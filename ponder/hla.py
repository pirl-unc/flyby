"""Species-agnostic MHC allele profiling, Parakeet 21-mer read counting, and immune-escape integration.

Uses ``mhcgnomes`` for species-agnostic MHC allele/gene normalization, ``datacache``
for cached IPD-IMGT/HLA reference retrieval, ``parakeet.FrozenHashTable`` for fast
2-bit-encoded discriminating 21-mer read counting, and ``pirlygenes`` for curated
APM / checkpoint / IFN-gamma / immune-escape gene sets.
"""

from __future__ import annotations

import gzip
import importlib
import json
import subprocess
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any

import datacache
import mhcgnomes
import numpy as np

from .cn import canonical_chrom, lookup_segment, resolve_array_backend
from .models import AnnotatedSv, CopyNumberResult, HlaAlleleCall, HlaImmuneResult, ImmuneGeneDisruption
from .sv import GRCH37_IMMUNE_LOCI, GRCH38_IMMUNE_LOCI

IMGT_HLA_RELEASE = "3650"
IMGT_HLA_NUC_URL = f"https://raw.githubusercontent.com/ANHIG/IMGTHLA/{IMGT_HLA_RELEASE}/fasta/hla_nuc.fasta"

GRCH38_MHC_REGION = ("chr6", 28_500_000, 33_600_000)
GRCH37_MHC_REGION = ("chr6", 28_000_000, 34_000_000)

_BASE_TO_2BIT: dict[int, int] = {
    ord("A"): 0,
    ord("a"): 0,
    ord("C"): 1,
    ord("c"): 1,
    ord("G"): 2,
    ord("g"): 2,
    ord("T"): 3,
    ord("t"): 3,
}

_COMPILED_KMER_KERNEL: dict[str, Any] = {}


def normalize_allele(allele: str) -> tuple[str, str]:
    """Normalize an MHC allele name via ``mhcgnomes`` to ``(two_field_allele, gene_name)``."""
    parsed = mhcgnomes.parse(allele, raise_on_error=False)
    if not isinstance(parsed, mhcgnomes.Allele):
        raise ValueError(f"Unrecognized MHC allele {allele!r}")
    if len(parsed.allele_fields) > 2:
        parsed = parsed.restrict_allele_fields(2)
    gene_str = parsed.gene.to_string() if parsed.gene is not None else parsed.gene_name
    return parsed.to_string(), gene_str


def fetch_imgt_hla_fasta(release: str = IMGT_HLA_RELEASE) -> Path:
    """Download and cache IPD-IMGT/HLA ``hla_nuc.fasta`` via ``datacache``."""
    url = f"https://raw.githubusercontent.com/ANHIG/IMGTHLA/{release}/fasta/hla_nuc.fasta"
    filename = f"imgt_hla_{release}_hla_nuc.fasta"
    return Path(datacache.fetch_file(url, filename=filename, subdir="ponder"))


def load_imgt_allele_sequences(
    fasta_path: str | Path,
    typed_alleles: Sequence[str],
) -> dict[str, str]:
    """Extract reference coding sequences from an IPD-IMGT/HLA FASTA for ``typed_alleles``."""
    targets: dict[str, str] = {}
    for raw in typed_alleles:
        canon, _ = normalize_allele(raw)
        targets[canon] = raw

    seqs: dict[str, list[str]] = {}
    active_key: str | None = None
    path = Path(fasta_path)
    opener = gzip.open if path.suffix == ".gz" else open

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                active_key = None
                parts = line[1:].strip().split()
                if len(parts) >= 2:
                    cand = parts[1]
                    parsed = mhcgnomes.parse(cand, raise_on_error=False)
                    if isinstance(parsed, mhcgnomes.Allele):
                        if len(parsed.allele_fields) > 2:
                            parsed = parsed.restrict_allele_fields(2)
                        canon = parsed.to_string()
                        if canon in targets and canon not in seqs:
                            active_key = canon
                            seqs[canon] = []
            elif active_key is not None:
                seqs[active_key].append(line.strip().upper())

    return {k: "".join(chunks) for k, chunks in seqs.items() if chunks}


def encode_kmers_2bit(seq: str, k: int = 21) -> list[int]:
    """Encode all valid canonical (min(fwd, revcomp)) k-mers of ``seq`` as 64-bit unsigned ints."""
    if not (1 <= k <= 31) or len(seq) < k:
        return []
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd = 0
    rev = 0
    valid_run = 0
    out: list[int] = []
    for ch in seq.encode("ascii", errors="ignore"):
        code = _BASE_TO_2BIT.get(ch)
        if code is None:
            fwd = 0
            rev = 0
            valid_run = 0
            continue
        fwd = ((fwd << 2) | code) & mask
        rev = (rev >> 2) | ((3 - code) << shift)
        valid_run += 1
        if valid_run >= k:
            out.append(fwd if fwd <= rev else rev)
    return out


def build_discriminating_kmer_index(
    allele_sequences: Mapping[str, str],
    *,
    k: int = 21,
) -> tuple[np.ndarray, np.ndarray, tuple[str, ...]]:
    """Build ``(keys_u64, allele_ids_i32, ordered_alleles)`` keeping k-mers unique to one allele."""
    ordered = tuple(sorted(allele_sequences))
    kmer_owner: dict[int, int] = {}
    ambiguous = -1

    for idx, allele in enumerate(ordered):
        seen_in_allele: set[int] = set()
        for code in encode_kmers_2bit(allele_sequences[allele], k=k):
            if code in seen_in_allele:
                continue
            seen_in_allele.add(code)
            prev = kmer_owner.get(code)
            if prev is None:
                kmer_owner[code] = idx
            elif prev != idx:
                kmer_owner[code] = ambiguous

    keys: list[int] = []
    vals: list[int] = []
    for code, owner in kmer_owner.items():
        if owner >= 0:
            keys.append(code)
            vals.append(owner)

    return (
        np.asarray(keys, dtype=np.uint64),
        np.asarray(vals, dtype=np.int32),
        ordered,
    )


def lookup_kmers_parakeet(table: Any, query_kmers: Any) -> Any:
    """Parakeet-compilable vectorized lookup over a ``FrozenHashTable``."""
    return np.array([table.get(q, np.int32(-1)) for q in query_kmers])


def compile_kmer_lookup(sub_backend: str) -> Any:
    """Compile and cache the Parakeet ``FrozenHashTable`` k-mer lookup kernel."""
    cached = _COMPILED_KMER_KERNEL.get(sub_backend)
    if cached is not None:
        return cached
    par = importlib.import_module("parakeet")
    compiled = par.jit(lookup_kmers_parakeet, backend=sub_backend)
    _COMPILED_KMER_KERNEL[sub_backend] = compiled
    return compiled


def count_allele_reads_from_sequences(
    sequences: Iterable[str],
    allele_sequences: Mapping[str, str],
    *,
    k: int = 21,
    min_hits_per_read: int = 1,
    backend: str = "auto",
) -> tuple[dict[str, int], str]:
    """Assign DNA or RNA read sequences to MHC alleles via discriminating 21-mer voting.

    Uses ``parakeet.FrozenHashTable`` when Parakeet is installed, falling back to an
    exact-parity Python dictionary lookup otherwise.
    """
    keys, vals, ordered = build_discriminating_kmer_index(allele_sequences, k=k)
    counts = {a: 0 for a in ordered}
    if len(keys) == 0:
        return counts, "python"

    resolved = resolve_array_backend(backend)
    use_parakeet = resolved.startswith("parakeet:") and len(keys) > 0
    sub_backend = resolved.split(":", 1)[1] if use_parakeet else ""

    read_offsets: list[int] = [0]
    all_kmers: list[int] = []
    for seq in sequences:
        kmers = encode_kmers_2bit(seq, k=k)
        all_kmers.extend(kmers)
        read_offsets.append(len(all_kmers))

    if not all_kmers:
        return counts, resolved if use_parakeet else "python"

    if use_parakeet:
        par = importlib.import_module("parakeet")
        # Avoid uint64 sentinel collision with empty_key=0 by shifting keys by +1.
        shifted_keys = keys + np.uint64(1)
        query = np.asarray(all_kmers, dtype=np.uint64) + np.uint64(1)
        table = par.FrozenHashTable.from_items(shifted_keys, vals, empty_key=0)
        kernel = compile_kmer_lookup(sub_backend)
        hits = np.asarray(kernel(table, query), dtype=np.int32)
        backend_used = resolved
    else:
        lut = {int(k_i): int(v_i) for k_i, v_i in zip(keys.tolist(), vals.tolist(), strict=True)}
        hits = np.asarray([lut.get(code, -1) for code in all_kmers], dtype=np.int32)
        backend_used = "python"

    n_alleles = len(ordered)
    for r_i in range(len(read_offsets) - 1):
        lo, hi = read_offsets[r_i], read_offsets[r_i + 1]
        if hi <= lo:
            continue
        read_hits = hits[lo:hi]
        valid = read_hits[read_hits >= 0]
        if valid.size == 0:
            continue
        tallies = np.bincount(valid, minlength=n_alleles)
        best_idx = int(np.argmax(tallies))
        best_cnt = int(tallies[best_idx])
        if best_cnt < min_hits_per_read:
            continue
        # Only count unambiguously assigned reads (strict winner).
        if int(np.sum(tallies == best_cnt)) == 1:
            counts[ordered[best_idx]] += 1

    return counts, backend_used


def iter_bam_region_sequences(bam_path: str | Path, region: str) -> Iterable[str]:
    """Stream primary read sequences overlapping ``region`` via ``pysam`` or ``samtools view``."""
    try:
        pysam = importlib.import_module("pysam")
    except ImportError:
        pysam = None

    if pysam is not None:
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            for read in bam.fetch(region=region):
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                    continue
                if read.query_sequence:
                    yield read.query_sequence
        return

    proc = subprocess.run(
        ["samtools", "view", "-F", "3844", str(bam_path), region],
        check=True,
        capture_output=True,
        text=True,
    )
    for line in proc.stdout.splitlines():
        cols = line.split("\t")
        if len(cols) >= 10 and cols[9] != "*":
            yield cols[9]


def count_allele_reads_from_bam(
    bam_path: str | Path,
    allele_sequences: Mapping[str, str],
    *,
    genome_build: str = "GRCh38",
    region: str | None = None,
    k: int = 21,
    backend: str = "auto",
) -> tuple[dict[str, int], str]:
    """Count discriminating 21-mer MHC allele reads directly from a DNA or RNA BAM."""
    if region is None:
        chrom, start, end = GRCH38_MHC_REGION if genome_build.upper().startswith("GRCH38") else GRCH37_MHC_REGION
        region = f"{chrom}:{start}-{end}"
    seqs = iter_bam_region_sequences(bam_path, region)
    return count_allele_reads_from_sequences(seqs, allele_sequences, k=k, backend=backend)


def curated_immune_escape_genes() -> dict[str, str]:
    """Return ``gene_symbol -> category`` from ``pirlygenes`` (with compact stdlib fallback)."""
    mapping: dict[str, str] = {}
    try:
        pg = importlib.import_module("pirlygenes")
        category_order = (
            ("MHC1_presentation", "mhc1_apm"),
            ("MHC2_presentation", "mhc2_apm"),
            ("Interferon_response", "ifng_pathway"),
            ("Immune_checkpoints", "checkpoint"),
            ("Immune_escape", "immune_escape"),
        )
        for pg_cat, label in category_order:
            for sym in sorted(pg.gene_set_symbols(pg_cat)):
                mapping.setdefault(str(sym).upper(), label)
    except Exception:
        fallback = {
            "HLA-A": "mhc1_apm",
            "HLA-B": "mhc1_apm",
            "HLA-C": "mhc1_apm",
            "B2M": "mhc1_apm",
            "TAP1": "mhc1_apm",
            "TAP2": "mhc1_apm",
            "TAPBP": "mhc1_apm",
            "NLRC5": "mhc1_apm",
            "ERAP1": "mhc1_apm",
            "ERAP2": "mhc1_apm",
            "CALR": "mhc1_apm",
            "PSMB8": "mhc1_apm",
            "PSMB9": "mhc1_apm",
            "PSMB10": "mhc1_apm",
            "CIITA": "mhc2_apm",
            "JAK1": "ifng_pathway",
            "JAK2": "ifng_pathway",
            "IFNGR1": "ifng_pathway",
            "IFNGR2": "ifng_pathway",
            "STAT1": "ifng_pathway",
            "IRF1": "ifng_pathway",
            "FAS": "ifng_pathway",
            "CASP8": "immune_escape",
            "CD274": "checkpoint",
            "PDCD1LG2": "checkpoint",
        }
        mapping.update(fallback)

    # Tumor-intrinsic T-cell exclusion / immune resistance drivers.
    for gene in ("PTEN", "STK11", "KEAP1", "CD58", "CDKN2A"):
        mapping.setdefault(gene, "immune_exclusion_driver")
    return mapping


def extract_somatic_variants_in_loci(
    somatic_vcf: str | Path | None,
    loci: Mapping[str, tuple[str, int, int]],
) -> dict[str, list[str]]:
    """Collect PASS somatic SNV/indel descriptions intersecting each curated locus."""
    hits: dict[str, list[str]] = {}
    if somatic_vcf is None or not Path(somatic_vcf).is_file():
        return hits
    path = Path(somatic_vcf)
    opener = gzip.open if path.suffix == ".gz" else open
    by_chrom: dict[str, list[tuple[str, int, int]]] = {}
    for gene, (c, s, e) in loci.items():
        by_chrom.setdefault(canonical_chrom(c), []).append((gene, s, e))

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 7:
                continue
            chrom = canonical_chrom(cols[0])
            regions = by_chrom.get(chrom)
            if not regions:
                continue
            filt = cols[6]
            if filt not in ("PASS", "."):
                continue
            pos = int(cols[1])
            ref, alt = cols[3], cols[4].split(",", 1)[0]
            for gene, gs, ge in regions:
                if gs <= pos <= ge:
                    hits.setdefault(gene, []).append(f"{chrom}:{pos}:{ref}>{alt}")
    return hits


def profile_hla(
    typed_alleles: Sequence[str],
    *,
    cn_result: CopyNumberResult | None = None,
    dna_counts: Mapping[str, int] | None = None,
    normal_dna_counts: Mapping[str, int] | None = None,
    rna_counts: Mapping[str, int] | None = None,
    somatic_vcf: str | Path | None = None,
    annotated_svs: Sequence[AnnotatedSv] = (),
    gene_tpm: Mapping[str, float] | None = None,
    genome_build: str = "GRCh38",
    loh_dna_fraction_threshold: float = 0.18,
    silenced_rna_fraction_threshold: float = 0.08,
    silenced_tpm_threshold: float = 1.0,
    backend_used: str = "python",
    output_json: str | Path | None = None,
) -> HlaImmuneResult:
    """Synthesize allele-specific MHC status and curated immune-escape disruption.

    Combines joint purity, ``chr6p`` allele-specific CN, DNA/RNA 21-mer read counts,
    somatic HLA/APM SNVs/indels, and focal HLA/immune-locus SVs. Never fabricates
    ``intact`` calls for heterozygous alleles lacking allelic read support.
    """
    loci = GRCH38_IMMUNE_LOCI if genome_build.upper().startswith("GRCH38") else GRCH37_IMMUNE_LOCI
    mhc_c, mhc_s, mhc_e = GRCH38_MHC_REGION if genome_build.upper().startswith("GRCH38") else GRCH37_MHC_REGION
    segments = cn_result.segments if cn_result is not None else ()
    purity = cn_result.purity if cn_result is not None else 1.0

    mhc_seg = lookup_segment(segments, mhc_c, mhc_s, mhc_e) if segments else None
    chr6p_loh = bool(mhc_seg.loh) if mhc_seg is not None else False
    chr6p_baf = mhc_seg.minor_baf if mhc_seg is not None else None

    somatic_by_gene = extract_somatic_variants_in_loci(somatic_vcf, loci)
    svs_by_gene: dict[str, list[AnnotatedSv]] = {}
    for asv in annotated_svs:
        for gene in asv.affected_genes:
            svs_by_gene.setdefault(gene, []).append(asv)

    tpm_upper = {k.upper(): float(v) for k, v in (gene_tpm or {}).items()}
    norm_dna: dict[str, int] = {}
    for raw_a, cnt in (dna_counts or {}).items():
        canon, _ = normalize_allele(raw_a)
        norm_dna[canon] = norm_dna.get(canon, 0) + int(cnt)
    norm_n_dna: dict[str, int] = {}
    for raw_a, cnt in (normal_dna_counts or {}).items():
        canon, _ = normalize_allele(raw_a)
        norm_n_dna[canon] = norm_n_dna.get(canon, 0) + int(cnt)
    norm_rna: dict[str, int] = {}
    for raw_a, cnt in (rna_counts or {}).items():
        canon, _ = normalize_allele(raw_a)
        norm_rna[canon] = norm_rna.get(canon, 0) + int(cnt)

    by_gene: dict[str, list[str]] = {}
    for raw_a in typed_alleles:
        canon, gene = normalize_allele(raw_a)
        by_gene.setdefault(gene, []).append(canon)

    allele_calls: list[HlaAlleleCall] = []
    for gene, alleles in sorted(by_gene.items()):
        unique_alleles = list(dict.fromkeys(alleles))
        is_het = len(unique_alleles) >= 2
        g_reg = loci.get(gene)
        g_seg = lookup_segment(segments, *g_reg) if (segments and g_reg) else mhc_seg
        g_cn_tot = g_seg.cn_total if g_seg is not None else None
        g_cn_min = g_seg.cn_minor if g_seg is not None else None
        g_muts = tuple(somatic_by_gene.get(gene, ()))
        g_svs = tuple(f"{s.event.svtype}:{s.event.sv_id}" for s in svs_by_gene.get(gene, ()))
        g_tpm = tpm_upper.get(gene.upper())

        dna_tot = sum(norm_dna.get(a, 0) for a in unique_alleles)
        n_dna_tot = sum(norm_n_dna.get(a, 0) for a in unique_alleles)
        rna_tot = sum(norm_rna.get(a, 0) for a in unique_alleles)

        for a in unique_alleles:
            d_cnt = norm_dna.get(a, 0)
            nd_cnt = norm_n_dna.get(a, 0)
            r_cnt = norm_rna.get(a, 0)
            d_frac = (d_cnt / dna_tot) if dna_tot > 0 else None
            nd_frac = (nd_cnt / n_dna_tot) if n_dna_tot > 0 else None
            r_frac = (r_cnt / rna_tot) if rna_tot > 0 else None

            # Normalize tumor DNA allelic fraction against matched-normal baseline if available.
            adj_d_frac = d_frac
            if d_frac is not None and nd_frac is not None and nd_frac > 0.05:
                adj_d_frac = d_frac / (2.0 * nd_frac)

            allele_cn: float | None = None
            if adj_d_frac is not None and g_cn_tot is not None:
                allele_cn = max(
                    0.0, (adj_d_frac * (2.0 * (1.0 - purity) + purity * g_cn_tot) - (1.0 - purity)) / max(purity, 1e-4)
                )

            status = "intact"
            note_parts: list[str] = []

            if g_svs:
                status = "sv_disrupted_dna"
                note_parts.append(f"disrupting_svs={','.join(g_svs)}")
            elif not is_het and g_seg is not None and g_seg.cn_total == 0:
                status = "lost_dna"
                note_parts.append("homozygous_deletion")
            elif (
                is_het
                and adj_d_frac is not None
                and (
                    (allele_cn is not None and allele_cn < 0.45)
                    or (chr6p_loh and adj_d_frac < 0.25)
                    or adj_d_frac < loh_dna_fraction_threshold
                )
            ):
                status = "lost_dna"
                note_parts.append(f"dna_frac={adj_d_frac:.3f}")
            elif g_muts:
                status = "mutated_dna"
                note_parts.append(f"somatic={','.join(g_muts)}")
            elif (is_het and r_frac is not None and r_frac < silenced_rna_fraction_threshold) or (
                g_tpm is not None and g_tpm < silenced_tpm_threshold
            ):
                status = "silenced_rna"
                note_parts.append(f"rna_frac={r_frac:.3f}" if r_frac is not None else f"tpm={g_tpm:.2f}")
            elif is_het and d_frac is None and r_frac is None:
                status = "unassessed"
                note_parts.append("no_allele_specific_dna_or_rna_counts")
            elif not is_het and g_seg is None and d_frac is None:
                status = "unassessed"
                note_parts.append("no_cn_or_dna_counts")
            else:
                if d_frac is not None:
                    note_parts.append(f"dna_frac={d_frac:.3f}")
                if r_frac is not None:
                    note_parts.append(f"rna_frac={r_frac:.3f}")

            allele_calls.append(
                HlaAlleleCall(
                    allele=a,
                    gene=gene,
                    status=status,
                    dna_reads=d_cnt,
                    normal_dna_reads=nd_cnt,
                    rna_reads=r_cnt,
                    chr6p_cn_total=g_cn_tot,
                    chr6p_cn_minor=g_cn_min,
                    somatic_variants=g_muts,
                    disrupting_svs=g_svs,
                    evidence_note="; ".join(note_parts),
                )
            )

    # Build unified immune-escape / APM / checkpoint / immune-exclusion disruption table.
    curated = curated_immune_escape_genes()
    immune_rows: list[ImmuneGeneDisruption] = []
    for gene, category in sorted(curated.items()):
        coord = loci.get(gene)
        seg = lookup_segment(segments, *coord) if (segments and coord) else None
        muts = tuple(somatic_by_gene.get(gene, ()))
        svs = tuple(f"{s.event.svtype}:{s.event.sv_id}" for s in svs_by_gene.get(gene, ()))
        tpm = tpm_upper.get(gene)

        homdel = bool(seg is not None and seg.cn_total == 0)
        loh = bool(seg is not None and seg.loh)
        focal_del_sv = any(s.event.svtype == "DEL" for s in svs_by_gene.get(gene, ()))
        disrupted = bool(homdel or muts or svs or (tpm is not None and tpm < 1.0 and category == "mhc1_apm"))

        summary_bits: list[str] = []
        if homdel:
            summary_bits.append("homozygous_deletion")
        elif loh:
            summary_bits.append(f"LOH({seg.cn_major}+{seg.cn_minor})" if seg else "LOH")
        if focal_del_sv and loh:
            summary_bits.append("biallelic_focal_sv_in_loh")
        elif svs:
            summary_bits.append(f"sv={','.join(svs)}")
        if muts:
            summary_bits.append(f"somatic={','.join(muts)}")
        if tpm is not None:
            summary_bits.append(f"tpm={tpm:.1f}")

        immune_rows.append(
            ImmuneGeneDisruption(
                gene=gene,
                category=category,
                cn_major=seg.cn_major if seg else None,
                cn_minor=seg.cn_minor if seg else None,
                cn_total=seg.cn_total if seg else None,
                loh=loh,
                homozygous_deletion=homdel,
                somatic_variants=muts,
                disrupting_svs=svs,
                rna_tpm=round(tpm, 3) if tpm is not None else None,
                disrupted=disrupted,
                summary="; ".join(summary_bits) if summary_bits else "intact",
            )
        )

    result = HlaImmuneResult(
        alleles=tuple(allele_calls),
        immune_genes=tuple(immune_rows),
        chr6p_mhc_loh=chr6p_loh,
        chr6p_mhc_minor_baf=chr6p_baf,
        backend_used=backend_used,
    )
    if output_json is not None:
        write_mhc_allele_status_json(result, output_json)
    return result


def write_mhc_allele_status_json(result: HlaImmuneResult, path: str | Path) -> Path:
    """Write Vaxrank-compatible ``mhc_allele_status.json``."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result.to_vaxrank_mhc_allele_status(), indent=2) + "\n", encoding="utf-8")
    return out
