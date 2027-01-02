"""Species-agnostic MHC allele profiling, Parakeet 21-mer read counting, and immune-escape integration.

Uses ``mhcgnomes`` for species-agnostic MHC allele/gene normalization, ``datacache``
for cached IPD-IMGT/HLA reference retrieval, ``parakeet.FrozenHashTable`` for fast
2-bit-encoded discriminating 21-mer read counting, and ``pirlygenes`` for curated
APM / checkpoint / IFN-gamma / immune-escape gene sets.
"""

from __future__ import annotations

import importlib
import json
import subprocess
from collections.abc import Callable, Iterable, Mapping, Sequence
from functools import lru_cache
from pathlib import Path
from typing import Any

import datacache
import mhcgnomes
import numpy as np

from .cn import lookup_segment, resolve_array_backend
from .common import MAX_NORMAL_VAF, alignment, read_count, validate_build
from .libraries import molecule_key
from .loci import GeneIntervals, gene_loci
from .models import AnnotatedSv, CopyNumberResult, HlaAlleleCall, HlaImmuneResult, ImmuneGeneDisruption
from .variants import TRUNCATING, Variant, read_variants, variants_by_gene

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


@lru_cache(maxsize=65536)
def _allele_names(allele: str) -> tuple[str, str, str]:
    """Keep the reference name separate from the two-field reporting name."""
    parsed = mhcgnomes.parse(allele, raise_on_error=False)
    if not isinstance(parsed, mhcgnomes.Allele):
        raise ValueError(f"Unrecognized MHC allele {allele!r}")
    full = parsed.to_string()
    if len(parsed.allele_fields) > 2:
        parsed = parsed.restrict_allele_fields(2)
    gene_str = parsed.gene.to_string() if parsed.gene is not None else parsed.gene_name
    return full, parsed.to_string(), gene_str


def normalize_allele(allele: str) -> tuple[str, str]:
    """Normalize an MHC allele name via ``mhcgnomes`` to ``(two_field_allele, gene_name)``."""
    _, name, gene = _allele_names(allele)
    return name, gene


def _counting_panel(references: Mapping[str, str]) -> dict[str, str]:
    """Give all templates for a typed two-field allele one vote per word.

    Both encoders discard words containing N, so no word crosses a template boundary.
    This representation is only for counting after typing.
    """
    groups: dict[str, dict[str, None]] = {}
    for name, seq in references.items():
        groups.setdefault(normalize_allele(name)[0], {})[seq] = None
    return {name: "N".join(seqs) for name, seqs in groups.items()}


def fetch_imgt_hla_fasta(release: str = IMGT_HLA_RELEASE, *, genomic: bool = False) -> Path:
    """Download and cache the genomic or spliced IPD-IMGT/HLA reference via ``datacache``."""
    name = "hla_gen.fasta" if genomic else "hla_nuc.fasta"
    url = f"https://raw.githubusercontent.com/ANHIG/IMGTHLA/{release}/fasta/{name}"
    if genomic:
        url += ".zip"
    return Path(datacache.fetch_file(url, filename=f"imgt_hla_{release}_{name}", subdir="flyby", decompress=genomic))


_BASE_LOOKUP = np.array([_BASE_TO_2BIT.get(i, 4) for i in range(256)], dtype=np.uint8)


def _word_windows(seq: str, k: int) -> tuple[np.ndarray, np.ndarray]:
    """Build all k-mers by doubling adjacent blocks, excluding ambiguous bases."""
    bases = _BASE_LOOKUP[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]
    valid = bases < 4
    forward = bases.astype(np.uint64)
    reverse = 3 - (forward & 3)
    size = 1
    while size < k:
        # A suffix of the second block fills the last partial doubling.
        step = min(size, k - size)
        mask = (1 << (2 * step)) - 1
        forward = (forward[:-step] << (2 * step)) | (forward[step:] & mask)
        reverse = (reverse[step:] << (2 * step)) | (reverse[:-step] & mask)
        valid = valid[:-step] & valid[step:]
        size += step
    return np.minimum(forward, reverse), valid


def _word_array(seq: str, k: int) -> np.ndarray:
    codes, valid = _word_windows(seq, k)
    return codes[valid]


def encode_kmers_2bit(seq: str, k: int = 21) -> list[int]:
    """Encode all valid canonical (min(fwd, revcomp)) k-mers of ``seq`` as 64-bit unsigned ints."""
    if not (1 <= k <= 31) or len(seq) < k:
        return []
    if len(seq) >= 512:
        return _word_array(seq, k).tolist()
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd = 0
    rev = 0
    valid_run = 0
    out: list[int] = []
    for ch in seq.encode("ascii", errors="replace"):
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
    on_assignment: Callable[[int, str], None] | None = None,
    backend: str = "auto",
) -> tuple[dict[str, int], str]:
    """Assign DNA or RNA read sequences to MHC alleles via discriminating 21-mer voting.

    Uses ``parakeet.FrozenHashTable`` when Parakeet is installed, falling back to an
    exact-parity Python dictionary lookup otherwise.
    """
    if not 1 <= k <= 31 or min_hits_per_read < 1:
        raise ValueError("Expected positive min_hits_per_read and k in [1, 31]")
    # A two-field FASTA selection can include multiple nucleotide templates.
    # Keep the original keys for generic counters and already unique panels.
    if any("*" in name and name.count(":") >= 2 for name in allele_sequences):
        grouped = _counting_panel(allele_sequences)
        if len(grouped) < len(allele_sequences):
            allele_sequences = grouped
    resolved = resolve_array_backend(backend)
    if k == 21 and len(allele_sequences) == 2 and resolved.startswith("parakeet:"):
        from ._hla_kernel import count_pair

        return count_pair(
            sequences, tuple(sorted(allele_sequences.items())), min_hits_per_read, on_assignment, resolved
        )
    keys, vals, ordered = build_discriminating_kmer_index(allele_sequences, k=k)
    counts = {a: 0 for a in ordered}
    if len(keys) == 0:
        return counts, "python"

    use_parakeet = resolved.startswith("parakeet:") and len(keys) > 0
    sub_backend = resolved.split(":", 1)[1] if use_parakeet else ""

    if use_parakeet:
        par = importlib.import_module("parakeet")
        table = par.FrozenHashTable.from_items(keys + np.uint64(1), vals, empty_key=0)
        kernel = compile_kmer_lookup(sub_backend)

        def lookup(batch: list[int]) -> np.ndarray:
            return np.asarray(kernel(table, np.asarray(batch, dtype=np.uint64) + np.uint64(1)), dtype=np.int32)
    else:
        lut = dict(zip(keys.tolist(), vals.tolist(), strict=True))

        def lookup(batch: list[int]) -> np.ndarray:
            return np.fromiter((lut.get(code, -1) for code in batch), dtype=np.int32)

    processed = 0

    def accumulate(batch: list[int], offsets: list[int]) -> None:
        if not batch:
            return
        hits = lookup(batch)
        for i, end in enumerate(offsets[1:]):
            subset = hits[offsets[i] : end]
            valid = subset[subset >= 0]
            if valid.size:
                ids, votes = np.unique(valid, return_counts=True)
                top = int(np.argmax(votes))
                if votes[top] >= min_hits_per_read and np.count_nonzero(votes == votes[top]) == 1:
                    allele = ordered[int(ids[top])]
                    counts[allele] += 1
                    if on_assignment:
                        on_assignment(processed + i, allele)

    offsets = [0]
    batch: list[int] = []
    for seq in sequences:
        batch.extend(encode_kmers_2bit(seq, k))
        offsets.append(len(batch))
        if len(batch) >= 131072 or len(offsets) > 4096:
            accumulate(batch, offsets)
            processed += len(offsets) - 1
            batch, offsets = [], [0]
    accumulate(batch, offsets)
    return counts, resolved if use_parakeet else "python"


def alignment_regions(names: Sequence[str], region: str, *, gene: str | None = None) -> list[str]:
    """Resolve primary names and MHC alternate haplotypes without guessing ALT offsets."""
    name, _, interval = region.partition(":")
    alt = name[3:] if name.startswith("chr") else "chr" + name
    primary = next((n for n in (name, alt) if n in names), None)
    regions = [primary + ":" + interval if interval else primary] if primary else []
    if name in ("chr6", "6"):
        regions.extend(n for n in names if n.removeprefix("chr").startswith(("6_GL", "6_KI")) and n.endswith("_alt"))
        if gene:
            # GRCh38 analysis sets include allele contigs. Their labels guide
            # extraction by locus only. Never use them as allele observations.
            regions.extend(n for n in names if n.startswith(gene + "*"))
    return regions


class _Mates:
    """Link primary mates within one locus and read group for blind exome typing."""

    def __init__(self) -> None:
        self.pending: dict[tuple[str, str, int, int, int], str] = {}

    def add(self, seq: str, name: str, group: str, flag: int, pos: int, mate: int) -> str | None:
        end = flag & 0xC0
        if not flag & 1 or flag & 8 or end not in (64, 128) or mate < 0 or not name or name == "*":
            return seq
        key = (group, name, end, pos, mate)
        partner = self.pending.pop((group, name, end ^ 0xC0, mate, pos), None)
        if partner is not None:
            # An N breaks every boundary word. The two ends contribute one
            # compatibility vote and overlapping words count once.
            return partner + "N" + seq if end == 128 else seq + "N" + partner
        if key in self.pending:
            return seq
        self.pending[key] = seq
        return None


def iter_molecule_sequences(bam_path, region, *, reference_filename=None, gene=None, stats=None):
    """Use one primary alignment per corrected cell/UMI at a locus.

    Prefer the longest aligned sequence, then mapping quality. Resolve
    ties by read name and sequence regardless of BAM order or allele.
    """
    best = {}
    alignments = tagged = 0
    with alignment(bam_path, reference_filename) as bam:
        for reg in alignment_regions(bam.references, region, gene=gene):
            records = bam.fetch(contig=reg) if reg.startswith("HLA-") else bam.fetch(region=reg)
            for read in records:
                if read.flag & 0xF04 or not read.query_sequence:
                    continue
                alignments += 1
                key = molecule_key(read)
                if key is None:
                    continue
                tagged += 1
                candidate = (
                    read.query_alignment_length, read.mapping_quality, read.query_name or "", read.query_sequence
                )
                if key not in best or candidate > best[key]:
                    best[key] = candidate
    if stats is not None:
        stats.update(alignments=alignments, tagged=tagged, molecules=len(best))
    for record in best.values():
        yield record[-1]


def iter_bam_region_sequences(
    bam_path: str | Path,
    region: str,
    *,
    reference_filename: str | Path | None = None,
    gene: str | None = None,
    link_mates: bool = False,
) -> Iterable[str]:
    """Stream primary read sequences overlapping region via pysam or samtools."""
    try:
        bam = alignment(bam_path, reference_filename)
    except ImportError:
        opts = ["-T", str(reference_filename)] if reference_filename else []
        header = subprocess.run(
            ["samtools", "view", "-H", *opts, str(bam_path)], check=True, capture_output=True, text=True
        )
        names = [
            x[3:]
            for line in header.stdout.splitlines()
            if line.startswith("@SQ")
            for x in line.split()
            if x.startswith("SN:")
        ]
        for reg in alignment_regions(names, region, gene=gene):
            if reg.startswith("HLA-"):
                reg = "{" + reg + "}"  # Quote colons in a samtools region.
            proc = subprocess.run(
                ["samtools", "view", "-F", "3844", *opts, str(bam_path), reg],
                check=True,
                capture_output=True,
                text=True,
            )
            mates = _Mates() if link_mates else None
            for line in proc.stdout.splitlines():
                cols = line.split("\t")
                if len(cols) < 10 or cols[9] == "*":
                    continue
                if mates is None or cols[6] not in ("=", cols[2]):
                    yield cols[9]
                    continue
                group = next((tag[5:] for tag in cols[11:] if tag.startswith("RG:Z:")), "")
                hit = mates.add(cols[9], cols[0], group, int(cols[1]), int(cols[3]) - 1, int(cols[7]) - 1)
                if hit is not None:
                    yield hit
            if mates is not None:
                yield from mates.pending.values()
        return
    with bam:
        for reg in alignment_regions(bam.references, region, gene=gene):
            records = bam.fetch(contig=reg) if reg.startswith("HLA-") else bam.fetch(region=reg)
            mates = _Mates() if link_mates else None
            for read in records:
                if read.flag & 0xF04 or not read.query_sequence:
                    continue
                if mates is None or read.next_reference_id != read.reference_id:
                    yield read.query_sequence
                    continue
                group = read.get_tag("RG") if read.has_tag("RG") else ""
                hit = mates.add(
                    read.query_sequence,
                    read.query_name,
                    group,
                    read.flag,
                    read.reference_start,
                    read.next_reference_start,
                )
                if hit is not None:
                    yield hit
            if mates is not None:
                yield from mates.pending.values()


def hla_region(gene: str, genome_build: str, gene_intervals: GeneIntervals | None = None) -> str:
    """Use a gene-specific lookup with flanks for each typed locus."""
    loci = gene_loci(genome_build, gene_intervals)
    if gene.upper() in loci:
        chrom, start, end = loci[gene.upper()]
        return f"{chrom}:{max(1, start - 2000)}-{end + 2000}"
    if gene and not gene.startswith("HLA-"):
        raise ValueError(f"Provide a gene BED interval for {gene}")
    chrom, start, end = GRCH38_MHC_REGION if genome_build == "GRCh38" else GRCH37_MHC_REGION
    return f"{chrom}:{start}-{end}"


def count_allele_reads_from_bam(
    bam_path: str | Path,
    allele_sequences: Mapping[str, str],
    *,
    genome_build: str = "GRCh38",
    region: str | None = None,
    gene_intervals: GeneIntervals | None = None,
    reference_filename: str | Path | None = None,
    k: int = 21,
    backend: str = "auto",
) -> tuple[dict[str, int], str]:
    """Count discriminating 21-mer MHC allele reads directly from a DNA or RNA BAM."""
    validate_build(genome_build)
    genes = {normalize_allele(a)[1] for a in allele_sequences}
    if region is None:
        counts: dict[str, int] = {}
        backends = set()
        for gene in sorted(genes):
            refs = {a: s for a, s in allele_sequences.items() if normalize_allele(a)[1] == gene}
            seqs = iter_bam_region_sequences(
                bam_path,
                hla_region(gene, genome_build, gene_intervals),
                reference_filename=reference_filename,
                gene=gene,
            )
            subcounts, used = count_allele_reads_from_sequences(seqs, refs, k=k, backend=backend)
            counts.update(subcounts)
            backends.add(used)
        return counts, ",".join(sorted(backends)) or "python"
    seqs = iter_bam_region_sequences(bam_path, region, reference_filename=reference_filename)
    return count_allele_reads_from_sequences(seqs, allele_sequences, k=k, backend=backend)


def curated_immune_escape_genes() -> dict[str, str]:
    """Return ``gene_symbol -> category`` from ``pirlygenes`` (with compact stdlib fallback)."""
    mapping: dict[str, str] = {}
    try:
        pg = importlib.import_module("pirlygenes.load_dataset")
        frame = pg.get_data("gene-sets")
        category_order = (
            ("MHC1_presentation", "mhc1_apm"),
            ("MHC2_presentation", "mhc2_apm"),
            ("Interferon_response", "ifng_pathway"),
            ("Immune_checkpoints", "checkpoint"),
            ("Immune_escape", "immune_escape"),
        )
        for pg_cat, label in category_order:
            for sym in sorted(frame.loc[frame["Category"] == pg_cat, "Symbol"]):
                mapping.setdefault(str(sym).upper(), label)
    except (ImportError, OSError, KeyError):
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


def reconcile_rna_counts(
    libraries: Mapping[str, Mapping[str, int]], minimum: int, *, typed_alleles: Sequence[str] = ()
) -> tuple[dict[str, int], list[dict[str, Any]], list[str]]:
    """Pool only complete pairs without convincing reversals of the favored allele."""
    by_gene: dict[str, set[str]] = {}
    normalized: dict[str, dict[str, int]] = {}
    for name, counts in libraries.items():
        if not isinstance(name, str) or not name.strip() or not isinstance(counts, Mapping) or not counts:
            raise ValueError("Expected named libraries of allele counts")
        normalized[name] = values = {}
        for raw, count in counts.items():
            count = read_count(count, "HLA RNA count")
            allele, gene = normalize_allele(raw)
            by_gene.setdefault(gene, set()).add(allele)
            values[allele] = values.get(allele, 0) + count
    # The observed libraries may cover only a subset of the typed panel.
    for raw in typed_alleles:
        allele, gene = normalize_allele(raw)
        if gene in by_gene:
            by_gene[gene].add(allele)
    pooled: dict[str, int] = {}
    rows, conflicts = [], []
    for gene, members in sorted(by_gene.items()):
        pair = sorted(members)
        totals = dict.fromkeys(pair, 0)
        directions = set()
        for name, values in normalized.items():
            observed = [a for a in pair if a in values]
            complete = len(observed) == len(pair) == 2
            depth = sum(values[a] for a in observed)
            if complete and depth >= minimum:
                # Score test of equal shares. Require a practical 60:40 difference too.
                delta = values[pair[0]] - values[pair[1]]
                if abs(delta) >= 0.2 * depth and delta**2 > 1.96**2 * depth:
                    directions.add(delta > 0)
            for a in observed:
                if complete or len(pair) == 1:
                    totals[a] += values[a]
                rows.append(
                    dict(
                        gene=gene,
                        library=name,
                        allele=a,
                        reads=values[a],
                        share=values[a] / depth if complete and depth >= minimum else None,
                    )
                )
        if len(directions) > 1:
            conflicts.append(gene)
        elif len(pair) == 1 or (len(pair) == 2 and any(members <= v.keys() for v in normalized.values())):
            pooled.update(totals)
    return pooled, rows, conflicts


def profile_hla(
    typed_alleles: Sequence[str] = (),
    *,
    variants: Sequence[Variant] | None = None,
    inferred: bool = False,
    cn_result: CopyNumberResult | None = None,
    dna_counts: Mapping[str, int] | None = None,
    normal_dna_counts: Mapping[str, int] | None = None,
    rna_counts: Mapping[str, int] | None = None,
    somatic_vcf: str | Path | None = None,
    annotated_svs: Sequence[AnnotatedSv] = (),
    gene_tpm: Mapping[str, float] | None = None,
    genome_build: str = "GRCh38",
    gene_intervals: GeneIntervals | None = None,
    purity: float | None = None,
    min_allele_reads: int = 20,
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
    if min_allele_reads < 1:
        raise ValueError("min_allele_reads must be positive")
    loci = gene_loci(genome_build, gene_intervals)
    mhc_c, mhc_s, mhc_e = GRCH38_MHC_REGION if genome_build.upper().startswith("GRCH38") else GRCH37_MHC_REGION
    segments = cn_result.segments if cn_result is not None else ()
    if purity is None and cn_result and cn_result.purity_identifiable:
        purity = cn_result.purity
    if purity is not None and not 0 < purity <= 1:
        raise ValueError("Purity must be in (0, 1]")

    mhc_seg = lookup_segment(segments, mhc_c, mhc_s, mhc_e) if segments else None
    chr6p_loh = bool(mhc_seg.loh) if mhc_seg is not None else False
    chr6p_baf = mhc_seg.minor_baf if mhc_seg is not None else None

    if variants is None:
        variants = tuple(read_variants(somatic_vcf)) if somatic_vcf is not None else ()
    # A measured zero cannot establish a damaging tumor event. Keep sites-only
    # annotations eligible when no allelic measurement is available.
    somatic_by_gene = variants_by_gene(
        [v for v in variants if not v.has_zero_tumor_support], genome_build, gene_intervals
    )
    normal_supported = {v.mutation_id for v in variants if (v.normal_vaf or 0) >= MAX_NORMAL_VAF}
    transcribed = {v.mutation_id for v in variants if (v.rna_alt or 0) >= 2}
    svs_by_gene: dict[str, list[AnnotatedSv]] = {}
    for asv in annotated_svs:
        if (asv.event.normal_vaf or 0) >= MAX_NORMAL_VAF:
            continue
        for gene in asv.affected_genes:
            svs_by_gene.setdefault(gene, []).append(asv)

    tpm_upper = {k.upper(): float(v) for k, v in (gene_tpm or {}).items()}
    norm_dna: dict[str, int] = {}
    for raw_a, cnt in (dna_counts or {}).items():
        canon, _ = normalize_allele(raw_a)
        norm_dna[canon] = norm_dna.get(canon, 0) + read_count(cnt, "HLA allele count")
    norm_n_dna: dict[str, int] = {}
    for raw_a, cnt in (normal_dna_counts or {}).items():
        canon, _ = normalize_allele(raw_a)
        norm_n_dna[canon] = norm_n_dna.get(canon, 0) + read_count(cnt, "HLA allele count")
    norm_rna: dict[str, int] = {}
    for raw_a, cnt in (rna_counts or {}).items():
        canon, _ = normalize_allele(raw_a)
        norm_rna[canon] = norm_rna.get(canon, 0) + read_count(cnt, "HLA allele count")

    by_gene: dict[str, list[str]] = {}
    for raw_a in typed_alleles or sorted(set(norm_dna) | set(norm_n_dna) | set(norm_rna)):
        canon, gene = normalize_allele(raw_a)
        by_gene.setdefault(gene, []).append(canon)

    allele_calls: list[HlaAlleleCall] = []
    for gene, alleles in sorted(by_gene.items()):
        unique_alleles = list(dict.fromkeys(alleles))
        typed_pair = len(unique_alleles) == 2 and not inferred
        g_reg = loci.get(gene)
        g_seg = lookup_segment(segments, g_reg[0], g_reg[1] - 1, g_reg[2]) if (segments and g_reg) else None
        g_cn_tot = g_seg.cn_total if g_seg is not None else None
        g_cn_min = g_seg.cn_minor if g_seg is not None else None
        g_muts = tuple(
            mid
            for mid, effects in somatic_by_gene.get(gene, {}).items()
            if mid not in normal_supported
            and (
                effects
                & (
                    TRUNCATING
                    | {
                        "missense_variant",
                        "missense_mutation",
                        "inframe_insertion",
                        "inframe_deletion",
                        "protein_altering_variant",
                        "coding_sequence_variant",
                    }
                )
            )
        )
        g_svs = tuple(f"{s.event.svtype}:{s.event.sv_id}" for s in svs_by_gene.get(gene, ()))
        g_tpm = tpm_upper.get(gene.upper())

        dna_tot = sum(norm_dna.get(a, 0) for a in unique_alleles)
        n_dna_tot = sum(norm_n_dna.get(a, 0) for a in unique_alleles)
        rna_tot = sum(norm_rna.get(a, 0) for a in unique_alleles)

        # Gate fractions at their source so the caller, report and Vaxrank
        # all see the same evidence. Keep raw counts even below threshold.
        dna_ok = dna_tot >= min_allele_reads and all(x in norm_dna for x in unique_alleles)
        normal_ok = n_dna_tot >= min_allele_reads and all(x in norm_n_dna for x in unique_alleles)
        rna_ok = rna_tot >= min_allele_reads and all(x in norm_rna for x in unique_alleles)
        for a in unique_alleles:
            d_frac = norm_dna[a] / dna_tot if typed_pair and dna_ok else None
            nd_frac = norm_n_dna[a] / n_dna_tot if typed_pair and normal_ok else None
            r_frac = norm_rna[a] / rna_tot if typed_pair and rna_ok else None

            # Normalize tumor DNA allelic fraction against matched-normal baseline if available.
            adj_d_frac = d_frac
            skewed_normal = nd_frac is not None and not 0.05 < nd_frac < 0.95
            if skewed_normal:
                # The assay may be dropping this allele in both specimens.
                adj_d_frac = None
            elif d_frac is not None and nd_frac is not None:
                adj_d_frac = d_frac * (1 - nd_frac) / (d_frac * (1 - nd_frac) + (1 - d_frac) * nd_frac)

            allele_cn: float | None = None
            if adj_d_frac is not None and g_cn_tot is not None and purity is not None:
                allele_cn = max(
                    0.0, (adj_d_frac * (2.0 * (1.0 - purity) + purity * g_cn_tot) - (1.0 - purity)) / max(purity, 1e-4)
                )

            status = "intact"
            note_parts: list[str] = []

            if skewed_normal:
                note_parts.append("unreliable_normal_allele_balance")
            if inferred:
                note_parts.append("provisional_reference_match")
            if g_svs or g_muts:
                note_parts.append("unphased_locus_event")
            if inferred:
                status = "unassessed"
            elif len(unique_alleles) > 2:
                status = "unassessed"
                note_parts.append("ambiguous_typing_more_than_two_alleles")
            elif g_cn_tot == 0:
                status = "lost_dna"
                note_parts.append("homozygous_deletion")
            elif adj_d_frac is not None and (
                (allele_cn is not None and allele_cn < 0.45)
                or (g_seg and g_seg.loh and adj_d_frac < 0.25)
                or adj_d_frac < loh_dna_fraction_threshold
            ):
                status = "lost_dna"
                note_parts.append("allelic_imbalance")
            elif r_frac is not None and r_frac < silenced_rna_fraction_threshold:
                status = "silenced_rna"
                note_parts.append("relative_rna_depletion")
            elif skewed_normal and not rna_ok:
                status = "unassessed"
            elif not dna_ok and not rna_ok:
                status = "unassessed"
                note_parts.append("insufficient_allelic_support")
            elif g_svs or g_muts:
                status = "unassessed"
            elif g_tpm is not None and g_tpm < silenced_tpm_threshold:
                status = "unassessed"
                note_parts.append("low_bulk_expression")
            if d_frac is not None:
                note_parts.append(f"dna_frac={d_frac:.3f}")
            if r_frac is not None:
                note_parts.append(f"rna_frac={r_frac:.3f}")
            allele_calls.append(
                HlaAlleleCall(
                    allele=a,
                    gene=gene,
                    status=status,
                    dna_reads=norm_dna.get(a),
                    normal_dna_reads=norm_n_dna.get(a),
                    rna_reads=norm_rna.get(a),
                    locus_cn_total=g_cn_tot,
                    locus_cn_minor=g_cn_min,
                    somatic_variants=g_muts,
                    disrupting_svs=g_svs,
                    evidence_note=", ".join(note_parts),
                    inferred=inferred,
                    dna_fraction=d_frac,
                    rna_fraction=r_frac,
                    normal_fraction=nd_frac,
                    allele_copy_number=round(allele_cn, 3) if allele_cn is not None else None,
                )
            )

    # Build unified immune-escape / APM / checkpoint / immune-exclusion disruption table.
    curated = dict(curated_immune_escape_genes())
    for name in gene_intervals or {}:
        curated.setdefault(name.upper(), "custom")
    immune_rows: list[ImmuneGeneDisruption] = []
    observed = sorted(tpm_upper[g] for g in curated if g in tpm_upper)
    for gene, category in sorted(curated.items()):
        coord = loci.get(gene)
        seg = lookup_segment(segments, coord[0], coord[1] - 1, coord[2]) if (segments and coord) else None
        muts = tuple(somatic_by_gene.get(gene, ()))
        svs = tuple(f"{s.event.svtype}:{s.event.sv_id}" for s in svs_by_gene.get(gene, ()))
        tpm = tpm_upper.get(gene)

        homdel = bool(seg is not None and seg.cn_total == 0)
        loh = bool(seg is not None and seg.loh)
        focal_del_sv = any(s.event.svtype == "DEL" for s in svs_by_gene.get(gene, ()))
        lof = tuple(
            mid
            for mid, effects in somatic_by_gene.get(gene, {}).items()
            if effects & TRUNCATING and mid not in normal_supported
        )
        disrupted = bool(homdel or lof or focal_del_sv)
        rank = round(sum(x <= tpm for x in observed) / len(observed), 4) if tpm is not None and observed else None
        expression = "unassessed"
        if tpm is not None:
            expression = "undetected" if tpm == 0 else "low" if tpm < silenced_tpm_threshold else "detected"
            if (
                len(observed) >= 5
                and rank is not None
                and rank >= 0.9
                and tpm > observed[len(observed) // 2]
                and tpm >= silenced_tpm_threshold
            ):
                expression = "high_in_panel"

        summary_bits: list[str] = []
        if homdel:
            summary_bits.append("homozygous_deletion")
        elif loh:
            summary_bits.append(f"LOH({seg.cn_major}+{seg.cn_minor})" if seg else "LOH")
        if focal_del_sv and loh:
            summary_bits.append("deletion_in_loh_phase_unknown")
        elif svs:
            summary_bits.append(f"sv={','.join(svs)}")
        if lof:
            summary_bits.append("predicted_loss_of_function")
        if muts:
            summary_bits.append(f"variants={','.join(muts)}")
        if set(muts) & normal_supported:
            summary_bits.append("normal_support")
        if tpm is not None:
            summary_bits.append(f"tpm={tpm:g}")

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
                rna_tpm=tpm,
                potential_disruption=disrupted,
                potential_loss_of_function=lof,
                expressed_variants=tuple(m for m in muts if m in transcribed),
                relative_expression=rank,
                expression=expression,
                summary=", ".join(summary_bits) if summary_bits else ("copy_number_only" if seg else "unassessed"),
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
