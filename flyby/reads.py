"""Streaming alignment summaries, matched depth and transcript evidence. Pysam stays optional."""

from __future__ import annotations

import importlib
import itertools
import random
from bisect import bisect_right
from collections import Counter, defaultdict
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from .cn import AUTOSOMES, NUCLEAR_CHROMS, canonical_chrom
from .common import alignment, open_text
from .hla import encode_kmers_2bit
from .libraries import molecule_key
from .models import DepthBin
from .variants import Variant


def pysam_module() -> Any:
    try:
        return importlib.import_module("pysam")
    except ImportError as exc:
        raise ImportError("Install flyby[bam] to read alignments or FASTQ") from exc


def read_qc(
    path: str | Path,
    *,
    nonhuman_contigs: Mapping[str, str] | None = None,
    contaminant_fasta: str | Path | None = None,
    adapter_sequences: Sequence[str] = (),
    limit: int = 50000,
    reference_filename: str | Path | None = None,
) -> dict[str, Any]:
    """Check primary reads from a bounded sample. Only explicitly labelled decoys count as foreign."""
    pysam = pysam_module()
    counts: Counter[str] = Counter()
    matches: Counter[str] = Counter()
    adapters = {"AGATCGGAAGAG", "CTGTCTCTTATA", *(x.upper() for x in adapter_sequences)}
    if any(not seq or set(seq) - set("ACGT") for seq in adapters):
        raise ValueError("Adapter sequences must contain only A, C, G and T")
    adapters.update([x.translate(str.maketrans("ACGT", "TGCA"))[::-1] for x in adapters])
    markers: dict[int, str] = {}
    if contaminant_fasta:
        with pysam.FastxFile(str(contaminant_fasta)) as refs:
            for ref in refs:
                for code in encode_kmers_2bit(ref.sequence, 31):
                    label = markers.setdefault(code, ref.name)
                    if label != ref.name:
                        markers[code] = ""

    if contaminant_fasta and not any(markers.values()):
        raise ValueError("Contaminant FASTA has no usable unique 31-mers")

    def identify(seq: str) -> str:
        hits = Counter(markers[k] for k in set(encode_kmers_2bit(seq, 31)) if markers.get(k))
        return next(iter(hits)) if len(hits) == 1 and max(hits.values()) >= 3 else ""

    unplaced: Counter[str] = Counter()
    n_unplaced = 0
    fastq = (
        str(path)
        .lower()
        .removesuffix(".gz")
        .removesuffix(".bgz")
        .removesuffix(".bgzf")
        .endswith((".fq", ".fastq", ".fa", ".fasta", ".fna", ".fas"))
    )
    decoys = nonhuman_contigs or {}
    index_counts = {}
    with pysam.FastxFile(str(path)) if fastq else alignment(path, reference_filename, indexed=False) as handle:
        indexed = not fastq and handle.has_index()
        if indexed and not handle.is_cram:
            index_counts = {item.contig: item.mapped for item in handle.get_index_statistics()}
            other = {k: n for k, n in index_counts.items() if canonical_chrom(k) not in NUCLEAR_CHROMS | {"chrM"} and n}
            index_counts = {
                "unmapped": handle.unmapped,
                "mapped": handle.mapped,
                "noncanonical_contigs": dict(Counter(other).most_common(20)),
                "nonhuman_contigs": {k: index_counts[k] for k in decoys if k in index_counts},
            }
        for read in handle:
            if not fastq and (read.is_secondary or read.is_supplementary):
                continue
            counts["primary_reads"] += 1
            seq = read.sequence if fastq else read.query_sequence
            quals = read.get_quality_array() if fastq else read.query_qualities
            if seq:
                seq = seq.upper()
                counts["bases"] += len(seq)
                counts["unknown_bases"] += seq.count("N")
                if any(a in seq[:60] or a in seq[-60:] for a in adapters):
                    counts["adapter_reads"] += 1
            if quals is not None:
                counts["quality_bases"] += len(quals)
                counts["q20_bases"] += int(np.count_nonzero(np.asarray(quals) >= 20))
            label = ""
            if not fastq:
                counts["unmapped"] += read.is_unmapped
                counts["duplicate"] += read.is_duplicate
                counts["low_mapq"] += not read.is_unmapped and read.mapping_quality < 20
                counts["qc_failed"] += read.is_qcfail
                if not read.is_unmapped and read.mapping_quality >= 20:
                    label = decoys.get(read.reference_name, "")
            if not label and markers and seq:
                label = identify(seq)
            if label:
                matches[label] += 1
            if counts["primary_reads"] >= limit:
                break
        if indexed and handle.is_cram:
            # CRAI contains offsets, not alignment counts. Leave genome-wide
            # totals absent and query only the requested decoy contigs.
            available = set(handle.references)
            index_counts["nonhuman_contigs"] = {
                name: sum(not r.is_unmapped for r in handle.fetch(name)) for name in decoys if name in available
            }
        # Unplaced reads in coordinate order are usually at the very end.
        # Report them separately because small files can overlap the prefix.
        if markers and indexed and (handle.is_cram or index_counts.get("unmapped")):
            for read in handle.fetch("*"):
                if read.is_secondary or read.is_supplementary or not read.query_sequence:
                    continue
                n_unplaced += 1
                if name := identify(read.query_sequence):
                    unplaced[name] += 1
                if n_unplaced >= limit:
                    break
    n = counts["primary_reads"]
    result: dict[str, Any] = {
        "index_totals": index_counts,
        "primary_reads": n,
        "sample": "file_prefix",
        "limit": limit,
        "mean_length": round(counts["bases"] / max(n, 1), 1),
        "q20_fraction": round(counts["q20_bases"] / counts["quality_bases"], 4) if counts["quality_bases"] else None,
        "adapter_reads": counts["adapter_reads"],
        "unknown_bases": counts["unknown_bases"],
        "nonhuman_reads": sum(matches.values()) if markers or (decoys and not fastq) else None,
        "nonhuman_matches": dict(matches),
        "unplaced_reads_checked": n_unplaced,
        "unplaced_marker_matches": dict(unplaced),
    }
    if not fastq and n:
        for name in ("unmapped", "duplicate", "low_mapq", "qc_failed"):
            result[f"{name}_fraction"] = round(counts[name] / n, 5)
    return result


def reference_names(handle: Any) -> dict[str, str]:
    return {canonical_chrom(c): c for c in handle.references}


def usable_alignment(read: Any) -> bool:
    return not read.flag & 0xF04 and read.mapping_quality >= 20


def _target_windows(intervals: Iterable[tuple[int, int]], *, max_gap: int = 1000):
    """Share one indexed seek for nearby targets. Retain the individual intervals."""
    group: list[tuple[int, int]] = []
    stop = 0
    for start, end in sorted(set(intervals)):
        if group and (start > stop + max_gap or end - group[0][0] > 100_000 or len(group) >= 1024):
            yield group
            group = []
            stop = 0
        group.append((start, end))
        stop = max(stop, end)
    if group:
        yield group


def _target_depth(bam, name: str, intervals: list[tuple[int, int]]):
    # A CRAM seek can repeatedly decode the same slice for adjacent targets.
    # Bridge short gaps, keeping both span and number of intervals bounded.
    gap = 10_000 if getattr(bam, "is_cram", False) else 1000
    for group in _target_windows(intervals, max_gap=gap):
        ends = list(itertools.accumulate((b for _, b in group), max))
        totals = [0] * len(group)
        for read in bam.fetch(name, group[0][0], ends[-1]):
            if not usable_alignment(read) or read.reference_end is None:
                continue
            # The prefix maximum keeps nested intervals searchable.
            for i in range(bisect_right(ends, read.reference_start), len(group)):
                start, end = group[i]
                if start >= read.reference_end:
                    break
                totals[i] += read.get_overlap(start, end)
        for (start, end), count in zip(group, totals, strict=True):
            yield start, end, count / (end - start)


def alignment_depth(
    path: str | Path,
    *,
    bin_size: int = 1000000,
    targets: str | Path | None = None,
    reference_filename: str | Path | None = None,
) -> dict[tuple[str, int, int], float]:
    """Return mean aligned bases per genomic interval from primary, nonduplicate reads."""
    if bin_size <= 0:
        raise ValueError("Expected positive bin size")
    depth: dict[tuple[str, int, int], float] = {}
    with alignment(path, reference_filename) as bam:
        names = reference_names(bam)
        if targets:
            intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
            lengths = dict(zip(bam.references, bam.lengths, strict=True))
            with open_text(targets) as f:
                for line in f:
                    if line.startswith(("#", "track", "browser")) or not line.strip():
                        continue
                    raw, s, e, *_ = line.split()
                    chrom, start, end = canonical_chrom(raw), int(s), int(e)
                    if chrom not in names or not 0 <= start < end <= lengths[names[chrom]]:
                        raise ValueError(f"Invalid or missing BED target {line.strip()}")
                    intervals[chrom].append((start, end))
                    depth[chrom, start, end] = 0.0
            for chrom, spans in intervals.items():
                for start, end, value in _target_depth(bam, names[chrom], spans):
                    depth[chrom, start, end] = value
        else:
            for chrom, name in names.items():
                if chrom not in NUCLEAR_CHROMS:
                    continue
                length = bam.get_reference_length(name)
                totals = np.zeros((length + bin_size - 1) // bin_size, dtype=np.int64)
                for r in bam.fetch(name):
                    if not usable_alignment(r):
                        continue
                    for start, end in r.get_blocks():
                        while start < end:
                            i = start // bin_size
                            stop = min(end, (i + 1) * bin_size)
                            totals[i] += stop - start
                            start = stop
                for i, n in enumerate(totals):
                    start = i * bin_size
                    end = min(length, start + bin_size)
                    depth[chrom, start, end] = int(n) / (end - start)
    return depth


def depth_from_bams(
    tumor_bam: str | Path,
    normal_bam: str | Path,
    *,
    bin_size: int = 1000000,
    targets: str | Path | None = None,
    reference_filename: str | Path | None = None,
) -> tuple[DepthBin, ...]:
    """Extract paired WGS bins or exome BED targets without inventing a normal track."""
    tumor = alignment_depth(tumor_bam, bin_size=bin_size, targets=targets, reference_filename=reference_filename)
    normal = alignment_depth(normal_bam, bin_size=bin_size, targets=targets, reference_filename=reference_filename)
    if not tumor or tumor.keys() != normal.keys():
        raise ValueError("Tumor and normal intervals differ or are empty")
    gc = {}
    if reference_filename:
        with pysam_module().FastaFile(str(reference_filename)) as fasta:
            names = reference_names(fasta)
            intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
            for chrom, start, end in tumor:
                intervals[chrom].append((start, end))
            for chrom, spans in intervals.items():
                if chrom not in names or max(b for _, b in spans) > fasta.get_reference_length(names[chrom]):
                    raise ValueError(f"Inconsistent reference for depth intervals on {chrom}")
                for group in _target_windows(spans):
                    left = group[0][0]
                    sequence = fasta.fetch(names[chrom], left, max(b for _, b in group)).upper()
                    for start, end in group:
                        seq = sequence[start - left : end - left]
                        g_c = seq.count("G") + seq.count("C")
                        n = g_c + seq.count("A") + seq.count("T")
                        if n:
                            gc[chrom, start, end] = g_c / n
    return tuple(DepthBin(*key, tumor[key], normal[key], gc_fraction=gc.get(key)) for key in tumor)


def relative_depth(
    tumor_bam: str | Path,
    bin_size: int,
    *,
    targets: str | Path | None = None,
    reference_filename: str | Path | None = None,
) -> list[dict[str, Any]]:
    """Unmatched tumor coverage relative to observed autosomal median, without absolute CN calls."""
    depth = alignment_depth(tumor_bam, bin_size=bin_size, targets=targets, reference_filename=reference_filename)
    autosomes = [v for (c, _, _), v in depth.items() if c in AUTOSOMES and v > 0]
    if not autosomes:
        return []
    center = float(np.median(autosomes))
    return [
        {"chrom": c, "start": s + 1, "end": e, "depth": round(v, 4), "depth_ratio": round(v / center, 4)}
        for (c, s, e), v in depth.items()
    ]


def _observed_allele(pr: Any, v: Variant) -> str | None:
    """Reconstruct a VCF allele across its whole reference span, including inserted bases."""
    read = pr.alignment
    q = pr.query_position
    if q is None or not read.query_sequence:
        return None
    if v.is_snv:
        return read.query_sequence[q] if pr.indel == 0 else "other"
    end = v.pos - 1 + len(v.ref)
    # A read ending at the anchor cannot distinguish REF from an insertion.
    if read.reference_end < end or (len(v.alt) > len(v.ref) and read.reference_end == end):
        return None
    # Pairs include insertions immediately following the final reference base.
    stop = read.query_alignment_end
    for query, ref, op in read.get_aligned_pairs(with_cigar=True):
        if ref is not None and ref >= end:
            if query is not None:
                stop = query
            else:
                return None
            break
        if ref is not None and ref >= v.pos - 1 and op == 3:
            return None
    if read.query_qualities is not None and any(x < 20 for x in read.query_qualities[q:stop]):
        return None
    return read.query_sequence[q:stop]


# Filter before htslib merges overlapping mates. Otherwise a discarded supplementary
# alignment can absorb the primary read's base quality and erase the whole fragment.
_PILEUP_OPTIONS: dict[str, Any] = {
    # Windows are consumed sequentially. CRAM cannot reopen an iterator for each one.
    "multiple_iterators": False,
    "stepper": "samtools",
    "flag_filter": 0xF04,
    "ignore_orphans": False,
    "compute_baq": False,
    "min_mapping_quality": 20,
    "min_base_quality": 20,
    "max_depth": 100000,
    "truncate": True,
}


def _add_molecule_votes(
    support: dict[str, Counter[str]], molecules: dict[tuple[str, str], Counter[str]], *, pseudobulk: bool = False
) -> None:
    """Count one strict majority per cell and UMI at this site. Ties provide no coverage."""
    for (cell, _), votes in molecules.items():
        allele = max(votes, key=votes.__getitem__)
        if 2 * votes[allele] > votes.total():
            support["bulk" if pseudobulk else cell][allele] += 1


def _pileup_windows(variants: Sequence[Variant], *, cram: bool = False):
    """Anchor each bounded seek on a requested site, including across round-number boundaries."""
    positions: dict[int, list[Variant]] = defaultdict(list)
    chrom = ""
    start = previous = 0
    span = 100_000 if cram else 10_000
    for v in sorted(variants, key=lambda v: (v.chrom, v.pos)):
        if positions and (v.chrom != chrom or v.pos - start >= span or v.pos - previous >= 10_000):
            yield chrom, positions
            positions = defaultdict(list)
        if not positions:
            chrom, start = v.chrom, v.pos
        positions[v.pos - 1].append(v)
        previous = v.pos
    if positions:
        yield chrom, positions


def pileup_counts(
    path: str | Path,
    variants: Sequence[Variant],
    *,
    by_cell: bool = False,
    bias: dict[str, dict[str, Any]] | None = None,
    reference_filename: str | Path | None = None,
    deduplicate_umis: bool = True,
    biallelic_only: bool = False,
    pseudobulk: bool = False,
    on_window: Callable[[int], None] | None = None,
) -> dict[str, dict[str, tuple[int, int]]]:
    """Count complete alleles in sorted windows, sharing seeks across nearby sites."""
    counts: dict[str, dict[str, tuple[int, int]]] = defaultdict(dict)
    if pseudobulk and (by_cell or bias is not None or not deduplicate_umis):
        raise ValueError("Pseudobulk counts require tagged molecules without per-cell output or read bias")
    if by_cell and bias is not None:
        raise ValueError("Read bias is available only for bulk observations")
    if not variants:
        return {}
    with alignment(path, reference_filename) as bam:
        names = reference_names(bam)
        completed = 0
        for chrom, positions in _pileup_windows(variants, cram=bam.is_cram):
            if on_window:
                completed += sum(map(len, positions.values()))
            if chrom not in names:
                if on_window:
                    on_window(completed)
                continue
            for col in bam.pileup(
                names[chrom],
                min(positions),
                max(positions) + 1,
                **_PILEUP_OPTIONS,
            ):
                for v in positions.get(col.reference_pos, ()):
                    sites: dict[str, Counter[str]] = defaultdict(Counter)
                    evidence: Counter[str] = Counter()
                    molecules: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)
                    for pr in col.pileups:
                        r = pr.alignment
                        q = pr.query_position
                        if q is None or not usable_alignment(r) or (by_cell and not r.has_tag("CB")):
                            continue
                        cell = r.get_tag("CB") if by_cell else "bulk"
                        observed = _observed_allele(pr, v)
                        if observed is None:
                            continue
                        allele = "alt" if observed == v.alt else "ref" if observed == v.ref else "other"
                        if pseudobulk:
                            key = molecule_key(r)
                            if key is not None:
                                molecules[key][allele] += 1
                            continue
                        if biallelic_only and allele == "other":
                            continue
                        if by_cell and deduplicate_umis and r.has_tag("UB"):
                            molecules[cell, r.get_tag("UB")][allele] += 1
                            continue
                        sites[cell][allele] += 1
                        if bias is not None and allele != "other":
                            evidence[allele + ("_reverse" if r.is_reverse else "_forward")] += 1
                            evidence[allele + "_near_end"] += (
                                min(q - r.query_alignment_start, r.query_alignment_end - 1 - q) < 5
                            )
                    if molecules:
                        _add_molecule_votes(sites, molecules, pseudobulk=pseudobulk)
                        if pseudobulk and biallelic_only and "bulk" in sites:
                            sites["bulk"].pop("other", None)
                            if not sites["bulk"]:
                                continue
                    if bias is not None and evidence:
                        flags = []
                        n_alt = sites["bulk"]["alt"]
                        n_ref = sites["bulk"]["ref"]
                        if n_alt >= 5 and n_ref >= 6:
                            if (
                                min(evidence["ref_forward"], evidence["ref_reverse"]) >= 3
                                and min(evidence["alt_forward"], evidence["alt_reverse"]) == 0
                            ):
                                flags.append("one_strand")
                            if evidence["alt_near_end"] == n_alt and evidence["ref_near_end"] <= 0.2 * n_ref:
                                flags.append("read_ends")
                        bias[v.mutation_id] = {**evidence, "flags": flags}
                    for cell, tally in sites.items():
                        counts[cell][v.mutation_id] = (sum(tally.values()), tally["alt"])
            if on_window:
                on_window(completed)
    return dict(counts)


def read_bias_qc(
    path: str | Path, variants: Sequence[Variant], limit: int = 500, reference_filename: str | Path | None = None
) -> dict[str, dict[str, Any]]:
    """Screen a reproducibly spaced subset of SNVs for ALT-only strand and end bias."""
    sites = [v for v in variants if v.is_snv]
    if len(sites) > limit:
        sites = [sites[i * len(sites) // limit] for i in range(limit)]
    evidence: dict[str, dict[str, Any]] = {}
    pileup_counts(path, sites, bias=evidence, reference_filename=reference_filename)
    return evidence


def supplement_counts(
    variants: Sequence[Variant],
    tumor: str | Path | None,
    normal: str | Path | None,
    rna: str | Path | None,
    rna_calls: Iterable[Variant] = (),
    *,
    rna_counts: Mapping[str, tuple[int, int]] | None = None,
    reference_filename: str | Path | None = None,
    bias: dict[str, dict[str, Any]] | None = None,
) -> tuple[Variant, ...]:
    """Fill missing DNA counts and record RNA support without treating absent coverage as wild type."""
    missing = [v for v in variants if v.depth is None or v.alt_count is None]
    if bias is not None:
        snvs = [v for v in variants if v.is_snv]
        missing.extend(snvs[:: max(1, (len(snvs) + 499) // 500)])
    t = (
        pileup_counts(tumor, list(dict.fromkeys(missing)), bias=bias, reference_filename=reference_filename).get(
            "bulk", {}
        )
        if tumor and missing
        else {}
    )
    n = (
        pileup_counts(normal, [v for v in variants if v.normal_alt is None], reference_filename=reference_filename).get(
            "bulk", {}
        )
        if normal
        else {}
    )
    r = {v.mutation_id: (v.depth, v.alt_count) for v in rna_calls if v.alt_count is not None}
    r.update(rna_counts or {})
    r.update({v.mutation_id: (v.rna_depth, v.rna_alt) for v in variants if v.rna_alt is not None})
    if rna:
        unmeasured = [v for v in variants if v.mutation_id not in r]
        r.update(pileup_counts(rna, unmeasured, reference_filename=reference_filename).get("bulk", {}))
    out = []
    for v in variants:
        if v.mutation_id not in t and v.mutation_id not in n and v.mutation_id not in r:
            out.append(v)
            continue
        # Only a new tumor measurement should replace FORMAT/AF. Its integer
        # counts may have been rounded from the original fraction.
        tumor_counts = t.get(v.mutation_id) if v.alt_count is None or v.depth is None else None
        d, a = tumor_counts or (v.depth, v.alt_count)
        nd, na = n.get(v.mutation_id, (v.normal_depth, v.normal_alt))
        rd, ra = r.get(v.mutation_id, (v.rna_depth, v.rna_alt))
        out.append(
            replace(
                v,
                depth=d,
                alt_count=a,
                vaf=None if tumor_counts else v.vaf,
                normal_depth=nd,
                normal_alt=na,
                rna_depth=rd,
                rna_alt=ra,
            )
        )
    return tuple(out)


def candidate_cell_snvs(
    bam_path: str | Path,
    reference: str | Path,
    cells: set[str],
    *,
    targets: str | Path | None = None,
    min_alt: int = 1,
    min_vaf: float = 0.1,
    deduplicate_umis: bool = True,
) -> dict[str, dict[str, tuple[int, int]]]:
    """Scan CB-tagged transcript alignments for recurrent mismatches. They are not somatic calls."""
    pysam = pysam_module()
    results: dict[str, dict[str, tuple[int, int]]] = defaultdict(dict)
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    if targets:
        with open_text(targets) as f:
            for line in f:
                if line.strip() and not line.startswith(("#", "track", "browser")):
                    c, a, b, *_ = line.split()
                    if not 0 <= int(a) < int(b):
                        raise ValueError(f"Invalid BED target {line.strip()}")
                    intervals[canonical_chrom(c)].append((int(a), int(b)))
    with alignment(bam_path, reference) as bam, pysam.FastaFile(str(reference)) as fasta:
        names = reference_names(fasta)
        contigs = reference_names(bam)
        if targets and intervals.keys() - contigs.keys():
            raise ValueError("Missing target chromosome in alignment")
        for chrom, name in contigs.items():
            if chrom not in NUCLEAR_CHROMS or (targets and chrom not in intervals):
                continue
            if chrom not in names or bam.get_reference_length(name) != fasta.get_reference_length(names[chrom]):
                raise ValueError(f"Missing or inconsistent reference for {chrom}")
            start = -1
            bases = ""
            length = bam.get_reference_length(name)
            spans: list[tuple[int, int]] = []
            for left, right in sorted(intervals[chrom]) if targets else [(0, length)]:
                if right > length:
                    raise ValueError(f"BED target exceeds {chrom} length")
                if spans and left <= spans[-1][1]:
                    spans[-1] = (spans[-1][0], max(spans[-1][1], right))
                else:
                    spans.append((left, right))
            columns = (col for a, b in spans for col in bam.pileup(name, a, b, **_PILEUP_OPTIONS))
            for col in columns:
                if col.nsegments < 6:
                    continue
                pos = col.reference_pos
                if pos >= start + len(bases):
                    start = pos
                    bases = fasta.fetch(names[chrom], pos, pos + 1000000).upper()
                ref = bases[pos - start]
                if ref not in "ACGT":
                    continue
                molecules: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)
                support: dict[str, Counter[str]] = defaultdict(Counter)
                for pr in col.pileups:
                    r = pr.alignment
                    if not usable_alignment(r) or pr.query_position is None or not r.has_tag("CB"):
                        continue
                    cell = r.get_tag("CB")
                    if cell not in cells or not r.query_sequence:
                        continue
                    base = r.query_sequence[pr.query_position]
                    if base not in "ACGT":
                        continue
                    if deduplicate_umis and r.has_tag("UB"):
                        molecules[cell, r.get_tag("UB")][base] += 1
                    else:
                        support[cell][base] += 1
                _add_molecule_votes(support, molecules)
                if len(support) < 6:
                    continue
                for alt in "ACGT":
                    if alt == ref:
                        continue
                    n = sum(
                        counts[alt] >= min_alt and counts[alt] >= min_vaf * counts.total()
                        for counts in support.values()
                    )
                    if not 3 <= n <= len(support) - 3:
                        continue
                    key = f"{chrom}:{pos + 1}:{ref}:{alt}"
                    for cell, counts in support.items():
                        results[cell][key] = (counts.total(), counts[alt])
    return dict(results)


def _germline_records(path: str | Path) -> Iterable[tuple[str, int, str, str, str]]:
    """Stream passing biallelic SNVs with INFO, without using sample genotypes."""
    header = False
    with open_text(path) as f:
        for line in f:
            if line.startswith("#CHROM"):
                header = True
            if line.startswith("#") or not line.strip():
                continue
            if not header:
                raise ValueError(f"Missing #CHROM header in {path}")
            c, pos, _, ref, alt, _, filt, info, *_ = line.rstrip("\r\n").split("\t", 8)
            ref, alt = ref.upper(), alt.upper()
            if filt not in ("PASS", ".") or len(ref) != 1 or len(alt) != 1:
                continue
            chrom = canonical_chrom(c)
            if ref not in "ACGT" or alt not in "ACGT" or ref == alt or (chrom not in AUTOSOMES and chrom != "chrX"):
                continue
            position = int(pos)
            if position < 1:
                raise ValueError("Germline positions must be positive")
            yield chrom, position, ref, alt, info
    if not header:
        raise ValueError(f"Missing #CHROM header in {path}")


def _germline_sites(path: str | Path) -> Iterable[tuple[str, int, str, str]]:
    """Collapse consecutive duplicates and reject split ALTs before sampling."""
    previous = None
    conflict = False
    for chrom, position, ref, alt, _ in _germline_records(path):
        site = (chrom, position, ref, alt)
        if previous is not None:
            if previous[:2] == site[:2]:
                conflict |= previous != site
                continue
            if not conflict:
                yield previous
        previous = site
        conflict = False
    if previous is not None and not conflict:
        yield previous


def germline_evidence(
    bins: Sequence[DepthBin],
    path: str | Path,
    normal: str | Path,
    tumor: str | Path,
    rna: str | Path | None = None,
    *,
    reference_filename: str | Path | None = None,
    max_sites: int = 20000,
) -> tuple[tuple[DepthBin, ...], dict[str, Any]]:
    """Use supplied biallelic germline sites for observed BAF and opposite-homozygote checks."""
    # Sample positions without holding millions of genotypes in memory or
    # requiring a sample selector for a multisample germline sites resource.
    rng = random.Random(0)
    if max_sites < 1:
        raise ValueError("Expected a positive germline site budget")
    # Reservoir-sample groups of adjacent sites. This shares seeks and
    # preserves local heterozygote density for within-bin BAF medians.
    batch_size = min(8, max_sites)
    batches: list[list[tuple[str, int, str, str]]] = []
    current: list[tuple[str, int, str, str]] = []
    seen = 0
    budget = (max_sites + batch_size - 1) // batch_size
    for site in _germline_sites(path):
        current.append(site)
        if len(current) == batch_size:
            seen += 1
            index = seen - 1 if seen <= budget else rng.randrange(seen)
            if index == len(batches):
                batches.append(current)
            elif index < len(batches):
                batches[index] = current
            current = []
    # Materialize only sampled records. A recurrent record must not count as
    # three heterozygotes. Exclude split multiallelic sites from biallelic BAF.
    unique = set(itertools.islice(itertools.chain(*batches, current), max_sites))
    multiplicity = Counter((c, pos) for c, pos, _, _ in unique)
    sites = [Variant(c, pos, ref, alt) for c, pos, ref, alt in sorted(unique) if multiplicity[c, pos] == 1]
    n = pileup_counts(normal, sites, reference_filename=reference_filename).get("bulk", {})
    t = pileup_counts(tumor, sites, reference_filename=reference_filename).get("bulk", {})
    r = pileup_counts(rna, sites, reference_filename=reference_filename).get("bulk", {}) if rna else {}
    stats = {}
    for name, obs in (("tumor", t), ("rna", r)):
        if not obs:
            continue
        opposite = 0
        tested = 0
        for key, (d, a) in obs.items():
            nd, na = n.get(key, (0, 0))
            if min(d, nd) < 12 or 0.05 < na / nd < 0.95:
                continue
            tested += 1
            opposite += int(abs(a / d - na / nd) >= 0.90)
        stats[name] = {"normal_homozygotes": tested, "opposite": opposite}
    groups: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
    for i, b in enumerate(bins):
        groups[canonical_chrom(b.chrom)].append((b.start, b.end, i))
    for group in groups.values():
        group.sort()
    baf: dict[int, list[float]] = defaultdict(list)
    for site in sites:
        nd, na = n.get(site.mutation_id, (0, 0))
        d, a = t.get(site.mutation_id, (0, 0))
        if min(d, nd) < 15 or not 0.3 <= na / nd <= 0.7:
            continue
        segments = groups.get(site.chrom, [])
        index = bisect_right(segments, site.pos - 1, key=lambda x: x[0]) - 1
        if index >= 0 and site.pos <= segments[index][1]:
            baf[segments[index][2]].append(min(a, d - a) / d)
    stats["n_hets"] = sum(len(v) for v in baf.values())
    return tuple(
        replace(b, minor_baf=float(np.median(baf[i])), n_het_snps=len(baf[i]))
        if len(baf[i]) >= 3 and b.minor_baf is None
        else b
        for i, b in enumerate(bins)
    ), stats
