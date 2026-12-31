"""Conservative HLA candidate selection and allele-level evidence collection."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from functools import lru_cache
from itertools import chain, product
from pathlib import Path

import numpy as np

from .common import alignment, open_text, validate_build
from .hla import (
    alignment_regions,
    count_allele_reads_from_bam,
    count_allele_reads_from_sequences,
    encode_kmers_2bit,
    fetch_imgt_hla_fasta,
    hla_region,
    iter_bam_region_sequences,
    normalize_allele,
)
from .loci import GeneIntervals

CLASS_I = {"HLA-A", "HLA-B", "HLA-C"}
CLASS_II = {"HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1"}


def load_hla_panel(path: str | Path, alleles: Sequence[str] = (), *, include_class_ii: bool = False) -> dict[str, str]:
    """Accept IPD-IMGT/HLA or allele-labelled FASTA. Prefer the longest two-field representative."""
    source = Path(path).absolute()
    stat = source.stat()
    identity = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
    selected = frozenset(normalize_allele(x)[0] for x in alleles)
    # No mutable mapping escapes the cache, and only reference files are cached.
    return _read_panel(source, identity, selected, include_class_ii).copy()


@lru_cache(maxsize=4)
def _read_panel(
    path: Path, identity: tuple[int, ...], selected: frozenset[str], include_class_ii: bool
) -> dict[str, str]:
    """Key the FASTA parse by file identity and requested allele set."""
    genes = CLASS_I | CLASS_II if include_class_ii else CLASS_I
    prefixes = tuple(a.removeprefix("HLA-").rstrip("NLSCAQ") for a in selected) or tuple(g[4:] + "*" for g in genes)
    refs: dict[str, str] = {}
    key = None
    with open_text(path) as f:
        chunks: list[str] = []
        for line in f:
            if line.startswith(">"):
                if key and len(seq := "".join(chunks)) > len(refs.get(key, "")):
                    refs[key] = seq
                chunks = []
                fields = line[1:].split()
                if not fields or (fields[0].startswith("HLA:") and len(fields) < 2):
                    raise ValueError("Missing allele in FASTA header")
                ipd = fields[0].startswith("HLA:")
                candidate = fields[1] if ipd else fields[0]
                if ipd and not candidate.removeprefix("HLA-").startswith(prefixes):
                    key = None
                    continue
                try:
                    canonical, gene = normalize_allele(candidate)
                except ValueError:
                    key = None
                    continue
                keep = canonical in selected if selected else gene in genes
                key = canonical if keep else None
            elif key:
                chunks.append(line.strip().upper())
        if key and len(seq := "".join(chunks)) > len(refs.get(key, "")):
            refs[key] = seq
    if not refs:
        raise ValueError("No matching HLA alleles in FASTA")
    return refs


def _best_pair(
    matches: dict[int, list[str]], missing: dict[int, int], spans: list[str], references: Mapping[str, str]
) -> set[str]:
    """Maximize jointly explained words, breaking ties by fewer unsupported words."""
    ranked = sorted(matches, key=int.bit_count, reverse=True)
    # A second allele must add coherent evidence beyond a well-covered
    # single allele. Rank by explained words less unsupported sequence.
    floor = min(missing.values(), default=0)
    # Short targeted panels can have different amplicon lengths. Use
    # completeness only as a tie breaker when coverage is sparse.
    extensive = bool(ranked and ranked[0].bit_count() > 500)
    cost = {m: missing[m] - floor if extensive else 0 for m in ranked}
    best = (0, 0)
    consensus: set[str] = set()
    ties: list[tuple[str, ...]] = []
    limit = 128

    def consider(score: tuple[int, int], *masks: int) -> None:
        nonlocal best, consensus
        names = {matches[m][0] for m in masks if len(matches[m]) == 1}
        if score > best:
            ties.clear()
            best, consensus = score, names
        elif score == best:
            consensus &= names
        if score == best and len(ties) <= limit:
            for pair in product(*(matches[m] for m in masks)):
                ties.append(pair)
                if len(ties) > limit:
                    break

    for i, a in enumerate(ranked):
        size = a.bit_count()
        if size * 2 < best[0]:
            break
        consider((size - cost[a], size if extensive else -missing[a]), a)
        for j in range(i + 1, len(ranked)):
            b = ranked[j]
            if size + b.bit_count() < best[0]:
                break
            combined = (a | b).bit_count()
            if combined < best[0] or combined - size < max(3, round(size * 0.02)):
                continue
            consider((combined - (cost[a] + cost[b]) // 2, combined if extensive else -missing[a] - missing[b]), a, b)
    if not spans or not 1 < len(ties) <= limit:
        return consensus
    # A read spanning two polymorphisms may resolve two otherwise equivalent
    # pairs. Only break ties with at least three more exact read matches.
    hits = {}
    for allele in {name for pair in ties for name in pair}:
        seq = references[allele].upper()
        reverse = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        hits[allele] = {i for i, word in enumerate(spans) if word in seq or word in reverse}
    scores = [len(set().union(*(hits[a] for a in pair))) for pair in ties]
    best_count = max(scores)
    return set.intersection(*(set(pair) for pair, n in zip(ties, scores, strict=True) if n > best_count - 3))


@lru_cache(maxsize=8)
def _reference_words(panel: tuple[tuple[str, str], ...], k: int) -> tuple[np.ndarray, tuple[np.ndarray, ...]]:
    """Cache only reference content. Each allele is a list of indices into the locus dictionary."""
    unique = [np.unique(np.asarray(encode_kmers_2bit(seq, k), dtype=np.uint64)) for _, seq in panel]
    words = np.unique(np.concatenate(unique))
    indices = tuple(np.searchsorted(words, row).astype(np.int32) for row in unique)
    for array in (words, *indices):
        array.flags.writeable = False
    return words, indices


def infer_hla_candidates(
    sequences: Iterable[str], references: Mapping[str, str], *, min_reads: int = 3, k: int = 21
) -> dict[str, str]:
    """Explain recurrent, locus-specific words jointly with up to two reference alleles.

    Tied solutions can share one identifiable allele. One match never establishes homozygosity.
    """
    if min_reads < 1 or not 1 <= k <= 31:
        raise ValueError("Expected positive min_reads and k in [1, 31]")
    grouped: dict[str, list[str]] = defaultdict(list)
    for allele in references:
        gene = allele.partition("*")[0] if allele.startswith("HLA-") and "*" in allele else normalize_allele(allele)[1]
        grouped[gene].append(allele)
    indexes = {}
    shared: set[int] = set()
    relevant: set[int] = set()
    for gene, alleles in grouped.items():
        indexes[gene] = _reference_words(tuple((a, references[a]) for a in alleles), k)
        keys = set(indexes[gene][0].tolist())
        shared.update(keys & relevant)
        relevant.update(keys)
    observed: Counter[int] = Counter()
    spans: list[str] = []
    for seq in sequences:
        overlap = relevant.intersection(encode_kmers_2bit(seq, k))
        if len(overlap) >= 3 and len(seq) >= 75 and len(spans) < 4096:
            for start in range(0, len(seq) - 74, 75):
                if len(spans) < 4096:
                    spans.append(seq[start : start + 75].upper())
        observed.update(overlap)
    chosen = {}
    for gene, alleles in grouped.items():
        # A Python integer serves as a compact set of observed words. Pair unions
        # and counts then run in native code without allocating a pair matrix.
        keys, indices = indexes[gene]
        words = keys.tolist()
        locus = set(words) - shared
        depths = [observed[w] for w in locus if observed[w] >= min_reads]
        if not depths:
            continue
        # At high coverage, recurrent errors also clear a fixed read floor.
        threshold = max(min_reads, 0.10 * float(np.quantile(depths, 0.95)))
        solid = {w for w in locus if observed[w] >= threshold}
        full_length = max(len(references[a]) for a in alleles)
        if len(solid) < 3:
            continue
        # Map solid words to consecutive bit positions. A separate sentinel
        # excludes cross-locus words from both evidence and missing counts.
        positions = {word: i for i, word in enumerate(solid)}
        codes = np.array([positions.get(w, -2 if w in shared else -1) for w in words], dtype=np.int32)
        bits = np.zeros(len(solid), dtype=bool)
        matches: dict[int, list[str]] = defaultdict(list)
        missing: dict[int, int] = {}
        for allele, index in zip(alleles, indices, strict=True):
            row = codes[index]
            hits = row[row >= 0]
            if hits.size < 3:
                continue
            bits.fill(False)
            bits[hits] = True
            mask = int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")
            # Penalize missing sequence as well as unsupported words so that a
            # truncated entry cannot win by omitting the uncovered exons.
            absent = int(np.count_nonzero(row == -1)) + max(0, full_length - len(references[allele]))
            if mask not in missing or absent < missing[mask]:
                matches[mask] = []
                missing[mask] = absent
            if absent == missing[mask]:
                matches[mask].append(allele)
        # The same coding sequence can occur under several expression suffixes.
        # In that case only a common two-field name is identifiable.
        for mask, names in matches.items():
            if len(names) < 2:
                continue
            base = names[0].rstrip("NLSCAQ")
            if base in names and all(n.rstrip("NLSCAQ") == base and references[n] == references[base] for n in names):
                matches[mask] = [base]
        if matches:
            # With essentially complete coverage, require credible sequence
            # support before evaluating diploid combinations.
            best = max(m.bit_count() for m in matches)
            if best > 500:
                matches = {m: n for m, n in matches.items() if m.bit_count() >= 0.85 * best}
                missing = {m: missing[m] for m in matches}
        for name in sorted(_best_pair(matches, missing, spans, references)):
            chosen[name] = references[name]
    return chosen


def hla_from_alignments(
    paths: Mapping[str, str | Path],
    alleles: Sequence[str],
    references: Mapping[str, str] | None,
    *,
    fasta: str | Path | None,
    genome_build: str,
    backend: str,
    gene_intervals: GeneIntervals | None = None,
    reference_filename: str | Path | None = None,
    min_reads: int = 3,
    include_class_ii: bool = False,
) -> tuple[dict[str, dict[str, int]], dict[str, str], list[str], str]:
    """Collect per-locus counts, using genomic and spliced references by assay."""
    validate_build(genome_build)
    warnings: list[str] = []
    given = {normalize_allele(a)[0]: seq for a, seq in (references or {}).items()}
    requested = {normalize_allele(a)[0] for a in alleles}

    def reads(path, gene):
        return iter_bam_region_sequences(
            path, hla_region(gene, genome_build, gene_intervals), reference_filename=reference_filename
        )

    genes = {normalize_allele(a)[1] for a in (requested or given)} or (
        CLASS_I | CLASS_II if include_class_ii else CLASS_I
    )
    active = {
        name: path for name, path in paths.items() if any(next(iter(reads(path, g)), None) for g in sorted(genes))
    }
    if not active:
        return {}, {}, ["No mapped reads in the MHC region."], "unassessed"
    panels: dict[bool, dict[str, str]] = {}
    selected: dict[str, str] = {}
    counted: dict[str, dict[str, int]] = {}
    backends = set()
    for label in ("normal", "tumor", "rna", "cells"):
        if label not in active:
            continue
        path = active[label]
        genomic = label in {"normal", "tumor"}
        if genomic not in panels:
            try:
                panels[genomic] = given or load_hla_panel(
                    fasta or fetch_imgt_hla_fasta(genomic=genomic), alleles, include_class_ii=include_class_ii
                )
            except OSError as exc:
                warnings.append(f"HLA reference unavailable ({exc}). Provide --hla-fasta for offline typing.")
                continue
        panel = panels[genomic]
        if requested:
            if requested - panel.keys():
                warnings.append("Missing HLA reference sequences. Incomplete loci cannot establish allele loss.")
            selected.update({a: panel[a] for a in sorted(requested) if a in panel})
        else:
            for gene in sorted(genes):
                if any(a.startswith(gene + "*") for a in selected):
                    continue
                choices = {a: s for a, s in panel.items() if a.startswith(gene + "*")}
                seqs = iter(reads(path, gene))
                first = next(seqs, None)
                if first is None or not choices:
                    continue
                inferred = infer_hla_candidates(chain((first,), seqs), choices, min_reads=min_reads)
                if inferred:
                    selected.update(inferred)
                    note = f"Provisional {gene} matches from {label}. Confirm with independent typing."
                    if len(inferred) == 1:
                        note += " Only one candidate resolved. This does not establish homozygosity or allele loss."
                    warnings.append(note)
        refs = {a: panel[a] for a in selected if a in panel}
        if label == "cells":
            selected.update(refs)
        elif refs:
            counted[label], used = count_allele_reads_from_bam(
                path,
                refs,
                genome_build=genome_build,
                backend=backend,
                gene_intervals=gene_intervals,
                reference_filename=reference_filename,
            )
            backends.add(used)
    if not requested and not selected:
        warnings.append("No unambiguous MHC reference matches.")
    return counted, selected, warnings, ",".join(sorted(backends)) or "unassessed"


def cell_allele_counts(
    path: str | Path,
    panel: Mapping[str, str],
    barcodes: set[str],
    *,
    genome_build: str,
    backend: str,
    gene_intervals: GeneIntervals | None = None,
    reference_filename: str | Path | None = None,
) -> dict[str, dict[str, int]]:
    """Assign bounded, explicitly paired barcode/sequence batches per gene."""
    counts: dict[str, dict[str, int]] = {}
    with alignment(path, reference_filename) as bam:
        for gene in sorted({normalize_allele(a)[1] for a in panel}):
            refs = {a: s for a, s in panel.items() if normalize_allele(a)[1] == gene}
            batch: list[tuple[str, str]] = []

            def flush(batch=batch, refs=refs):
                def record(i: int, allele: str):
                    barcode = batch[i][0]
                    counts.setdefault(barcode, dict.fromkeys(panel, 0))[allele] += 1

                if batch:
                    count_allele_reads_from_sequences(
                        (s for _, s in batch), refs, on_assignment=record, backend=backend
                    )
                    batch.clear()

            region = hla_region(gene, genome_build, gene_intervals)
            for reg in alignment_regions(bam.references, region):
                for read in bam.fetch(region=reg):
                    if read.flag & 0xF04 or not read.has_tag("CB") or not read.query_sequence:
                        continue
                    barcode = read.get_tag("CB")
                    if barcode in barcodes:
                        batch.append((barcode, read.query_sequence))
                        if len(batch) >= 4096:
                            flush()
            flush()
    return counts
