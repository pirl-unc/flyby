"""Conservative HLA candidate selection and allele-level evidence collection."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from functools import lru_cache
from itertools import chain, combinations, product
from pathlib import Path

import numpy as np

from .common import alignment, open_text, validate_build
from .hla import (
    _allele_names,
    _counting_panel,
    alignment_regions,
    count_allele_reads_from_bam,
    count_allele_reads_from_sequences,
    encode_kmers_2bit,
    fetch_imgt_hla_fasta,
    hla_region,
    iter_bam_region_sequences,
    normalize_allele,
)
from .hla_index import LocusIndex, _reference_words
from .hla_pairs import FragmentEvidence, _families, read_evidence, read_pair
from .hla_ranking import Ranking
from .loci import GeneIntervals

CLASS_I = {"HLA-A", "HLA-B", "HLA-C"}
CLASS_II = {"HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1"}


def load_hla_panel(path: str | Path, alleles: Sequence[str] = (), *, include_class_ii: bool = False) -> dict[str, str]:
    """Read IPD or labelled FASTA, retaining distinct sequences within each two-field allele.

    A two-field request includes all its nucleotide variants. A more specific
    request restricts the reference to that subtype and its descendants.
    """
    source = Path(path).absolute()
    stat = source.stat()
    identity = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
    selected = frozenset(_allele_names(x)[0] for x in alleles)
    # No mutable mapping escapes the cache, and only reference files are cached.
    return _read_panel(source, identity, selected, include_class_ii).copy()


@lru_cache(maxsize=4)
def _read_panel(
    path: Path, identity: tuple[int, ...], selected: frozenset[str], include_class_ii: bool
) -> dict[str, str]:
    """Key the FASTA parse by file identity and requested allele set."""
    genes = CLASS_I | CLASS_II if include_class_ii else CLASS_I
    requested = _requested_names(selected)
    prefixes = tuple(a.removeprefix("HLA-").rstrip("NLSCAQ") for a in requested) or tuple(g[4:] + "*" for g in genes)
    refs: dict[str, str] = {}
    key = None
    chunks: list[str] = []

    def save() -> None:
        if key and chunks:
            seq = "".join(chunks)
            if seq and refs.setdefault(key, seq) != seq:
                raise ValueError(f"Conflicting FASTA sequences for {key}. Use distinct full allele names.")

    with open_text(path) as f:
        for line in f:
            if line.startswith(">"):
                save()
                key = None
                chunks = []
                fields = line[1:].split()
                if not fields or (fields[0].startswith("HLA:") and len(fields) < 2):
                    raise ValueError("Missing allele in FASTA header")
                ipd = fields[0].startswith("HLA:")
                candidate = fields[1] if ipd else fields[0]
                if ipd and not candidate.removeprefix("HLA-").startswith(prefixes):
                    continue
                try:
                    full, family, gene = _allele_names(candidate)
                except ValueError:
                    continue
                keep = _wanted(full, family, requested) if requested else gene in genes
                if keep:
                    key = full
            elif key:
                chunks.append(line.strip().upper())
        save()
    if not refs:
        raise ValueError("No matching HLA alleles in FASTA")
    # Deduplicate identical sequences only within a reporting allele. Keep
    # aliases in different families so equivalent calls remain ambiguous.
    unique: dict[str, dict[str, str]] = defaultdict(dict)
    for full in sorted(refs):
        family = normalize_allele(full)[0]
        unique[family].setdefault(refs[full], full)
    result = {}
    for family, variants in unique.items():
        if len(variants) == 1 and family in selected:
            result[family] = next(iter(variants))
        else:
            result.update((full, seq) for seq, full in variants.items())
    return result


def _requested_names(alleles: Iterable[str]) -> dict[str, set[str]]:
    names: dict[str, set[str]] = defaultdict(set)
    for allele in alleles:
        full, family, _ = _allele_names(allele)
        names[family].add(full)
    return names


def _wanted(full: str, family: str, requested: Mapping[str, set[str]]) -> bool:
    choices = requested.get(family, set())
    # The expression suffix follows the last field, including on four-field names.
    return family in choices or any(full == a or full.startswith(a.rstrip("NLSCAQ") + ":") for a in choices)


def _best_pair(
    matches: dict[int, list[str]],
    missing: dict[int, int],
    spans: list[str],
    references: Mapping[str, str],
    *,
    pair_gain: int = 0,
) -> dict[str, str]:
    """Score full sequences, then return each resolved two-field name and a winning template."""
    # The same coding sequence can occur under several expression suffixes.
    # In that case only a common two-field name is identifiable.
    for mask, names in matches.items():
        if len(names) < 2:
            continue
        base = next((n for n in names if n == n.rstrip("NLSCAQ")), None)
        if base is not None and all(
            normalize_allele(n)[0].rstrip("NLSCAQ") == normalize_allele(base)[0] and references[n] == references[base]
            for n in names
        ):
            matches[mask] = [base]
    family = {a: normalize_allele(a)[0] for names in matches.values() for a in names}
    families = {m: {family[a] for a in names} for m, names in matches.items()}
    ranked = sorted(matches, key=int.bit_count, reverse=True)
    # A second allele must add coherent evidence beyond a well-covered
    # single allele. Rank by explained words less unsupported sequence.
    floor = min(missing.values(), default=0)
    # Short targeted panels can have different amplicon lengths. Use
    # completeness only as a tie breaker when coverage is sparse.
    extensive = bool(ranked and ranked[0].bit_count() > 500)
    cost = {m: missing[m] - floor if extensive else 0 for m in ranked}
    single = max((m.bit_count() - cost[m] for m in ranked), default=0)
    best = (0, 0)
    consensus: dict[str, str] = {}
    ties: list[tuple[str, ...]] = []
    limit = 128

    def consider(score: tuple[int, int], *masks: int) -> None:
        nonlocal best, consensus
        if score < best:
            return
        options = [families[m] for m in masks]
        if len(masks) == 2 and len(options[0]) == 1 and options[0] == options[1]:
            return  # Two synonymous alternatives cannot fill both genotype slots.
        # Intersect at reporting resolution even when the number of tied
        # sequence combinations is too large for the span tie-breaker.
        required = {next(iter(o)) for o in options if len(o) == 1}
        if len(options) == 2 and len(options[0] | options[1]) == 2:
            required = options[0] | options[1]
        if score > best:
            ties.clear()
            best = score
            # Keep a compatible pair even if an ambiguous mask also has a
            # template from the other (required) family.
            winner = next(
                pair
                for pair in product(*(matches[m] for m in masks))
                if len(pair) == 1 or family[pair[0]] != family[pair[1]]
            )
            consensus = {family[a]: a for a in winner if family[a] in required}
        else:
            consensus = {name: a for name, a in consensus.items() if name in required}
        if len(ties) <= limit:
            for pair in product(*(matches[m] for m in masks)):
                if len(pair) == 2 and family[pair[0]] == family[pair[1]]:
                    continue
                ties.append(pair)
                if len(ties) > limit:
                    break

    for i, a in enumerate(ranked):
        size = a.bit_count()
        if size * 2 < best[0]:
            break
        consider((size - cost[a], size if extensive else -missing[a]), a)
        minimum = pair_gain or max(3, round(size * 0.02))
        for j in range(i + 1, len(ranked)):
            b = ranked[j]
            if size + b.bit_count() < best[0]:
                break
            combined = (a | b).bit_count()
            if combined < best[0] or combined - size < minimum:
                continue
            score = combined - (cost[a] + cost[b]) // 2
            if score >= single + pair_gain:
                consider((score, combined if extensive else -missing[a] - missing[b]), a, b)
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
    survivors = [pair for pair, n in zip(ties, scores, strict=True) if n > best_count - 3]
    shared = set.intersection(*({family[a] for a in pair} for pair in survivors))
    winner = ties[scores.index(best_count)]
    return {family[a]: a for a in winner if family[a] in shared}


def _observations(sequences: Iterable[str], relevant: set[int], k: int) -> tuple[Counter[int], list[str]]:
    """Count each word once per read. Group identical reads in bounded, sample-local batches."""
    observed: Counter[int] = Counter()
    spans: list[str] = []
    repeats: Counter[str] = Counter()

    def flush() -> None:
        for seq, copies in repeats.items():
            for word in relevant.intersection(encode_kmers_2bit(seq, k)):
                observed[word] += copies
        repeats.clear()

    bases = 0
    for seq in sequences:
        # Preserve the original order of reads used for the phasing tie-break.
        if len(spans) < 4096:
            overlap = relevant.intersection(encode_kmers_2bit(seq, k))
            if len(overlap) >= 3 and len(seq) >= 75:
                for start in range(0, len(seq) - 74, 75):
                    spans.append(seq[start : start + 75].upper())
                    if len(spans) == 4096:
                        break
            observed.update(overlap)
        else:
            repeats[seq] += 1
            bases += len(seq)
            if bases >= 2_000_000 or len(repeats) >= 8192:
                flush()
                bases = 0
    flush()
    return observed, spans


def _rna_pair(
    alleles: list[str],
    indices: tuple[np.ndarray, ...],
    depths: np.ndarray,
    scale: float,
    min_reads: int,
    spans: list[str],
    references: Mapping[str, str],
) -> dict[str, str] | None:
    """Depth-weighted diploid search for well-covered class I transcripts.

    Return None to retain the sparse-data scorer. An empty result means
    the weighted search itself was ambiguous.
    """
    lengths = np.array([len(row) for row in indices])
    typical = int(np.median(lengths))
    if typical < 500 or scale < 30:
        return None
    # Downweight weak recurrent errors without discarding whole regions of
    # uneven RNA coverage. Quantize to eighths for exact integer pair scores.
    solid = depths >= max(min_reads, 0.005 * scale)
    weights = np.maximum(1, np.rint(8 * np.sqrt(np.minimum(depths[solid] / scale, 1)))).astype(int)
    hits = np.array([np.count_nonzero(solid[row]) for row in indices])
    best = int(hits.max())
    if best < 0.75 * typical:
        return None

    # A bit represents one eighth of a word. Union counts a word just once,
    # even when both transcripts explain it. Compare lengths to the typical
    # transcript so an exceptional insertion cannot redefine completeness.
    positions = np.cumsum(solid, dtype=np.int32) - 1
    bits = np.zeros(len(weights), dtype=bool)
    matches: dict[int, list[str]] = defaultdict(list)
    missing: dict[int, int] = {}
    families = {a: normalize_allele(a)[0] for a in alleles}
    variants: dict[str, set[str]] = defaultdict(set)
    for i, allele in enumerate(alleles):
        variants[families[allele]].add(references[allele].upper())
        if hits[i] < 0.85 * best:
            continue
        row = indices[i]
        bits.fill(False)
        bits[positions[row[solid[row]]]] = True
        mask = int.from_bytes(np.packbits(np.repeat(bits, weights)).tobytes(), "little")
        absent = max(typical, int(lengths[i])) - int(hits[i])
        penalty = 4 * absent + 8 * max(0, int(lengths[i]) - typical)
        if mask not in missing or penalty < missing[mask]:
            matches[mask] = []
            missing[mask] = penalty
        if penalty == missing[mask]:
            matches[mask].append(allele)

    # Short reads often miss the transcript ends. When one or two nearly
    # complete templates already explain the signal to within half a 21-mer
    # substitution, score those explanations without any family preference.
    min_gain = 10 * 8
    target = int(weights.sum()) - min_gain
    complete = {m: matches[m] for m in matches if missing[m] <= min_gain}
    if any(m.bit_count() >= target for m in complete) or any(
        (a | b).bit_count() >= target for a, b in combinations(complete, 2)
    ):
        return _best_pair(complete, {m: 2 * missing[m] for m in complete}, spans, references, pair_gain=min_gain)

    # Reference diversity is a bounded preference, not a population frequency.
    # Give identical evidence masks one score, never resolve a tie by family size.
    credit = {name: min(24, round(4 * np.log2(len(seqs)))) for name, seqs in variants.items()}
    # _best_pair averages per-template costs. Double them here to charge
    # both members, including two copies in the one-template comparison.
    cost = {m: 2 * (missing[m] - 8 * max(credit[families[a]] for a in names)) for m, names in matches.items()}
    # Retain good single candidates, complete templates and complementary
    # partners even if the latter have weak expression. Include boundary ties.
    scores = {m: m.bit_count() - cost[m] for m in matches}
    lead = max(scores, key=scores.__getitem__)
    extra = {m: 2 * (m & ~lead).bit_count() - cost[m] for m in matches}
    keep: set[int] = set()
    for criterion in (scores, extra, {m: -cost[m] for m in matches}):
        cutoff = sorted(criterion.values(), reverse=True)[min(127, len(criterion) - 1)]
        keep.update(m for m, score in criterion.items() if score >= cutoff)
    # Ten effective words must be gained over each partner and the best
    # penalized singleton. No second call merely for a better prior.
    finalists = {m: names for m, names in matches.items() if m in keep}
    return _best_pair(finalists, cost, spans, references, pair_gain=min_gain)


def infer_hla_candidates(
    sequences: Iterable[str],
    references: Mapping[str, str] | LocusIndex,
    *,
    min_reads: int = 3,
    k: int = 21,
    rna: bool = False,
    genomic: bool = False,
    wes: bool = False,
    ranking: Ranking | None = None,
    rescue: bool = False,
    _evidence: dict[str, FragmentEvidence] | None = None,
) -> dict[str, str]:
    """Explain recurrent, locus-specific words jointly with up to two reference alleles.

    Return two-field names with the supported reference sequences. Ties at
    higher resolution retain the shared name and one best-scoring template.
    At the default word length pass rna=True for coding sequences, or
    genomic=True for genomic sequences, to consider read linkage at a
    single class I locus. Use wes=True for exome capture. One match never
    establishes homozygosity.
    """
    genomic = genomic or wes
    if rna and genomic:
        raise ValueError("Choose a coding RNA panel or a genomic DNA panel")
    if min_reads < 1 or not 1 <= k <= 31:
        raise ValueError("Expected positive min_reads and k in [1, 31]")
    grouped: dict[str, list[str]] = defaultdict(list)
    index = None
    if isinstance(references, LocusIndex):
        if k != 21:
            raise ValueError("The class I index requires 21-mers")
        index = references
        references = index.references
        grouped[index.gene] = list(references)
    else:
        for allele in sorted(references):
            grouped[normalize_allele(allele)[1]].append(allele)
    indexes = {}
    shared: set[int] = set()
    relevant: set[int] = set()
    linked = (rna or genomic) and len(grouped) == 1 and k == 21 and next(iter(grouped)) in CLASS_I
    for gene, alleles in grouped.items():
        indexes[gene] = (
            (index.words, index.indices) if index else _reference_words(tuple((a, references[a]) for a in alleles), k)
        )
        if linked:
            continue
        keys = set(indexes[gene][0].tolist())
        shared.update(keys & relevant)
        relevant.update(keys)
    if linked:
        gene = next(iter(grouped))
        alleles = grouped[gene]
        keys, indices = indexes[gene]
        levels, signatures, spans = read_evidence(sequences, keys)
        families = index.families if index else None
        if _evidence is not None:
            families = families or _families(tuple((a, references[a]) for a in alleles))
            _evidence[gene] = FragmentEvidence(indices, *families, levels, signatures, tuple(alleles) if rna else ())
        active = levels[levels >= min_reads]
        if not active.size:
            return {}
        pair = read_pair(
            alleles,
            indices,
            levels,
            float(np.quantile(active, 0.95)),
            min_reads,
            signatures,
            references,
            rna=rna,
            wes=wes,
            ranking=ranking,
            rescue=rescue,
            family_data=families,
        )
        if pair is not None:
            return {a: references[seq] for a, seq in sorted(pair.items())}
        observed = Counter({int(keys[i]): int(levels[i]) for i in np.flatnonzero(levels)})
    else:
        observed, spans = _observations(sequences, relevant, k)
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
        scale = float(np.quantile(depths, 0.95))
        if rna and gene in CLASS_I and len(grouped) == 1 and k == 21:
            pair = _rna_pair(
                alleles, indices, np.array([observed[w] for w in words]), scale, min_reads, spans, references
            )
            if pair is not None:
                chosen.update((name, references[a]) for name, a in sorted(pair.items()))
                continue
        threshold = max(min_reads, 0.10 * scale)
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
        if matches:
            # With essentially complete coverage, require credible sequence
            # support before evaluating diploid combinations.
            best = max(m.bit_count() for m in matches)
            if best > 500:
                matches = {m: n for m, n in matches.items() if m.bit_count() >= 0.85 * best}
                missing = {m: missing[m] for m in matches}
        for name, template in sorted(_best_pair(matches, missing, spans, references).items()):
            chosen[name] = references[template]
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
    wes: bool = False,
) -> tuple[dict[str, dict[str, int]], dict[str, str], list[str], str]:
    """Collect per-locus counts, using genomic and spliced references by assay."""
    validate_build(genome_build)
    warnings: list[str] = []
    requested = _requested_names(alleles)
    given = {}
    for name, seq in (references or {}).items():
        full, family, _ = _allele_names(name)
        if not requested or _wanted(full, family, requested):
            given[full] = seq

    def reads(path, gene, *, fragments=False):
        return iter_bam_region_sequences(
            path,
            hla_region(gene, genome_build, gene_intervals),
            reference_filename=reference_filename,
            gene=gene,
            link_mates=fragments,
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
    templates: dict[bool, dict[str, str]] = defaultdict(dict)
    counted: dict[str, dict[str, int]] = {}
    backends = set()
    for label in ("normal", "tumor", "rna", "cells"):
        if label not in active:
            continue
        path = active[label]
        genomic = label in {"normal", "tumor"}
        if genomic not in panels:
            try:
                panels[genomic] = (
                    given
                    if references
                    else load_hla_panel(
                        fasta or fetch_imgt_hla_fasta(genomic=genomic), alleles, include_class_ii=include_class_ii
                    )
                )
            except OSError as exc:
                warnings.append(f"HLA reference unavailable ({exc}). Provide --hla-fasta for offline typing.")
                continue
        panel = panels[genomic]
        if requested:
            typed = _counting_panel(panel)
            if requested.keys() - typed.keys():
                warnings.append("Missing HLA reference sequences. Incomplete loci cannot establish allele loss.")
            selected.update(typed)
            templates[genomic] = typed
        else:
            for gene in sorted(genes):
                if any(a.startswith(gene + "*") for a in selected):
                    continue
                choices = {a: s for a, s in panel.items() if a.startswith(gene + "*")}
                capture = wes and genomic and gene in CLASS_I
                seqs = iter(reads(path, gene, fragments=capture))
                first = next(seqs, None)
                if first is None or not choices:
                    continue
                inferred = infer_hla_candidates(
                    chain((first,), seqs),
                    choices,
                    min_reads=min_reads,
                    rna=label == "rna",
                    genomic=genomic,
                    wes=capture,
                )
                if inferred:
                    selected.update(inferred)
                    templates[genomic].update(inferred)
                    note = f"Provisional {gene} matches from {label}. Confirm with independent typing."
                    if len(inferred) == 1:
                        note += " Only one candidate resolved. This does not establish homozygosity or allele loss."
                    warnings.append(note)
            # A genomic winner can have a different set of spliced records.
            # Reuse its exact template for the same assay, and count all
            # compatible sequences for previously typed loci in another assay.
            other = selected.keys() - templates[genomic].keys()
            if other:
                compatible = {a: seq for a, seq in panel.items() if normalize_allele(a)[0] in other}
                templates[genomic].update(_counting_panel(compatible))
        refs = templates[genomic]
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
            for reg in alignment_regions(bam.references, region, gene=gene):
                records = bam.fetch(contig=reg) if reg.startswith("HLA-") else bam.fetch(region=reg)
                for read in records:
                    if read.flag & 0xF04 or not read.has_tag("CB") or not read.query_sequence:
                        continue
                    barcode = read.get_tag("CB")
                    if barcode in barcodes:
                        batch.append((barcode, read.query_sequence))
                        if len(batch) >= 4096:
                            flush()
            flush()
    return counts
