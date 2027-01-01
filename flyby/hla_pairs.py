"""Read compatibility and diploid scoring for blind, single-locus class I typing."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from .hla import _word_windows, normalize_allele
from .hla_ranking import Ranking


@dataclass(frozen=True)
class FragmentEvidence:
    """One locus in one library. Never put this in a report or a reference cache."""

    indices: tuple[np.ndarray, ...]
    labels: np.ndarray
    diversity: np.ndarray
    depth: np.ndarray
    signatures: Counter[bytes]
    coding_templates: tuple[str, ...] = ()


def _batch_hits(batch: list[str], lookup: dict[int, int], k: int = 21) -> Iterable[list[int]]:
    """Encode once per batch. The N separators invalidate boundary words."""
    words, valid = _word_windows("N".join(batch), k)
    ends = np.cumsum([len(seq) + 1 for seq in batch])
    bounds = np.searchsorted(np.flatnonzero(valid), ends)
    codes = words[valid].tolist()
    left = 0
    for right in bounds:
        # Retain physical order when removing repeats, choosing the same
        # orientation for a read and its reverse complement.
        hits = [lookup[w] for w in codes[left:right] if w in lookup]
        yield list(dict.fromkeys(min(hits, hits[::-1])))
        left = right


def read_evidence(
    sequences: Iterable[str], words: np.ndarray, *, k: int = 21
) -> tuple[np.ndarray, Counter[bytes], list[str]]:
    """Count a word once per read and retain linkage for the pair search."""
    if not 1 <= k <= 31:
        raise ValueError("Expected 1 to 31 bases per word")
    lookup = {w: i for i, w in enumerate(words.tolist())}
    depth = np.zeros(len(words), dtype=np.int64)
    signatures: Counter[bytes] = Counter()
    spans: list[str] = []
    repeats: Counter[str] = Counter()
    pending: list[str] = []

    def flush() -> None:
        eligible: set[str] = set()
        for seq, hits in zip(repeats, _batch_hits(list(repeats), lookup, k), strict=True):
            if not hits:
                continue
            count = repeats[seq]
            row = np.asarray(hits, dtype=np.int32)
            depth[row] += count
            if len(row) >= 5:
                signatures[row.tobytes()] += count
            if pending and len(row) >= 3:
                eligible.add(seq)
        # Preserve order and multiplicity for the sparse fallback's original
        # spanning-read tie breaker, even when a batch has duplicate reads.
        for seq in pending:
            if len(spans) >= 4096:
                break
            if seq in eligible:
                for j in range(0, len(seq) - 74, 75):
                    spans.append(seq[j : j + 75].upper())
                    if len(spans) == 4096:
                        break
        pending.clear()
        repeats.clear()

    bases = 0
    for seq in sequences:
        if seq not in repeats:
            bases += len(seq)
        repeats[seq] += 1
        if len(spans) < 4096 and len(seq) >= 75:
            pending.append(seq)
        if len(pending) >= 8192 or bases >= 512_000 or len(repeats) >= 8192:
            flush()
            bases = 0
    if repeats:
        flush()
    return depth, signatures, spans


def _fragment_classes(
    signatures: Counter[bytes], matrix: np.ndarray, positive: np.ndarray, *, fallbacks=None
) -> dict[int, float]:
    """Intersect template bitsets within each read, grouping equal results.

    In long, noisy reads a single error can contradict an otherwise good
    assignment. If the full intersection fails, divide one vote between
    local windows. A single molecule cannot cast multiple full votes.
    """
    packed = np.packbits(matrix.T, axis=1, bitorder="little")
    carriers = {w: int.from_bytes(bits, "little") for w, bits in zip(positive.tolist(), packed, strict=True)}
    classes: dict[int, float] = defaultdict(float)
    for signature, count in signatures.items():
        bits = [carriers[w] for w in np.frombuffer(signature, np.int32).tolist() if w in carriers]
        if len(bits) < 5:
            continue
        mask = bits[0]
        for x in bits[1:]:
            mask &= x
            if not mask:
                break
        if mask:
            classes[mask] += count
        if len(bits) > 160 and (not mask or fallbacks is not None):
            # If the only whole-read templates are later omitted, the same
            # local matches must be available as in a fresh, smaller search.
            windows = classes if not mask or fallbacks is None else fallbacks.setdefault(mask, defaultdict(float))
            for start in range(0, len(bits), 160):
                block = bits[start : start + 160]
                if len(block) < 5:
                    continue
                mask = block[0]
                for x in block[1:]:
                    mask &= x
                if mask:
                    windows[mask] += count * len(block) / len(bits)
    return classes


def _unpack(classes: dict[int, float], n: int) -> tuple[np.ndarray, np.ndarray]:
    # Sum in a stable order independent of the order of distinct reads.
    masks = sorted(classes)
    width = (n + 7) // 8
    data = b"".join(m.to_bytes(width, "little") for m in masks)
    rows = np.frombuffer(data, dtype=np.uint8).reshape(len(masks), width)
    matches = np.unpackbits(rows, axis=1, count=n, bitorder="little")
    return matches.T.astype(np.float64), np.array([classes[m] for m in masks])


def _compatibility(
    signatures: Counter[bytes], matrix: np.ndarray, positive: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    return _unpack(_fragment_classes(signatures, matrix, positive), len(matrix))


def _union(matrix: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Joint support for each pair, and its gain over its stronger member."""
    support = matrix @ weights
    shared = (matrix * weights) @ matrix.T
    return support[:, None] + support[None, :] - shared, np.minimum(support[:, None], support[None, :]) - shared


def _shortlist(
    indices: tuple[np.ndarray, ...],
    hits: np.ndarray,
    sizes: np.ndarray,
    weight: np.ndarray,
    cost: np.ndarray,
    credit: np.ndarray,
    *,
    wes: bool = False,
) -> np.ndarray:
    """Keep strong single hits and partners explaining the lead's residual evidence."""
    # Cast one row at a time. NumPy gathers are faster with native indices,
    # while storing the entire genomic index as intp would double its size.
    fit = np.array([weight[np.asarray(x, dtype=np.intp)].sum() for x in indices])
    single = fit - 2 * cost + 2 * credit
    rest = weight.copy()
    rest[indices[int(np.argmax(single))]] = 0
    extra = np.array([rest[np.asarray(x, dtype=np.intp)].sum() for x in indices])
    keep = np.zeros(len(indices), dtype=bool)
    for rank in (single, extra - cost + credit, hits - cost + credit, fit - cost):
        bound = min(96, len(rank))
        cutoff = np.partition(rank, -bound)[-bound]
        offer = rank >= cutoff
        # No residual coverage can tie thousands of exome entries. Keep
        # stronger hits and omit the whole boundary tie for this ranking.
        if wes and np.count_nonzero(offer) > 4 * bound:
            offer = rank > cutoff
        keep |= offer
    # A shorter record can have every word supported and still rank
    # behind thousands of records sharing extra flanking sequence.
    # Reserve places for fractional coverage and residual evidence with
    # no family preference. Skip a criterion only if it is uninformative.
    for rank in (hits / np.maximum(1, sizes), extra - cost):
        bound = min(48, len(rank))
        offer = rank >= np.partition(rank, -bound)[-bound]
        if np.count_nonzero(offer) <= 192:
            keep |= offer
    if not keep.any():
        return np.arange(len(indices))
    return np.flatnonzero(keep)


@lru_cache(maxsize=8)
def _families(panel: tuple[tuple[str, str], ...]) -> tuple[np.ndarray, np.ndarray]:
    """Cache only fixed reference labels and sequence diversity, in input order."""
    # Identical sequences with and without an expression suffix are
    # distinguishable only to the unsuffixed two-field name.
    families = [(normalize_allele(a)[0], seq) for a, seq in panel]
    present = set(families)
    labels = []
    templates: dict[str, set[str]] = defaultdict(set)
    sequences = []
    for family, seq in families:
        base = family.rstrip("NLSCAQ")
        label = base if (base, seq) in present else family
        upper = seq.upper()
        labels.append(label)
        templates[label].add(upper)
        sequences.append(upper)
    # Identical sequences receive equal credit across reporting names.
    credits: dict[str, float] = {}
    for variants in templates.values():
        value = min(6.0, float(np.log2(len(variants))))
        for seq in variants:
            credits[seq] = max(credits.get(seq, 0.0), value)
    names = np.array(labels)
    diversity = np.array([credits[seq] for seq in sequences])
    names.flags.writeable = diversity.flags.writeable = False
    return names, diversity


def read_pair(
    alleles: list[str],
    indices: tuple[np.ndarray, ...],
    depth: np.ndarray,
    scale: float,
    min_reads: int,
    signatures: Counter[bytes],
    references: Mapping[str, str],
    *,
    rna: bool,
    wes: bool = False,
    ranking: Ranking | None = None,
    rescue: bool = False,
    family_data: tuple[np.ndarray, np.ndarray] | None = None,
) -> dict[str, str] | None:
    """Rank one or two templates. None requests the original sparse-data path."""
    sizes = np.array([len(x) for x in indices])
    typical = float(np.median(sizes))
    if typical < (500 if rna else 1500) or scale < (30 if rna else 5):
        return None
    solid = depth >= max(min_reads, 0.005 * scale)
    hits = np.array([np.count_nonzero(solid[np.asarray(x, dtype=np.intp)]) for x in indices])
    if hits.max() < typical * (0.75 if rna else 0.25):
        return None
    weight = np.sqrt(np.minimum(1, depth / scale)) * solid
    names, diversity = family_data or _families(tuple((a, references[a]) for a in alleles))
    # Genomic entries have different flanks and capture footprints. Only
    # compare completeness to a typical length for spliced coding sequences.
    cost = np.zeros(len(indices))
    if rna:
        cost = 0.5 * (np.maximum(sizes, typical) - hits) + np.maximum(0, sizes - typical)
    keep = _shortlist(indices, hits, sizes, weight, cost, diversity * (4 if rna else 9), wes=wes)
    # A large boundary tie gives an uninformative shortlist. Fall back
    # to the compact bitset scorer instead of building an unbounded matrix.
    if len(keep) > 768:
        return None
    positive = np.flatnonzero(solid)
    ids = np.cumsum(solid, dtype=np.int32) - 1
    matrix = np.zeros((len(keep), len(positive)), np.uint8)
    for row, i in zip(matrix, keep, strict=True):
        x = indices[i]
        row[ids[x[solid[x]]]] = 1
    compatible, counts = _compatibility(signatures, matrix, positive)
    if not len(counts):
        return None
    reads, read_gain = _union(compatible, counts)
    norm = reads.diagonal().max()
    if norm < min_reads:
        return None
    words, word_gain = _union(matrix.astype(float), weight[positive])
    # If the data already identify one or two nearly complete templates,
    # turn off the preference for well-represented families.
    complete = (np.maximum(typical, sizes[keep]) - hits[keep]) <= 20
    clean = bool(np.any(words[complete][:, complete] >= weight.sum() - 10))
    adjust = -cost[keep] / typical
    if not clean:
        adjust += diversity[keep] * (0.008 if rna else 0.004)
    score = reads / norm + 0.5 * words / typical + adjust[:, None] + adjust[None, :]
    families = names[keep]
    # Compare with the best singleton as well as each pair member.
    # Two inferior partial templates can otherwise appear to improve.
    fraction = 0.02 if rna or clean else 0.10
    supported = reads >= norm + max(min_reads, fraction * norm) - 1e-8
    supported &= (word_gain >= 100) | (read_gain >= 0.10 * norm) | clean
    if wes and not clean:
        # Captured shared exons inflate total depth. Allow smaller gains
        # for pairs with a word length of new sequence and reciprocal
        # fragment counts above the square root of singleton support.
        supported |= (
            (reads >= norm + max(min_reads, 0.02 * norm) - 1e-8) & (word_gain >= 21) & (read_gain >= np.sqrt(norm))
        )
    valid = (families[:, None] != families[None, :]) & (word_gain >= 8) & supported
    valid &= score >= score.diagonal().max() + 0.02
    if rescue and wes and not clean and str(families[0]).startswith("HLA-B*"):
        # For a captured locus, test a smaller gain only when the weaker
        # allele adds both sequence diversity and independent fragments.
        extra = (families[:, None] != families[None, :]) & (word_gain >= 14)
        extra &= read_gain >= max(6, np.sqrt(norm) / 4)
        extra &= reads >= norm + max(4, min_reads, 0.01 * norm) - 1e-8
        supported |= extra
        valid |= extra & (score >= score.diagonal().max() + 0.01)
    np.fill_diagonal(valid, True)
    if ranking is not None:
        ranking.record(
            families, score, valid, reads, read_gain, words, word_gain, supported, typical, norm,
            templates=[alleles[i] for i in keep],
        )
    score[~valid] = -np.inf
    left, right = np.nonzero(score >= score.max() - 1e-8)
    shared = {families[left[0]], families[right[0]]}
    for i, j in zip(left, right, strict=True):
        shared.intersection_update((families[i], families[j]))
    result = {}
    for i in (left[0], right[0]):
        family = str(families[i])
        if family in shared:
            result[family] = alleles[keep[i]]
    return result
