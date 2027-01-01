"""Bounded, exploratory recheck of ambiguous short-read genomic pairs."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from functools import lru_cache
from importlib import import_module

import numpy as np

_COMPLEMENT = str.maketrans("ACGT", "TGCA")
MAX_GAP = 0.005
MAX_PAIRS = 10


def _distance(query: str, target: str, align) -> int:
    """Best infix edit distance on either strand, capped at four.

    At most three edits leave at least one of four disjoint seeds intact.
    Include three bases of drift on both sides of every seed placement.
    """
    best = 4
    for strand in (query, query.translate(_COMPLEMENT)[::-1]):
        if strand in target:
            return 0
        if best == 1:
            continue
        width = len(strand) // 4
        starts = set()
        for offset in range(0, 4 * width, width):
            seed = strand[offset : offset + width]
            pos = target.find(seed)
            while pos >= 0:
                starts.add(pos - offset)
                pos = target.find(seed, pos + 1)
        for start in starts:
            window = target[max(0, start - 3) : start + len(strand) + 3]
            edits = align(strand, window, mode="HW", k=best - 1)["editDistance"]
            if edits >= 0:
                best = edits
                if best <= 1:
                    break
    return best


def _distance_lookup(refs: list[str], align):
    """Index placements once. Equal windows in related templates need only one alignment."""
    width = 16
    positions = {}
    for i, target in enumerate(refs):
        for pos in range(len(target) - width + 1):
            positions.setdefault(target[pos : pos + width], []).append((i, pos))

    @lru_cache(maxsize=4096)
    def distances(end: str) -> np.ndarray:
        if len(end) < 4 * width:
            return np.array([_distance(end, ref, align) for ref in refs])
        best = [4] * len(refs)
        for strand in (end, end.translate(_COMPLEMENT)[::-1]):
            # Four disjoint seeds guarantee a placement for up to three edits.
            # Account for at most three bases of drift from any matching seed.
            starts = {
                (i, pos - offset)
                for offset in range(0, 4 * width, width)
                for i, pos in positions.get(strand[offset : offset + width], ())
            }
            edits = {}
            for i, start in starts:
                if not best[i]:
                    continue
                window = refs[i][max(0, start - 3) : start + len(end) + 3]
                if window not in edits:
                    if strand in window:
                        edits[window] = 0
                    else:
                        distance = align(strand, window, mode="HW", k=3)["editDistance"]
                        edits[window] = distance if distance >= 0 else 4
                best[i] = min(best[i], edits[window])
        return np.array(best)

    return distances


def _losses(fragments: Iterable[str], pairs: list[tuple[str, str]]) -> tuple[int, list[int]]:
    """Both ends must fit one template. Cap each fragment's excess cost at two."""
    try:
        align = import_module("edlib").align
    except ImportError as exc:
        raise ImportError("Install flyby[realign] for genomic realignment") from exc
    refs = list(dict.fromkeys(t for pair in pairs for t in pair))
    indices = np.array([[refs.index(t) for t in pair] for pair in pairs])

    distances = _distance_lookup(refs, align)
    losses = np.zeros(len(pairs), dtype=np.int64)
    informative = 0
    for fragment in fragments:
        # As in the word index, N separates stretches of observed bases.
        ends = fragment.upper().split("N")
        if len(ends) > 2 or any(len(s) < 35 or set(s) - set("ACGT") for s in ends):
            continue
        total = distances(ends[0])
        if len(ends) == 2:
            total = total + distances(ends[1])
        costs = total[indices].min(axis=1)
        best = costs.min()
        if best <= 2 and best != costs.max():
            losses += np.minimum(costs - best, 2)
            informative += 1
    distances.cache_clear()
    return informative, losses.tolist()


def recheck(
    locus: dict,
    templates: list[tuple[str, str]],
    references: Mapping[str, str],
    fragments: Iterable[str],
    *,
    challenger: tuple[dict, tuple[str, str]] | None = None,
    wes: bool = True,
) -> dict:
    """Keep the original result separate. A singleton or a large tie is never extended."""
    result = dict(status="skipped", calls=locus["calls"], informative_fragments=0, alternatives=[])
    if locus["status"] not in ("pair", "tied"):
        return result
    rows = locus["alternatives"]
    close = [i for i, row in enumerate(rows) if rows[0]["score"] - row["score"] <= MAX_GAP]
    if not wes or len(close) == 1:
        if not challenger or locus["status"] != "pair":
            return result
        row, template = challenger
        rows = [rows[0], row]
        templates = [templates[0], template]
        close = [0, 1]
        result.update(basis="sequence_evidence", challenger=row)
    elif len(close) > MAX_PAIRS or any(len(rows[i]["alleles"]) != 2 for i in close):
        return result
    pairs = [(references[templates[i][0]], references[templates[i][1]]) for i in close]
    count, losses = _losses(fragments, pairs)
    order = sorted(close, key=lambda i: losses[i])
    first, second = order[:2]
    alternatives = [dict(alleles=rows[i]["alleles"], excess_edits=losses[i]) for i in order]
    result.update(informative_fragments=count, alternatives=alternatives)
    if losses[second] - losses[first] < 2:
        return dict(result, status="inconclusive")
    calls = rows[first]["alleles"]
    return dict(result, status="agrees" if calls == locus["calls"] else "revised", calls=calls)
