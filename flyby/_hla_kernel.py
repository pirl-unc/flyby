"""Optional Parakeet fast path for two typed alleles at one locus."""

from __future__ import annotations

import importlib
from collections.abc import Callable, Iterable
from functools import lru_cache
from typing import Any

import numpy as np

from .hla import _BASE_LOOKUP, build_discriminating_kmer_index

par = importlib.import_module("parakeet")


def _vote_pair(bases, offsets, lut, table, threshold):
    """Canonical rolling 21-mers. Table keys reserve zero for empty slots."""

    def vote(i):
        fw = np.uint64(0)
        rv = np.uint64(0)
        run = 0
        first = 0
        second = 0
        for j in range(offsets[i], offsets[i + 1]):
            c = np.uint64(lut[bases[j]])
            if c < np.uint64(4):
                fw = ((fw << np.uint64(2)) | c) & np.uint64(4398046511103)  # 42 bits
                rv = (rv >> np.uint64(2)) | ((np.uint64(3) ^ c) << np.uint64(40))
                run += 1
                if run >= 21:
                    owner = table.get(min(fw, rv) + np.uint64(1), np.int32(-1))
                    if owner == 0:
                        first += 1
                    if owner == 1:
                        second += 1
            else:
                run = 0
                fw = np.uint64(0)
                rv = np.uint64(0)
        return np.int32(
            0 if first > second and first >= threshold else 1 if second > first and second >= threshold else -1
        )

    return par.imap(vote, len(offsets) - 1)


@lru_cache(maxsize=16)
def _table(panel: tuple[tuple[str, str], ...]) -> Any:
    keys, values, _ = build_discriminating_kmer_index(dict(panel))
    if not len(keys):
        return None
    return par.FrozenHashTable.from_items(keys + np.uint64(1), values, empty_key=0)


@lru_cache(maxsize=8)
def _compile(target: str) -> Any:
    return par.jit(_vote_pair, backend=target)


def count_pair(
    sequences: Iterable[str],
    panel: tuple[tuple[str, str], ...],
    threshold: int,
    record: Callable[[int, str], None] | None,
    backend: str,
) -> tuple[dict[str, int], str]:
    names = tuple(a for a, _ in panel)
    table = _table(panel)
    if table is None:
        return dict.fromkeys(names, 0), "python"
    kernel = _compile(backend.split(":")[1])
    totals = np.zeros(2, dtype=np.int64)
    processed = 0
    reads: list[str] = []
    offsets = [0]

    def flush() -> None:
        nonlocal processed
        if offsets[-1] >= 21:
            bases = np.frombuffer("".join(reads).encode("ascii", "replace"), dtype=np.uint8)
            ids = np.asarray(kernel(bases, np.asarray(offsets, np.int64), _BASE_LOOKUP, table, threshold))
            totals[:] += np.bincount(ids[ids >= 0], minlength=2)
            if record is not None:
                for i in np.flatnonzero(ids >= 0):
                    record(processed + int(i), names[ids[i]])
        processed += len(reads)
        reads.clear()
        offsets[:] = [0]

    for seq in sequences:
        reads.append(seq)
        offsets.append(offsets[-1] + len(seq))
        if len(reads) == 1024 or offsets[-1] >= 2_000_000:
            flush()
    if reads:
        flush()
    return dict(zip(names, totals.tolist(), strict=True)), backend
