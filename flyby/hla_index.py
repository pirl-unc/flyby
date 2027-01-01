"""Optional persistent class I reference index. No sample observations are cached."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib.metadata import version
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import BadZipFile

import numpy as np

from .hla import _word_array
from .hla_pairs import _families

# Bump when parsing, deduplication, family attribution or word encoding changes.
_FORMAT = "class-I-21-v1"


@lru_cache(maxsize=8)
def _reference_words(panel: tuple[tuple[str, str], ...], k: int) -> tuple[np.ndarray, tuple[np.ndarray, ...]]:
    """Cache only reference content. Each allele is a list of indices into the locus dictionary."""
    unique = [np.unique(_word_array(seq, k)) for _, seq in panel]
    words = np.unique(np.concatenate(unique))
    indices = tuple(np.searchsorted(words, row).astype(np.int32) for row in unique)
    for array in (words, *indices):
        array.flags.writeable = False
    return words, indices


@dataclass(frozen=True)
class LocusIndex:
    gene: str
    references: dict[str, str]
    words: np.ndarray
    indices: tuple[np.ndarray, ...]
    families: tuple[np.ndarray, np.ndarray]


def _save(path: Path, locus: LocusIndex) -> None:
    """Publish a complete archive atomically, including with concurrent builders."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        name = Path(tmp.name)
        try:
            np.savez(
                tmp,
                identity=np.array(path.stem),
                names=np.array(list(locus.references)),
                sequences=np.array(list(locus.references.values()), dtype="S"),
                words=locus.words,
                sizes=np.array([len(x) for x in locus.indices], dtype=np.int64),
                rows=np.concatenate(locus.indices),
                labels=locus.families[0],
                diversity=locus.families[1],
            )
            tmp.close()
            name.replace(path)
        finally:
            name.unlink(missing_ok=True)


def _load(path: Path, gene: str) -> LocusIndex:
    # NPZ validates each member's CRC. Never deserialize Python objects.
    with path.open("rb") as src, np.lib.npyio.NpzFile(src, allow_pickle=False) as data:
        if data["identity"].item() != path.stem:
            raise ValueError("Mismatched HLA index")
        names = data["names"].tolist()
        seqs = [x.decode("ascii") for x in data["sequences"].tolist()]
        words, sizes, rows = data["words"], data["sizes"], data["rows"]
        labels, diversity = data["labels"], data["diversity"]
    if (
        not names
        or words.ndim != 1
        or words.dtype != np.uint64
        or rows.dtype != np.int32
        or sizes.dtype != np.int64
        or diversity.dtype != np.float64
        or labels.dtype.kind != "U"
        or names != sorted(set(names))
        or not all(n.startswith(gene + "*") for n in names)
        or sizes.shape != labels.shape
        or sizes.shape != diversity.shape
        or sizes.shape != (len(names),)
        or np.any(sizes < 0)
        or rows.shape != (sizes.sum(),)
        or (rows.size and (rows.min() < 0 or rows.max() >= len(words)))
    ):
        raise ValueError("Invalid HLA index")
    for array in (words, rows, labels, diversity):
        array.flags.writeable = False
    indices = tuple(np.split(rows, np.cumsum(sizes)[:-1]))
    return LocusIndex(gene, dict(zip(names, seqs, strict=True)), words, indices, (labels, diversity))


@lru_cache(maxsize=8)
def indexed_locus(cache: Path, fasta: Path, digest: str, gene: str) -> LocusIndex:
    """Reuse a reference across processes, keyed by FASTA content, parser, locus and format."""
    from .hla_typing import load_hla_panel

    path = cache / f"{_FORMAT}-{version('mhcgnomes')}-{digest}-{gene}.npz"
    try:
        return _load(path, gene)
    except (FileNotFoundError, BadZipFile, ValueError, KeyError, EOFError):
        pass
    panel = tuple(sorted((a, s) for a, s in load_hla_panel(fasta).items() if a.startswith(gene + "*")))
    if not panel:
        raise ValueError(f"Missing {gene} reference sequences")
    words, indices = _reference_words(panel, 21)
    result = LocusIndex(gene, dict(panel), words, indices, _families(panel))
    _save(path, result)
    return result
