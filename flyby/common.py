"""Shared input conventions and thresholds."""

import gzip
from functools import lru_cache
from numbers import Integral
from pathlib import Path
from typing import IO, Any

import yaml

from .settings import BUILDS as BUILDS

MAX_NORMAL_VAF = 0.10


def read_count(value: object, field: str = "read count") -> int:
    """Keep integer evidence exact, including NumPy scalars, through JSON and YAML."""
    if type(value) is int and value >= 0:
        return value
    if isinstance(value, Integral) and not isinstance(value, bool) and int(value) >= 0:
        return int(value)
    raise ValueError(f"Expected a nonnegative integer for {field}, got {value!r}")


def validate_build(build: str) -> str:
    if build not in BUILDS:
        raise ValueError(f"Unsupported genome build {build!r}. Choose GRCh37 or GRCh38.")
    return build


def open_text(path: str | Path) -> IO[str]:
    if str(path).lower().endswith((".gz", ".bgz", ".bgzf")):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def write_document(path: str | Path, text: str) -> None:
    """Write a JSON or YAML document, matching the reader for gzip paths."""
    p = Path(path)
    if p.suffix.lower() in (".bgz", ".bgzf"):
        try:
            from pysam import BGZFile
        except ImportError:
            # Sequential readers also accept standard gzip without the BAM extra.
            pass
        else:
            with BGZFile(str(p), "wb", index=None) as stream:
                stream.write(text.encode("utf-8"))
            return
    if p.suffix.lower() in (".gz", ".bgz", ".bgzf"):
        with gzip.open(p, "wt", encoding="utf-8") as stream:
            stream.write(text)
    else:
        p.write_text(text, encoding="utf-8")


def dump_yaml(data: dict[str, Any]) -> str:
    """Prefer libyaml for large expression dictionaries, with safe Python fallback."""
    return yaml.dump(data, Dumper=getattr(yaml, "CSafeDumper", yaml.SafeDumper), sort_keys=False)


def parse_info_map(info_str: str) -> dict[str, str]:
    """Parse a VCF INFO column into a key-value dict."""
    out: dict[str, str] = {}
    if not info_str or info_str == ".":
        return out
    for token in info_str.split(";"):
        if "=" in token:
            k, v = token.split("=", 1)
            out[k] = v
        elif token:
            out[token] = "true"
    return out


def alignment(path: str | Path, reference_filename: str | Path | None = None, *, indexed: bool = True):
    """Open BAM/CRAM with explicit reference and check indexed random access early."""
    import importlib

    try:
        pysam = importlib.import_module("pysam")
    except ImportError as exc:
        raise ImportError("Install flyby[bam] to read alignments") from exc
    bam = pysam.AlignmentFile(str(path), reference_filename=str(reference_filename) if reference_filename else None)
    if indexed and not bam.has_index():
        bam.close()
        raise ValueError(f"Missing alignment index for {path}. Run samtools index on a coordinate-sorted file.")
    return bam


@lru_cache(maxsize=512)
def canonical_chrom(chrom: str) -> str:
    """Normalize contig names to ``chr1..chr22``, ``chrX``, ``chrY``, ``chrM``."""
    raw = chrom.strip()
    if raw.lower().startswith("chr"):
        suffix = raw[3:]
    else:
        suffix = raw
    upper = suffix.upper()
    if upper in ("MT", "M"):
        return "chrM"
    if upper in ("X", "Y"):
        return f"chr{upper}"
    if upper.isdigit():
        return f"chr{int(upper)}"
    return raw
