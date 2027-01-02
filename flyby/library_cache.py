"""Private, opt-in reuse of per-library measurements across patient visits."""

from __future__ import annotations

import gzip
import hashlib
import json
import sys
import zlib
from base64 import b64decode, b64encode
from collections import Counter
from importlib.metadata import version
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from .version import __version__


def _stamp(path):
    path = Path(path)
    stat = path.stat()
    return str(path.resolve()), stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def entry(directory, alignment, reference, assay, build, kind, *settings):
    """Invalidate when data, indexes, reference, software or measurement settings change."""
    if directory is None:
        return None
    alignment = Path(alignment)
    files = [alignment]
    for ext in (".bai", ".crai", ".csi"):
        for path in (Path(str(alignment) + ext), alignment.with_suffix(ext)):
            if path.is_file():
                files.append(path)
    if reference:
        files.append(Path(reference))
        for ext in (".fai", ".gzi"):
            path = Path(str(reference) + ext)
            if path.is_file():
                files.append(path)
    environment = ("library-v1", __version__, sys.byteorder, version("pysam"), version("mhcgnomes"))
    key = (kind, environment, [_stamp(f) for f in files], assay, build, settings)
    digest = hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()
    return Path(directory) / f"{kind}-{digest}.gz"


def load(path):
    if path is None:
        return None
    try:
        with gzip.open(path, "rb") as handle:
            checksum = handle.readline(66).strip()
            payload = handle.read()
        if checksum == hashlib.sha256(path.stem.encode() + payload).hexdigest().encode():
            return json.loads(payload)
    except (FileNotFoundError, EOFError, gzip.BadGzipFile, zlib.error, ValueError):
        pass
    return None


def save(path, value):
    if path is None:
        return
    path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    payload = json.dumps(value, allow_nan=False, separators=(",", ":")).encode()
    checksum = hashlib.sha256(path.stem.encode() + payload).hexdigest().encode()
    with NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        name = Path(tmp.name)
        try:
            with gzip.GzipFile(fileobj=tmp, mode="wb", compresslevel=1) as stream:
                stream.write(checksum + b"\n")
                stream.write(payload)
            tmp.close()
            name.replace(path)
        finally:
            name.unlink(missing_ok=True)


def pack(data):
    """Store compact integer word IDs, never read names, barcodes or raw sequences."""
    active = np.flatnonzero(data.depth)
    return dict(
        active=active.tolist(),
        depth=data.depth[active].tolist(),
        signatures=[[b64encode(key).decode("ascii"), int(n)] for key, n in data.signatures.items()],
    )


def unpack(row, index, rna):
    from .hla_pairs import FragmentEvidence

    depth = np.zeros(len(index.words), np.int64)
    depth[np.asarray(row["active"], dtype=np.int64)] = row["depth"]
    signatures = Counter({b64decode(k, validate=True): n for k, n in row["signatures"]})
    templates = tuple(index.references) if rna else ()
    return FragmentEvidence(index.indices, *index.families, depth, signatures, templates)
