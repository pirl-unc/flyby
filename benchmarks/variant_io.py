"""Time VCF ingestion, merging and bounded TSV writers with independent round-trip checks."""

import argparse
import csv
import gzip
import re
import resource
import statistics
import sys
import tempfile
import time
from pathlib import Path
from unittest.mock import patch

import pyarrow
import pyarrow.csv as arrow_csv

import flyby
from benchmarks.integrated import fixture
from flyby import variants
from flyby.evidence import MUTATION_COLUMNS, mutation_batches, mutation_rows


def measure(name, fn, n, repeats):
    times = []
    for _ in range(repeats + 1):
        start = time.perf_counter()
        result = fn()
        times.append(time.perf_counter() - start)
    warm = statistics.median(times[1:])
    print(f"{name} first={times[0]:.5f}s warm={warm:.5f}s rows/s={n / warm:.0f}", flush=True)
    return result


def write_buffered(path, profile):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(MUTATION_COLUMNS)
        writer.writerows(mutation_rows(profile))


def write_arrow(path, profile):
    options = arrow_csv.WriteOptions(delimiter="\t")
    batches = mutation_batches(profile)
    first = next(batches, None)
    if first is None:
        return write_buffered(path, profile)
    with arrow_csv.CSVWriter(str(path), first.schema, write_options=options) as stream:
        stream.write_batch(first)
        for batch in batches:
            stream.write_batch(batch)


def validate(path, profile):
    with path.open(newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        if tuple(next(rows)) != MUTATION_COLUMNS:
            raise RuntimeError("Unexpected header")
        for i, (values, expected) in enumerate(zip(rows, mutation_rows(profile), strict=True)):
            for key, text, value in zip(MUTATION_COLUMNS, values, expected, strict=True):
                if value is None:
                    valid = text == ""
                elif isinstance(value, bool):
                    valid = text.lower() == str(value).lower()
                elif isinstance(value, float):
                    valid = float(text) == value
                else:
                    valid = text == str(value)
                if not valid:
                    raise RuntimeError(f"{path.name} differs at {i} {key}")


def benchmark(root, n, repeats):
    inputs = fixture(root, n)
    zipped = inputs["somatic_vcf"]
    plain = zipped.with_suffix("")
    with gzip.open(zipped, "rb") as src:
        plain.write_bytes(src.read())
    print("Arrow", pyarrow.__version__, "rows", n)

    def inflate():
        with gzip.open(zipped, "rb") as stream:
            return sum(len(chunk) for chunk in iter(lambda: stream.read(65536), b""))

    if measure("gunzip", inflate, n, repeats) != plain.stat().st_size:
        raise RuntimeError("Incomplete VCF decompression")
    with patch.object(variants, "_SIMPLE_AD", re.compile(r"(?!)")):
        reference = measure("scalar VCF", lambda: tuple(variants.read_variants(plain)), n, repeats)
    for path in (plain, zipped):
        rows = measure(path.name, lambda path=path: tuple(variants.read_variants(path)), n, repeats)
        if rows != reference or len(rows) != n:
            raise RuntimeError("Batched records differ from scalar parsing")
    merged = measure("merge", lambda: variants.merge_variants(rows), n, repeats)
    if measure("merge repeated calls", lambda: variants.merge_variants(rows + reference), n * 2, repeats) != merged:
        raise RuntimeError("Repeated calls changed the merged measurements")
    profile = flyby.run(**inputs)
    if merged != profile.mutations:
        raise RuntimeError("Merged records differ from integration")
    measure("tuples", lambda: sum(1 for _ in mutation_rows(profile)), n, repeats)
    measure("record batches", lambda: sum(batch.num_rows for batch in mutation_batches(profile)), n, repeats)
    for writer in (write_buffered, write_arrow):
        target = root / writer.__name__
        measure(writer.__name__, lambda writer=writer, target=target: writer(target, profile), n, repeats)
        validate(target, profile)
        print("bytes", target.stat().st_size)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("peak MiB including validation", round(rss / (2**20 if sys.platform == "darwin" else 1024), 1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--variants", type=int, default=42426)
    args = parser.parse_args()
    if min(args.repeats, args.variants) < 1:
        parser.error("expected positive repeats and variant count")
    with tempfile.TemporaryDirectory() as temp:
        benchmark(Path(temp), args.variants, args.repeats)
