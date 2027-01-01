"""Benchmark one local HLA locus without downloading data. See benchmarks/README.md."""

import argparse
import resource
import statistics
import sys
import time
import tracemalloc
from collections import Counter
from unittest.mock import patch

import flyby
from flyby import hla_typing
from flyby.hla import _counting_panel, hla_region, iter_bam_region_sequences, normalize_allele


def measure(label, fn, repeats, *, work=None):
    times = []
    first = None
    for i in range(repeats + 1):
        start = time.perf_counter()
        result = fn()
        times.append(time.perf_counter() - start)
        if i and result != first:
            raise RuntimeError(f"{label} changed after warm-up")
        first = result
    warm = statistics.median(times[1:])
    rate = "" if not work else f" reads/s={work[0] / warm:.0f} bases/s={work[1] / warm:.0f}"
    print(f"{label} first={times[0]:.5f}s warm={warm:.5f}s{rate}", flush=True)
    return result


def blind(reads, refs, repeats, *, rna=False, genomic=False):
    rows = []

    def timed(fn):
        def wrapper(*args, **kwargs):
            start = time.perf_counter()
            result = fn(*args, **kwargs)
            rows[-1][fn.__name__] += time.perf_counter() - start
            return result

        return wrapper

    def infer():
        rows.append(Counter())
        start = time.perf_counter()
        candidates = flyby.infer_hla_candidates(reads, refs, rna=rna, genomic=genomic)
        rows[-1]["scoring_and_setup"] = time.perf_counter() - start - sum(rows[-1].values())
        return candidates

    with patch.multiple(
        hla_typing,
        _reference_words=timed(hla_typing._reference_words),
        _observations=timed(hla_typing._observations),
        read_evidence=timed(hla_typing.read_evidence),
    ):
        result = measure("blind typing", infer, repeats)
    for key, elapsed in rows[0].items():
        print(f"  {key} first={elapsed:.5f}s warm={statistics.median(r[key] for r in rows[1:]):.5f}s")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam")
    parser.add_argument("fasta")
    assay = parser.add_mutually_exclusive_group()
    assay.add_argument("--genomic", action="store_true", help="Use a genomic reference for DNA")
    assay.add_argument("--rna", action="store_true", help="Use the RNA scorer with a coding reference")
    parser.add_argument("--gene", default="HLA-B")
    parser.add_argument("--build", choices=["GRCh37", "GRCh38"], default="GRCh38")
    parser.add_argument("--reference", help="FASTA for CRAM decoding")
    parser.add_argument("--backend", default="auto")
    parser.add_argument("--alleles", nargs=2, help="Separate two-field pair for counting only")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--memory", action="store_true", help="Record Python allocation peak in a separate run")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    if args.memory:
        tracemalloc.start()
    panel = measure("FASTA", lambda: flyby.load_hla_panel(args.fasta, include_class_ii=True), args.repeats)
    refs = {a: s for a, s in panel.items() if a.startswith(args.gene + "*")}

    def stream():
        return iter_bam_region_sequences(
            args.bam, hla_region(args.gene, args.build), reference_filename=args.reference, gene=args.gene
        )

    reads = measure("read extraction", lambda: list(stream()), args.repeats)
    if not refs or not reads:
        parser.error("no matching reference or reads")
    work = len(reads), sum(map(len, reads))
    print(f"reads={work[0]} bases={work[1]} references={len(refs)}")
    matched = blind(reads, refs, args.repeats, rna=args.rna, genomic=args.genomic)
    print("provisional candidates", sorted(matched))
    if args.alleles:
        names = {normalize_allele(a)[0] for a in args.alleles}
        matched = _counting_panel({a: seq for a, seq in refs.items() if normalize_allele(a)[0] in names})
        if len(matched) != 2:
            parser.error("expected two different alleles in the requested locus")
    if matched:

        def count(sequences, backend, record=None):
            return flyby.count_allele_reads_from_sequences(sequences, matched, backend=backend, on_assignment=record)

        counts, backend = measure("typed including I/O", lambda: count(stream(), args.backend), args.repeats, work=work)
        measure("typed in memory", lambda: count(reads, args.backend), args.repeats, work=work)
        print(backend, counts)
        expected = [None] * len(reads)
        observed = [None] * len(reads)
        reference, _ = count(reads, "numpy", expected.__setitem__)
        count(reads, args.backend, observed.__setitem__)
        if counts != reference or observed != expected:
            raise RuntimeError("Typed counts or assignments diverged from the reference")
    if args.memory:
        print("Python peak bytes", tracemalloc.get_traced_memory()[1])
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("peak MiB including validation", round(rss / (2**20 if sys.platform == "darwin" else 1024), 1))


if __name__ == "__main__":
    main()
