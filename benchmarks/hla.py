"""Benchmark a local reference and indexed public HLA slice, without downloading data."""

import argparse
import statistics
import time
import tracemalloc

import flyby
from flyby.hla import hla_region, iter_bam_region_sequences


def measure(label, fn, repeats):
    times = []
    for _ in range(repeats + 1):
        start = time.perf_counter()
        result = fn()
        times.append(time.perf_counter() - start)
    print(f"{label} first={times[0]:.4f}s warm={statistics.median(times[1:]):.4f}s")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam")
    parser.add_argument("fasta")
    parser.add_argument("--gene", default="HLA-B")
    parser.add_argument("--build", choices=["GRCh37", "GRCh38"], default="GRCh38")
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
        return iter_bam_region_sequences(args.bam, hla_region(args.gene, args.build))

    reads = measure("read extraction", lambda: list(stream()), args.repeats)
    if not refs or not reads:
        parser.error("no matching reference or reads")
    print(f"reads={len(reads)} bases={sum(map(len, reads))} references={len(refs)}")
    matched = measure("blind typing", lambda: flyby.infer_hla_candidates(reads, refs), args.repeats)
    print("provisional candidates", sorted(matched))
    if matched:
        expected = flyby.count_allele_reads_from_sequences(reads, matched, backend="numpy")[0]
        counts, backend = measure(
            "typed including I/O", lambda: flyby.count_allele_reads_from_sequences(stream(), matched), args.repeats
        )
        print(backend, counts)
        if counts != expected:
            raise RuntimeError("Typed counts diverged from the reference")
    if args.memory:
        print("Python peak bytes", tracemalloc.get_traced_memory()[1])


if __name__ == "__main__":
    main()
