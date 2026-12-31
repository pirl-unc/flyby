"""Profile file opens and indexed windows without retaining reads or printing genomic sites."""

import argparse
import resource
import statistics
import sys
import time
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from flyby import reads, run
from flyby.common import alignment
from flyby.variants import read_variants


class Access:
    """Wrap only what the benchmark measures. Preserve htslib's iterators and filters."""

    def __init__(self, handle, counts):
        self.handle = handle
        self.counts = counts
        counts["opens"] += 1

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.handle.close()

    def __getattr__(self, key):
        return getattr(self.handle, key)

    def __iter__(self):
        self.counts["sequential_passes"] += 1
        return iter(self.handle)

    def fetch(self, *args, **kwargs):
        self.counts["fetches"] += 1
        return self.handle.fetch(*args, **kwargs)

    def pileup(self, *args, **kwargs):
        self.counts["pileups"] += 1
        return self.handle.pileup(*args, **kwargs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam")
    parser.add_argument("--normal")
    parser.add_argument("--reference")
    parser.add_argument("--targets")
    parser.add_argument("--sites")
    parser.add_argument("--germline")
    parser.add_argument("--barcodes", type=Path)
    parser.add_argument(
        "--profile-assay",
        choices=("wes", "wgs", "panel"),
        help="Time flyby.run on the supplied alignments and sites, without blind typing or report writing",
    )
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1 or (args.germline and not args.normal) or (args.barcodes and not args.reference):
        parser.error("Use positive repeats, a normal for germline evidence and a reference for barcodes")

    def measure(name, fn):
        times = []
        counts = Counter()

        def opened(*a, **kw):
            return Access(alignment(*a, **kw), counts)

        with patch.object(reads, "alignment", opened):
            for _ in range(args.repeats + 1):
                counts.clear()
                start = time.perf_counter()
                result = fn()
                times.append(time.perf_counter() - start)
        warm = statistics.median(times[1:])
        rate = ""
        if name.endswith("depth"):
            bases = round(sum((end - start) * d for (_, start, end), d in result.items()))
            rate = f" interval_bases/s={bases / warm:.0f}"
        if name == "bounded QC":
            rate = f" primary_reads/s={result['primary_reads'] / warm:.0f}"
        print(name, dict(counts), f"first={times[0]:.5f}s warm={warm:.5f}s{rate}", flush=True)
        return result

    ref = args.reference
    if args.profile_assay:
        measure(
            "paired analysis" if args.normal else "tumor-only analysis",
            lambda: run(
                tumor_bam=args.bam,
                normal_bam=args.normal,
                reference_filename=ref,
                targets=args.targets,
                somatic_vcf=args.sites,
                germline_vcf=args.germline,
                assay=args.profile_assay,
                scan_depth=True,
                infer_hla=False,
            ),
        )
    measure("bounded QC", lambda: reads.read_qc(args.bam, reference_filename=ref))
    depth = measure(
        "targeted depth" if args.targets else "alignment depth",
        lambda: reads.alignment_depth(args.bam, targets=args.targets, reference_filename=ref),
    )
    print(
        "intervals", len(depth), "aligned bases", round(sum((end - start) * d for (_, start, end), d in depth.items()))
    )
    if args.sites:
        sites = list(read_variants(args.sites))
        measure("site pileups", lambda: reads.pileup_counts(args.bam, sites, reference_filename=ref))
    if args.germline:
        bins = reads.depth_from_bams(args.bam, args.normal, targets=args.targets, reference_filename=ref)
        measure(
            "germline BAF and concordance",
            lambda: reads.germline_evidence(bins, args.germline, args.normal, args.bam, reference_filename=ref),
        )
    if args.barcodes:
        cells = set(args.barcodes.read_text().splitlines())
        measure("cell candidates", lambda: reads.candidate_cell_snvs(args.bam, ref, cells, targets=args.targets))
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("peak MiB", round(rss / (2**20 if sys.platform == "darwin" else 1024), 1))


if __name__ == "__main__":
    main()
