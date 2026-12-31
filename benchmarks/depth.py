"""Time indexed BAM/CRAM or precomputed depth without mixing I/O and CN fitting."""

import argparse
import resource
import statistics
import sys
import time
from collections import Counter
from unittest.mock import patch

from flyby import cn
from flyby.reads import depth_from_bams


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--bins")
    source.add_argument("--tumor")
    parser.add_argument("--normal")
    parser.add_argument("--targets")
    parser.add_argument("--reference")
    parser.add_argument("--assay", choices=["wes", "wgs", "panel"], default="wes")
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1 or (args.tumor and not args.normal):
        parser.error("Supply a matched normal with tumor and positive repeats")
    start = time.perf_counter()
    bins = (
        cn.load_depth_bins_json(args.bins)
        if args.bins
        else depth_from_bams(args.tumor, args.normal, targets=args.targets, reference_filename=args.reference)
    )
    load = time.perf_counter() - start
    print(f"load={load:.4f}s bins={len(bins)}")
    reference = cn.profile_cn(bins, assay=args.assay, backend="numpy")
    times = []

    def timed(fn):
        def wrapped(*a, **kw):
            start = time.perf_counter()
            result = fn(*a, **kw)
            totals[fn.__name__] += time.perf_counter() - start
            return result

        return wrapped

    stages = ("gc_normalize_log2_ratios", "_pool_targets", "segment_chromosome_bins", "infer_sex_karyotype")
    compile_grid = cn.compile_cn_kernel

    def instrument_grid(*a, **kw):
        kernel = compile_grid(*a, **kw)

        def wrapped(*args):
            start = time.perf_counter()
            result = kernel(*args)
            totals["grid"] += time.perf_counter() - start
            return result

        return wrapped

    with patch.multiple(cn, compile_cn_kernel=instrument_grid, **{name: timed(getattr(cn, name)) for name in stages}):
        for _ in range(args.repeats + 1):
            totals = Counter()
            start = time.perf_counter()
            result = cn.profile_cn(bins, assay=args.assay)
            totals["total"] = time.perf_counter() - start
            times.append(totals)
            for key in ("segments", "ploidy", "purity", "purity_range", "inferred_sex", "wgd"):
                if getattr(result, key) != getattr(reference, key):
                    raise RuntimeError(f"Backend mismatch in {key}")
    if "grid" in times[0]:
        stages += ("grid",)
    print(result.backend_used, "first", dict(times[0]), "segments", len(result.segments))
    print("load plus first", round(load + times[0]["total"], 5))
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("peak MiB including validation", round(rss / (2**20 if sys.platform == "darwin" else 1024), 1))
    print("warm medians", {name: statistics.median(t[name] for t in times[1:]) for name in (*stages, "total")})


if __name__ == "__main__":
    main()
