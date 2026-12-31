import resource
import sys
import time

import numpy as np

import flyby


def simulate(p, n, noise, leakage, seed):
    rng = np.random.default_rng(seed)
    copies = [(1, 1), (1, 1), (1, 1), (1, 1), (1, 1), (1, 1), (1, 0), (2, 0), (2, 1), (3, 1)]
    bins = []
    for c in range(1, 21):
        M, m = copies[(c - 1) % len(copies)]
        total = p * (M + m) + 2 * (1 - p)
        for i in range(150):
            bins.append(
                flyby.DepthBin(
                    str(c),
                    i * 1000000,
                    (i + 1) * 1000000,
                    30 * total / 2 * float(rng.lognormal(0, noise)),
                    30.0,
                    minor_baf=min(0.5, max(0, (1 - p + p * m) / total + float(rng.normal(0, noise / 5)))),
                )
            )
    v = []
    for j in range(n):
        c = j % 20 + 1
        M, m = copies[(c - 1) % len(copies)]
        total = p * (M + m) + 2 * (1 - p)
        ccf = 1 if j // 20 % 3 else 0.35
        vaf = p * ccf / total
        v.append(
            flyby.Variant(
                str(c),
                j + 1,
                "A",
                "G",
                100,
                int(rng.binomial(100, vaf)),
                normal_depth=100,
                normal_alt=int(rng.binomial(100, leakage * vaf)),
            )
        )
    start = time.perf_counter()
    result = flyby.run(variants=v, depth_bins=bins, backend="numpy", output_dir=f"sim-{p}-{n}-{seed}")
    fit = result.clonality
    err = (
        [
            abs(x.cellular_prevalence - (1 if (int(x.mutation_id.split(":")[1]) - 1) // 20 % 3 else 0.35))
            for x in fit.variants
        ]
        if fit
        else []
    )
    print(
        p,
        n,
        "total",
        round(time.perf_counter() - start, 3),
        "MiB",
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // (1024**2 if sys.platform == "darwin" else 1024),
        "p",
        result.purity,
        "seg",
        len(result.cn.segments),
        "CN correct",
        sum(1 for s in result.cn.segments if (s.cn_major, s.cn_minor) == copies[(int(s.chrom[3:]) - 1) % 10]),
        "ccf MAE",
        round(float(np.mean(err)), 3) if err else None,
        "nfit",
        len(err),
        "assessment",
        result.qc["sample_assessment"],
        "trace_ratio",
        result.qc["normal_to_tumor_signal_ratio"],
        flush=True,
    )


for p in (0, 0.2, 0.5, 0.8, 1):
    simulate(p, 1000 if p else 0, 0.035, 0.03, 125)
simulate(0.8, 10000, 0.035, 0.03, 127)
