import statistics as s
import time
from collections import Counter

import numpy as np

import flyby

for sigma in (0.035, 0.08, 0.14):
    for with_baf in (True, False):
        calls = Counter()
        ps = []
        segs = []
        n_alt = []
        timing = []
        for seed in range(20):
            rng = np.random.default_rng(9100 + seed)
            ratios = rng.lognormal(0, sigma, size=3000)
            noise = np.minimum(0.5, np.maximum(0, rng.normal(0.5, sigma / 5, size=3000)))
            bins = [
                flyby.DepthBin(
                    str(i // 150 + 1),
                    i % 150 * 1000000,
                    (i % 150 + 1) * 1000000,
                    float(v) * 30,
                    30.0,
                    minor_baf=float(noise[i]) if with_baf else None,
                )
                for i, v in enumerate(ratios)
            ]
            t = time.perf_counter()
            p = flyby.run(depth_bins=bins, backend="numpy")
            timing.append(time.perf_counter() - t)
            if p.purity.estimate is not None:
                ps.append(p.purity.estimate)
            n_alt.append(p.qc["altered_segments"])
            calls[p.qc["sample_assessment"]] += 1
            segs.append(len(p.cn.segments))
        print(
            "NULL",
            sigma,
            with_baf,
            dict(calls),
            "purity resolved",
            len(ps),
            "median p",
            s.median(ps) if ps else None,
            "medsegments",
            s.median(segs),
            "med time",
            round(s.median(timing), 3),
            flush=True,
        )
for leak in (0, 0.005, 0.01, 0.03, 0.05):
    out = []
    for seed in range(20):
        rng = np.random.default_rng(seed)
        variants = [
            flyby.Variant("1", i + 1, "C", "T", 100, int(alt), normal_depth=100, normal_alt=int(a))
            for i, (alt, a) in enumerate(zip(rng.binomial(100, 0.4, 1000), rng.binomial(100, 0.4 * leak, 1000)))
        ]
        from flyby.quality import sample_qc

        q, notes = sample_qc(variants, None, flyby.Purity(), None, preservation="unknown", reads={})
        out.append((q["normal_to_tumor_signal_ratio"], any("carryover" in w for w in notes)))
    print("LEAK", leak, "ratio median", s.median([x[0] for x in out]), "flags", sum(x[1] for x in out), flush=True)
