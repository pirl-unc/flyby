"""DNA mixture sensitivity and false flags on simulated independent fingerprint counts."""

import argparse
import json
from collections import Counter, defaultdict

import numpy as np

from flyby.fingerprint import compare_fingerprints
from flyby.mixture import estimate_mixture
from flyby.models import Variant


def simulate(repeats, size, depth, seed):
    rng = np.random.default_rng(seed)
    sites = [Variant(f"chr{1 + i % 5}", 1 + 250000 * (i // 5), "A", "C") for i in range(size)]
    af = rng.uniform(0.2, 0.8, size)
    counts = defaultdict(Counter)
    errors = defaultdict(list)

    def sequence(f, error):
        n = rng.poisson(depth, size)
        return np.column_stack((n, rng.binomial(n, error + (1 - 2 * error) * f)))

    for _ in range(repeats):
        donor, other = rng.binomial(2, af, (2, size)) / 2
        normal = sequence(donor, 0.005)
        dropout = np.where(rng.random(size) < 0.25, rng.binomial(1, donor), donor)
        for label, fraction, source, error in [
            ("replicate", 0, donor, 0.005),
            ("dropout", 0, dropout, 0.005),
            ("higher_error", 0, donor, 0.02),
            *((f"mix_{p}", p / 100, donor, 0.005) for p in (1, 2, 5, 10, 20)),
        ]:
            target = sequence((1 - fraction) * source + fraction * other, error)
            pair = compare_fingerprints(
                sites, af, normal, target, left_imbalance=False, right_imbalance=label == "dropout"
            )
            row = counts[label]
            row["trials"] += 1
            row["previous_match"] += int(pair["status"] == "match")
            if pair["status"] not in ("match", "review") or "relative_model_favored" in pair["flags"]:
                row["ineligible"] += 1
                continue
            report = estimate_mixture(sites, af, normal, target)
            row[report["status"]] += 1
            if report["fraction"] is not None:
                errors[label].append(abs(report["fraction"] - fraction))
            if pair["status"] == "match" and report["status"] in ("no_clear_signal", "insufficient"):
                row["remaining_match"] += 1
    for label, values in errors.items():
        counts[label]["mean_absolute_error_when_estimated"] = round(float(np.mean(values)), 5)
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, default=500)
    parser.add_argument("--depth", type=int, default=40)
    parser.add_argument("--repeats", type=int, default=250)
    parser.add_argument("--seed", type=int, default=23961)
    args = parser.parse_args()
    print(json.dumps(simulate(args.repeats, args.sites, args.depth, args.seed), indent=2))
