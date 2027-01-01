"""Synthetic screening checks. Simulate counts directly, without sequencing or alignment."""

import argparse
from collections import Counter

import numpy as np

from flyby.fingerprint import compare_fingerprints
from flyby.models import Variant


def simulate(repeats: int, size: int, seed: int) -> dict[str, Counter]:
    rng = np.random.default_rng(seed)
    af = rng.uniform(0.2, 0.8, size)
    sites = [Variant(f"chr{1 + i % 5}", 1 + 250000 * (i // 5), "A", "C") for i in range(size)]
    outcomes = {}

    def sequence(fraction, depth=40):
        n = rng.poisson(depth, size)
        return np.column_stack((n, rng.binomial(n, 0.01 + 0.98 * fraction)))

    def transmit(parent):
        return rng.binomial(1, parent / 2)

    for _ in range(repeats):
        mother, father, other = rng.binomial(2, af, (3, size))
        donor = transmit(mother) + transmit(father)
        sibling = transmit(mother) + transmit(father)
        normal = sequence(donor / 2)
        dropout = np.where(rng.random(size) < 0.2, transmit(donor), donor / 2)
        for label, target, imbalance in [
            ("replicate", sequence(donor / 2), False),
            ("dropout", sequence(dropout), True),
            ("unrelated", sequence(other / 2), False),
            ("parent", sequence(mother / 2), False),
            ("sibling", sequence(sibling / 2), False),
            ("mixture_20pct", sequence((0.8 * donor + 0.2 * other) / 2), False),
            ("low_depth", sequence(donor / 2, 2), False),
        ]:
            result = compare_fingerprints(sites, af, normal, target, left_imbalance=False, right_imbalance=imbalance)
            outcomes.setdefault(label, Counter())[result["status"]] += 1
    return outcomes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=1000)
    parser.add_argument("--sites", type=int, default=200)
    parser.add_argument("--seed", type=int, default=1729)
    args = parser.parse_args()
    for group, counts in simulate(args.repeats, args.sites, args.seed).items():
        print(group, dict(sorted(counts.items())))
