"""Challenge blind RNA typing with templates excluded by the common-only panel."""

import argparse
import random
from collections import Counter
from pathlib import Path

from flyby.hla import normalize_allele
from flyby.hla_typing import infer_hla_candidates, load_hla_panel


def fragments(seq, count, rng):
    """Sample 100-base starts uniformly. Introduce a substitution in 20% of reads."""
    for _ in range(count):
        start = rng.randrange(len(seq) - 99)
        read = seq[start : start + 100]
        if rng.random() < 0.2:
            j = rng.randrange(len(read))
            read = read[:j] + rng.choice("ACGT".replace(read[j], "")) + read[j + 1 :]
        yield read


def challenge(panel, common, rng, pairs):
    """Pair a single-template family outside CIWD common with a common family."""
    families = {a: normalize_allele(a)[0] for a in panel}
    counts = Counter(families.values())
    length = Counter(map(len, panel.values())).most_common(1)[0][0]
    eligible = [a for a, seq in panel.items() if len(seq) == length and set(seq) <= set("ACGT")]
    controls = [a for a in eligible if families[a] in common]
    others = [a for a in eligible if families[a] not in common and counts[families[a]] == 1 and a[-1].isdigit()]
    if not controls or len(others) < pairs:
        raise ValueError("Insufficient distinct families for the requested challenge")
    for i, other in enumerate(rng.sample(others, pairs)):
        control = rng.choice(controls)
        reads = list(fragments(panel[other], 400 if i % 2 else 1400, rng))
        reads.extend(fragments(panel[control], 1400, rng))
        rng.shuffle(reads)
        yield reads, families[other], families[control]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seed", type=int, default=433)
    parser.add_argument("--pairs", type=int, default=10, help="Number per locus")
    args = parser.parse_args()
    if args.pairs < 1:
        parser.error("Use at least one pair per locus")
    rng = random.Random(args.seed)
    full = load_hla_panel(args.directory / "hla_nuc.fasta")
    common = {normalize_allele(a)[0] for a in load_hla_panel(args.directory / "common.fa")}
    totals = {False: Counter(), True: Counter()}
    for gene in ("HLA-A", "HLA-B", "HLA-C"):
        panel = {a: full[a] for a in sorted(full) if a.startswith(gene + "*")}
        for reads, other, control in challenge(panel, common, rng, args.pairs):
            for weighted, stats in totals.items():
                calls = set(infer_hla_candidates(reads, panel, rna=weighted))
                stats.update(
                    pairs=1,
                    common=int(control in calls),
                    outside_common=int(other in calls),
                    exact=int(calls == {other, control}),
                    called=len(calls),
                )
    for weighted, stats in totals.items():
        print("RNA" if weighted else "Unweighted", dict(stats))


if __name__ == "__main__":
    main()
