"""Stress test noisy long genomic reads enriched around coding regions."""

import argparse
import inspect
import random
from collections import Counter, defaultdict
from pathlib import Path

from flyby.hla import normalize_allele
from flyby.hla_typing import infer_hla_candidates, load_hla_panel


def capture(genome, coding, rng, error):
    """Center a genomic fragment on a randomly chosen matching coding 31-mer."""
    anchors = [genome.find(coding[j : j + 31]) for j in range(0, len(coding) - 30, 15)]
    anchors = [x for x in anchors if x >= 0]
    if not anchors:
        raise ValueError("No shared coding target")
    width = rng.randint(1200, 2200)
    start = max(0, min(rng.choice(anchors) - rng.randrange(width), len(genome) - width))
    fragment = genome[start : start + width]
    out = []
    for base in fragment:
        event = rng.random()
        if event < error / 4:
            continue
        if event < error / 2:
            out.append(rng.choice("ACGT"))
        elif event < error:
            base = rng.choice("ACGT".replace(base, ""))
        out.append(base)
    seq = "".join(out)
    return seq if rng.randrange(2) else seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def pairs(panel, coding, common, count, rng):
    families = defaultdict(list)
    for a, seq in sorted(panel.items()):
        if a in coding and len(seq) >= 2600 and len(coding[a]) >= 1000 and set(seq + coding[a]) <= set("ACGT"):
            families[normalize_allele(a)[0]].append(a)
    frequent = sorted(families.keys() & common)
    other = sorted(f for f in families.keys() - common if f[-1].isdigit())
    for i, first in enumerate(rng.sample(frequent, count)):
        second = rng.choice(other) if i % 2 else rng.choice([f for f in frequent if f != first])
        yield rng.choice(families[first]), rng.choice(families[second])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seed", type=int, default=222)
    parser.add_argument("--pairs", type=int, default=4, help="Pairs per locus")
    args = parser.parse_args()
    if args.pairs < 1:
        parser.error("Use at least one pair")
    rng = random.Random(args.seed)
    genomes = load_hla_panel(args.directory / "hla_gen.fasta")
    coding = load_hla_panel(args.directory / "hla_nuc.fasta")
    common = {normalize_allele(a)[0] for a in load_hla_panel(args.directory / "common.fa")}
    # Run this same script with either the old or new Flyby package.
    options = {"genomic": True} if "genomic" in inspect.signature(infer_hla_candidates).parameters else {}
    totals = defaultdict(Counter)
    for gene in ("A", "B", "C"):
        panel = {a: s for a, s in genomes.items() if a.startswith(f"HLA-{gene}*")}
        for pair in pairs(panel, coding, common, args.pairs, rng):
            expected = {normalize_allele(a)[0] for a in pair}
            for error in (0.001, 0.05):
                reads = [capture(panel[a], coding[a], rng, error) for a in pair for _ in range(40)]
                rng.shuffle(reads)
                calls = set(infer_hla_candidates(reads, panel, **options))
                totals[error].update(
                    pairs=1,
                    expected=len(expected),
                    matched=len(calls & expected),
                    called=len(calls),
                    outside_common=len((calls & expected) - common),
                    exact=int(calls == expected),
                )
        print(gene, dict(totals), flush=True)


if __name__ == "__main__":
    main()
