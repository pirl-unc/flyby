"""CIWD R/C paired-template stress test. Uses no donor measurements or identity verification."""

import argparse
import csv
import json
import random
from collections import Counter, defaultdict
from pathlib import Path

from benchmarks.hla_capture import capture
from benchmarks.hla_challenge import fragments
from flyby.hla import normalize_allele
from flyby.hla_joint import _decide
from flyby.hla_rank import GENES
from flyby.hla_ranking import Ranking
from flyby.hla_typing import infer_hla_candidates, load_hla_panel


def sample_pairs(genomes, coding, classes, pairs, rng):
    families = defaultdict(list)
    for allele, seq in sorted(genomes.items()):
        if (
            allele in coding
            and len(seq) >= 2600
            and len(coding[allele]) >= 1000
            and set(seq + coding[allele]) <= set("ACGT")
        ):
            families[normalize_allele(allele)[0]].append(allele)

    def choose(label):
        names = sorted(x for x in families if classes.get(x) == label and x[-1].isdigit())
        return rng.sample(names, pairs)

    for rare, common in zip(choose("R"), choose("C"), strict=True):
        yield rng.choice(families[rare]), rng.choice(families[common])


def exome(genome, coding, rng):
    anchors = [genome.find(coding[i : i + 31]) for i in range(0, len(coding) - 30, 15)]
    anchors = [p for p in anchors if p >= 0]
    for _ in range(300):
        start = max(0, min(rng.choice(anchors) - rng.randrange(240), len(genome) - 240))
        yield genome[start : start + 100] + "N" + genome[start + 140 : start + 240]


def rank(seqs, panel, assay):
    ranking = Ranking(15)
    calls = infer_hla_candidates(
        seqs, panel, ranking=ranking, wes=assay == "wes", genomic=assay != "rna", rna=assay == "rna"
    )
    return ranking.finish(calls)


def simulate(data, ciwd, seed, pairs):
    rng = random.Random(seed)
    with ciwd.open() as src:
        classes = {"HLA-" + r["ALLELE"]: r["TOTAL"] for r in csv.DictReader(src)}
    genomes = load_hla_panel(data / "hla_gen.fasta")
    coding = load_hla_panel(data / "hla_nuc.fasta")
    totals = defaultdict(Counter)
    runs = {
        "wes": dict(role="normal", assay="WES", covered_sites=0),
        "wgs": dict(role="tumor", assay="WGS", covered_sites=0),
        "rna": dict(role="tumor", assay="RNA", covered_sites=0),
    }
    for gene in GENES:
        panel = {a: s for a, s in genomes.items() if a.startswith(gene + "*")}
        coding_panel = {a: s for a, s in coding.items() if a.startswith(gene + "*")}
        for names in sample_pairs(panel, coding_panel, classes, pairs, rng):
            rare, common = (normalize_allele(a)[0] for a in names)
            seqs = {
                "wes": [f for a in names for f in exome(panel[a], coding[a], rng)],
                "wgs": [f for a in names for f in fragments(panel[a], 500, rng)],
                "rna": [f for a, n in zip(names, (200, 600), strict=True) for f in fragments(coding[a], n, rng)],
            }
            results = {
                assay: rank(reads, coding_panel if assay == "rna" else panel, assay) for assay, reads in seqs.items()
            }
            results["combined"] = _decide(runs, results)
            for error in (0.001, 0.05):
                reads = [capture(panel[a], coding[a], rng, error) for a in names for _ in range(40)]
                results[f"long_capture_{error}"] = rank(reads, panel, "wes")
            for assay, locus in results.items():
                calls = set(locus["calls"])
                totals[assay].update(
                    loci=1,
                    rare=int(rare in calls),
                    common=int(common in calls),
                    exact=int(calls == {rare, common}),
                    empty=int(not calls),
                )
    return totals


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("ciwd", type=Path)
    p.add_argument("--pairs", type=int, default=10)
    p.add_argument("--seed", type=int, default=769)
    args = p.parse_args()
    print(json.dumps(simulate(**vars(args)), indent=2))
