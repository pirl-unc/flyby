"""Development-only fusion check on matched HLA slices. No identity evidence in these files."""

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

from benchmarks.hla_compare import GENES, cohort, load_truth, validate
from flyby.hla_joint import _combine
from flyby.hla_rank import rank_hla

ASSAYS = ("wgs", "wes", "rna")


def measures(genes, expected):
    stats = Counter()
    for gene, answer in genes.items():
        exact = int(set(answer) == expected[gene])
        stats.update(
            exact=exact,
            matched=len(expected[gene] & set(answer)),
            reported=len(answer),
            expected=len(expected[gene]),
            empty=int(not answer),
            loci=1,
        )
        stats[gene] += exact
    stats["complete"] = int(stats["exact"] == 3)
    return stats


def compare(directory, labels):
    totals = defaultdict(Counter)
    for row in cohort("matched", "wes"):
        donor = row["donor"]
        rankings = {a: json.loads((directory / f"{donor}-{a}.json").read_text()) for a in ASSAYS}
        expected = labels[donor]
        runs = {
            a: dict(specimen="donor", assay=a.upper(), role="normal", extraction=a, covered_sites=0) for a in ASSAYS
        }
        result = _combine(runs, rankings)
        by_assay = {a: {g: rankings[a]["loci"][g]["calls"] for g in GENES} for a in ASSAYS}
        agreement = {}
        for gene in GENES:
            counts = Counter(tuple(x[gene]) for x in by_assay.values() if x[gene])
            agreement[gene] = next((p for p, n in counts.items() if n >= 2), ())
        for a, calls in by_assay.items():
            totals[a].update(measures(calls, expected))
        totals["agreement"].update(measures(agreement, expected))
        totals["combined"].update(measures({g: r["calls"] for g, r in result["loci"].items()}, expected))
        retained = {
            g: r["normal_calls"] if r["status"] == "unresolved" else r["calls"] for g, r in result["loci"].items()
        }
        totals["retain_unresolved_anchor"].update(measures(retained, expected))
        for g, r in result["loci"].items():
            totals["decisions"][r["status"]] += 1
            if set(r["calls"]) != set(by_assay["wgs"][g]):
                totals["decisions"]["gained"] += int(set(r["calls"]) == expected[g])
                totals["decisions"]["lost"] += int(set(by_assay["wgs"][g]) == expected[g])
    return totals


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["call", "score"])
    p.add_argument("data", type=Path)
    p.add_argument("directory", type=Path)
    args = p.parse_args()
    if args.action == "score":
        print(json.dumps(compare(args.directory, load_truth(args.data / "truth.tsv")), indent=2))
        return
    args.directory.mkdir(exist_ok=True, parents=True)
    for assay in ASSAYS:
        for row in cohort("matched", assay):
            name = row["donor"] + "-" + assay
            bam = args.data / (name + ".bam")
            validate(bam, row)
            fasta = args.data / ("hla_nuc.fasta" if assay == "rna" else "hla_gen.fasta")
            result = rank_hla(bam, assay=assay, platform="short", genome_build=row["build"], hla_fasta=fasta, limit=15)
            with (args.directory / (name + ".json")).open("x") as out:
                json.dump(result, out, allow_nan=False)


if __name__ == "__main__":
    main()
