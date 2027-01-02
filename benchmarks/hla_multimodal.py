"""Score matched genomic HLA rankings. These slices cannot test patient identity."""

import argparse
import csv
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

from benchmarks.hla_assays import GENES, load_truth, prepare, validate
from flyby.hla_joint import _combine
from flyby.hla_rank import rank_hla

COHORTS = ("new", "additional", "paired", "vienna", "long", "catalog")
PLATFORMS = {"wes": "short", "wgs": "short", "ont": "ont", "hifi": "hifi"}


def samples(cohort):
    groups = defaultdict(dict)
    with Path(__file__).with_suffix(".tsv").open() as src:
        for row in csv.DictReader(src, delimiter="\t"):
            if row["cohort"] != cohort:
                continue
            assays = groups[row["donor"]]
            if row["assay"] in assays:
                raise ValueError("Repeated donor/assay")
            assays[row["assay"]] = row
    if not groups or any(not {"wes", "wgs"} <= set(r) for r in groups.values()):
        raise ValueError("Expected matched short-read DNA libraries")
    return groups


def call(path, row, directory, data):
    import pysam

    validate(path, row)
    if row["assay"] in ("wes", "wgs"):
        with pysam.AlignmentFile(path) as src:
            groups = src.header.to_dict().get("RG", [])
        if not groups or any(g.get("SM") != row["donor"] or g.get("PL", "").lower() != "illumina" for g in groups):
            raise ValueError(f"Unexpected short-read sample or platform at {path}")
    assay = row["assay"]
    start = time.perf_counter()
    report = rank_hla(
        path,
        assay="wes" if assay == "wes" else "wgs",
        platform=PLATFORMS[assay],
        genome_build=row["build"],
        realign=assay in ("wes", "wgs"),
        hla_fasta=data / "hla_gen.fasta",
        hla_cache=directory / "index",
        limit=15,
    )
    report["seconds"] = time.perf_counter() - start
    with (directory / f"{path.stem}.json").open("x") as out:
        json.dump(report, out, allow_nan=False)


def measure(counts, calls, truth, tied=False):
    exact = not tied and set(calls) == truth
    counts.update(
        loci=1,
        exact=int(exact),
        empty=int(not calls),
        expected=len(truth),
        matched=len(set(calls) & truth),
        reported=len(calls),
    )
    return exact


def score(groups, directory, truth, classes, *, include=None):
    """Count gains and regressions on identical labels, including no-calls in the denominator."""
    if include and (len(include) < 2 or len(set(include)) != len(include)):
        raise ValueError("Select at least two distinct assays")
    totals = defaultdict(Counter)
    digest = json.loads(Path(__file__).with_name("hla_wes_grch37.json").read_text())["method"]["sha256"]
    for donor, assays in groups.items():
        if include and not set(include) <= set(assays):
            continue
        ranks = {}
        runs = {}
        for key in include or assays:
            row = assays[key]
            ranked = json.loads((directory / f"{donor}-{key}.json").read_text())
            if (
                ranked["method"]["sha256"] != digest
                or ranked["method"]["model"] != "flyby-sets-v1"
                or ranked["method"]["build"] != row["build"]
                or ranked["method"]["rescue"]
                or ranked["platform"] != PLATFORMS[key]
                or ranked["assay"] != ("wes" if key == "wes" else "wgs")
            ):
                raise ValueError(f"Unexpected reference or assay for {donor}-{key}")
            for gene, locus in ranked["loci"].items():
                if ("realignment" in locus) != (key in ("wgs", "wes") and gene == "HLA-B"):
                    raise ValueError(f"Unexpected realignment configuration for {donor}-{key}")
            ranks[key] = ranked
            runs[key] = dict(
                specimen="donor",
                role="normal",
                assay=ranked["assay"].upper(),
                platform="Illumina" if ranked["platform"] == "short" else key,
                extraction=key,
                covered_sites=0,
            )
        decision = _combine(runs, ranks)
        totals["samples"]["donors"] += 1
        for gene in GENES:
            answer = truth[donor][gene]
            if not answer:
                totals["samples"]["unlabeled"] += 1
                continue
            calls = {}
            for key, report in ranks.items():
                locus = report["loci"][gene]
                tied = locus["status"] == "tied"
                calls[key] = locus["calls"], tied
                if key in ("wgs", "wes") and gene == "HLA-B":
                    check = locus["realignment"]
                    tied = tied and check["status"] != "revised"
                    calls[key + "_checked"] = check["calls"], tied
                    totals[key + "_checks"][check["status"]] += 1
                elif key in ("wgs", "wes"):
                    calls[key + "_checked"] = calls[key]
            joint = decision["loci"][gene]
            calls["joint"] = joint["calls"], False
            exact = {}
            for method, (names, tied) in calls.items():
                exact[method] = measure(totals[method], names, answer, tied)
                measure(totals[gene + "/" + method], names, answer, tied)
                for allele in answer:
                    category = classes.get(allele, "unknown")
                    totals["ciwd_" + category + "/" + method].update(expected=1, matched=int(allele in names))
            measure(totals["decision/" + joint.get("basis", joint["status"])], joint["calls"], answer)
            for key in exact.keys() - {"joint"}:
                totals[key].update(
                    joint_gains=int(exact["joint"] and not exact[key]),
                    joint_losses=int(exact[key] and not exact["joint"]),
                )
    if not totals["samples"]["donors"]:
        raise ValueError("No donors with requested assays")
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "call", "score"))
    parser.add_argument("cohort", choices=COHORTS)
    parser.add_argument("data", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--include", nargs="+", choices=tuple(PLATFORMS), help="Score a subset of assays")
    args = parser.parse_args()
    groups = samples(args.cohort)
    if args.action == "score":
        with (args.data / "ciwd.csv").open() as src:
            classes = {"HLA-" + r["ALLELE"]: r["TOTAL"] for r in csv.DictReader(src)}
        labels = load_truth(args.data / "truth.tsv")
        result = score(groups, args.directory, labels, classes, include=args.include)
        print(json.dumps(result, indent=2, sort_keys=True))
        return
    args.data.mkdir(exist_ok=True, parents=True)
    args.directory.mkdir(exist_ok=True, parents=True)
    for donor, assays in groups.items():
        for key, row in assays.items():
            path = args.data / f"{donor}-{key}.bam"
            if args.action == "prepare":
                prepare(path, row, args.reference)
            else:
                call(path, row, args.directory, args.data)


if __name__ == "__main__":
    main()
