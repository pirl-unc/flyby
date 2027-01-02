"""Blind alternatives, independently fitted WES reliability and partial-label validation."""

import argparse
import csv
import json
import statistics
import time
from collections import Counter, defaultdict
from pathlib import Path

import datacache

from benchmarks.donors import GENES, TYPES
from benchmarks.hla_assays import load_truth, prepare, validate
from flyby.hla import fetch_imgt_hla_fasta
from flyby.hla_rank import calibrate, rank_hla, stratum


def rows():
    with Path(__file__).with_suffix(".tsv").open() as file:
        records = list(csv.DictReader(file, delimiter="\t"))
    with Path(__file__).with_name("hla_vienna.tsv").open() as file:
        records.extend(csv.DictReader(file, delimiter="\t"))
    seen = set()
    families = {}
    for row in records:
        d, a = row["donor"], row["assay"]
        split = "evaluation" if row["split"] == "long" else row["split"]
        if (d, a) in seen or families.setdefault(row["family"], (d, split)) != (d, split):
            raise ValueError("Repeated donor/assay or overlapping family")
        seen.add((d, a))
    return records


def predict(data, directory, records, rescue):
    directory.mkdir(parents=True, exist_ok=True)
    for row in records:
        a = row["assay"]
        name = row["donor"] + "-" + a
        bam = data / (name + ".bam")
        validate(bam, row)
        start = time.perf_counter()
        report = rank_hla(
            bam,
            assay="wes" if a == "wes" else "wgs",
            platform="short" if a == "wes" else a,
            genome_build=row["build"],
            hla_fasta=data / "hla_gen.fasta",
            rescue=rescue,
        )
        report["seconds"] = time.perf_counter() - start
        with (directory / (name + ".json")).open("x") as out:
            json.dump(report, out, allow_nan=False)
        print(name, round(report["seconds"], 3), flush=True)


def results(records, directory, labels):
    for row in records:
        donor = row["donor"]
        name = donor + "-" + row["assay"]
        report = json.loads((directory / (name + ".json")).read_text())
        expected = labels[donor]
        if not any(expected.values()) or (row["split"] in ("evaluation", "calibration") and not all(expected.values())):
            raise ValueError("Missing required labels")
        yield report, expected


def fit(cases):
    bins = {key: dict(total=0, correct=0) for key in ("limited", "separated")}
    method = None
    for report, expected in cases:
        if report["assay"] != "wes" or report["platform"] != "short":
            raise ValueError("Expected short-read exomes")
        if method and method != report["method"]:
            raise ValueError("Mixed models")
        method = report["method"]
        for gene, locus in report["loci"].items():
            key = stratum(locus)
            if key and expected[gene]:
                bins[key]["total"] += 1
                bins[key]["correct"] += int(set(locus["calls"]) == expected[gene])
    return dict(schema="flyby-reliability-v1", method=method, bins=bins)


def score(cases, catalog, table=None):
    counts = defaultdict(Counter)
    times = []
    errors = []
    if table:
        total = sum(x["total"] for x in table["bins"].values())
        baseline = (sum(x["correct"] for x in table["bins"].values()) + 1) / (total + 2)
    for report, expected in cases:
        if table:
            calibrate(report, table)
        times.append(report["seconds"])
        complete = True
        for gene in GENES:
            locus = report["loci"][gene]
            target = expected[gene]
            if not target:
                counts["all"]["unresolved_labels"] += 1
                complete = False
                continue
            calls = set(locus["calls"])
            exact = int(calls == target and locus["status"] != "tied")
            complete &= bool(exact)
            top = any(set(x["alleles"]) == target for x in locus.get("alternatives", []))
            screened = any(set(x["alleles"]) == target for x in locus.get("screened", []))
            stats = Counter(
                loci=1,
                exact=exact,
                matched=len(calls & target),
                expected=len(target),
                called=len(calls),
                empty=int(not calls),
                top5=int(top),
                screened5=int(screened),
                tied=int(locus["status"] == "tied"),
            )
            counts["all"].update(stats)
            counts[gene].update(stats)
            if evidence := locus["confidence"]:
                counts["reliability_" + evidence["stratum"]].update(loci=1, exact=exact)
                estimate = evidence["estimated_exact"]
                errors.append(((estimate - exact) ** 2, (baseline - exact) ** 2))
            for allele in target:
                category = catalog.get(allele, "absent")
                counts["ciwd_" + category].update(expected=1, matched=int(allele in calls))
        counts["all"].update(donors=1, fully_typed=int(all(expected.values())), complete=int(complete))
    output = dict(counts)
    if errors:
        output["brier"] = dict(
            n=len(errors), model=statistics.mean(e[0] for e in errors), constant=statistics.mean(e[1] for e in errors)
        )
    output["median_seconds"] = statistics.median(times)
    output["first_seconds"] = times[0]
    return output


def main():
    from benchmarks.donors import CIWD

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["prepare", "call", "fit", "score"])
    p.add_argument("data", type=Path)
    p.add_argument("directory", nargs="?", type=Path)
    p.add_argument("--split", choices=["calibration", "evaluation", "long", "uncommon", "vienna"], required=True)
    p.add_argument("--reference", type=Path, help="GRCh38 FASTA for Vienna ONT CRAM extraction")
    p.add_argument("--platform", choices=["hifi", "ont"])
    p.add_argument("--rescue", action="store_true")
    p.add_argument("--calibration", type=Path)
    args = p.parse_args()
    if args.rescue and (args.action != "call" or args.split in ("long", "vienna")):
        p.error("Use --rescue only for WES call")
    if args.platform and args.split != "long":
        p.error("--platform selects a long-read subset")
    if args.action == "fit" and args.split != "calibration":
        p.error("Only the calibration split can train a table")
    if args.calibration and (args.action != "score" or args.split not in ("evaluation", "uncommon")):
        p.error("Use --calibration to score separate WES donors")
    if args.action != "prepare" and not args.directory:
        p.error("Supply a prediction directory")
    records = [r for r in rows() if r["split"] == args.split and (not args.platform or args.platform == r["assay"])]
    root = args.data
    if args.action == "prepare":
        root.mkdir(parents=True, exist_ok=True)
        for name, url in [("truth.tsv", TYPES), ("ciwd.csv", CIWD)]:
            if not (root / name).exists():
                datacache.fetch_file(url, destination=str(root / name))
        if not (root / "hla_gen.fasta").exists():
            (root / "hla_gen.fasta").symlink_to(fetch_imgt_hla_fasta("3650", genomic=True).resolve())
        for row in records:
            prepare(root / (row["donor"] + "-" + row["assay"] + ".bam"), row, args.reference)
    elif args.action == "call":
        predict(root, args.directory, records, args.rescue)
    else:
        tables = results(records, args.directory, load_truth(root / "truth.tsv"))
        if args.action == "fit":
            report = fit(tables)
        else:
            with (root / "ciwd.csv").open() as src:
                catalog = {"HLA-" + x["ALLELE"]: x["TOTAL"] for x in csv.DictReader(src)}
            calibration = json.loads(args.calibration.read_text()) if args.calibration else None
            report = score(tables, catalog, calibration)
        print(json.dumps(report, indent=2, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
