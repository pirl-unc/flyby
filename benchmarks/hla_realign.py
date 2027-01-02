"""Evaluate selective HLA-B realignment with separate prediction and label-scoring steps."""

import argparse
import csv
import json
import statistics
import time
from collections import Counter
from pathlib import Path

import datacache

from benchmarks.donors import TYPES
from benchmarks.hla_assays import load_truth, prepare, validate
from benchmarks.hla_compare import cohort
from benchmarks.hla_validation import rows
from flyby.hla import fetch_imgt_hla_fasta
from flyby.hla_rank import calibrate, rank_hla

GENE = "HLA-B"


def records(development=False):
    if development:
        data = [row for split in ("matched", "evaluation", "challenge") for row in cohort(split, "wes")]
        data.extend(r for r in rows() if r["assay"] == "wes")
        name = "hla_b.tsv"
    else:
        data = []
        name = "hla_realign.tsv"
    with Path(__file__).with_name(name).open() as stream:
        data.extend(csv.DictReader(stream, delimiter="\t"))
    if len({x["donor"] for x in data}) != len(data):
        raise ValueError("Repeated exome in comparison")
    return data


def score(samples, labels, directory):
    table = json.loads(Path(__file__).with_name("hla_wes_grch37.json").read_text())
    counts = Counter()
    estimates = []
    times = []
    for row in samples:
        donor = row["donor"]
        target = labels[donor][GENE]
        if not target:
            raise ValueError(f"Unresolved {GENE} for {donor}")
        report = json.loads((directory / (donor + ".json")).read_text())
        locus = report["loci"][GENE]
        realigned = locus["realignment"]
        revised = realigned["status"] == "revised"
        before, after = set(locus["calls"]), set(realigned["calls"])
        base = before == target and locus["status"] != "tied"
        new = after == target and (revised or locus["status"] != "tied")
        counts.update(
            donors=1,
            baseline=int(base),
            realigned=int(new),
            gains=int(new and not base),
            losses=int(base and not new),
            expected=len(target),
            baseline_matched=len(target & before),
            matched=len(target & after),
            baseline_called=len(before),
            called=len(after),
            empty=int(not after),
            ties=int(locus["status"] == "tied" and not revised),
        )
        counts[realigned["status"]] += 1
        times.append(report["seconds"])
        # Only the frozen unmodified call has an applicable calibration table.
        calibrate(report, table)
        if confidence := locus["confidence"]:
            estimates.append((confidence["estimated_exact"], base))
    training = table["bins"].values()
    constant = (1 + sum(x["correct"] for x in training)) / (2 + sum(x["total"] for x in training))
    result = dict(counts=counts, first_seconds=times[0], median_warm_seconds=statistics.median(times[1:]))
    if estimates:
        result["baseline_reliability"] = dict(
            n=len(estimates),
            brier=statistics.mean((p - y) ** 2 for p, y in estimates),
            constant=statistics.mean((constant - y) ** 2 for _, y in estimates),
        )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "call", "score"))
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    samples = records(args.development)
    data, directory = args.data, args.output
    if args.action == "score":
        print(json.dumps(score(samples, load_truth(data / "truth.tsv"), directory), indent=2))
        return
    data.mkdir(parents=True, exist_ok=True)
    panel = data / "hla_gen.fasta"
    if args.action == "prepare":
        if not panel.exists():
            panel.symlink_to(fetch_imgt_hla_fasta("3650", genomic=True).resolve())
        if not (data / "truth.tsv").exists():
            datacache.fetch_file(TYPES, destination=str(data / "truth.tsv"))
    else:
        directory.mkdir(parents=True, exist_ok=True)
    for row in samples:
        donor = row["donor"]
        bam = data / (donor + "-wes.bam")
        if args.action == "prepare":
            prepare(bam, row, None)
            continue
        validate(bam, row)
        start = time.perf_counter()
        report = rank_hla(
            bam, assay="wes", platform="short", genome_build="GRCh37", hla_fasta=panel, genes=(GENE,), realign=True
        )
        report["seconds"] = time.perf_counter() - start
        with (directory / (donor + ".json")).open("x") as output:
            json.dump(report, output, allow_nan=False)
        print(donor, round(report["seconds"], 3), flush=True)


if __name__ == "__main__":
    main()
