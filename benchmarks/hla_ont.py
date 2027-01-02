"""Test singleton extensions on new ONT libraries from previously studied WES donors."""

import argparse
import csv
import json
import time
from collections import Counter
from pathlib import Path

from benchmarks.hla_assays import GENES, load_truth, prepare, validate
from benchmarks.hla_realign import records
from flyby.hla_joint import _decide
from flyby.hla_rank import rank_hla
from flyby.hla_ranking import ont_extension


def matched():
    exomes = {r["donor"]: r for earlier in (True, False) for r in records(earlier)}
    with Path(__file__).with_name("hla_vienna_matched.tsv").open() as src:
        ont = list(csv.DictReader(src, delimiter="\t"))
    if len({row["family"] for row in ont}) != len(ont):
        raise ValueError("Repeated family")
    for row in ont:
        wes = exomes[row["donor"]]
        if wes.get("family", row["family"]) != row["family"]:
            raise ValueError("Inconsistent family")
        yield row, wes


def score(samples, labels, directory):
    totals = {arm: Counter() for arm in ("ont", "wes", "extension", "wes_confirmed", "without_platform", "joint")}
    # Known links only. The slices use different builds and lack fingerprint markers.
    runs = dict(
        ont=dict(role="normal", assay="WGS", platform="ONT", extraction="o", covered_sites=0),
        wes=dict(role="normal", assay="WES", platform="Illumina", extraction="w", covered_sites=0),
    )
    for row, _ in samples:
        donor = row["donor"]
        ont, wes = [json.loads((directory / f"{donor}-{a}.json").read_text())["loci"] for a in ("ont", "wes")]
        for g in GENES:
            truth = labels[donor][g]
            if not truth:
                continue
            x, y = ont[g], wes[g]
            # Measure the effect of hiding ONT platform metadata under the current rules.
            masked = _decide(dict(runs, ont=dict(runs["ont"], platform="other")), dict(ont=x, wes=y))
            joint = _decide(runs, dict(ont=x, wes=y))
            before = x["status"] != "tied" and set(x["calls"]) == truth
            for arm, calls in (
                ("ont", x["calls"]),
                ("wes", y["calls"]),
                ("extension", ont_extension(x)),
                ("wes_confirmed", ont_extension(x, y)),
                ("without_platform", masked["calls"]),
                ("joint", joint["calls"]),
            ):
                status = y["status"] if arm == "wes" else x["status"]
                if arm == "without_platform":
                    status = masked["status"]
                if arm == "joint":
                    status = joint["status"]
                exact = status != "tied" and set(calls) == truth
                totals[arm].update(
                    loci=1,
                    exact=int(exact),
                    expected=len(truth),
                    matched=len(set(calls) & truth),
                    called=len(calls),
                    empty=int(not calls),
                    changed=int(calls != x["calls"]),
                    gains=int(exact and not before),
                    losses=int(before and not exact),
                )
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "call", "score"))
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference", type=Path, help="GRCh38 reference FASTA for Vienna CRAMs")
    args = parser.parse_args()
    if args.action == "score":
        print(json.dumps(score(matched(), load_truth(args.data / "truth.tsv"), args.output), indent=2))
        return
    args.output.mkdir(parents=True, exist_ok=True)
    for pair in matched():
        for row in pair:
            name = row["donor"] + "-" + row["assay"]
            path = args.data / f"{name}.bam"
            if args.action == "prepare":
                prepare(path, row, args.reference)
                continue
            validate(path, row)
            start = time.perf_counter()
            exome = row["assay"] == "wes"
            report = rank_hla(
                path,
                assay="wes" if exome else "wgs",
                platform="short" if exome else "ont",
                genome_build=row["build"],
                hla_fasta=args.data / "hla_gen.fasta",
                limit=15,
            )
            report["seconds"] = time.perf_counter() - start
            with (args.output / f"{name}.json").open("x") as out:
                json.dump(report, out, allow_nan=False)


if __name__ == "__main__":
    main()
