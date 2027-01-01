"""Compare shared fragment scoring with consensus on known public donor links."""

import argparse
import csv
import hashlib
import json
import statistics
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from benchmarks.hla_assays import GENES, load_truth, prepare, validate
from benchmarks.hla_multimodal import COHORTS, PLATFORMS, measure, samples
from flyby.hla_joint import _combine
from flyby.hla_rank import rank_hla
from flyby.hla_shared import MODEL, _candidates

SPLITS = ("development", "reserved", "catalog", "rna", "pilot", "followup")
CODING = "6fc5723d51a650c75ffd631245f1a49e2eead70752cc3bb06f738b027366752a"
GENOMIC = json.loads(Path(__file__).with_name("hla_wes_grch37.json").read_text())["method"]["sha256"]


def partition(cohort, family):
    if cohort == "catalog":
        return "catalog"
    if cohort == "paired" or (
        cohort == "additional" and hashlib.sha256(("shared31" + family).encode()).digest()[0] < 128
    ):
        return "development"
    return "reserved"


def groups(split):
    if split == "followup":
        # Reuse the exact DNA slices while testing a newly linked RNA library.
        source = {**groups("development"), **groups("reserved")}
        linked = {}
        with Path(__file__).with_name("hla_rna_followup.tsv").open() as src:
            for row in csv.DictReader(src, delimiter="\t"):
                d = row["donor"]
                dna = source[d]
                if d in linked or row["assay"] != "rna" or row["family"] != dna["wgs"]["family"]:
                    raise ValueError("Unexpected RNA link")
                linked[d] = dict(wes=dna["wes"], wgs=dna["wgs"], rna=row)
        return linked
    if split in ("pilot", "rna"):
        path = "hla_assays.tsv" if split == "pilot" else "hla_shared.tsv"
        rows = defaultdict(dict)
        with Path(__file__).with_name(path).open() as src:
            for row in csv.DictReader(src, delimiter="\t"):
                donor, key = row["donor"], row["assay"]
                if donor == "HG002":
                    continue
                if key in rows[donor]:
                    raise ValueError("Repeated donor/assay")
                rows[donor][key] = row
        if not rows or any(set(d) != {"rna", "wgs", "wes"} for d in rows.values()):
            raise ValueError("Expected three assays per donor")
        return rows
    return {
        donor: assays
        for cohort in COHORTS
        for donor, assays in samples(cohort).items()
        if partition(cohort, assays["wgs"]["family"]) == split
    }


def call(donor, assays, data, cache):
    """Call before loading any labels. Cross-build slices cannot test identity."""
    import pysam

    ranks, evidence, runs = {}, {}, {}
    for key, row in assays.items():
        path = data / f"{donor}-{key}.bam"
        validate(path, row)
        if key in ("wes", "wgs"):
            with pysam.AlignmentFile(path) as src:
                rg = src.header.to_dict().get("RG", [])
            if not rg or any(g.get("SM") != donor or g.get("PL", "").lower() != "illumina" for g in rg):
                raise ValueError(f"Unexpected short-read sample or platform at {path}")
        assay = key if key in ("wes", "rna") else "wgs"
        platform = "short" if key == "rna" else PLATFORMS[key]
        start = time.perf_counter()
        ranks[key] = rank_hla(
            path,
            assay=assay,
            platform=platform,
            genome_build=row["build"],
            hla_fasta=data / ("hla_nuc.fasta" if key == "rna" else "hla_gen.fasta"),
            hla_cache=cache,
            realign=key in ("wes", "wgs"),
            limit=15,
            _evidence=evidence.setdefault(key, {}),
        )
        ranks[key]["seconds"] = time.perf_counter() - start
        runs[key] = dict(
            specimen="n",
            role="normal",
            assay=assay.upper(),
            platform="Illumina" if platform == "short" else platform,
            extraction=key,
            covered_sites=0,
        )
    start = time.perf_counter()
    result = _combine(runs, ranks, evidence=evidence)
    result["shared_seconds"] = time.perf_counter() - start
    result["independent"] = ranks
    return result


def check(report, assays):
    if report["model"] != MODEL or set(report["independent"]) != set(assays):
        raise ValueError("Unexpected model or libraries")
    for key, row in assays.items():
        rank = report["independent"][key]
        method = rank["method"]
        if (
            method["model"] != "flyby-sets-v1"
            or method["build"] != row["build"]
            or method["rescue"]
            or method["sha256"] != (CODING if key == "rna" else GENOMIC)
            or rank["platform"] != ("short" if key == "rna" else PLATFORMS[key])
            or rank["assay"] != (key if key in ("rna", "wes") else "wgs")
            or ("realignment" in rank["loci"]["HLA-B"]) != (key in ("wes", "wgs"))
        ):
            raise ValueError(f"Unexpected method for {row['donor']}-{key}")


def score(cohort, directory, truth, classes=None):
    counts = defaultdict(Counter)
    seconds = []
    paired = []
    additions = defaultdict(list)
    for donor, assays in cohort.items():
        report = json.loads((directory / f"{donor}.json").read_text())
        check(report, assays)
        seconds.append(report["shared_seconds"])
        counts["samples"].update(donors=1, libraries=len(assays))
        n = delta = 0
        changes = Counter()
        for gene in GENES:
            answer = truth[donor][gene]
            if not answer:
                counts["samples"]["unlabeled"] += 1
                continue
            decision = report["loci"][gene]
            calls = {
                "consensus": (report["consensus"]["loci"][gene]["calls"], False),
                "shared": (decision["calls"], False),
                "before_normal_guard": (decision.get("model_calls", decision["calls"]), False),
            }
            for key, rank in report["independent"].items():
                row = rank["loci"][gene]
                adjusted = row.get("realignment", row)
                calls[key] = (adjusted["calls"], row["status"] == "tied" and adjusted["status"] != "revised")
                if len(assays) > 2:
                    calls["without_" + key] = (decision["leave_one_out"][key]["calls"], False)
            exact = {}
            for method, (names, tied) in calls.items():
                exact[method] = measure(counts[method], names, answer, tied)
                measure(counts[gene + "/" + method], names, answer, tied)
                if classes:
                    for allele in answer:
                        category = classes.get(allele, "unknown")
                        counts[f"ciwd_{category}/{method}"].update(expected=1, matched=int(allele in names))
            if len(assays) == 3:
                (extra,) = assays.keys() - {"wes", "wgs"}
                for arm, baseline, with_extra in [
                    ("wes", "wes", "without_wgs"),
                    ("wgs", "wgs", "without_wes"),
                    ("both", "without_" + extra, "shared"),
                ]:
                    # Each comparison uses precisely the same donors and labels.
                    old, new = exact[baseline], exact[with_extra]
                    key = f"add_{extra}/{arm}"
                    changes[key] += int(new) - int(old)
                    counts[key].update(
                        loci=1, before=int(old), after=int(new), gains=int(new and not old), losses=int(old and not new)
                    )
            n += 1
            delta += int(exact["shared"]) - int(exact["consensus"])
            for method in calls.keys() - {"shared"}:
                counts[method].update(
                    shared_gains=int(exact["shared"] and not exact[method]),
                    shared_losses=int(exact[method] and not exact["shared"]),
                )
            review = gene in report["review_loci"]
            # High weight is conditional on a restricted candidate set. Count
            # errors even if review was requested or the exact label is absent.
            ranked = decision.get("alternatives")
            if (
                ranked
                and len(decision["calls"]) == 2
                and ranked[0]["alleles"] == decision["calls"]
                and ranked[0]["model_weight"] >= 0.95
            ):
                counts["high_weight_pairs"].update(
                    loci=1,
                    flagged=int(review),
                    incorrect=int(not exact["shared"]),
                    unflagged_incorrect=int(not review and not exact["shared"]),
                )
            if not exact["shared"]:
                in_top_five = any(set(x["alleles"]) == answer for x in decision.get("alternatives", []))
                candidates = _candidates(rank["loci"][gene] for rank in report["independent"].values())
                unanimous = all(
                    rank["loci"][gene]["calls"] == decision["calls"] for rank in report["independent"].values()
                )
                counts["errors"].update(
                    withheld=int(not decision["calls"]),
                    incorrect=int(bool(decision["calls"])),
                    unflagged=int(not review),
                    in_top_five=int(in_top_five),
                    unflagged_missing_from_top_five=int(not review and not in_top_five),
                    unflagged_unanimous=int(not review and unanimous),
                    unflagged_missing_from_pool=int(not review and not answer.issubset(candidates)),
                )
            measure(counts["review" if review else "unflagged"], decision["calls"], answer)
            measure(counts["status/" + decision["status"]], decision["calls"], answer)
            counts["review_reasons"].update(decision.get("review_reasons", []))
        if n:
            paired.append((n, delta))
            for key, change in changes.items():
                additions[key].append((n, change))
    if not paired:
        raise ValueError("No resolved labels for the selected donors")

    # Resample donors together with all their resolved loci to preserve pairing.
    def interval(rows):
        draw = np.random.default_rng(31).integers(len(rows), size=(10000, len(rows)))
        total, gains = np.asarray(rows)[draw].sum(axis=1).T
        return np.quantile(100 * gains / total, [0.025, 0.975]).tolist()

    return dict(
        counts,
        median_shared_seconds=statistics.median(seconds),
        shared_minus_consensus_pp_95=interval(paired),
        added_assay_pp_95={key: interval(rows) for key, rows in additions.items()},
        labeled_donors=len(paired),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "call", "score"))
    parser.add_argument("split", choices=SPLITS)
    parser.add_argument("data", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--cache", type=Path)
    args = parser.parse_args()
    cohort = groups(args.split)
    if args.action == "score":
        classes = None
        if (args.data / "ciwd.csv").exists():
            with (args.data / "ciwd.csv").open() as src:
                classes = {"HLA-" + r["ALLELE"]: r["TOTAL"] for r in csv.DictReader(src)}
        result = score(cohort, args.directory, load_truth(args.data / "truth.tsv"), classes)
        print(json.dumps(result, indent=2, sort_keys=True))
        return
    args.data.mkdir(exist_ok=True, parents=True)
    args.directory.mkdir(exist_ok=True, parents=True)
    for donor, assays in cohort.items():
        if args.action == "prepare":
            for key, row in assays.items():
                prepare(args.data / f"{donor}-{key}.bam", row, args.reference)
        else:
            report = call(donor, assays, args.data, args.cache or args.directory / "index")
            check(report, assays)
            with (args.directory / f"{donor}.json").open("x") as out:
                json.dump(report, out, allow_nan=False)


if __name__ == "__main__":
    main()
