"""Frozen HLA-B comparison on unrelated exomes. Never look up labels while calling."""

import argparse
import csv
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np

from benchmarks.hla_assays import load_truth, prepare, validate
from flyby.hla import hla_region, iter_bam_region_sequences
from flyby.hla_pairs import read_evidence, read_pair
from flyby.hla_ranking import Ranking
from flyby.hla_typing import _reference_words, infer_hla_candidates, load_hla_panel

GENE = "HLA-B"


def prefer_shorter(base, shorter):
    """Require direct support for replacing an eligible equal-evidence alternative."""
    if base["status"] != "pair" or not base["evidence_tie"] or shorter["status"] != "pair" or shorter["evidence_tie"]:
        return False
    lead = base["alternatives"][0]
    candidate = shorter["alternatives"][0]
    if lead["alleles"] == candidate["alleles"]:
        return False
    tied = any(
        x["alleles"] == candidate["alleles"]
        and abs(x["fragments"] - lead["fragments"]) < 1e-8
        and abs(x["evidence_score"] - lead["evidence_score"]) < 1e-8
        for x in base["alternatives"]
    )
    beats = any(
        x["alleles"] == lead["alleles"]
        and x["fragments"] < candidate["fragments"]
        and x["evidence_score"] < candidate["evidence_score"]
        for x in shorter["alternatives"]
    )
    return tied and beats


def rank(reads, panel, k):
    trace = Ranking(10)
    if k == 21:
        return trace.finish(infer_hla_candidates(reads, panel, wes=True, ranking=trace))
    keys, idx = _reference_words(tuple(panel.items()), k)
    depth, sigs, _ = read_evidence(reads, keys, k=k)
    active = depth[depth >= 3]
    if not len(active):
        return trace.finish({})
    calls = read_pair(
        list(panel), idx, depth, float(np.quantile(active, 0.95)), 3, sigs, panel, rna=False, wes=True, ranking=trace
    )
    return trace.finish(calls or {})


def call(bam, panel):
    reads = list(iter_bam_region_sequences(bam, hla_region(GENE, "GRCh37"), gene=GENE, link_mates=True))
    base = rank(reads, panel, 21)
    shorter = rank(reads, panel, 15)
    longer = rank(reads, panel, 31)
    return dict(base=base, shorter=shorter, longer=longer, changed=prefer_shorter(base, shorter))


def score(records, root, labels):
    stats = {k: Counter() for k in ("base", "shorter", "longer", "conditional")}
    for row in records:
        donor = row["donor"]
        target = labels[donor][GENE]
        if not target:
            raise ValueError(f"Unresolved {GENE} in {donor}")
        record = json.loads((root / (donor + ".json")).read_text())
        record["conditional"] = record["shorter"] if record["changed"] else record["base"]
        baseline = record["base"]
        for name, total in stats.items():
            result = record[name]
            names = set(result["calls"])
            exact = names == target and result["status"] != "tied"
            was = set(baseline["calls"]) == target and baseline["status"] != "tied"
            top5 = any(set(x["alleles"]) == target for x in result.get("alternatives", [])[:5])
            total.update(
                loci=1,
                exact=int(exact),
                expected=len(target),
                matched=len(target & names),
                called=len(names),
                gains=int(exact and not was),
                losses=int(was and not exact),
                empty=int(not names),
                top5=int(top5),
                ties=int(result["status"] == "tied"),
                changed=int(names != set(baseline["calls"])),
            )
    return stats


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["prepare", "call", "score"])
    p.add_argument("data", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    with Path(__file__).with_suffix(".tsv").open() as src:
        records = list(csv.DictReader(src, delimiter="\t"))
    if args.action == "score":
        print(json.dumps(score(records, args.output, load_truth(args.data / "truth.tsv")), indent=2))
        return
    panel = {}
    if args.action == "call":
        args.output.mkdir(parents=True, exist_ok=True)
        refs = load_hla_panel(args.data / "hla_gen.fasta")
        panel = {a: s for a, s in sorted(refs.items()) if a.startswith(GENE + "*")}
    for row in records:
        bam = args.data / (row["donor"] + "-wes.bam")
        if args.action == "prepare":
            prepare(bam, row, None)
            continue
        validate(bam, row)
        start = time.perf_counter()
        results = call(bam, panel)
        with (args.output / (row["donor"] + ".json")).open("x") as out:
            json.dump(results, out, allow_nan=False)
        print(row["donor"], round(time.perf_counter() - start, 3), flush=True)


if __name__ == "__main__":
    main()
