"""Conservative comparison of class I alternatives after direct identity checks."""

from __future__ import annotations

import re
from collections import Counter, defaultdict
from pathlib import Path

from .hla_rank import GENES, rank_hla
from .hla_ranking import ont_extension


def _source(run):
    if run["assay"] == "RNA":
        return "rna"
    return run["role"]


def _representatives(runs):
    """Keep at most one measurement per extraction and specimen/assay."""
    selected = {}
    extractions = set()
    measured = set()
    for key in sorted(runs, key=lambda k: (-runs[k]["covered_sites"], k)):
        run = runs[key]
        group = run["specimen"], run["assay"]
        if run["extraction"] in extractions or group in measured:
            continue
        extractions.add(run["extraction"])
        measured.add(group)
        selected[key] = run
    return selected


def _confirmed_extension(runs, usable, anchor):
    """An ONT singleton can gain a partner with independent normal short-read WES."""
    source = runs[anchor]
    if source["assay"] != "WGS" or _platform(source.get("platform", "")) != "ont":
        return None
    original = usable[anchor]
    pair = ont_extension(original)
    if pair == original["calls"]:
        return None
    confirmations = []
    for key, locus in usable.items():
        run = runs[key]
        # Do not resolve disagreement between informative libraries.
        if locus["calls"] and not set(locus["calls"]) <= set(pair):
            return None
        if (
            _source(run) == "normal"
            and run["assay"] == "WES"
            and _platform(run.get("platform", "")) == "short"
            and source["extraction"] != run["extraction"]
            and ont_extension(original, locus) == pair
        ):
            confirmations.append(key)
    if confirmations:
        return pair, sorted(confirmations)
    return None


def _decide(runs, loci):
    usable = {k: loci[k] for k in runs if loci[k].get("alternatives")}
    normal = [k for k in usable if _source(runs[k]) == "normal"]
    if not normal:
        return dict(status="no_normal_evidence", calls=[], changed=False)
    anchor = min(normal, key=lambda k: (runs[k]["assay"] != "WGS", -runs[k]["covered_sites"], k))
    original = usable[anchor]
    result = dict(
        anchor=anchor,
        normal_calls=original["calls"],
        calls=original["calls"],
        changed=False,
        status="normal_only",
        confidence=None,
    )
    strong = {
        tuple(usable[k]["calls"])
        for k in normal
        if usable[k]["status"] == "pair" and not usable[k]["evidence_tie"] and (usable[k]["gap"] or 0) >= 0.01
    }
    if len(strong) > 1:
        return dict(result, status="normal_conflict", calls=[])
    if len(usable) < 2:
        return result

    # A reference adjustment enters once through the anchor. Other runs
    # contribute evidence for compatible sets in their own score range.
    # Split the weight across related samples of the same evidence type.
    sources = Counter(_source(runs[k]) for k in usable if k != anchor)
    totals = defaultdict(float)
    support = {}
    leaders = {}
    for k, locus in usable.items():
        source = _source(runs[k])
        field = "score" if k == anchor else "evidence_score"
        weight = 1.0 if k == anchor else {"normal": 1.0, "tumor": 0.6, "rna": 0.4}[source] / sources[source]
        best = max(row[field] for row in locus["alternatives"])
        for row in locus["alternatives"]:
            pair = tuple(row["alleles"])
            value = weight * max(0.0, 1.0 - (best - row[field]) / 0.03)
            totals[pair] += value
            support.setdefault(pair, {})[k] = round(value, 6)
        if locus["status"] == "pair":
            leaders.setdefault(tuple(locus["calls"]), []).append(k)
    ordered = sorted(totals, key=lambda pair: (-totals[pair], pair))
    result["alternatives"] = [
        dict(
            alleles=list(pair),
            score=round(totals[pair], 6),
            contributions=support[pair],
            leading_runs=sorted(leaders.get(pair, [])),
        )
        for pair in ordered[:5]
    ]
    if extension := _confirmed_extension(runs, usable, anchor):
        pair, confirmations = extension
        # The screened pair did not receive a vote from the anchor. Show
        # why a tied independent comparison can now be resolved.
        if totals[tuple(pair)] >= totals[ordered[0]] - 1e-8:
            return dict(
                result,
                status="refined",
                calls=pair,
                changed=True,
                basis="ont_wes_extension",
                confirming_normals=confirmations,
                screened_anchor=original["screened"][0],
            )
    proposed = ordered[0]
    if len(ordered) > 1 and totals[proposed] - totals[ordered[1]] < 1e-8:
        return dict(result, status="unresolved", calls=[])
    if list(proposed) == original["calls"] and original["status"] == "single":
        return dict(result, status="single")
    if list(proposed) == original["calls"] and original["status"] == "pair":
        return dict(result, status="corroborated" if len(leaders.get(proposed, [])) >= 2 else "normal_only")

    # A contributing assay must resolve both names. A tumor or RNA
    # singleton can never turn an inherited pair into a singleton.
    other = [k for k in leaders.get(proposed, []) if k != anchor]
    anchor_sets = {tuple(entry["alleles"]): entry for entry in original["alternatives"]}
    close = proposed in anchor_sets and original["alternatives"][0]["score"] - anchor_sets[proposed]["score"] <= 0.02
    if not other or len(proposed) != 2 or (strong and proposed not in strong):
        return dict(result, status="unresolved", calls=[])
    if original["status"] == "single":
        # Require normal evidence for the second name, even if the
        # singleton filter rejected it, and two distinct other assays.
        screened = any(tuple(x["alleles"]) == proposed and x["reciprocal_gain"] >= 3 for x in original["screened"])
        if not (
            set(original["calls"]) <= set(proposed)
            and (screened or close)
            and len({runs[k]["assay"] for k in other}) >= 2
        ):
            return dict(result, status="unresolved", calls=[])
    elif not close or (original["status"] == "pair" and len(other) < 2):
        return dict(result, status="unresolved", calls=[])
    return dict(result, status="refined", calls=list(proposed), changed=True)


def _combine(runs, rankings):
    representatives = _representatives(runs)
    results = {}
    for gene in GENES:
        loci = {k: r["loci"][gene] for k, r in rankings.items()}
        decision = _decide(representatives, loci)
        decision["leave_one_out"] = {}
        for key in representatives:
            remaining = {k: v for k, v in representatives.items() if k != key}
            check = _decide(remaining, loci)
            decision["leave_one_out"][key] = dict(calls=check["calls"], status=check["status"])
        results[gene] = decision
    return dict(
        status="provisional",
        review_loci=[
            g
            for g, d in results.items()
            if d["status"] not in ("corroborated", "refined") or d.get("basis") == "ont_wes_extension"
        ],
        representatives=sorted(representatives),
        excluded_replicates=sorted(set(runs) - set(representatives)),
        loci=results,
    )


def _platform(value):
    name = value.lower()
    if re.search(r"(?<![a-z])ont(?![a-z])", name) or "nanopore" in name:
        return "ont"
    if "hifi" in name:
        return "hifi"
    return "short" if "illumina" in name else "other"


def joint_hla(report, runs, root: Path, reference, genomic, coding):
    """Called only on the in-memory results of this manifest's QC pass."""
    if report["review_required"]:
        return dict(status="blocked_identity", loci={})
    roles = {x["id"]: x["role"] for x in report["specimens"]}
    sources = {row["id"]: dict(row, role=roles[row["specimen"]]) for row in report["runs"]}
    if not any(_source(run) == "normal" for run in sources.values()):
        return dict(status="no_normal_dna", loci={})
    ranked = {}
    for key, run in runs.items():
        assay = run["assay"].lower()
        ref = root / run["reference_filename"] if "reference_filename" in run else reference
        ranked[key] = rank_hla(
            root / run["path"],
            assay=assay,
            platform=_platform(run["platform"]),
            genome_build=run["build"],
            reference_filename=ref,
            hla_fasta=coding if assay == "rna" else genomic,
            limit=15,
        )
    result = _combine(sources, ranked)
    result["independent"] = ranked
    return result
