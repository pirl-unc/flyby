"""Conservative comparison of class I alternatives after direct identity checks."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Callable
from pathlib import Path

from . import hla_shared
from .console import silent
from .hla_rank import GENES, rank_hla
from .hla_ranking import ont_extension
from .libraries import RNA_ASSAYS, technology


def _source(run):
    if run["assay"] in RNA_ASSAYS:
        return "rna"
    return run["role"]


def _representatives(runs, *, shared=False):
    """Retain independent technologies only with distinct declared extractions."""
    selected = {}
    extractions = set()
    measured = defaultdict(set)
    for key in sorted(runs, key=lambda k: (-runs[k]["covered_sites"], k)):
        run = runs[key]
        extraction = run.get("extraction")
        assay = "RNA" if run["assay"] in RNA_ASSAYS else run["assay"]
        group = run["specimen"], run["assay"] if shared else assay
        separate = shared or (assay == "WGS" and _source(run) == "normal")
        platform = technology(run.get("platform", "")) if extraction and separate else "other"
        seen = measured[group]
        repeated = platform in seen or "other" in seen or (seen and platform == "other")
        if extraction in extractions or repeated:
            continue
        if extraction:
            extractions.add(extraction)
        seen.add(platform)
        selected[key] = run
    return selected


def _confirmed_extension(runs, usable, anchor):
    """An ONT singleton can gain a partner with independent normal short-read WES."""
    source = runs[anchor]
    if source["assay"] != "WGS" or technology(source.get("platform", "")) != "ont":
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
            and technology(run.get("platform", "")) == "short"
            and source.get("extraction")
            and run.get("extraction")
            and source["extraction"] != run["extraction"]
            and ont_extension(original, locus) == pair
        ):
            confirmations.append(key)
    if confirmations:
        return pair, sorted(confirmations)
    return None


def _normal_consensus(usable, normal, strong):
    """Identify independent normal pairs and partial observations of those pairs."""
    resolved = defaultdict(list)
    partial = []
    for key in normal:
        locus = usable[key]
        if locus["status"] == "pair":
            resolved[tuple(locus["calls"])].append(key)
        elif locus["status"] == "single":
            partial.append(key)
    for pair, supporters in resolved.items():
        if strong and pair not in strong:
            continue
        if len(supporters) >= 2 and 2 * len(supporters) > len(normal):
            return list(pair), "normal_majority", sorted(supporters), []
        # A singleton that is consistent with a different normal library's
        # pair is partial evidence. Never give it a vote for the second name.
        if not partial or len(resolved) != 1 or any(not set(x["calls"]).issubset(pair) for x in usable.values()):
            continue
        if any(x["status"] == "tied" for x in usable.values()):
            continue
        for key in supporters:
            top = usable[key]["alternatives"][0]
            if top.get("reciprocal_gain", 0) < 3 or top.get("word_gain", 0) < 21:
                continue
            # Require strictly more reciprocal support for the pair than
            # *all* singleton support in each partial library. Deep, one-name
            # calls could otherwise acquire a spurious second allele.
            if all(top["reciprocal_gain"] > usable[k].get("best_singleton_fragments", float("inf")) for k in partial):
                return list(pair), "partial_normal_match", sorted(supporters), sorted(partial)
    return None


def _confirmed_recheck(usable, normal, strong):
    """Promote only a revised pair independently confirmed in other normal DNA."""
    revised = {
        k: usable[k]["realignment"]["calls"]
        for k in normal
        if usable[k].get("realignment", {}).get("status") == "revised"
    }
    if not revised:
        return None
    pair = next(iter(revised.values()))
    if strong and tuple(pair) not in strong:
        return None
    for k, locus in usable.items():
        if not set(revised.get(k, locus["calls"])).issubset(pair):
            return None
    confirmations = [k for k in normal if k not in revised and usable[k]["status"] == "pair"]
    if confirmations or len(revised) > 1:
        return pair, sorted(revised), sorted(confirmations)
    return None


def _decide(runs, loci):
    usable = {k: loci[k] for k in runs if loci[k].get("alternatives")}
    normal = [k for k in usable if _source(runs[k]) == "normal"]
    if not normal:
        return dict(status="no_normal_evidence", calls=[], changed=False)
    anchor = min(
        normal,
        key=lambda k: (
            runs[k]["assay"] != "WGS",
            -usable[k].get("best_singleton_fragments", 0),
            -runs[k]["covered_sites"],
            k,
        ),
    )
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
        if original["status"] == "tied":
            return dict(result, status="unresolved", calls=[])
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
    extractions = {runs[k].get("extraction") for k in normal}
    independent = len(normal) >= 2 and None not in extractions and len(extractions) == len(normal)
    if independent and (recheck := _confirmed_recheck(usable, normal, strong)):
        pair, revised, confirmations = recheck
        changed = pair != original["calls"]
        return dict(
            result,
            status="refined" if changed else "corroborated",
            calls=pair,
            changed=changed,
            basis="confirmed_realignment",
            realigned_normals=revised,
            confirming_normals=confirmations,
        )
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
    if independent and (consensus := _normal_consensus(usable, normal, strong)):
        pair, basis, confirmations, partial = consensus
        changed = pair != original["calls"]
        return dict(
            result,
            status="refined" if changed else "corroborated" if len(confirmations) > 1 else "normal_only",
            calls=pair,
            changed=changed,
            basis=basis,
            confirming_normals=confirmations,
            partial_normals=partial,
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
            and len({"RNA" if _source(runs[k]) == "rna" else runs[k]["assay"] for k in other}) >= 2
        ):
            return dict(result, status="unresolved", calls=[])
    elif not close or (original["status"] == "pair" and len(other) < 2):
        return dict(result, status="unresolved", calls=[])
    return dict(result, status="refined", calls=list(proposed), changed=True)


def _compare_run(decision, locus):
    """Compare independent calls without interpreting absence as a biological loss."""
    joint = set(decision["calls"])
    observed = set(locus["calls"])
    if not joint:
        return dict(status="no_joint_call")
    if locus["status"] not in ("single", "pair"):
        return dict(status="unresolved")
    if observed == joint:
        status = "same_set"
    elif observed < joint:
        status = "partial"
    elif observed > joint:
        status = "additional"
    else:
        status = "discordant"
    return dict(status=status, joint_only=sorted(joint - observed), run_only=sorted(observed - joint))


def _replicated_conflict(runs, loci, decision, score):
    """Keep a replicated DNA result separate from a shallow ONT disagreement."""
    if decision["status"] != "normal_conflict":
        return decision
    normals = {k: v for k, v in runs.items() if v["source"] == "normal"}
    primary = {k: v for k, v in normals.items() if v["technology"] in ("short", "hifi")}
    other = normals.keys() - primary.keys()
    if not other or len({(v["assay"], v["technology"]) for v in primary.values()}) < 2:
        return decision
    if not all(v.get("extraction") for v in primary.values()):
        return decision
    pairs = {tuple(loci[k]["calls"]) for k in primary}
    if len(pairs) != 1 or any(
        loci[k]["status"] != "pair" or loci[k].get("realignment", {}).get("status") == "revised" for k in primary
    ):
        return decision
    pair = list(next(iter(pairs)))
    # Completely disjoint calls can indicate a sample problem. Retain the veto.
    if any(
        normals[k]["technology"] != "ont"
        or not set(pair).intersection(loci[k]["calls"])
        or not loci[k].get("alternatives")
        # Restrict this fallback to very shallow libraries (<10 fragments
        # per allele on average). Even here the conflict remains visible.
        or loci[k]["alternatives"][0].get("fragments", 20) >= 20
        for k in other
    ):
        return decision
    restricted = score(primary, _decide(primary, loci))
    if restricted.get("basis") != "shared_fragments" or restricted["calls"] != pair:
        return decision
    return dict(
        decision,
        status="discordant_normal",
        calls=pair,
        changed=pair != decision["normal_calls"],
        confirming_normals=sorted(primary),
        discordant_runs=sorted(other),
        model_status="normal_conflict",
        review_reasons=["shallow_ont_conflict"],
    )


def _combine(runs, rankings, *, evidence=None):
    shared = evidence is not None
    representatives = _representatives(runs, shared=shared)
    if shared:
        representatives = {
            k: dict(run, technology=technology(run.get("platform", "")), source=_source(run))
            for k, run in representatives.items()
        }
    results = {}
    for gene in GENES:
        loci = {k: r["loci"][gene] for k, r in rankings.items()}
        score = hla_shared.scorer(representatives, loci, evidence, gene) if shared else None
        decision = _decide(representatives, loci)
        if score:
            decision = score(representatives, decision)
            decision = _replicated_conflict(representatives, loci, decision, score)
        decision["run_comparisons"] = {k: _compare_run(decision, locus) for k, locus in loci.items()}
        decision["leave_one_out"] = {}
        for key in representatives:
            remaining = {k: v for k, v in representatives.items() if k != key}
            check = _decide(remaining, loci)
            if score:
                check = score(remaining, check)
                check = _replicated_conflict(remaining, loci, check, score)
            decision["leave_one_out"][key] = dict(calls=check["calls"], status=check["status"])
        if score:
            hla_shared.review(decision, representatives, loci)
        results[gene] = decision
    result = dict(
        status="provisional",
        differing_loci=[
            g
            for g, d in results.items()
            if any(x["status"] in ("partial", "additional", "discordant") for x in d["run_comparisons"].values())
        ],
        review_loci=[
            g
            for g, d in results.items()
            if d["status"] not in ("corroborated", "refined", "supported")
            or d.get("review_reasons")
            or d.get("basis") in ("ont_wes_extension", "partial_normal_match", "confirmed_realignment")
            or any(rankings[k]["loci"][g].get("realignment", {}).get("status") == "revised" for k in representatives)
        ],
        representatives=sorted(representatives),
        excluded_replicates=sorted(set(runs) - set(representatives)),
        loci=results,
    )
    if shared:
        result["model"] = hla_shared.MODEL
        result["consensus"] = _combine(runs, rankings)
    return result


def joint_hla(
    report,
    runs,
    root: Path,
    reference,
    genomic,
    coding,
    *,
    hla_cache=None,
    evidence_cache=None,
    realign=False,
    shared=False,
    progress: Callable[[str], None] = silent,
):
    """Called only on the in-memory results of this manifest's QC pass."""
    if report["review_required"]:
        return dict(status="blocked_identity", loci={})
    roles = {x["id"]: x["role"] for x in report["specimens"]}
    sources = {row["id"]: dict(row, role=roles[row["specimen"]]) for row in report["runs"]}
    if not any(_source(run) == "normal" for run in sources.values()):
        return dict(status="no_normal_dna", loci={})
    ranked = {}
    evidence = {k: {} for k in _representatives(sources, shared=True)} if shared else None
    for index, (key, run) in enumerate(runs.items(), 1):
        progress(f"Ranking HLA for library {index}/{len(runs)}  {run['assay']}")
        assay = run["assay"].lower()
        ref = root / run["reference_filename"] if "reference_filename" in run else reference
        platform = technology(run["platform"])
        ranked[key] = rank_hla(
            root / run["path"],
            assay=assay,
            platform=platform,
            realign=realign and platform == "short" and _source(sources[key]) == "normal",
            genome_build=run["build"],
            reference_filename=ref,
            hla_fasta=coding if run["assay"] in RNA_ASSAYS else genomic,
            limit=15,
            hla_cache=hla_cache,
            _library_cache=evidence_cache,
            _evidence=evidence.get(key) if evidence is not None else None,
        )
    progress("Scoring shared genotypes and library omissions" if shared else "Comparing HLA rankings")
    result = _combine(sources, ranked, evidence=evidence)
    result["independent"] = ranked
    return result
