"""Experimental shared two-field HLA search over linked fragment evidence."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cache, lru_cache

import numpy as np

from .hla import normalize_allele
from .hla_pairs import FragmentEvidence, _fragment_classes, _unpack

MODEL = "flyby-shared-v3"
MAX_NAMES = 64
TIE = 1e-8


@dataclass(frozen=True)
class Projection:
    first: np.ndarray
    second: np.ndarray
    neither: np.ndarray
    total: float
    diversity: np.ndarray


def _candidates(loci):
    pool = set()
    for locus in loci:
        pool.update(locus["calls"])
        pool.update(locus.get("realignment", {}).get("calls", []))
        for field, limit in (("alternatives", 6), ("screened", 3)):
            for row in locus.get(field, [])[:limit]:
                pool.update(row["alleles"])
    return pool


@dataclass(frozen=True)
class _Panel:
    labels: np.ndarray
    diversity: np.ndarray
    classes: dict[int, float]
    fallbacks: dict[int, dict[int, float]]
    aliases: tuple[str, ...]

    def restrict(self, keep):
        if keep.all():
            return self.classes
        mask = int.from_bytes(np.packbits(keep, bitorder="little"), "little")
        classes: dict[int, float] = defaultdict(float)
        for bits, count in self.classes.items():
            if bits & mask:
                classes[bits & mask] += count
            elif bits in self.fallbacks:
                for block, weight in self.fallbacks[bits].items():
                    if block & mask:
                        classes[block & mask] += weight
        return dict(classes)


def _panel(data: FragmentEvidence, names, platform) -> _Panel:
    selected = np.flatnonzero(np.isin(data.labels, names))
    labels = data.labels[selected]
    # The single-library ranker collapses expression suffixes when two
    # coding sequences are identical. Genomic templates may distinguish
    # them. Restore only actual raw entries, never infer a missing sequence.
    aliases = []
    missing = set(names).difference(labels)
    if missing and data.coding_templates:
        extra = []
        for index, template in enumerate(data.coding_templates):
            if template.endswith(("N", "L", "S", "C", "A", "Q")):
                name = normalize_allele(template)[0]
                if name in missing:
                    extra.append(index)
                    aliases.append(name)
        if extra:
            selected = np.concatenate((selected, extra))
            labels = np.concatenate((labels, aliases))
    recurrent = data.depth[data.depth >= 3]
    scale = np.quantile(recurrent, 0.95) if recurrent.size else 0
    positive = np.flatnonzero(data.depth >= max(2 if platform == "ont" else 3, 0.005 * scale))
    matrix = np.empty((len(selected), len(positive)), np.uint8)
    hit = np.empty(len(data.depth), np.uint8)
    for row, index in zip(matrix, selected, strict=True):
        hit.fill(0)
        hit[data.indices[index]] = 1
        row[:] = hit[positive]
    fallbacks = {}
    classes = _fragment_classes(data.signatures, matrix, positive, fallbacks=fallbacks)
    return _Panel(labels, data.diversity[selected], classes, fallbacks, tuple(sorted(set(aliases))))


def _project(panel, names) -> Projection | None:
    """Select one coherent reference sequence per name and count each fragment once."""
    labels = panel.labels
    keep = np.isin(labels, names)
    if len(np.unique(labels[keep])) != len(names):
        return None
    matches, counts = _unpack(panel.restrict(keep), len(labels))
    support = matches @ counts
    best = []
    for name in names:
        candidates = np.flatnonzero(labels == name)
        best.append(candidates[np.argmax(support[candidates])])
    masks = matches[best]
    shared = (masks * counts) @ masks.T
    i, j = np.triu_indices(len(names))
    both = shared[i, j]
    total = float(counts.sum())
    first = np.maximum(0, support[best][i] - both)
    second = np.maximum(0, support[best][j] - both)
    neither = np.maximum(0, total - first - second - both)
    return Projection(first, second, neither, total, panel.diversity[best])


@lru_cache(maxsize=32)
def _grid(source, assay, platform):
    """Balance and background are library-specific nuisance parameters."""
    if source == "normal":
        f = np.linspace(0.05, 0.95, 19)
        prior = (f * (1 - f)) ** (5 if assay == "WES" else 10)
    else:
        # Either copy may be absent in tumor DNA or silent in RNA.
        f = np.linspace(0, 1, 21)
        prior = 1 / np.sqrt((f + 0.025) * (1.025 - f)) if source == "rna" else np.ones_like(f)
    floor = {"ont": 0.10, "other": 0.05}.get(platform, 0.01)
    background = np.array([0.0, 0.01, 0.05])
    error = floor + (1 - floor) * background[:, None]
    log_prior = np.log(np.array([0.8, 0.15, 0.05])[:, None] * (prior / prior.sum()))
    left = np.log(error + (1 - error) * f)
    return f, log_prior, left, left[:, ::-1], np.log(error)


def _likelihood(p: Projection, source, assay, platform):
    """Marginal composite log likelihood and conditional mean first-allele balance."""
    f, prior, left, right, neither = _grid(source, assay, platform)
    # Cap the effective depth before integrating. Reads need not be independent.
    weight = min(1.0, 100 / max(1.0, p.total))
    values = prior + weight * (
        p.first[:, None, None] * left + p.second[:, None, None] * right + p.neither[:, None, None] * neither
    )
    peak = values.max(axis=(1, 2))
    mass = np.exp(values - peak[:, None, None]).sum(axis=1)
    norm = mass.sum(axis=1)
    return peak + np.log(norm), (mass @ f) / norm


def _summary(p, top, mean, weight):
    x, y, z = p.first[top], p.second[top], p.neither[top]
    return dict(
        exclusive_fraction=float(x / (x + y)) if x + y > TIE else None,
        first_only=float(x),
        second_only=float(y),
        both=float(max(0, p.total - x - y - z)),
        neither=float(z),
        first_balance=float(mean[top]) if x + y > TIE else None,
        weight=weight,
    )


def _partial(keys, runs, loci, project):
    """Keep a fallback observation only with independent, ranked confirmation."""
    normal = [k for k in keys if runs[k]["source"] == "normal"]
    if not normal or not all(loci[k]["status"] == "fallback" for k in normal):
        return None
    name = loci[normal[0]]["calls"]
    if len(name) != 1 or any(loci[k]["calls"] != name for k in keys):
        return None
    rna = [k for k in keys if runs[k]["source"] == "rna" and loci[k]["status"] == "single"]
    if not rna:
        return None
    support = {}
    for key in normal + rna:
        data = project(key, tuple(name))
        if isinstance(data, str):
            return None
        p = data[0]
        support[key] = float(p.total - p.neither[0])
        if support[key] < 3:
            return None
    anchor = min(normal, key=lambda k: (-support[k], k))
    return dict(
        status="partial_normal",
        basis="confirmed_fallback",
        anchor=anchor,
        normal_calls=name,
        calls=name,
        changed=False,
        confidence=None,
        partial_support=support,
        review_reasons=["unranked_normal"],
    )


def _protect_agreement(decision, runs, loci, projections):
    """Preserve replicated observations when supplemental data contradict their own ranking."""
    keys = sorted(projections)
    primary = [k for k in keys if runs[k]["source"] == "normal" and runs[k]["technology"] in ("short", "hifi")]
    extra = [
        k
        for k in keys
        if runs[k]["source"] == "rna" or (runs[k]["source"] == "normal" and runs[k]["technology"] == "ont")
    ]
    if not primary or not extra or len(primary) + len(extra) != len(keys):
        return decision
    original = loci[primary[0]]["calls"]
    if not original or any(
        loci[k]["calls"] != original or loci[k].get("realignment", {}).get("status") == "revised" for k in primary
    ):
        return decision
    reason = None
    # A single name remains partial. Never turn two singletons into proof
    # of homozygosity or discard a partner reported by high-quality DNA.
    if decision["status"] == "possible_dropout" and len(original) == 1:
        if (
            decision["alternatives"][0]["alleles"] == original
            and all(loci[k]["status"] == "single" for k in primary)
            and all(loci[k]["status"] in ("single", "pair") and set(original) <= set(loci[k]["calls"]) for k in extra)
        ):
            reason = "unconfirmed_partner"
    elif (
        decision["status"] in ("refined", "supported")
        and len(original) == 2
        and decision["calls"] != original
        and all(loci[k]["status"] == "pair" for k in keys)
    ):
        removed = set(original).difference(decision["calls"])
        if all(loci[k]["calls"] == original for k in extra):
            reason = "independent_pair_agreement"
        elif (
            all(not loci[k]["evidence_tie"] and (loci[k]["gap"] or 0) >= 0.01 for k in primary)
            and all(removed <= set(loci[k]["calls"]) for k in extra)
            and all(k in primary or runs[k]["source"] == "rna" for k in keys)
        ):
            reason = "replicated_allele"
    # RNA expression and suffix aliases are not independent genomic evidence.
    # Keep a ranked normal observation if only transcripts suggest a new
    # expression suffix, or no ranked transcript supports the replacement.
    if (
        reason is None
        and all(runs[k]["source"] == "rna" for k in extra)
        and any(loci[k]["status"] in ("single", "pair") for k in primary)
        and all(loci[k]["status"] in ("single", "pair", "fallback") for k in primary)
    ):
        added = set(decision["calls"]).difference(original)
        ranked = [k for k in extra if loci[k]["status"] in ("pair", "single")]
        if added and any(name.endswith(("N", "L", "S", "C", "A", "Q")) for name in added):
            reason = "rna_expression_suffix"
        elif added and (
            not ranked or (len(original) == 2 and not any(loci[k]["calls"] == decision["calls"] for k in ranked))
        ):
            reason = "rna_unconfirmed_change"
        elif decision["status"] == "insufficient_normal_support" and len(original) == 1:
            if all(
                loci[k]["status"] == "fallback" or (loci[k]["status"] == "single" and not loci[k]["evidence_tie"])
                for k in primary
            ):
                reason = "partial_dna_only"
        if reason:
            return dict(
                decision,
                calls=original,
                status="normal_only" if len(original) == 2 else "partial_normal",
                model_calls=decision["calls"],
                model_status=decision["status"],
                changed=original != decision["normal_calls"],
                review_reasons=[*decision["review_reasons"], reason],
            )
    if reason is None:
        return decision
    decision["review_reasons"].append(reason)
    return dict(
        decision,
        status="partial_normal" if len(original) == 1 else "independent_agreement",
        calls=original,
        changed=original != decision["normal_calls"],
        model_calls=decision["calls"],
        model_status=decision["status"],
        confirming_runs=keys,
    )


def review(decision, runs, loci):
    """Flag fragile results even when the top model weight is numerically close to one."""
    if decision.get("basis") != "shared_fragments" or len(decision["calls"]) != 2:
        return
    reasons = decision["review_reasons"]
    if decision["alternatives"][0]["model_weight"] < 0.95:
        reasons.append("competing_model_weight")
    keys = decision["leader_support"]
    if any(loci[k].get("evidence_tie") and runs[k]["source"] == "normal" for k in keys):
        reasons.append("library_evidence_tie")
    # Large unexplained read fractions can coexist with near-unit weight
    # when the correct sequence is missing from the tested alternatives.
    for k, support in keys.items():
        if runs[k]["technology"] != "short" or not support:
            continue
        total = sum(support[f] for f in ("first_only", "second_only", "both", "neither"))
        # Compare to the nominal error floor plus two sampling deviations.
        # RNA has additional transcript and mapping noise. This is a review
        # screen only, since linked observations need not be independent.
        rate = 0.01
        if runs[k]["source"] == "rna":
            # Allow even the largest background term in the likelihood grid.
            rate += (1 - rate) * 0.05
        bound = rate * total + 2 * np.sqrt(rate * (1 - rate) * total)
        if total >= 100 and support["neither"] > bound:
            reasons.append("unexplained_fragments")
            break
    pairs = {tuple(loci[k]["calls"]) for k in keys if loci[k]["status"] == "pair"}
    if tuple(decision["calls"]) not in pairs:
        reasons.append("no_independent_pair")
    for k in keys:
        omitted = decision["leave_one_out"][k]
        if omitted["status"] == "no_normal_evidence" or omitted["calls"] == decision["calls"]:
            continue
        if len(pairs) > 1 or runs[k]["source"] == "rna" or runs[k]["technology"] == "ont":
            reasons.append("library_sensitive")
            break


def scorer(runs, loci, evidence, gene):
    """Cache projections within one locus, including exact leave-one-library-out reruns."""

    panels = {}

    @cache
    def project(key, names):
        data = evidence.get(key, {}).get(gene)
        run = runs[key]
        if data is None:
            return "missing_evidence"
        if key not in panels or not panels[key][0].issuperset(names):
            panels[key] = (set(names), _panel(data, names, run["technology"]))
        p = _project(panels[key][1], names)
        if p is None:
            return "incomplete_reference"
        if p.total < 3:
            return "low_depth"
        return p, *_likelihood(p, run["source"], run["assay"], run["technology"])

    def decide(keys, baseline):
        if len(keys) < 2 or baseline["status"] == "normal_conflict":
            return baseline
        if baseline["status"] == "no_normal_evidence":
            return _partial(keys, runs, loci, project) or baseline
        anchor = baseline["anchor"]
        reference = evidence.get(anchor, {}).get(gene)
        if reference is None:
            return dict(baseline, calls=[], changed=False, status="missing_normal_evidence")
        pool = _candidates(loci[k] for k in keys)
        names = tuple(sorted(pool.intersection(reference.labels.tolist())))
        result: dict = dict(
            anchor=anchor,
            normal_calls=baseline["normal_calls"],
            confidence=None,
            changed=False,
            calls=[],
            excluded_names=sorted(pool.difference(names)),
            excluded_runs={},
        )
        if not names or len(names) > MAX_NAMES:
            return dict(result, status="candidate_limit" if names else "no_candidates")
        projections = {}
        for key in sorted(keys):
            projected = project(key, names)
            if isinstance(projected, str):
                result["excluded_runs"][key] = projected
            else:
                projections[key] = projected
        if anchor not in projections:
            return dict(result, status="missing_normal_evidence")
        if len(projections) < 2:
            return dict(
                result,
                status="normal_only",
                calls=loci[anchor]["calls"] if loci[anchor]["status"] in ("single", "pair") else [],
            )
        result["coding_aliases"] = {
            k: sorted(set(panels[k][1].aliases).intersection(names)) for k in projections if panels[k][1].aliases
        }
        decision = _infer(result, runs, loci, names, projections)
        # A tumor or RNA observation alone cannot overturn a replicated pair
        # also supported by a fresh search restricted to normal DNA.
        if decision["status"] == "refined":
            normals = [k for k in keys if runs[k]["source"] == "normal"]
            replicated = (
                len(normals) < len(keys)
                and len({(runs[k]["assay"], runs[k]["technology"]) for k in normals}) >= 2
                and all(
                    k in projections and loci[k]["status"] == "pair" and loci[k]["calls"] == baseline["normal_calls"]
                    for k in normals
                )
            )
            if replicated and decide(normals, baseline)["calls"] == baseline["normal_calls"]:
                decision["review_reasons"].append("replicated_normal_pair")
                return dict(
                    decision,
                    calls=baseline["normal_calls"],
                    status="normal_consensus",
                    changed=False,
                    model_calls=decision["calls"],
                    confirming_normals=sorted(normals),
                )
        return _protect_agreement(decision, runs, loci, projections)

    return decide


def _compare_balance(support, anchor):
    """Descriptive differences only. Exclusive support can depend on capture and mapping."""

    def fraction(row):
        if row["first_only"] + row["second_only"] >= 10:
            return row["exclusive_fraction"]
        return None

    baseline = fraction(support[anchor])
    if baseline is None:
        return {}
    return {k: value - baseline for k, row in support.items() if k != anchor and (value := fraction(row)) is not None}


def _infer(result, runs, loci, names, projections):
    # Separate normal technologies can add evidence. Visits don't multiply the
    # budget for one assay, and all tumors / all RNA each share one budget.
    groups = {}
    for key in projections:
        run = runs[key]
        groups[key] = (
            (run["source"], run["assay"], run["technology"]) if run["source"] == "normal" else (run["source"],)
        )
    sizes = Counter(groups.values())
    weights = {k: {"normal": 1.0, "tumor": 0.6, "rna": 0.4}[g[0]] / sizes[g] for k, g in groups.items()}
    contributions = {k: (ll - ll.max()) * weights[k] for k, (_, ll, _) in projections.items()}
    raw = np.sum(list(contributions.values()), axis=0)
    i, j = np.triu_indices(len(names))
    diversity = projections[result["anchor"]][0].diversity
    prior = diversity[i] + diversity[j]
    scores = raw + prior
    order = np.argsort(-scores, kind="stable")
    top = order[0]
    mass = np.exp(scores - scores[top])
    mass /= mass.sum()
    gap = float(scores[top] - scores[order[1]]) if len(order) > 1 else None
    result.update(
        candidate_sets=len(order),
        gap=gap,
        basis="shared_fragments",
        alternatives=[
            dict(
                alleles=sorted({names[i[t]], names[j[t]]}),
                score=float(scores[t]),
                model_weight=float(mass[t]),
                reference_credit=float(prior[t]),
                contributions={k: float(v[t]) for k, v in contributions.items()},
            )
            for t in order[:5]
        ],
        leader_support={k: _summary(p, top, mean, weights[k]) for k, (p, _, mean) in projections.items()},
    )
    leader = result["alternatives"][0]["alleles"]
    normal = [k for k in projections if runs[k]["source"] == "normal"]
    reasons = []
    if raw[top] < raw.max() - TIE:
        reasons.append("prior_reversal")
    elif (np.abs(raw - raw[top]) <= TIE).sum() > 1:
        reasons.append("evidence_tie")
    if gap is not None and gap < 1:
        reasons.append("small_gap")
    if result["excluded_names"] or result["excluded_runs"]:
        reasons.append("incomplete_panel")
    # Show differences for a comparable pair even if the model leader is
    # a singleton and the inherited call must be withheld.
    anchor = result["anchor"]
    original = result["normal_calls"]
    if len(original) == 2 and original != leader and set(original) <= set(names):
        a, b = sorted(names.index(n) for n in original)
        idx = np.flatnonzero((i == a) & (j == b))[0]
        result["normal_pair_support"] = {
            k: _summary(p, idx, mean, weights[k]) for k, (p, _, mean) in projections.items()
        }
    support = result["leader_support"] if len(leader) == 2 else result.get("normal_pair_support")
    if support:
        delta = _compare_balance(support, anchor)
        result["balance_comparison"] = dict(
            alleles=leader if len(leader) == 2 else original, anchor=anchor, exclusive_fraction_delta=delta
        )
        if any(abs(x) >= 0.3 for x in delta.values()):
            reasons.append("balance_shift")
        row = support[anchor]
        if row["first_only"] + row["second_only"] >= 10 and abs(row["exclusive_fraction"] - 0.5) >= 0.4:
            reasons.append("normal_imbalance")
    result["review_reasons"] = reasons
    if gap is not None and (gap <= TIE or np.ptp(raw) <= TIE):
        return dict(result, status="unresolved")
    if len(leader) == 1:
        if any(loci[k]["status"] == "pair" for k in normal):
            return dict(result, status="possible_dropout")
        return dict(result, status="single", calls=leader, changed=leader != result["normal_calls"])
    for field in ("first_only", "second_only"):
        if sum(result["leader_support"][k][field] for k in normal) < 3:
            return dict(result, status="insufficient_normal_support")
    changed = leader != result["normal_calls"]
    return dict(result, calls=leader, status="refined" if changed else "supported", changed=changed)
