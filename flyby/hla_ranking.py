"""Summarize a single locus without changing the scorer's tie or fallback rules."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Ranking:
    limit: int = 5
    report: dict = field(default_factory=dict)
    templates: list[tuple[str, str]] = field(default_factory=list, init=False, repr=False)
    challenger: tuple[dict, tuple[str, str]] | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        if not 1 <= self.limit <= 25:
            raise ValueError("Expected 1 to 25 ranked genotype sets")

    def record(
        self, names, score, valid, reads, read_gain, words, word_gain, supported, typical, norm, *, templates=None
    ):
        """Collapse synonymous template pairs *after* scoring, never before."""
        # Two-field identifiers are sorted once. Reduce all templates for
        # each unordered pair with vectorized sorting, including singletons.
        labels, ids = np.unique(names, return_inverse=True)
        i, j = np.triu_indices(len(names))
        keep = (i == j) | (ids[i] != ids[j])
        i, j = i[keep], j[keep]
        codes = np.minimum(ids[i], ids[j]) * len(labels) + np.maximum(ids[i], ids[j])
        # Prefer a passing template even if another template for the same
        # two-field genotype failed the evidence screen at a higher score.
        order = np.lexsort((-score[i, j], ~valid[i, j], codes))
        tops = order[np.r_[True, np.diff(codes[order]) != 0]]
        i, j = i[tops], j[tops]
        order = np.argsort(-score[i, j], kind="stable")
        passing = order[valid[i[order], j[order]]]
        failed = order[~valid[i[order], j[order]]]
        if templates is not None:
            self.templates = [(templates[i[k]], templates[j[k]]) for k in passing[: self.limit]]
        lead = passing[0]
        best = score[i[lead], j[lead]]
        data = reads[i, j] / norm + 0.5 * words[i, j] / typical
        # Equal weighted coverage can arise from different words. This
        # flag records an aggregate tie, not sequence identity.
        tied = (np.abs(reads[i, j] - reads[i[lead], j[lead]]) < 1e-8) & (
            np.abs(words[i, j] - words[i[lead], j[lead]]) < 1e-8
        )

        def entry(k):
            a, b = i[k], j[k]
            result: dict = dict(
                alleles=sorted({str(names[a]), str(names[b])}),
                score=float(score[a, b]),
                evidence_score=float(data[k]),
                fragments=float(reads[a, b]),
                reciprocal_gain=float(read_gain[a, b]),
                word_gain=float(word_gain[a, b]),
            )
            if not valid[a, b]:
                result["reason"] = "support" if not supported[a, b] or word_gain[a, b] < 8 else "score"
            return result

        # Search all passing two-field sets before truncating the display.
        # Revisit a prior-sensitive substitution only if one pair wins on
        # sequence evidence alone and improves *both* measured components.
        self.challenger = None
        if templates is not None and i[lead] != j[lead]:
            other = passing[np.argmax(data[passing])]
            a, b = i[other], j[other]
            if (
                a != b
                and reads[a, b] >= reads[i[lead], j[lead]] + 3
                and words[a, b] >= words[i[lead], j[lead]] + 1
                and np.count_nonzero(data[passing] >= data[other] - 1e-8) == 1
                and set(entry(other)["alleles"]) & set(entry(lead)["alleles"])
            ):
                self.challenger = entry(other), (templates[a], templates[b])

        gap = float(best - score[i[passing[1]], j[passing[1]]]) if len(passing) > 1 else None
        # The reference prior can separate nearly identical observations.
        # Compare all passing sets, including those outside the display limit.
        evidence_gap = float(data[lead] - data[passing[1:]].max()) if len(passing) > 1 else None
        self.report = dict(
            evidence_gap=evidence_gap,
            alternatives=[entry(k) for k in passing[: self.limit]],
            screened=[entry(k) for k in failed[: self.limit]],
            eligible_sets=len(passing),
            screened_sets=len(failed),
            gap=gap,
            best_singleton_fragments=float(norm),
            equal_support_sets=int(tied[passing].sum()),
            evidence_tie=bool(tied[passing].sum() > 1),
            top_ties=int((score[i[passing], j[passing]] >= best - 1e-8).sum()),
        )

    def finish(self, calls: dict[str, str]) -> dict:
        if not self.report:
            status = "fallback" if calls else "insufficient"
        elif self.report["top_ties"] > 1:
            status = "tied"
        elif len(calls) == 1:
            status = "single"
        else:
            status = "pair"
        result = dict(status=status, calls=sorted(calls), confidence=None, **self.report)
        gap = self.report.get("evidence_gap")
        if status == "pair" and gap is not None and gap < 0.005 and (self.report["gap"] or 0) >= 0.01:
            result["review_reasons"] = ["reference_sensitive"]
        return result


def ont_extension(ont: dict, wes: dict | None = None) -> list[str]:
    """Compare the leading rejected pair with the singleton. Never change a pair."""
    if ont["status"] != "single" or not ont.get("screened"):
        return ont["calls"]
    top = ont["screened"][0]
    if len(ont["screened"]) > 1 and top["score"] - ont["screened"][1]["score"] <= 1e-8:
        return ont["calls"]
    gain = top["score"] - ont["alternatives"][0]["score"]
    if not set(ont["calls"]) < set(top["alleles"]) or top["reciprocal_gain"] < 2:
        return ont["calls"]
    if wes is None:
        if gain >= 0.10 and top["fragments"] >= ont["best_singleton_fragments"] + 2 and top["word_gain"] >= 50:
            return top["alleles"]
    elif wes["status"] == "pair" and wes["calls"] == top["alleles"] and gain > 0 and top["word_gain"] >= 21:
        return top["alleles"]
    return ont["calls"]
