"""Summarize a single locus without changing the scorer's tie or fallback rules."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Ranking:
    limit: int = 5
    report: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not 1 <= self.limit <= 25:
            raise ValueError("Expected 1 to 25 ranked genotype sets")

    def record(self, names, score, valid, reads, read_gain, words, word_gain, supported, typical, norm):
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

        gap = float(best - score[i[passing[1]], j[passing[1]]]) if len(passing) > 1 else None
        self.report = dict(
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
        return dict(status=status, calls=sorted(calls), confidence=None, **self.report)
