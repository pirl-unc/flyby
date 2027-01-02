"""Compare measured copy number, breakpoint coordinates and RNA between tumor samples."""

from __future__ import annotations

import csv
from itertools import combinations, pairwise, product

import numpy as np

from .cn import AUTOSOMES, canonical_chrom
from .common import open_text
from .evidence import SegmentIndex
from .fingerprint import check_panel_build
from .models import CopyNumberSegment
from .rna import load_expression_tpm
from .sv import parse_sv_vcf


def _segments(path):
    """Flyby's one-based inclusive allele-specific segment format."""
    segments = []
    with open_text(path) as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        fields = {"chrom", "start", "end", "cn_major", "cn_minor"}
        if not fields.issubset(rows.fieldnames or []):
            raise ValueError("Expected chrom, start, end, cn_major and cn_minor in CN segments")
        for row in rows:
            chrom = canonical_chrom(row["chrom"])
            start, end = int(row["start"]) - 1, int(row["end"])
            major, minor = int(row["cn_major"]), int(row["cn_minor"])
            total = major + minor
            if start < 0 or end <= start or minor < 0 or major < minor or int(row.get("cn_total", total)) != total:
                raise ValueError(f"Invalid CN segment at {chrom}:{start + 1}")
            sub = row.get("subclonal_cn")
            if sub and (not np.isfinite(float(sub)) or float(sub) < 0):
                raise ValueError(f"Invalid subclonal CN at {chrom}:{start + 1}")
            segments.append(
                CopyNumberSegment(chrom, start, end, major, minor, total, 0.0, subclonal_cn=float(sub) if sub else None)
            )
    if not segments:
        raise ValueError("Empty CN segment file")
    index = SegmentIndex.from_segments(segments)
    for chrom, group in index.by_chrom.items():
        if any(a.end > b.start for a, b in pairwise(group)):
            raise ValueError(f"Overlapping CN segments on {chrom}")
    return index


def _compare_segments(a, b):
    """Weight by shared autosomal span, without a base-resolution expansion."""
    measured = total_changed = allele_changed = 0
    for chrom in a.by_chrom.keys() & b.by_chrom.keys() & set(AUTOSOMES):
        x, y = a.by_chrom[chrom], b.by_chrom[chrom]
        i = j = 0
        while i < len(x) and j < len(y):
            left, right = x[i], y[j]
            if left.subclonal_cn is None and right.subclonal_cn is None:
                span = max(0, min(left.end, right.end) - max(left.start, right.start))
                measured += span
                total_changed += span * (left.cn_total != right.cn_total)
                allele_changed += span * ((left.cn_major, left.cn_minor) != (right.cn_major, right.cn_minor))
            i += left.end <= right.end
            j += right.end <= left.end
    return dict(compared_bp=measured, total_changed_bp=total_changed, allele_specific_changed_bp=allele_changed)


def _breakpoints(path, build):
    check_panel_build(path, build)
    result = set()
    for event in parse_sv_vcf(path):
        if event.is_unmated or event.normal_support or event.normal_vaf:
            continue
        ends = sorted(((event.chrom1, event.pos1), (event.chrom2, event.pos2)))
        result.add((event.svtype, *ends))
    return result


def _expression(left, right):
    genes = sorted(left.keys() & right.keys())
    a, b = np.log2(1.0 + np.array([[table[g] for g in genes] for table in (left, right)], dtype=float))
    delta = b - a
    top = np.argsort(-np.abs(delta), kind="stable")[:10]
    return dict(
        shared_genes=len(genes),
        largest_changes=[
            dict(gene=genes[i], left_tpm=left[genes[i]], right_tpm=right[genes[i]], log2_change=float(delta[i]))
            for i in top
            if delta[i] != 0
        ],
    )


def context(report, runs, root):
    """Keep assays attached to their own specimens and never pool technical repeats."""
    cn, sv, expression = {}, {}, {}
    for key, run in runs.items():
        if "cn_segments" in run:
            cn[key] = _segments(root / run["cn_segments"])
        if "sv_vcf" in run:
            sv[key] = _breakpoints(root / run["sv_vcf"], run["build"])
        if "expression_tpm" in run:
            expression[key] = load_expression_tpm(root / run["expression_tpm"])
    if not (cn or sv or expression):
        return {}, {}
    days = {v["id"]: v["day"] for v in report["visits"]}
    samples = {s["id"]: days[s["visit"]] for s in report["specimens"] if s["role"] == "tumor"}
    by_sample = {s: [k for k, run in runs.items() if run["specimen"] == s] for s in samples}
    pairs = []
    for a, b in combinations(sorted(samples, key=samples.__getitem__), 2):
        comparisons = []
        for x, y in product(by_sample[a], by_sample[b]):
            values = {}
            if x in cn and y in cn:
                values["copy_number"] = _compare_segments(cn[x], cn[y])
            if x in sv and y in sv:
                values["breakpoints"] = dict(left=len(sv[x]), right=len(sv[y]), shared_exact=len(sv[x] & sv[y]))
            if x in expression and y in expression and runs[x]["assay"] == runs[y]["assay"]:
                values["expression"] = _expression(expression[x], expression[y])
            if values:
                comparisons.append(dict(left=x, right=y, **values))
        if comparisons:
            pairs.append(dict(first=a, second=b, days=[samples[a], samples[b]], comparisons=comparisons))
    return cn, dict(visit_comparisons=pairs)
