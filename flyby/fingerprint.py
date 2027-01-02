"""Conservative, exploratory cross-library comparisons on a common SNP panel."""

from __future__ import annotations

import random
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
from pathlib import Path

import numpy as np

from .cn import AUTOSOMES
from .common import alignment, open_text, parse_info_map, validate_build
from .models import Variant
from .reads import _germline_records, pileup_counts, reference_names

BATCH = 32


def _check_length(build: str, length: int, label: str) -> None:
    if length in (249250621, 248956422) and (length == 249250621) != (build == "GRCh37"):
        raise ValueError(f"Genome build differs from {build} for {label}")


def check_panel_build(path: str | Path, build: str) -> None:
    """Check a recognized chromosome 1 length when present in a VCF header."""
    with open_text(path) as stream:
        for line in stream:
            if not line.startswith("##"):
                break
            if line.startswith("##contig=<"):
                fields = dict(v.split("=", 1) for v in line[10:].rstrip(">\r\n").split(",") if "=" in v)
                if fields.get("ID") in ("1", "chr1") and "length" in fields:
                    _check_length(build, int(fields["length"]), Path(path).name)


def load_panel(path: str | Path, build: str, max_sites: int) -> tuple[list[Variant], np.ndarray]:
    """Space out common autosomal markers and keep the full MHC chromosome independent."""
    validate_build(build)
    if type(max_sites) is not int or max_sites < 1:
        raise ValueError("Expected a positive SNP budget")
    check_panel_build(path, build)
    loci: dict[tuple[str, int], tuple[str, str, float] | None] = {}
    for chrom, pos, ref, alt, info in _germline_records(path):
        if chrom not in AUTOSOMES or chrom == "chr6":
            continue
        af = parse_info_map(info).get("AF", ".")
        value = float(af) if af not in (".", "") else 0.0
        if not 0 <= value <= 1:
            raise ValueError("Invalid panel INFO/AF")
        record = ref, alt, value
        # Split ALTs and conflicting duplicates cannot supply a biallelic prior.
        previous = loci.setdefault((chrom, pos), record)
        if previous != record:
            loci[chrom, pos] = None
    chosen = []
    last: dict[str, int] = {}
    for (chrom, pos), marker in sorted(loci.items()):
        if marker is None or pos - last.get(chrom, -250000) < 250000:
            continue
        ref, alt, af = marker
        if 0.2 <= af <= 0.8:
            chosen.append((chrom, pos, ref, alt, af))
            last[chrom] = pos
    if not chosen:
        raise ValueError("No eligible sites. Supply an autosomal fingerprint VCF with common INFO/AF values.")
    if len(chosen) > max_sites:
        chosen = sorted(random.Random(0).sample(chosen, max_sites))
    return [Variant(c, p, r, a) for c, p, r, a, _ in chosen], np.array([v[-1] for v in chosen])


def _scan(path, sites, reference, pseudobulk, on_window=None):
    """One sequential stream per independent reader. Only numeric counts cross processes."""
    counts = pileup_counts(
        path, sites, reference_filename=reference, biallelic_only=True, pseudobulk=pseudobulk, on_window=on_window
    ).get("bulk", {})
    return np.array([counts.get(v.mutation_id, (0, 0)) for v in sites], dtype=np.int64).reshape(-1, 2)


def fingerprint(
    path: Path,
    sites: list[Variant],
    build: str,
    reference: Path | None = None,
    on_window: Callable[[int], None] | None = None,
    pool: ProcessPoolExecutor | None = None,
    pseudobulk: bool = False,
) -> np.ndarray:
    """Return depth and alternate count per marker. Missing data have zero depth."""
    with alignment(path, reference) as handle:
        names = reference_names(handle)
        if "chr1" in names:
            length = handle.get_reference_length(names["chr1"])
            _check_length(build, length, path.name)
        if len({r["SM"] for r in handle.header.to_dict().get("RG", []) if r.get("SM")}) > 1:
            raise ValueError(f"Multiple samples in {path.name}. Split the alignment before comparison.")
    if pool is None:
        return _scan(path, sites, reference, pseudobulk, on_window)
    # Panel sites are separated by >=250 kb, so no pileup window or mate
    # overlap correction is split. Reassemble by offset, never finish order.
    batches = {
        pool.submit(_scan, path, sites[i : i + BATCH], reference, pseudobulk): i for i in range(0, len(sites), BATCH)
    }
    result = np.empty((len(sites), 2), dtype=np.int64)
    completed = 0
    for task in as_completed(batches):
        start = batches[task]
        part = task.result()
        result[start : start + len(part)] = part
        completed += len(part)
        if on_window is not None:
            on_window(completed)
    return result


def _likelihoods(counts: np.ndarray, imbalance: bool) -> np.ndarray:
    """Relative likelihoods of 0/1/2 ALT copies. Allow dropout in tumor or RNA."""
    depth, alt = counts.T
    n = np.minimum(depth, 40)
    k = n * (alt / np.maximum(depth, 1))
    f = np.array([0.01, 0.25, 0.5, 0.75, 0.99])
    prob = np.exp(np.outer(k, np.log(f)) + np.outer(n - k, np.log1p(-f)))
    weights = [0.1, 0.15, 0.5, 0.15, 0.1] if imbalance else [0.0, 0.05, 0.9, 0.05, 0.0]
    values = np.column_stack((prob[:, 0], prob @ weights, prob[:, 4]))
    return np.maximum(values / values.max(axis=1, keepdims=True), 0.001)


def _scores(left: np.ndarray, right: np.ndarray, af: np.ndarray) -> dict[str, float]:
    """Compare a shared genotype with unrelated, parent-child and full-sibling models."""
    ref = 1 - af
    prior = np.column_stack((ref**2, 2 * af * ref, af**2))
    same = (prior * left * right).sum(axis=1)
    unrelated = (prior * left).sum(axis=1) * (prior * right).sum(axis=1)
    # One inherited allele is shared. Average the two independent alleles
    # over the panel frequency, conditional on that shared allele.
    one = np.zeros_like(af)
    for i, weight in enumerate((ref, af)):
        a = ref * left[:, i] + af * left[:, i + 1]
        b = ref * right[:, i] + af * right[:, i + 1]
        one += weight * a * b
    sibling = 0.25 * same + 0.5 * one + 0.25 * unrelated
    return {
        name: float(np.log10(same / other).sum())
        for name, other in (("unrelated", unrelated), ("parent_child", one), ("siblings", sibling))
    }


def _minor_excess(counts: np.ndarray, anchor: np.ndarray) -> bool:
    """Flag repeated low fractions at sites near homozygous in an independent run."""
    n, alt = counts.T
    d, a = anchor.T
    mono = (d >= 20) & (np.minimum(a, d - a) <= 0.02 * d)
    usable = mono & (n >= 20)
    discordant = np.where(a > d / 2, n - alt, alt)
    modest = (discordant >= np.maximum(3, n * 0.08)) & (discordant <= n * 0.25)
    return bool(usable.sum() >= 10 and (usable & modest).sum() >= max(3, usable.sum() * 0.1))


def compare_fingerprints(
    sites: list[Variant],
    af: np.ndarray,
    left: np.ndarray,
    right: np.ndarray,
    *,
    left_imbalance: bool,
    right_imbalance: bool,
) -> dict:
    """Report screening evidence only. Never substitute agreement at HLA."""
    return _compare(
        _chromosomes(sites), af, left, right, _likelihoods(left, left_imbalance), _likelihoods(right, right_imbalance)
    )


def _chromosomes(sites):
    codes = {}
    return np.array([codes.setdefault(s.chrom, len(codes)) for s in sites])


def compare_panel(sites, af, evidence, imbalanced):
    """Compute each library's genotype likelihoods once, independent of its partners."""
    chrom = _chromosomes(sites)
    likelihoods = {k: _likelihoods(counts, imbalanced[k]) for k, counts in evidence.items()}
    for a, b in combinations(evidence, 2):
        yield a, b, _compare(chrom, af, evidence[a], evidence[b], likelihoods[a], likelihoods[b])


def _compare(chrom, af, left, right, left_likelihoods, right_likelihoods):
    shared = (left[:, 0] >= 8) & (right[:, 0] >= 8)
    x, y = left[shared], right[shared]
    chromosomes = len(np.unique(chrom[shared]))
    a = x[:, 1] / x[:, 0]
    b = y[:, 1] / y[:, 0]
    opposite = int((np.abs(a - b) >= 0.90).sum())
    result: dict = dict(
        status="insufficient",
        shared_sites=len(x),
        chromosomes=chromosomes,
        opposite=opposite,
        log10_ratios=None,
        flags=[],
    )
    if len(x) < 50 or chromosomes < 4:
        result["flags"].append("low_overlap")
        return result
    if any(min((v >= 0.8).sum(), (v <= 0.2).sum(), ((v > 0.2) & (v < 0.8)).sum()) < 3 for v in (a, b)):
        result["flags"].append("low_genotype_diversity")
        return result
    scores = _scores(left_likelihoods[shared], right_likelihoods[shared], af[shared])
    result["log10_ratios"] = {k: round(v, 4) for k, v in scores.items()}
    unrelated = scores["unrelated"]
    relative = min(scores["parent_child"], scores["siblings"])
    if _minor_excess(x, y) or _minor_excess(y, x):
        result["flags"].append("minor_allele_excess")
    if relative <= -2 and unrelated - relative >= 2:
        result["flags"].append("relative_model_favored")
        result["status"] = "review"
    elif unrelated <= -6 or (opposite >= 3 and opposite > 0.05 * len(x)):
        result["status"] = "conflict"
    elif len(x) < 100:
        result["flags"].append("limited_overlap")
    elif unrelated >= 6 and relative >= 2:
        result["status"] = "match"
    if "minor_allele_excess" in result["flags"] and result["status"] != "conflict":
        result["status"] = "review"
    return result
