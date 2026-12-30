"""Parakeet-accelerated CAVI clonal deconvolution (coding-priority, ``[0.01, 1.00]`` CCF grid).

Guarantees 100% inclusion of coding somatic variants (both SNVs and indels) before
filling the remaining genome-wide budget with deterministically stratified somatic
SNVs, solving the genotype-state variational mixture model with Parakeet or NumPy.
"""

from __future__ import annotations

import gzip
import hashlib
import importlib
import math
import time
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from .cn import (
    NUCLEAR_CHROMS,
    canonical_chrom,
    extract_vcf_ad_vaf,
    lookup_segment,
    normal_cn_for_interval,
    resolve_array_backend,
    resolve_tumor_sample_column,
)
from .models import ClonalityResult, ClonalityVariantFit, CopyNumberResult

_COMPILED_CLONE_KERNELS: dict[tuple[str, str], Any] = {}


@dataclass(frozen=True, slots=True)
class ClonalityRow:
    """Single somatic variant input row for clonal deconvolution."""

    mutation_id: str
    sample_id: str
    ref_counts: int
    alt_counts: int
    normal_cn: int
    major_cn: int
    minor_cn: int
    purity: float
    is_coding: bool = False


def lgamma_lanczos_f64(x: Any) -> Any:
    """9-term Lanczos approximation of ``lgamma(x)`` compilable by Parakeet."""
    z = x - 1.0
    acc = (
        0.99999999999980993
        + 676.5203681218851 / (z + 1.0)
        - 1259.1392167224028 / (z + 2.0)
        + 771.32342877765313 / (z + 3.0)
        - 176.61502916214059 / (z + 4.0)
        + 12.507343278686905 / (z + 5.0)
        - 0.13857109526572012 / (z + 6.0)
        + 9.9843695780195716e-6 / (z + 7.0)
        + 1.5056327351493116e-7 / (z + 8.0)
    )
    t = z + 7.5
    return 0.9189385332046727 + (z + 0.5) * np.log(t) - t + np.log(acc)


def binomial_loglik_mult_f64(
    ref_counts: Any,
    alt_counts: Any,
    normal_cn: Any,
    total_cn: Any,
    purity: Any,
    error_rate: Any,
    grid: Any,
    mult: float,
) -> Any:
    """Binomial log-likelihood tensor ``[N, S, G]`` for multiplicity ``mult``."""
    denom = (1.0 - purity) * normal_cn + purity * total_cn
    f_clamped = np.minimum(np.maximum((purity * mult * grid) / denom, 0.0), 1.0)
    mu = (1.0 - error_rate) * f_clamped + error_rate * (1.0 - f_clamped)
    mu = np.minimum(np.maximum(mu, 1e-9), 1.0 - 1e-9)
    return alt_counts * np.log(mu) + ref_counts * np.log(1.0 - mu)


def beta_binomial_loglik_mult_f64(
    ref_counts: Any,
    alt_counts: Any,
    normal_cn: Any,
    total_cn: Any,
    purity: Any,
    error_rate: Any,
    grid: Any,
    mult: float,
    precision: float,
) -> Any:
    """Beta-binomial log-likelihood tensor ``[N, S, G]`` for multiplicity ``mult``."""
    denom = (1.0 - purity) * normal_cn + purity * total_cn
    f_clamped = np.minimum(np.maximum((purity * mult * grid) / denom, 0.0), 1.0)
    mu = (1.0 - error_rate) * f_clamped + error_rate * (1.0 - f_clamped)
    mu = np.minimum(np.maximum(mu, 1e-9), 1.0 - 1e-9)
    alpha = precision * mu
    beta = precision * (1.0 - mu)
    return (
        lgamma_lanczos_f64(alt_counts + alpha)
        + lgamma_lanczos_f64(ref_counts + beta)
        - lgamma_lanczos_f64(alt_counts + ref_counts + precision)
        - lgamma_lanczos_f64(alpha)
        - lgamma_lanczos_f64(beta)
        + lgamma_lanczos_f64(precision + 0.0 * mu)
    )


def cavi_theta_update(gamma: Any, log_lik_flat: Any) -> Any:
    """Cluster grid log-posterior update ``gamma.T @ log_lik_flat``."""
    return np.dot(gamma.T, log_lik_flat)


def cavi_gamma_logits(log_lik_flat: Any, theta_flat: Any, log_pi: Any) -> Any:
    """Variant cluster log-responsibility update ``log_lik_flat @ theta_flat.T + log_pi``."""
    return np.dot(log_lik_flat, theta_flat.T) + log_pi


def compile_clonality_kernel(sub_backend: str, fn: Any) -> Any:
    """Compile and cache a Parakeet clonality kernel."""
    key = (sub_backend, fn.__name__)
    cached = _COMPILED_CLONE_KERNELS.get(key)
    if cached is not None:
        return cached
    par = importlib.import_module("parakeet")
    compiled = par.jit(fn, backend=sub_backend)
    _COMPILED_CLONE_KERNELS[key] = compiled
    return compiled


def digamma_scalar(x: float) -> float:
    """Accurate digamma ``psi(x)`` for positive real ``x``."""
    result = 0.0
    while x < 8.0:
        result -= 1.0 / x
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    return result + math.log(x) - 0.5 * inv - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 / 252.0))


def read_vcf_clonality_candidates(
    vcf_path: str | Path,
    cn_result: CopyNumberResult,
    *,
    sample_id: str,
    is_coding: bool,
    allow_indels: bool,
    min_depth: int,
    min_alt: int,
    genome_build: str,
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
) -> list[ClonalityRow]:
    """Read eligible somatic variants from a VCF and annotate with allele-specific CN."""
    path = Path(vcf_path)
    opener = gzip.open if path.suffix == ".gz" else open
    tumor_col = 0
    rows: list[ClonalityRow] = []

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                hdr = line.rstrip("\r\n").split("\t")
                if len(hdr) >= 10:
                    tumor_col = resolve_tumor_sample_column(
                        hdr[9:], tumor_sample=tumor_sample, normal_sample=normal_sample
                    )
                continue
            if line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 10:
                continue
            chrom_raw, pos_s, _, ref, alt_field, _, filt, _, fmt_s = cols[:9]
            if filt not in ("PASS", "."):
                continue
            chrom = canonical_chrom(chrom_raw)
            if chrom not in NUCLEAR_CHROMS:
                continue
            pos = int(pos_s)
            fmt = fmt_s.split(":")
            sample_vals = cols[9 + tumor_col].split(":")
            for alt_i, alt in enumerate(alt_field.split(","), start=1):
                if not alt or alt == "." or alt.startswith("<") or ref.upper() == alt.upper():
                    continue
                is_snv = len(ref) == 1 and len(alt) == 1
                if not is_snv and not allow_indels:
                    continue
                ref_c, alt_c, _vaf = extract_vcf_ad_vaf(fmt, sample_vals, alt_index=alt_i)
                if ref_c is None or alt_c is None:
                    continue
                if ref_c + alt_c < min_depth or alt_c < min_alt:
                    continue
                seg = lookup_segment(cn_result.segments, chrom, pos - 1, pos)
                major_cn = max(1, seg.cn_major) if seg else 1
                minor_cn = max(0, seg.cn_minor) if seg else 1
                norm_cn = normal_cn_for_interval(chrom, pos - 1, pos, cn_result.inferred_sex, genome_build=genome_build)
                if norm_cn == 0:
                    continue
                rows.append(
                    ClonalityRow(
                        mutation_id=f"{chrom}:{pos}:{ref}:{alt}",
                        sample_id=sample_id,
                        ref_counts=ref_c,
                        alt_counts=alt_c,
                        normal_cn=norm_cn,
                        major_cn=major_cn,
                        minor_cn=minor_cn,
                        purity=cn_result.purity,
                        is_coding=is_coding,
                    )
                )
    return rows


def build_clonality_rows(
    somatic_vcf: str | Path,
    cn_result: CopyNumberResult,
    *,
    sample_id: str = "tumor",
    coding_vcf: str | Path | None = None,
    max_variants: int = 2500,
    min_depth: int = 15,
    min_alt: int = 2,
    genome_build: str = "GRCh38",
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
) -> tuple[tuple[ClonalityRow, ...], int, int]:
    """Build coding-priority clonality input rows (100% coding SNVs+indels + stratified WGS SNVs).

    Returns
    -------
    tuple[tuple[ClonalityRow, ...], int, int]
        ``(selected_rows, coding_included, coding_total)``.
    """
    selected: dict[str, ClonalityRow] = {}
    coding_total = 0

    if coding_vcf is not None and Path(coding_vcf).is_file():
        coding_rows = read_vcf_clonality_candidates(
            coding_vcf,
            cn_result,
            sample_id=sample_id,
            is_coding=True,
            allow_indels=True,
            min_depth=min_depth,
            min_alt=min_alt,
            genome_build=genome_build,
            tumor_sample=tumor_sample,
            normal_sample=normal_sample,
        )
        for row in coding_rows:
            if row.mutation_id not in selected:
                selected[row.mutation_id] = row
        coding_total = len(selected)

    wgs_rows = read_vcf_clonality_candidates(
        somatic_vcf,
        cn_result,
        sample_id=sample_id,
        is_coding=False,
        allow_indels=False,
        min_depth=min_depth,
        min_alt=min_alt,
        genome_build=genome_build,
        tumor_sample=tumor_sample,
        normal_sample=normal_sample,
    )

    remaining_budget = max(0, max_variants - len(selected))
    extra_by_chrom: dict[str, list[tuple[str, ClonalityRow]]] = defaultdict(list)
    for row in wgs_rows:
        if row.mutation_id in selected:
            continue
        chrom = row.mutation_id.split(":", 1)[0]
        h = hashlib.sha256(row.mutation_id.encode("utf-8")).hexdigest()
        extra_by_chrom[chrom].append((h, row))

    total_extra = sum(len(v) for v in extra_by_chrom.values())
    if remaining_budget > 0 and total_extra > 0:
        if total_extra <= remaining_budget:
            for bucket in extra_by_chrom.values():
                for _, row in bucket:
                    selected[row.mutation_id] = row
        else:
            chroms = sorted(extra_by_chrom)
            quotas: dict[str, int] = {}
            remainders: list[tuple[float, str]] = []
            for c in chroms:
                exact = (len(extra_by_chrom[c]) / total_extra) * remaining_budget
                base = min(len(extra_by_chrom[c]), math.floor(exact))
                quotas[c] = base
                remainders.append((exact - base, c))
            assigned = sum(quotas.values())
            for _rem, c in sorted(remainders, key=lambda x: (-x[0], x[1])):
                if assigned >= remaining_budget:
                    break
                if quotas[c] < len(extra_by_chrom[c]):
                    quotas[c] += 1
                    assigned += 1
            for c in chroms:
                bucket = sorted(extra_by_chrom[c], key=lambda item: (item[0], item[1].mutation_id))
                for _, row in bucket[: quotas[c]]:
                    selected[row.mutation_id] = row

    ordered = tuple(selected[k] for k in sorted(selected))
    coding_included = sum(1 for r in ordered if r.is_coding)
    return ordered, coding_included, coding_total


def check_clonality_fit_health(result: ClonalityResult) -> dict[str, Any]:
    """Evaluate posterior fit health (assignment confidence, coding coverage, convergence)."""
    probs = [v.cluster_assignment_prob for v in result.variants]
    median_prob = float(np.median(probs)) if probs else 0.0
    warnings: list[str] = []
    if not result.converged:
        warnings.append("cavi_not_converged")
    if median_prob < 0.75:
        warnings.append(f"low_median_assignment_prob({median_prob:.3f})")
    if result.coding_variants_total > 0 and result.coding_variants_included < result.coding_variants_total:
        warnings.append(f"incomplete_coding_coverage({result.coding_variants_included}/{result.coding_variants_total})")
    return {
        "healthy": len(warnings) == 0,
        "median_assignment_prob": round(median_prob, 4),
        "warnings": warnings,
    }


def fit_clonality(
    rows: Sequence[ClonalityRow],
    *,
    num_clusters: int = 10,
    num_restarts: int = 5,
    num_grid_points: int = 100,
    max_iters: int = 200,
    convergence_tol: float = 1e-6,
    density: str = "beta-binomial",
    precision: float = 500.0,
    dirichlet_alpha: float = 0.1,
    error_rate: float = 0.001,
    seed: int = 42,
    backend: str = "auto",
    coding_variants_total: int | None = None,
    output_tsv: str | Path | None = None,
) -> ClonalityResult:
    """Fit genotype-state CAVI clonal mixture model over a ``[0.01, 1.00]`` CCF grid.

    Parameters
    ----------
    rows
        Per-variant count, copy-number, and purity rows.
    density
        Likelihood model (``"beta-binomial"`` or ``"binomial"``).
    backend
        Execution backend (``"auto"``, ``"numpy"``, or ``"parakeet:<target>"``).
    output_tsv
        Optional output path for Vaxrank-compatible ``clonality.tsv``.

    Returns
    -------
    ClonalityResult
        Variational fit summary and per-variant posterior CCF assignments.
    """
    if not rows:
        raise ValueError("fit_clonality requires at least one ClonalityRow")
    if density not in ("binomial", "beta-binomial"):
        raise ValueError(f"Unsupported density {density!r}")
    t0 = time.perf_counter()

    backend_used = resolve_array_backend(backend)
    use_parakeet = backend_used.startswith("parakeet:")
    sub_backend = backend_used.split(":", 1)[1] if use_parakeet else ""
    if sub_backend == "metal":
        # Float64 stability for Lanczos beta-binomial on CPU/OpenMP/NumPy.
        backend_used = "numpy"
        use_parakeet = False

    by_mut: dict[str, dict[str, ClonalityRow]] = {}
    sample_set: set[str] = set()
    is_coding_map: dict[str, bool] = {}
    for row in rows:
        sample_set.add(row.sample_id)
        by_mut.setdefault(row.mutation_id, {})[row.sample_id] = row
        is_coding_map[row.mutation_id] = is_coding_map.get(row.mutation_id, False) or row.is_coding

    mut_ids = sorted(by_mut)
    sample_ids = sorted(sample_set)
    n_mut = len(mut_ids)
    n_samp = len(sample_ids)
    n_grid = num_grid_points
    n_clust = min(num_clusters, n_mut)

    ref_arr = np.zeros((n_mut, n_samp, 1), dtype=np.float64)
    alt_arr = np.zeros((n_mut, n_samp, 1), dtype=np.float64)
    norm_arr = np.full((n_mut, n_samp, 1), 2.0, dtype=np.float64)
    maj_arr = np.ones((n_mut, n_samp, 1), dtype=np.float64)
    tot_arr = np.full((n_mut, n_samp, 1), 2.0, dtype=np.float64)
    pur_arr = np.ones((n_mut, n_samp, 1), dtype=np.float64)
    err_arr = np.full((n_mut, n_samp, 1), error_rate, dtype=np.float64)

    for i, mid in enumerate(mut_ids):
        for j, sid in enumerate(sample_ids):
            cell = by_mut[mid].get(sid)
            if cell is None:
                continue
            ref_arr[i, j, 0] = float(cell.ref_counts)
            alt_arr[i, j, 0] = float(cell.alt_counts)
            norm_arr[i, j, 0] = float(cell.normal_cn)
            maj_arr[i, j, 0] = float(max(1, cell.major_cn))
            tot_arr[i, j, 0] = float(max(1, cell.major_cn + cell.minor_cn))
            pur_arr[i, j, 0] = float(cell.purity)

    # Full [0.01, 1.00] grid so clonal mutations reach CCF=1.00 cleanly (#319 fix).
    grid_1d = np.linspace(0.01, 1.00, n_grid, dtype=np.float64)
    grid_3d = grid_1d.reshape((1, 1, n_grid))
    max_mult = max(1, int(np.max(maj_arr)))

    theta_fn: Any = compile_clonality_kernel(sub_backend, cavi_theta_update) if use_parakeet else cavi_theta_update
    gamma_fn: Any = compile_clonality_kernel(sub_backend, cavi_gamma_logits) if use_parakeet else cavi_gamma_logits

    # Marginalize uniformly over allowed integer multiplicities m in 1..major_cn.
    log_lik = np.full((n_mut, n_samp, n_grid), -np.inf, dtype=np.float64)
    if density == "beta-binomial":
        bb_fn: Any = (
            compile_clonality_kernel(sub_backend, beta_binomial_loglik_mult_f64)
            if use_parakeet
            else beta_binomial_loglik_mult_f64
        )
        for m in range(1, max_mult + 1):
            ll_m = np.asarray(
                bb_fn(ref_arr, alt_arr, norm_arr, tot_arr, pur_arr, err_arr, grid_3d, float(m), float(precision)),
                dtype=np.float64,
            )
            valid = maj_arr >= float(m)
            log_lik = np.logaddexp(log_lik, np.where(valid, ll_m, -np.inf))
    else:
        bn_fn: Any = (
            compile_clonality_kernel(sub_backend, binomial_loglik_mult_f64)
            if use_parakeet
            else binomial_loglik_mult_f64
        )
        for m in range(1, max_mult + 1):
            ll_m = np.asarray(
                bn_fn(ref_arr, alt_arr, norm_arr, tot_arr, pur_arr, err_arr, grid_3d, float(m)),
                dtype=np.float64,
            )
            valid = maj_arr >= float(m)
            log_lik = np.logaddexp(log_lik, np.where(valid, ll_m, -np.inf))
    log_lik = log_lik - np.log(maj_arr)
    log_lik_flat = log_lik.reshape((n_mut, n_samp * n_grid))

    # Empirical MAP CCF per mutation for deterministic symmetry-breaking initialization.
    map_idx = np.argmax(log_lik[:, 0, :], axis=1)
    map_ccf = grid_1d[map_idx]

    rng = np.random.default_rng(seed)
    best_elbo = -math.inf
    best_gamma = np.ones((n_mut, n_clust), dtype=np.float64) / n_clust
    best_theta = np.ones((n_clust, n_samp, n_grid), dtype=np.float64) / n_grid
    best_iters = 0
    best_conv = False

    for restart in range(num_restarts):
        if restart == 0 and n_clust > 1:
            # Quantile-seeded centers across empirical MAP CCFs break symmetric-init traps.
            centers = np.quantile(map_ccf, np.linspace(0.05, 0.98, n_clust))
            dists = np.abs(map_ccf[:, None] - centers[None, :])
            gamma_logits = -15.0 * dists
        else:
            gamma_logits = rng.normal(0.0, 0.5, size=(n_mut, n_clust))
        gamma_logits -= np.max(gamma_logits, axis=1, keepdims=True)
        gamma = np.exp(gamma_logits)
        gamma /= np.sum(gamma, axis=1, keepdims=True)

        prev_elbo = -math.inf
        converged = False
        iters = 0
        theta = np.ones((n_clust, n_samp, n_grid), dtype=np.float64) / n_grid

        for it in range(1, max_iters + 1):
            iters = it
            nk = np.sum(gamma, axis=0)
            alpha_k = dirichlet_alpha + nk
            psi_sum = digamma_scalar(float(np.sum(alpha_k)))
            log_pi = np.array([digamma_scalar(float(a)) - psi_sum for a in alpha_k], dtype=np.float64)

            theta_logits = np.asarray(theta_fn(gamma, log_lik_flat), dtype=np.float64).reshape(
                (n_clust, n_samp, n_grid)
            )
            theta_logits -= np.max(theta_logits, axis=2, keepdims=True)
            theta = np.exp(theta_logits)
            theta /= np.sum(theta, axis=2, keepdims=True)

            theta_flat = theta.reshape((n_clust, n_samp * n_grid))
            g_logits = np.asarray(gamma_fn(log_lik_flat, theta_flat, log_pi), dtype=np.float64)
            g_max = np.max(g_logits, axis=1, keepdims=True)
            lse = g_max + np.log(np.sum(np.exp(g_logits - g_max), axis=1, keepdims=True))
            gamma = np.exp(g_logits - lse)

            elbo = float(np.sum(lse)) - float(np.sum(theta * np.log(np.maximum(theta, 1e-300))))
            if it > 2 and abs(elbo - prev_elbo) <= convergence_tol * max(1.0, abs(prev_elbo)):
                converged = True
                prev_elbo = elbo
                break
            prev_elbo = elbo

        if prev_elbo > best_elbo:
            best_elbo = prev_elbo
            best_gamma = gamma
            best_theta = theta
            best_iters = iters
            best_conv = converged

    # Merge near-identical clusters (including tied split-mass clones) and sort descending by CCF.
    hard_cluster = np.argmax(best_gamma, axis=1)
    cluster_mean_ccf = np.sum(best_theta * grid_3d, axis=2)  # [K, S]
    cluster_var_ccf = np.maximum(0.0, np.sum(best_theta * (grid_3d**2), axis=2) - cluster_mean_ccf**2)
    cluster_std_ccf = np.sqrt(cluster_var_ccf)

    active_raw = sorted({int(c) for c in hard_cluster}, key=lambda k: -float(cluster_mean_ccf[k, 0]))
    canonical_map: dict[int, int] = {}
    canonical_reps: list[int] = []
    for k in active_raw:
        merged_into: int | None = None
        for idx, rep in enumerate(canonical_reps):
            if float(np.max(np.abs(cluster_mean_ccf[k] - cluster_mean_ccf[rep]))) < 0.03:
                merged_into = idx
                break
        if merged_into is None:
            canonical_map[k] = len(canonical_reps)
            canonical_reps.append(k)
        else:
            canonical_map[k] = merged_into

    # Fold probability mass from any tied duplicate clusters (even with 0 hard-argmax assignments)
    # into their matching canonical cluster, then renormalize across canonical clusters.
    n_final = len(canonical_reps)
    merged_gamma = np.zeros((n_mut, n_final), dtype=np.float64)
    for k in range(n_clust):
        target = canonical_map.get(k)
        if target is None and n_final > 0:
            dists = [float(np.max(np.abs(cluster_mean_ccf[k] - cluster_mean_ccf[rep]))) for rep in canonical_reps]
            best_rep = int(np.argmin(dists))
            if dists[best_rep] < 0.05:
                target = best_rep
        if target is not None:
            merged_gamma[:, target] += best_gamma[:, k]
    row_sums = np.sum(merged_gamma, axis=1, keepdims=True)
    merged_gamma = np.where(row_sums > 0.0, merged_gamma / np.maximum(row_sums, 1e-12), 1.0 / max(1, n_final))

    variants: list[ClonalityVariantFit] = []
    for i, mid in enumerate(mut_ids):
        orig_k = int(hard_cluster[i])
        new_k = canonical_map[orig_k]
        rep_k = canonical_reps[new_k]
        prob = float(merged_gamma[i, new_k])
        for j, sid in enumerate(sample_ids):
            variants.append(
                ClonalityVariantFit(
                    mutation_id=mid,
                    sample_id=sid,
                    cluster_id=new_k,
                    cellular_prevalence=round(float(cluster_mean_ccf[rep_k, j]), 4),
                    cellular_prevalence_std=round(float(cluster_std_ccf[rep_k, j]), 4),
                    cluster_assignment_prob=round(min(1.0, prob), 4),
                    is_coding=is_coding_map[mid],
                )
            )

    coding_inc = sum(1 for mid in mut_ids if is_coding_map[mid])
    coding_tot = coding_variants_total if coding_variants_total is not None else coding_inc
    result = ClonalityResult(
        variants=tuple(variants),
        elbo=round(best_elbo, 4),
        active_clusters=n_final,
        converged=best_conv,
        iterations=best_iters,
        coding_variants_included=coding_inc,
        coding_variants_total=coding_tot,
        backend_used=backend_used,
        wall_seconds=round(max(time.perf_counter() - t0, 1e-9), 6),
    )
    health = check_clonality_fit_health(result)
    result = ClonalityResult(
        variants=result.variants,
        elbo=result.elbo,
        active_clusters=result.active_clusters,
        converged=result.converged,
        iterations=result.iterations,
        coding_variants_included=result.coding_variants_included,
        coding_variants_total=result.coding_variants_total,
        fit_health=health,
        backend_used=result.backend_used,
        wall_seconds=result.wall_seconds,
    )
    if output_tsv is not None:
        write_clonality_tsv(result, output_tsv)
    return result


def write_clonality_tsv(result: ClonalityResult, path: str | Path) -> Path:
    """Write Vaxrank ``--clonality-input`` compatible clonality TSV."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "mutation_id\tsample_id\tcluster_id\tcellular_prevalence\tcellular_prevalence_std\tcluster_assignment_prob"
    ]
    for v in result.variants:
        lines.append(
            f"{v.mutation_id}\t{v.sample_id}\t{v.cluster_id}\t"
            f"{v.cellular_prevalence:.4f}\t{v.cellular_prevalence_std:.4f}\t{v.cluster_assignment_prob:.4f}"
        )
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out
