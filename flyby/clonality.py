"""Variational mixture over a CCF grid with matched Parakeet and NumPy kernels."""

from __future__ import annotations

import importlib
import math
import time
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np

from .cn import (
    resolve_array_backend,
)
from .evidence import clonality_rows, estimate_purity
from .models import ClonalityResult, ClonalityRow, ClonalityVariantFit, CopyNumberResult
from .variants import merge_variants, read_variants

_COMPILED_CLONE_KERNELS: dict[tuple[str, str], Any] = {}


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


def select_rows(rows: Sequence[ClonalityRow], limit: int | None) -> tuple[ClonalityRow, ...]:
    """Prioritize coding alleles and spread an optional remaining budget across sorted loci."""
    if limit is None or len(rows) <= limit:
        return tuple(rows)
    if limit < 1:
        raise ValueError("Expected a positive fit budget")
    coding = {r.mutation_id for r in rows if r.is_coding}
    other = sorted({r.mutation_id for r in rows} - coding)
    k = min(len(other), max(0, limit - len(coding)))
    chosen = set(sorted(coding)[:limit]) | {other[i * len(other) // k] for i in range(k)}
    return tuple(r for r in rows if r.mutation_id in chosen)


def build_clonality_rows(
    somatic_vcf: str | Path,
    cn_result: CopyNumberResult | None = None,
    *,
    sample_id: str = "tumor",
    coding_vcf: str | Path | None = None,
    max_variants: int | None = None,
    min_depth: int = 15,
    min_alt: int = 2,
    purity: float | None = None,
    genome_build: str = "GRCh38",
    assay: str = "wgs",
    preservation: str = "unknown",
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
    inferred_sex: str | None = None,
) -> tuple[tuple[ClonalityRow, ...], int, int]:
    """Build count-supported rows with optional CN and supplied or inferred purity."""
    from .common import validate_build

    validate_build(genome_build)
    variants = merge_variants(
        v
        for path, coding in ((somatic_vcf, False), (coding_vcf, True))
        if path
        for v in read_variants(path, tumor_sample=tumor_sample, normal_sample=normal_sample, coding=coding)
    )
    estimate = estimate_purity(variants, cn_result, purity=purity, assay=assay, preservation=preservation)
    all_rows = clonality_rows(
        variants,
        cn_result,
        estimate,
        sample_id=sample_id,
        genome_build=genome_build,
        min_depth=min_depth,
        min_alt=min_alt,
        inferred_sex=inferred_sex,
    )
    rows = select_rows(all_rows, max_variants)
    return rows, sum(r.is_coding for r in rows), sum(r.is_coding for r in all_rows)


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


def _likelihood_groups(ids: list[str], single: dict[str, ClonalityRow]) -> tuple[list[str], np.ndarray | None]:
    """Group identical single-sample likelihood inputs, never rounded VAFs."""
    if not single or len(ids) < 128:
        return ids, None
    representatives = []
    lookup = {}
    inverse = []
    for mid in ids:
        r = single[mid]
        key = (r.ref_counts, r.alt_counts, r.normal_cn, r.major_cn, r.minor_cn, r.purity)
        group = lookup.setdefault(key, len(lookup))
        if group == len(representatives):
            representatives.append(mid)
        inverse.append(group)
    if len(representatives) == len(ids):
        return ids, None
    return representatives, np.asarray(inverse, dtype=np.intp)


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
    if (
        not all(math.isfinite(x) for x in (precision, error_rate, dirichlet_alpha, convergence_tol))
        or min(num_clusters, num_restarts, max_iters) < 1
        or num_grid_points < 2
        or precision <= 0
        or dirichlet_alpha <= 0
        or not 0 < error_rate < 0.5
        or convergence_tol < 0
    ):
        raise ValueError("Invalid clonality grid, prior, error rate or iteration count")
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
    sample_ids = sorted({r.sample_id for r in rows})
    single: dict[str, ClonalityRow] = {}
    coding_ids = set()
    for row in rows:
        if (
            min(row.ref_counts, row.alt_counts, row.minor_cn) < 0
            or row.ref_counts + row.alt_counts < 1
            or row.normal_cn < 0
            or row.major_cn < max(1, row.minor_cn)
            or not 0 < row.purity <= 1
        ):
            raise ValueError(f"Invalid counts, CN or purity for {row.mutation_id}")
        if len(sample_ids) == 1:
            if row.mutation_id in single:
                raise ValueError(f"Duplicate mutation/sample pair {row.mutation_id}, {row.sample_id}")
            single[row.mutation_id] = row
        else:
            group = by_mut.setdefault(row.mutation_id, {})
            if row.sample_id in group:
                raise ValueError(f"Duplicate mutation/sample pair {row.mutation_id}, {row.sample_id}")
            group[row.sample_id] = row
        if row.is_coding:
            coding_ids.add(row.mutation_id)

    mut_ids = sorted(single or by_mut)
    n_mut = len(mut_ids)
    n_samp = len(sample_ids)
    n_grid = num_grid_points
    n_clust = min(num_clusters, n_mut)

    representatives, inverse = _likelihood_groups(mut_ids, single)
    n_groups = len(representatives)
    weights = np.bincount(inverse).astype(np.float64)[:, None] if inverse is not None else None
    ref_arr = np.zeros((n_groups, n_samp, 1), dtype=np.float64)
    alt_arr = np.zeros((n_groups, n_samp, 1), dtype=np.float64)
    norm_arr = np.full((n_groups, n_samp, 1), 2.0, dtype=np.float64)
    maj_arr = np.ones((n_groups, n_samp, 1), dtype=np.float64)
    tot_arr = np.full((n_groups, n_samp, 1), 2.0, dtype=np.float64)
    pur_arr = np.ones((n_groups, n_samp, 1), dtype=np.float64)
    err_arr = np.full((n_groups, n_samp, 1), error_rate, dtype=np.float64)

    for i, mid in enumerate(representatives):
        for j, sid in enumerate(sample_ids):
            cell = single[mid] if single else by_mut[mid].get(sid)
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

    # After grouping, the two dense updates are small BLAS products. Avoid
    # repeated JIT dispatch on CPU. Keep the compiled likelihood kernel.
    compiled_updates = use_parakeet and (inverse is None or sub_backend == "cuda")
    theta_fn: Any = compile_clonality_kernel(sub_backend, cavi_theta_update) if compiled_updates else cavi_theta_update
    gamma_fn: Any = compile_clonality_kernel(sub_backend, cavi_gamma_logits) if compiled_updates else cavi_gamma_logits

    # Marginalize uniformly over allowed integer multiplicities m in 1..major_cn.
    log_lik = np.full((n_groups, n_samp, n_grid), -np.inf, dtype=np.float64)
    beta = density == "beta-binomial"
    fn = beta_binomial_loglik_mult_f64 if beta else binomial_loglik_mult_f64
    kernel: Any = compile_clonality_kernel(sub_backend, fn) if use_parakeet else fn
    observed = (ref_arr + alt_arr)[:, :, 0] > 0
    # Only amplified observations incur work for higher multiplicities.
    arrays = (ref_arr, alt_arr, norm_arr, tot_arr, pur_arr, err_arr)
    for m in range(1, max_mult + 1):
        valid = observed & (maj_arr[:, :, 0] >= m)
        args = [np.ascontiguousarray(a[valid].reshape(-1, 1, 1)) for a in arrays]
        extra = (float(precision),) if beta else ()
        ll_m = np.asarray(kernel(*args, grid_3d, float(m), *extra), dtype=np.float64)
        log_lik[valid] = np.logaddexp(log_lik[valid], ll_m.reshape(-1, n_grid))
    log_lik -= np.log(maj_arr)
    log_lik[~observed] = 0
    log_lik_flat = log_lik.reshape((n_groups, n_samp * n_grid))

    # Empirical MAP CCF per mutation for deterministic symmetry-breaking initialization.
    map_idx = np.argmax(log_lik.sum(axis=1), axis=1)
    map_ccf = grid_1d[map_idx if inverse is None else map_idx[inverse]]

    rng = np.random.default_rng(seed)
    best_elbo = -math.inf
    best_gamma = np.ones((n_groups, n_clust), dtype=np.float64) / n_clust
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
        # Preserve the full seeded initialization draw, including random
        # restarts. Sum posterior mass only after each row is normalized.
        if inverse is not None:
            mass = np.column_stack([np.bincount(inverse, weights=col) for col in gamma.T])
        else:
            mass = gamma

        prev_elbo = -math.inf
        converged = False
        iters = 0
        theta = np.ones((n_clust, n_samp, n_grid), dtype=np.float64) / n_grid

        for it in range(1, max_iters + 1):
            iters = it
            nk = np.sum(mass, axis=0)
            alpha_k = dirichlet_alpha + nk
            psi_sum = digamma_scalar(float(np.sum(alpha_k)))
            log_pi = np.array([digamma_scalar(float(a)) - psi_sum for a in alpha_k], dtype=np.float64)

            theta_logits = np.asarray(theta_fn(mass, log_lik_flat), dtype=np.float64).reshape((n_clust, n_samp, n_grid))
            theta_logits -= np.max(theta_logits, axis=2, keepdims=True)
            theta = np.exp(theta_logits)
            theta /= np.sum(theta, axis=2, keepdims=True)

            theta_flat = theta.reshape((n_clust, n_samp * n_grid))
            g_logits = np.asarray(gamma_fn(log_lik_flat, theta_flat, log_pi), dtype=np.float64)
            g_max = np.max(g_logits, axis=1, keepdims=True)
            gamma = np.exp(g_logits - g_max)
            denom = gamma.sum(axis=1, keepdims=True)
            gamma /= denom
            lse = g_max + np.log(denom)

            # Following the first update, group members have identical
            # responsibilities. Both sufficient statistics and ELBO need
            # the number of observations represented by each row.
            mass = gamma if weights is None else gamma * weights
            log_z = np.sum(lse if weights is None else lse * weights)
            elbo = float(log_z) - float(np.sum(theta * np.log(np.maximum(theta, 1e-300))))
            # q(pi) is Dirichlet, q(theta) has a uniform discrete prior.
            kl = (
                math.lgamma(float(alpha_k.sum()))
                - sum(math.lgamma(float(a)) for a in alpha_k)
                - math.lgamma(n_clust * dirichlet_alpha)
                + n_clust * math.lgamma(dirichlet_alpha)
                + float((alpha_k - dirichlet_alpha) @ log_pi)
            )
            elbo -= kl + n_clust * n_samp * math.log(n_grid)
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

    active_raw = sorted({int(c) for c in hard_cluster}, key=lambda k: -float(cluster_mean_ccf[k].mean()))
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
    merged_gamma = np.zeros((n_groups, n_final), dtype=np.float64)
    obs_weight = observed if weights is None else observed * weights
    pooled = np.zeros((n_final, n_samp, n_grid))
    for k in range(n_clust):
        target = canonical_map.get(k)
        if target is None and n_final > 0:
            dists = [float(np.max(np.abs(cluster_mean_ccf[k] - cluster_mean_ccf[rep]))) for rep in canonical_reps]
            best_rep = int(np.argmin(dists))
            if dists[best_rep] < 0.05:
                target = best_rep
        if target is not None:
            merged_gamma[:, target] += best_gamma[:, k]
            mass = best_gamma[:, k] @ obs_weight
            pooled[target] += mass[:, None] * best_theta[k]
    total_mass = pooled.sum(axis=2, keepdims=True)
    pooled = np.divide(pooled, total_mass, out=np.full_like(pooled, 1 / n_grid), where=total_mass > 0)
    cluster_mean_ccf = pooled @ grid_1d
    cluster_std_ccf = np.sqrt(np.maximum(0, pooled @ (grid_1d**2) - cluster_mean_ccf**2))
    row_sums = np.sum(merged_gamma, axis=1, keepdims=True)
    merged_gamma = np.where(row_sums > 0.0, merged_gamma / np.maximum(row_sums, 1e-12), 1.0 / max(1, n_final))

    variants: list[ClonalityVariantFit] = []
    assignments = merged_gamma.argmax(axis=1).tolist()
    means = [[round(float(x), 4) for x in row] for row in cluster_mean_ccf]
    stds = [[round(float(x), 4) for x in row] for row in cluster_std_ccf]
    probabilities = [round(min(1.0, float(prob)), 4) for prob in merged_gamma.max(axis=1)]
    # Only the output needs per-mutation records. Cluster statistics above
    # stay on the compact set of likelihood rows throughout the fit.
    indices = range(n_mut) if inverse is None else inverse.tolist()
    for mid, i in zip(mut_ids, indices, strict=True):
        k = assignments[i]
        for j, sid in enumerate(sample_ids):
            if observed[i, j]:
                variants.append(
                    ClonalityVariantFit(
                        mid,
                        sid,
                        k,
                        means[k][j],
                        stds[k][j],
                        probabilities[i],
                        mid in coding_ids,
                    )
                )

    coding_inc = len(coding_ids)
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
    if sub_backend == "metal":
        health["warnings"].append("Metal lacks float64 for clonality. Used NumPy.")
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
        "mutation_id\tsample_id\tcluster_id\tcellular_prevalence\tcellular_prevalence_std\tcluster_assignment_prob\tdna_ccf\tsource_tool"
    ]
    for v in result.variants:
        lines.append(
            f"{v.mutation_id}\t{v.sample_id}\t{v.cluster_id}\t"
            f"{v.cellular_prevalence:.4f}\t{v.cellular_prevalence_std:.4f}\t{v.cluster_assignment_prob:.4f}\t{v.cellular_prevalence:.4f}\tflyby"
        )
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out
