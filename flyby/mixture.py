"""Directional DNA mixture evidence conditional on a separate normal fingerprint."""

from __future__ import annotations

from math import lgamma

import numpy as np

from .models import Variant

# Profile a nuisance background error in both the null and mixture models.
_FRACTIONS = np.arange(31) / 100
_ERRORS = np.array([0.0001, 0.001, 0.003, 0.005, 0.01, 0.015, 0.02, 0.03])


def _profile(n: np.ndarray, k: np.ndarray, freq: np.ndarray) -> np.ndarray:
    """Log likelihood for each mixture fraction and error rate, with an outlier component."""
    # Limit the influence of deep markers. Use the same effective binomial
    # coefficients for the genotype terms and the flat outlier comparison.
    log_choose = np.array([lgamma(d + 1) - lgamma(a + 1) - lgamma(d - a + 1) for d, a in zip(n, k, strict=True)])
    # A coarse error grid alone can turn an off-grid sequencing error rate
    # into a false mixture signal. Also fit a constant rate to these counts,
    # downweighting outliers under the same flat component as the grid.
    null = np.clip(k.sum() / n.sum(), 1e-6, 0.5)
    for _ in range(6):
        mass = 0.99 * np.exp(log_choose + k * np.log(null) + (n - k) * np.log1p(-null))
        weight = mass / (mass + 0.01 / (n + 1))
        null = np.clip((weight @ k) / max(1.0, weight @ n), 1e-6, 0.5)
    error = np.append(_ERRORS, null)[None, :, None]
    mixed = _FRACTIONS[:, None, None] * (1 - 2 * error)
    # Integrate over 0, 1 and 2 discordant copies in a single unrelated
    # contributor. Avoid allocating a sites x grid x genotype tensor.
    prob = np.zeros((len(_FRACTIONS), error.size, len(n)))
    for copies, prior in enumerate(((1 - freq) ** 2, 2 * freq * (1 - freq), freq**2)):
        p = error + mixed * (copies / 2)
        prob += prior * np.exp(log_choose + k * np.log(p) + (n - k) * np.log1p(-p))
    return np.log(0.99 * prob + 0.01 / (n + 1)).sum(axis=2)


def estimate_mixture(sites: list[Variant], af: np.ndarray, normal: np.ndarray, target: np.ndarray) -> dict:
    """Screen for unrelated DNA in target, assuming a clean, same-source normal."""
    depth, alt = normal.T
    n, observed = target.T
    usable = (depth >= 20) & (np.minimum(alt, depth - alt) <= 0.02 * depth) & (n >= 20)
    anchor_alt = alt[usable] > depth[usable] / 2
    chrom = np.array([v.chrom for v, use in zip(sites, usable, strict=True) if use])
    summary: dict = dict(
        status="insufficient",
        sites=len(chrom),
        chromosomes=len(set(chrom)),
        fraction=None,
        support_range=None,
        log10_gain=None,
    )
    if len(chrom) < 50 or summary["chromosomes"] < 4 or min(anchor_alt.sum(), (~anchor_alt).sum()) < 5:
        return summary
    n, observed = n[usable], observed[usable]
    k = np.where(anchor_alt, n - observed, observed)
    freq = np.where(anchor_alt, 1 - af[usable], af[usable])
    effective = np.minimum(n, 100)
    grid = _profile(effective, k * (effective / n), freq)
    profile = grid.max(axis=1)
    best = int(np.argmax(profile))
    gain = float((profile[best] - profile[0]) / np.log(10))
    support = _FRACTIONS[profile >= profile[best] - np.log(10)]
    # Require recurrent observations across chromosomes before flagging a
    # mixture. Do not interpret a fit at the upper bound as a point estimate.
    recurrent = (k >= 3) & (k <= 0.4 * n)
    signal = gain >= 3 and len(set(chrom[recurrent])) >= 3
    interior = signal and best < len(_FRACTIONS) - 1
    status = "no_clear_signal"
    if signal:
        status = "possible_mixture" if interior else "at_upper_limit"
    return dict(
        summary,
        status=status,
        fraction=float(_FRACTIONS[best]) if interior else None,
        support_range=[float(support[0]), float(support[-1])] if interior else None,
        log10_gain=round(gain, 4),
        discordant_reads=int(k.sum()),
        depth=int(n.sum()),
        recurrent_sites=int(recurrent.sum()),
    )


def screen_pair(pair, runs, roles, evidence, sites, af):
    """Only independent, compatible DNA with a normal anchor supports the calculation."""
    left, right = pair["left"], pair["right"]
    if pair["shared_material"] in ("library", "extraction", "aliquot"):
        return []
    if "RNA" in (runs[left]["assay"], runs[right]["assay"]):
        return []
    if pair["status"] not in ("match", "review") or "relative_model_favored" in pair["flags"]:
        return []
    results = []
    for anchor, target in ((left, right), (right, left)):
        if roles[runs[anchor]["specimen"]] != "normal":
            continue
        estimate = estimate_mixture(sites, af, evidence[anchor], evidence[target])
        results.append(dict(anchor=anchor, target=target, **estimate))
    return results
