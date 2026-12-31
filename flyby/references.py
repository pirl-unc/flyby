"""Compact offline RNA references and their reproducible source transforms."""

from __future__ import annotations

import csv
import importlib
from collections.abc import Mapping
from functools import lru_cache
from importlib.util import find_spec
from pathlib import Path
from typing import Any

import numpy as np


def _local_path(name: str) -> Path:
    pg = importlib.import_module("pirlygenes.load_dataset")
    for root in pg.data_roots():
        if (path := root / name).is_file():
            return path
    raise FileNotFoundError(f"Pirlygenes local data missing {name}")


@lru_cache(maxsize=1)
def _cohorts_source() -> tuple[list[str], list[str], np.ndarray, np.ndarray]:
    """Keep just the marker rows, in the original TPM space, not the whole transcriptome."""
    pg = importlib.import_module("pirlygenes.load_dataset")
    parquet = importlib.import_module("pyarrow.parquet")
    markers: set[str] = set()
    for name in (
        "lineage-genes",
        "cancer-lineage-panels",
        "cancer-compartment-panels",
        "cancer-family-panels",
        "cancer-supertype-panels",
    ):
        markers.update(pg.get_data(name)["Symbol"].str.upper())
    path = _local_path("cohort-expression-matrices/tpm.parquet")
    with parquet.ParquetFile(path) as reader:
        # Filter each chunk before pandas conversion. Do not load the other normalizations.
        chunks = []
        for batch in reader.iter_batches(batch_size=8192, use_threads=False):
            symbols = batch.column("Symbol").to_pylist()
            mask = [bool(s) and s.upper() in markers for s in symbols]
            if any(mask):
                chunks.append(batch.filter(mask).to_pandas(use_threads=False))
    if not chunks:
        raise ValueError("No lineage markers in cohort matrix")
    frame = importlib.import_module("pandas").concat(chunks)
    frame["Symbol"] = frame["Symbol"].str.upper()
    frame = frame.drop(columns="Ensembl_Gene_ID").groupby("Symbol").max()
    x = frame.to_numpy(dtype=float)
    valid = np.isfinite(x) & (x >= 0)
    keep = valid.mean(axis=1) >= 0.8
    if not keep.any():
        raise ValueError("Insufficient shared cohort markers")
    values = np.log2(1 + np.where(valid[keep], x[keep], np.nan))
    baseline = np.nanmedian(values, axis=1)
    return list(frame.index[keep]), list(frame.columns), baseline, np.maximum(values - baseline[:, None], 0)


def compare_cohorts(tpm: Mapping[str, float]) -> dict[str, Any]:
    """Rank cohort medians by cosine similarity of above-median marker expression."""
    genes, codes, baseline, refs = _cohorts()
    values = np.array([tpm.get(g, np.nan) for g in genes])
    observed = np.isfinite(values)
    n = int(observed.sum())
    result: dict[str, Any] = {
        "measured": n,
        "available": len(codes),
        "compared": 0,
        "status": "insufficient",
        "matches": [],
    }
    if n < 50 or np.ptp(values[observed]) <= 0:
        return result
    sample = np.maximum(np.log2(1 + values[observed]) - baseline[observed], 0)
    ref = refs[observed]
    valid = np.isfinite(ref)
    shared = valid.sum(axis=0)
    ref = np.where(valid, ref, 0)
    products = ref * sample[:, None]
    norms = np.sqrt((ref**2).sum(axis=0) * ((sample[:, None] ** 2) * valid).sum(axis=0))
    usable = (shared >= max(50, 0.8 * n)) & (norms > 0) & ((products > 0).sum(axis=0) >= 3)
    scores = np.divide(products.sum(axis=0), norms, out=np.zeros_like(norms), where=usable)
    result["compared"] = int(usable.sum())
    if result["compared"] < 2:
        return result
    names = np.asarray(genes)[observed]
    for j in np.argsort(-scores, kind="stable")[:5]:
        if usable[j]:
            top = np.argsort(-products[:, j], kind="stable")[:5]
            result["matches"].append(
                {
                    "cohort": str(codes[j]),
                    "similarity": round(float(scores[j]), 4),
                    "shared": int(shared[j]),
                    "support": names[top[products[top, j] > 0]].tolist(),
                }
            )
    first, second = result["matches"][:2]
    result["status"] = (
        "weak"
        if first["similarity"] < 0.6
        else "close"
        if first["similarity"] - second["similarity"] < 0.05
        else "leading"
    )
    return result


# HPA column names. Group related cell types before fitting the two broad components.
_HPA = {
    "immune": (
        "T-cells",
        "B-cells",
        "NK-cells",
        "Macrophages",
        "monocytes",
        "dendritic cells",
        "granulocytes",
        "Plasma cells",
    ),
    "stromal": ("Fibroblasts", "Endothelial cells", "Smooth muscle cells", "Adipocytes", "Mesothelial cells"),
}


@lru_cache(maxsize=1)
def _background_source() -> tuple[list[str], np.ndarray, np.ndarray]:
    pg = importlib.import_module("pirlygenes.load_dataset")
    _local_path("hpa-cell-type-expression.csv")
    frame = pg.get_data("hpa-cell-type-expression").dropna(subset=["Symbol"])
    frame = frame.set_index(frame["Symbol"].str.upper())
    frame = frame[~frame.index.duplicated()]
    signatures = pg.get_data("estimate-signatures")
    columns, masks = [], []
    for name, keys in _HPA.items():
        mean = frame[list(keys)].mean(axis=1).to_numpy(dtype=float)
        if not np.isfinite(mean).all() or mean.min() < 0 or mean.sum() <= 0:
            raise ValueError("Invalid HPA reference")
        columns.append(mean * (1e6 / mean.sum()))
        markers = signatures.loc[signatures["Category"].str.lower() == name, "Symbol"]
        masks.append(frame.index.isin(markers.str.upper()))
    return list(frame.index), np.column_stack(columns), np.column_stack(masks)


@lru_cache(maxsize=1)
def _families_source() -> dict[str, str]:
    # Read the small local OncoRef registry without importing its plotting stack.
    spec = find_spec("oncoref")
    if not spec or not spec.origin:
        return {}
    path = Path(spec.origin).parent / "data" / "cancer-type-registry.csv"
    if not path.is_file():
        return {}
    with path.open(encoding="utf-8") as stream:
        return {r["code"].upper(): r["family"] for r in csv.DictReader(stream)}


def _coefficients(matrix: np.ndarray, sample: np.ndarray) -> np.ndarray:
    """Exact nonnegative least squares for one or two independent columns."""
    fit, _, rank, _ = np.linalg.lstsq(matrix, sample, rcond=None)
    if rank < matrix.shape[1]:
        raise ValueError("Indistinguishable background templates")
    if np.all(fit >= 0):
        return fit
    # An optimum on the boundary lies on one of the two nonnegative axes.
    candidates = np.diag(np.maximum(0, (matrix.T @ sample) / (matrix**2).sum(axis=0)))
    errors = np.sum((matrix @ candidates - sample[:, None]) ** 2, axis=0)
    return candidates[:, int(np.argmin(errors))]


def background_fractions(
    tpm: Mapping[str, float], cancer_type: str | None, compartments: set[str], min_genes: int
) -> dict[str, Any]:
    """Estimate background RNA mass, protecting potential malignant lineages from subtraction."""
    genes, templates, markers = _background()
    values = np.array([tpm.get(g, np.nan) for g in genes])
    observed = np.isfinite(values)
    if observed.sum() < min_genes or not np.any(values[observed] > 0):
        raise ValueError("Too few genes matched the HPA reference or all matches were zero")
    family = _families().get(cancer_type.upper(), "") if cancer_type else ""
    protected = set()
    if family.startswith("heme-") or (not family and "HEMATOLYMPHOID" in compartments):
        protected.add("immune")
    if family in {"sarcoma", "renal-mesenchymal"} or (not family and "MESENCHYMAL" in compartments):
        protected.add("stromal")
    keys = [k for k in _HPA if k not in protected]
    if not keys:
        raise ValueError("Both backgrounds overlap potential tumor lineages")
    indices = [list(_HPA).index(k) for k in keys]
    signatures = markers[:, indices]
    if np.any(signatures[observed].sum(axis=0) < 10):
        raise ValueError("Too few measured immune or stromal markers")
    train = observed & signatures.any(axis=1)
    design = templates[:, indices]
    coef = _coefficients(design[train], values[train])
    # Attribute only measured RNA, clipping each gene at its observed abundance.
    components = design[observed] * coef
    modeled = components.sum(axis=1)
    scale = np.minimum(1.0, values[observed] / np.maximum(modeled, 1e-15))
    mass = (components * scale[:, None]).sum(axis=0) / sum(tpm.values())
    warnings = tuple(
        f"Skipped {key} subtraction because it may overlap the tumor lineage." for key in sorted(protected)
    )
    return {
        "background_fractions": dict(zip(keys, mass.tolist(), strict=True)),
        "residual_fraction": max(0.0, 1 - float(mass.sum())),
        "warnings": warnings,
    }


@lru_cache(maxsize=1)
def _bundle() -> dict[str, np.ndarray]:
    from importlib.resources import files

    with files("flyby").joinpath("data", "rna.npz").open("rb") as stream:
        with np.load(stream, allow_pickle=False) as bundle:
            return dict(bundle)


@lru_cache(maxsize=1)
def _cohorts() -> tuple[list[str], list[str], np.ndarray, np.ndarray]:
    data = _bundle()
    return data["genes"].tolist(), data["codes"].tolist(), data["center"], data["refs"]


@lru_cache(maxsize=1)
def _background() -> tuple[list[str], np.ndarray, np.ndarray]:
    data = _bundle()
    return data["bg_genes"].tolist(), data["templates"], data["masks"]


@lru_cache(maxsize=1)
def _families() -> dict[str, str]:
    import json

    return json.loads(str(_bundle()["families"]))


def cell_line_matches(tpm: Mapping[str, float]) -> list[dict[str, Any]]:
    """Rank broad DepMap lineages separately from tumor cohort similarities."""
    data = _bundle()
    genes = data["genes"]
    values = np.array([tpm.get(g, np.nan) for g in genes])
    observed = np.isfinite(values)
    # Positive-only transcriptome tables often omit true zeros. Do not apply
    # zero filling to small panels, where missing usually means unmeasured.
    if observed.mean() < 0.5 or (observed.mean() < 0.95 and len(tpm) < 10000):
        return []
    if np.count_nonzero(values > 0) < 50 or np.ptp(values[observed]) <= 0:
        return []
    terms = np.log2(1 + np.nan_to_num(values))[:, None] * data["weights"]
    scores = terms.sum(axis=0) + data["bias"]

    def support(j: int) -> list[str]:
        top = np.argsort(-terms[:, j], kind="stable")[:5]
        return genes[top[terms[top, j] > 0]].tolist()

    return [
        {
            "lineage": str(data["labels"][j]),
            "score": round(float(scores[j]), 4),
            "support": support(int(j)),
        }
        for j in np.argsort(-scores, kind="stable")[:3]
    ]


def rna_content(tpm: Mapping[str, float]) -> dict[str, Any]:
    """Interpolate a marker projection between solid cell lines and HPA backgrounds."""
    if len(tpm) < 10000 or not 850000 <= sum(tpm.values()) <= 1150000:
        return {}
    data = _bundle()
    values = np.array([tpm.get(g, np.nan) for g in data["signatures"]])
    if np.isfinite(values).mean() < 0.70 or np.ptp(values[np.isfinite(values)]) <= 0:
        return {}
    estimate = float(np.nan_to_num(values) @ data["content"] + data["offset"])
    error = float(data["error"])
    if not -error <= estimate <= 1 + error:
        return {"warnings": ("RNA marker total outside the range of the mixture references.",)}
    point = min(1.0, max(0.0, estimate))
    return {"estimate": point, "purity_range": (max(0.0, point - error), min(1.0, point + error))}
