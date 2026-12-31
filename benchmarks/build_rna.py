"""Reproduce the compact RNA reference from local public expression tables.

No sample identifiers or individual profiles go into the package. See docs/rna-validation.md.
"""

import argparse
import json
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from pirlygenes.load_dataset import get_data

from flyby.references import _HPA, _background_source, _cohorts_source, _families_source

# Exclude both demos and all lines from the same contributors, even in the final fit.
DEMO = {"ACH-000699", "ACH-000644"}


def models(directory, registry, markers, source):
    meta = (
        pd.read_csv(registry)
        .merge(
            pd.read_csv(directory / "depmap_model_metadata/24Q4/Model.csv", usecols=["ModelID", "PatientID"]),
            left_on="depmap_model_id",
            right_on="ModelID",
            validate="many_to_one",
        )
        .set_index("model_id")
    )
    assert meta.index.is_unique
    meta = meta.dropna(subset=["PatientID", "oncotree_lineage", "cancer_code"])
    excluded = meta.loc[meta.ModelID.isin(DEMO), "PatientID"]
    assert meta.ModelID.isin(DEMO).sum() == len(DEMO)
    meta = meta[~meta.PatientID.isin(excluded)]
    path = source or directory / "hpa_cell_line_rna/v23/rna_celline.tsv"
    # The TSV is about a gigabyte. Stream batches into a bounded numeric matrix.
    symbols = sorted(markers)
    lines = {s: i for i, s in enumerate(meta.index)}
    genes = {s: i for i, s in enumerate(symbols)}
    values = np.zeros((len(lines), len(genes)), dtype=np.float32)
    seen = np.zeros(len(lines), dtype=bool)
    for batch in pd.read_csv(
        path, sep="\t", keep_default_na=False, chunksize=250000, usecols=["Cell line", "Gene name", "TPM"]
    ):
        i, j = batch["Cell line"].map(lines), batch["Gene name"].map(genes)
        keep = i.notna() & j.notna()
        rows, cols = i[keep].to_numpy(int), j[keep].to_numpy(int)
        np.maximum.at(values, (rows, cols), batch.TPM[keep].to_numpy(float))
        seen[rows] = True
    data = pd.DataFrame(values[seen], index=meta.index[seen], columns=symbols)
    return meta.loc[data.index], data


def ridge(x, y):
    mean = x.mean(axis=0)
    z = x - mean
    weights = np.linalg.solve(z.T @ z + 500 * np.eye(z.shape[1]), z.T @ y)
    return weights, y.mean(0) - mean @ weights


def content_weights(tumor, high, healthy):
    peak = healthy.max(0)
    selected = (peak >= 30) & (peak > 4 * high)
    # Limit leverage of highly expressed genes in any one background.
    weight = np.where(selected, np.minimum(1, 2000 / np.maximum(peak, 1)), 0.0)
    low, high = np.median(tumor @ weight), np.median(healthy @ weight)
    return weight / (low - high), high / (high - low)


def fit(meta, data, genes, signatures):
    lineage = meta.oncotree_lineage
    common = lineage.map(lineage.value_counts()) >= 10
    y = pd.get_dummies(lineage[common]).astype(float)
    labels = y.columns.to_numpy(dtype=str)
    x = np.log2(1 + data.loc[common, genes].to_numpy(float))
    donors = meta.PatientID.map(lambda s: int(sha256(s.encode()).hexdigest(), 16) % 5)
    folds = donors[common].to_numpy()
    pred = np.zeros_like(y.values)
    for f in range(5):
        w, bias = ridge(x[folds != f], y.values[folds != f])
        pred[folds == f] = x[folds == f] @ w + bias
    order = np.argsort(-pred, axis=1)
    correct = labels[order] == lineage[common].to_numpy()[:, None]
    print(
        "Lineage donors, lines, top-1 and top-3",
        meta[common].PatientID.nunique(),
        len(x),
        int(correct[:, 0].sum()),
        int(correct[:, :3].any(1).sum()),
    )
    w, bias = ridge(x, y.values)
    allowed = ~lineage.isin(["Myeloid", "Lymphoid", "Soft Tissue", "Bone"])
    tumor = data.loc[allowed, signatures].to_numpy()
    healthy = get_data("hpa-cell-type-expression").dropna(subset=["Symbol"])
    healthy = healthy.set_index(healthy.Symbol.str.upper())
    columns = [s for group in _HPA.values() for s in group]
    healthy = healthy[~healthy.index.duplicated()][columns]
    normals = (healthy / healthy.sum() * 1e6).loc[signatures].to_numpy().T
    # Held-out cell lines and one held-out cell type per mixture. Each
    # background subtype is left out of training in turn.
    errors = []
    folds = donors[allowed].to_numpy()
    for f in range(5):
        training = tumor[folds != f]
        high = np.quantile(training, 0.95, axis=0)
        for i, normal in enumerate(normals):
            weight, offset = content_weights(training, high, np.delete(normals, i, axis=0))
            pure = tumor[folds == f] @ weight
            for p in (0, 0.25, 0.5, 0.75, 1):
                errors.extend(np.abs(np.clip(p * pure + (1 - p) * (normal @ weight) + offset, 0, 1) - p))
    error = float(np.quantile(errors, 0.9))
    print(
        "Content lines, backgrounds, mixtures, MAE, P90", len(tumor), len(normals), len(errors), np.mean(errors), error
    )
    coefficient, offset = content_weights(tumor, np.quantile(tumor, 0.95, axis=0), normals)
    selected = coefficient != 0
    return dict(
        labels=labels,
        weights=w,
        bias=bias,
        signatures=np.asarray(signatures)[selected],
        content=coefficient[selected],
        offset=offset,
        error=error,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("sources", type=Path)
    parser.add_argument("registry", type=Path)
    args = parser.parse_args()
    genes, codes, center, refs = _cohorts_source()
    bg_genes, templates, masks = _background_source()
    meta, data = models(args.sources, args.registry, set(genes + bg_genes), None)
    model = fit(meta, data, genes, bg_genes)
    np.savez_compressed(
        "flyby/data/rna.npz",
        genes=np.asarray(genes),
        codes=np.asarray(codes),
        center=center,
        refs=refs,
        bg_genes=np.asarray(bg_genes),
        templates=templates,
        masks=masks,
        families=json.dumps(_families_source(), sort_keys=True),
        pirlygenes=version("pirlygenes"),
        **model,
    )


if __name__ == "__main__":
    main()
