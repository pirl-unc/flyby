"""Stress-test cohort retrieval on perturbed versions of its own reference profiles.

This is a reproducible implementation check, not independent validation.
Run with the Pirlygenes data bundle already cached.
"""

from collections import Counter
from importlib.metadata import version
from time import perf_counter

import numpy as np
from pyarrow.parquet import ParquetFile

from flyby.references import _background, _cohorts, _local_path, compare_cohorts


def main():
    genes, codes, _, _ = _cohorts()
    background_genes, templates, _ = _background()
    background = dict(zip(background_genes, templates, strict=True))
    rng = np.random.default_rng(5)
    with ParquetFile(_local_path("cohort-expression-matrices/tpm.parquet")) as parquet:
        frame = parquet.read(use_threads=False).to_pandas(use_threads=False)
    frame = frame[frame.Symbol.str.upper().isin(genes)].set_index("Symbol")
    frame.index = frame.index.str.upper()
    samples = []
    for code in codes:
        expr = {}
        for gene, tpm in frame[code].dropna().items():
            if rng.random() < 0.25:
                continue
            immune, stromal = background.get(gene, (0, 0))
            expr[gene] = float(0.75 * tpm + 0.15 * immune + 0.10 * stromal)
        samples.append(expr)

    start = perf_counter()
    results = [compare_cohorts(tpm) for tpm in samples]
    print(f"Pirlygenes {version('pirlygenes')}, {len(samples)} rankings in {perf_counter() - start:.3f} s")
    for k in (1, 5):
        count = sum(
            code in {r["cohort"] for r in result["matches"][:k]} for code, result in zip(codes, results, strict=True)
        )
        print(f"Top {k} recovery {count}/{len(samples)}")
    print(dict(Counter(result["status"] for result in results)))


if __name__ == "__main__":
    main()
