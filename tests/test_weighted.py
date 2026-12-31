"""Compare grouped CAVI against the explicit, ungrouped likelihood matrix."""

import pytest

from flyby import clonality
from flyby.models import ClonalityRow


@pytest.mark.parametrize("density", ["binomial", "beta-binomial"])
@pytest.mark.parametrize("backend", ["numpy", "auto"])
def test_grouped_likelihood_preserves_every_assignment(density, backend, monkeypatch):
    rows = [
        ClonalityRow(
            str(i),
            "sample",
            40 - i % 3,
            20 if i % 2 else 4,
            1 if i % 13 == 0 else 2,
            1 + (i % 3),
            1,
            0.8 if i % 7 else 0.65,
            i % 4 == 1,
        )
        for i in range(350)
    ]
    opts = dict(num_grid_points=35, num_clusters=4, num_restarts=3, seed=54, density=density, backend=backend)
    grouped = clonality.fit_clonality(rows, **opts)
    monkeypatch.setattr(clonality, "_likelihood_groups", lambda ids, *_: (ids, None))
    reference = clonality.fit_clonality(rows, **opts)
    assert grouped.variants == reference.variants
    assert len(grouped.variants) == len(rows)
    assert grouped.elbo == pytest.approx(reference.elbo, abs=1e-4)
    assert grouped.iterations == reference.iterations
    assert grouped.converged == reference.converged
    assert grouped.coding_variants_included == reference.coding_variants_included


def test_large_sparse_multi_sample_rows_are_not_collapsed():
    rows = [ClonalityRow(str(i), "a", 30, 10, 2, 1, 1, 0.8) for i in range(150)]
    rows.append(ClonalityRow("42", "b", 20, 20, 2, 2, 0, 0.6))
    result = clonality.fit_clonality(rows, num_clusters=2, num_restarts=1, backend="numpy")
    assert [(v.mutation_id, v.sample_id) for v in result.variants if v.sample_id == "b"] == [("42", "b")]
    assert len(result.variants) == 151
    with pytest.raises(ValueError, match="Duplicate"):
        clonality.fit_clonality(rows + rows[:1], backend="numpy")
    with pytest.raises(ValueError, match="Invalid"):
        clonality.fit_clonality(rows, precision=float("nan"))


def test_weighted_fit_keeps_flags_per_allele_and_detects_single_sample_duplicates():
    rows = [ClonalityRow(str(i), "primary", 28, 12, 2, 1, 1, 0.8, i % 2 == 0) for i in range(256)]
    result = clonality.fit_clonality(rows, num_clusters=2, num_restarts=1, backend="numpy")
    assert len(result.variants) == 256
    assert result.coding_variants_included == 128
    assert all(v.is_coding == (int(v.mutation_id) % 2 == 0) for v in result.variants)
    with pytest.raises(ValueError, match="Duplicate"):
        clonality.fit_clonality(rows + rows[:1], backend="numpy")


def test_sparse_high_copy_fit_matches_numpy_with_missing_samples():
    rows = [
        ClonalityRow(f"m{i:03d}", sample, 45, 4 + i % 20, 2, 18 if i == 0 else 2, 1, 0.75)
        for i in range(150)
        for sample in ("one", "two")
        if sample == "one" or i % 7 == 0
    ]
    kwargs = dict(num_clusters=3, num_grid_points=45, num_restarts=2, seed=20)
    expected = clonality.fit_clonality(rows, backend="numpy", **kwargs)
    actual = clonality.fit_clonality(rows[::-1], backend="auto", **kwargs)
    assert actual.variants == expected.variants
    assert actual.elbo == pytest.approx(expected.elbo, rel=1e-9, abs=1e-4)
    assert actual.fit_health == expected.fit_health
    assert len(actual.variants) == len(rows)
