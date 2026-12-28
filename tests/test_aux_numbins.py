import numpy as np
import pytest

import riskfolio.src.AuxFunctions as af


@pytest.mark.parametrize("n_samples", [10, 100, 1000])
def test_numbins_univariate(n_samples):
    z = (8 + 324 * n_samples + 12 * (36 * n_samples + 729 * n_samples**2) ** 0.5) ** (
        1 / 3
    )
    expected = np.int32(np.round(z / 6 + 2 / (3 * z) + 1 / 3))

    result = af.numBins(n_samples)
    assert isinstance(result, np.int32)
    assert result == expected
    assert af.numBins(n_samples, None) == expected


@pytest.mark.parametrize("corr", [0.0, 0.5, -0.5])
@pytest.mark.parametrize("n_samples", [10, 100, 1000])
def test_numbins_bivariate_interior_corr(n_samples, corr):
    expected = np.int32(
        np.round(2**-0.5 * (1 + (1 + 24 * n_samples / (1 - corr**2)) ** 0.5) ** 0.5)
    )
    result = af.numBins(n_samples, corr)
    assert isinstance(result, np.int32)
    assert result == expected
    assert result == af.numBins(n_samples, -corr)


@pytest.mark.parametrize(
    "corr",
    [
        1.0,
        -1.0,
        1,
        -1,
        np.float64(1.0),
        np.float64(-1.0),
        1.0 - 1e-12,
        -(1.0 - 1e-12),
        1.0 - 1e-15,
        -(1.0 - 1e-15),
        1.0 + 1e-15,
        -(1.0 + 1e-15),
    ],
)
@pytest.mark.parametrize("n_samples", [10, 100, 1000])
def test_numbins_unit_and_near_unit_corr_falls_back_to_univariate(n_samples, corr):
    univariate = af.numBins(n_samples, None)
    result = af.numBins(n_samples, corr)
    assert isinstance(result, np.int32)
    assert result == univariate


@pytest.mark.parametrize(
    "corr",
    [0.9999, -0.9999, 1.0 - 1e-6, -(1.0 - 1e-6), 1.0 - 1e-11, -(1.0 - 1e-11)],
)
def test_numbins_high_corr_below_threshold_uses_bivariate_formula(corr):
    n_samples = 100
    expected = np.int32(
        np.round(2**-0.5 * (1 + (1 + 24 * n_samples / (1 - corr**2)) ** 0.5) ** 0.5)
    )
    result = af.numBins(n_samples, corr)
    assert isinstance(result, np.int32)
    assert result == expected
    assert result > 0


@pytest.mark.parametrize(
    "bad_corr",
    [1.0 + 1e-9, -(1.0 + 1e-9), 1.5, -2.0, np.nan, np.inf, -np.inf],
)
def test_numbins_rejects_invalid_corr(bad_corr):
    with pytest.raises(ValueError, match="corr must be a finite value"):
        af.numBins(100, bad_corr)


def test_information_matrix_hgr_handles_perfect_correlations():
    rng = np.random.default_rng(42)
    x = rng.normal(0.0, 0.01, size=200)
    X = np.column_stack([x, 2.0 * x, -x])

    mi = af.mutual_info_matrix(X, bins_info="HGR", normalize=True)
    vi = af.var_info_matrix(X, bins_info="HGR", normalize=True)

    assert np.all(np.isfinite(mi))
    assert np.all(np.isfinite(vi))
    np.testing.assert_allclose(np.diag(mi), 1.0)
    np.testing.assert_allclose(np.diag(vi), 0.0, atol=1e-12)
