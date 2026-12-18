import os

import numpy as np
import pandas as pd
import pytest

import riskfolio.src.ParamsEstimation as pe

PRICES = pd.read_csv(
    os.path.join(os.path.dirname(__file__), "stock_prices.csv"),
    index_col=0,
    parse_dates=True,
)
RETURNS = PRICES.pct_change().dropna()


def raw_js_intensity(X):
    T, n = X.shape
    m = X.mean().to_numpy()
    ev = np.linalg.eigvalsh(np.cov(X, rowvar=False))
    return (n * ev.mean() - 2 * ev.max()) / T / np.sum((m - m.mean()) ** 2)


@pytest.mark.parametrize(
    "start, n_assets, expected_intensity, raw_sign",
    [
        # 3 assets: n * mean(eig) < 2 * max(eig), raw intensity is about -298.
        (378, 3, 0.0, -1),
        # 5 assets: raw intensity is about 4.16, past the target.
        (756, 5, 1.0, 1),
    ],
)
def test_james_stein_intensity_is_clipped(
    start, n_assets, expected_intensity, raw_sign
):
    X = RETURNS.iloc[start : start + 60, :n_assets]
    raw = raw_js_intensity(X)
    assert np.sign(raw) == raw_sign and not 0 <= raw <= 1

    m = X.mean().to_numpy()
    expected = (1 - expected_intensity) * m + expected_intensity * m.mean()
    mu = pe.mean_vector(X, method="JS", target="b1")
    np.testing.assert_allclose(mu.to_numpy().ravel(), expected, rtol=1e-12)


def test_james_stein_unchanged_inside_unit_interval():
    X = RETURNS.iloc[:252, :8]
    a = raw_js_intensity(X)
    assert 0 < a < 1

    m = X.mean().to_numpy()
    expected = (1 - a) * m + a * m.mean()
    mu = pe.mean_vector(X, method="JS", target="b1")
    np.testing.assert_allclose(mu.to_numpy().ravel(), expected, rtol=1e-12)


@pytest.mark.parametrize("target", ["b1", "b2", "b3"])
@pytest.mark.parametrize("start, n_assets", [(378, 3), (756, 5), (0, 11)])
def test_james_stein_stays_between_sample_mean_and_target(target, start, n_assets):
    X = RETURNS.iloc[start : start + 60, :n_assets]
    m = X.mean().to_numpy()
    mu = pe.mean_vector(X, method="JS", target=target).to_numpy().ravel()
    # mu = (1 - a) * m + a * b with a constant target b, so the spread between
    # any two assets shrinks by the same factor 1 - a, with a in [0, 1].
    i, j = np.argmax(m), np.argmin(m)
    a = 1 - (mu[i] - mu[j]) / (m[i] - m[j])
    np.testing.assert_allclose(mu - mu.mean(), (1 - a) * (m - m.mean()), atol=1e-15)
    assert -1e-12 <= a <= 1 + 1e-12


def test_james_stein_equal_means_is_finite():
    X = pd.DataFrame(
        np.random.default_rng(0).normal(0, 0.01, (100, 4)), columns=list("ABCD")
    )
    X = X - X.mean() + 0.001
    mu = pe.mean_vector(X, method="JS", target="b1")
    np.testing.assert_allclose(mu.to_numpy().ravel(), np.full(4, 0.001), rtol=1e-12)
