import numpy as np
import pandas as pd
import pytest

import riskfolio.src.RiskFunctions as rk


@pytest.fixture
def multi_asset_returns():
    return np.array(
        [
            [0.01, -0.02, 0.03],
            [-0.01, 0.02, -0.01],
            [0.02, 0.01, 0.02],
            [-0.02, -0.01, 0.00],
        ]
    )


@pytest.mark.parametrize(
    "probs",
    [
        np.array([0.1, 0.2, 0.3, 0.4]),
        np.array([[0.1], [0.2], [0.3], [0.4]]),
        np.array([[0.1, 0.2, 0.3, 0.4]]),
    ],
    ids=["1d", "column", "row"],
)
@pytest.mark.parametrize("as_dataframe", [False, True], ids=["ndarray", "dataframe"])
def test_sharpe_multi_asset_with_probs_and_inferred_mu(
    multi_asset_returns, probs, as_dataframe
):
    w = np.array([[0.5], [0.3], [0.2]])
    rf = 0.001
    probs_1d = np.ravel(probs)
    returns = (
        pd.DataFrame(multi_asset_returns, columns=["A", "B", "C"])
        if as_dataframe
        else multi_asset_returns
    )

    result = rk.Sharpe(returns=returns, w=w, rf=rf, probs=probs)

    expected_mu = np.average(multi_asset_returns, axis=0, weights=probs_1d).reshape(
        1, -1
    )
    expected_ret = (expected_mu @ w).item()
    centered = multi_asset_returns - expected_mu
    expected_cov = centered.T @ (probs_1d[:, None] * centered)
    expected_risk = np.sqrt((w.T @ expected_cov @ w).item())
    expected = (expected_ret - rf) / expected_risk

    assert result == pytest.approx(expected, rel=1e-12)
    assert result == pytest.approx(
        rk.Sharpe(returns=returns, w=w, mu=expected_mu, rf=rf, probs=probs),
        rel=1e-12,
    )


@pytest.mark.parametrize("rm", ["MV", "MAD", "CVaR"])
def test_sharpe_multi_asset_with_probs_matches_explicit_mu(multi_asset_returns, rm):
    w = np.array([[0.4], [0.4], [0.2]])
    probs = np.array([0.15, 0.25, 0.35, 0.25])
    rf = 0.002
    expected_mu = np.average(multi_asset_returns, axis=0, weights=probs).reshape(1, -1)

    inferred = rk.Sharpe(returns=multi_asset_returns, w=w, rm=rm, rf=rf, probs=probs)
    explicit = rk.Sharpe(
        returns=multi_asset_returns,
        w=w,
        mu=expected_mu,
        rm=rm,
        rf=rf,
        probs=probs,
    )

    assert np.isfinite(inferred)
    assert inferred == pytest.approx(explicit, rel=1e-12)


@pytest.mark.parametrize("as_series", [False, True], ids=["ndarray", "series"])
def test_sharpe_single_asset_with_probs(multi_asset_returns, as_series):
    single = multi_asset_returns[:, [0]]
    probs = np.array([[0.1], [0.2], [0.3], [0.4]])
    rf = 0.001
    data = pd.Series(single.ravel(), name="A") if as_series else single

    result = rk.Sharpe(returns=data, rf=rf, probs=probs)

    probs_1d = probs.ravel()
    expected_mean = np.average(single.ravel(), weights=probs_1d)
    expected_std = np.sqrt(
        np.average((single.ravel() - expected_mean) ** 2, weights=probs_1d)
    )
    assert result == pytest.approx((expected_mean - rf) / expected_std, rel=1e-12)
