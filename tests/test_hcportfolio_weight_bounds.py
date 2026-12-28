import os

import numpy as np
import pandas as pd
import pytest

import riskfolio as rp

MODELS = ["HRP", "HERC", "NCO"]


@pytest.fixture(scope="module")
def sample_returns():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "stock_prices.csv")
    prices = pd.read_csv(path, index_col=0)
    return prices.pct_change().dropna().iloc[-200:]


def _assert_valid_weights(weights, lower_bound, upper_bound, tol=1e-12):
    assert weights is not None
    assert weights.columns.tolist() == ["weights"]
    w = weights["weights"]
    assert np.all(np.isfinite(w.to_numpy()))
    assert w.sum() == pytest.approx(1.0, abs=tol)
    assert np.all(w.to_numpy() >= lower_bound.loc[w.index].to_numpy() - tol)
    assert np.all(w.to_numpy() <= upper_bound.loc[w.index].to_numpy() + tol)


@pytest.mark.parametrize("model", MODELS)
def test_w_min_only_scalar_renormalizes(sample_returns, model):
    unconstrained = rp.HCPortfolio(returns=sample_returns).optimization(
        model=model, rm="MV"
    )["weights"]
    w_min = 0.05
    assert (unconstrained < w_min).any()

    port = rp.HCPortfolio(returns=sample_returns, w_min=w_min)
    weights = port.optimization(model=model, rm="MV")

    lower = pd.Series(w_min, index=sample_returns.columns)
    upper = pd.Series(1.0, index=sample_returns.columns)
    _assert_valid_weights(weights, lower, upper)


@pytest.mark.parametrize("model", MODELS)
def test_w_min_only_series_cascading_renormalizes(sample_returns, model):
    assets = sample_returns.columns.tolist()
    # Asymmetric lower bounds (sum = 0.75) that force cascading downward redistribution.
    w_min = pd.Series(
        [0.12, 0.10, 0.09, 0.08, 0.07, 0.07, 0.06, 0.05, 0.05, 0.04, 0.02],
        index=assets,
    )
    port = rp.HCPortfolio(returns=sample_returns, w_min=w_min)
    weights = port.optimization(model=model, rm="MV")

    upper = pd.Series(1.0, index=assets)
    _assert_valid_weights(weights, w_min, upper)


@pytest.mark.parametrize("model", MODELS)
def test_w_max_only_scalar_and_tight_renormalizes(sample_returns, model):
    assets = sample_returns.columns.tolist()
    for w_max in [0.15, 0.10]:
        port = rp.HCPortfolio(returns=sample_returns, w_max=w_max)
        weights = port.optimization(model=model, rm="MV")

        lower = pd.Series(0.0, index=assets)
        upper = pd.Series(w_max, index=assets)
        _assert_valid_weights(weights, lower, upper)


@pytest.mark.parametrize("model", MODELS)
def test_w_max_only_series_renormalizes(sample_returns, model):
    assets = sample_returns.columns.tolist()
    w_max = pd.Series(
        [0.12, 0.11, 0.10, 0.10, 0.09, 0.09, 0.11, 0.10, 0.08, 0.09, 0.11],
        index=assets,
    )
    port = rp.HCPortfolio(returns=sample_returns, w_max=w_max)
    weights = port.optimization(model=model, rm="MV")

    lower = pd.Series(0.0, index=assets)
    _assert_valid_weights(weights, lower, w_max)


@pytest.mark.parametrize("model", MODELS)
def test_combined_w_min_and_w_max_scalar_renormalizes(sample_returns, model):
    assets = sample_returns.columns.tolist()
    w_min, w_max = 0.05, 0.15
    port = rp.HCPortfolio(returns=sample_returns, w_min=w_min, w_max=w_max)
    weights = port.optimization(model=model, rm="MV")

    lower = pd.Series(w_min, index=assets)
    upper = pd.Series(w_max, index=assets)
    _assert_valid_weights(weights, lower, upper)


@pytest.mark.parametrize("model", MODELS)
def test_combined_w_min_and_w_max_series_with_pinned_asset(sample_returns, model):
    assets = sample_returns.columns.tolist()
    w_min = pd.Series(
        [0.10, 0.08, 0.07, 0.06, 0.05, 0.05, 0.04, 0.04, 0.03, 0.03, 0.02],
        index=assets,
    )
    w_max = pd.Series(
        [0.10, 0.14, 0.14, 0.12, 0.12, 0.11, 0.11, 0.10, 0.10, 0.10, 0.10],
        index=assets,
    )
    port = rp.HCPortfolio(returns=sample_returns, w_min=w_min, w_max=w_max)
    weights = port.optimization(model=model, rm="MV")

    _assert_valid_weights(weights, w_min, w_max)
    assert weights.loc[assets[0], "weights"] == pytest.approx(0.10, abs=1e-12)


@pytest.mark.parametrize("model", MODELS)
def test_exact_sum_bounds_converge(sample_returns, model):
    assets = sample_returns.columns.tolist()
    exact_min = pd.Series(
        [0.12, 0.11, 0.10, 0.10, 0.09, 0.09, 0.09, 0.08, 0.08, 0.07, 0.07],
        index=assets,
    )
    assert exact_min.sum() == pytest.approx(1.0)

    port_min = rp.HCPortfolio(returns=sample_returns, w_min=exact_min)
    w_from_min = port_min.optimization(model=model, rm="MV")
    np.testing.assert_allclose(
        w_from_min["weights"].to_numpy(), exact_min.to_numpy(), atol=1e-12
    )

    port_max = rp.HCPortfolio(returns=sample_returns, w_max=exact_min)
    w_from_max = port_max.optimization(model=model, rm="MV")
    np.testing.assert_allclose(
        w_from_max["weights"].to_numpy(), exact_min.to_numpy(), atol=1e-12
    )


def test_zero_weight_adjustable_assets_absorb_positive_delta_without_nan(
    sample_returns, monkeypatch
):
    returns = sample_returns.iloc[:, :3]
    assets = returns.columns.tolist()
    port = rp.HCPortfolio(
        returns=returns,
        w_max=pd.Series([0.5, 0.5, 0.4], index=assets),
    )
    monkeypatch.setattr(
        port,
        "_recursive_bisection",
        lambda *args, **kwargs: pd.Series([0.0, 0.0, 1.0], index=assets),
    )

    weights = port.optimization(model="HRP", rm="MV")

    lower = pd.Series(0.0, index=assets)
    upper = pd.Series([0.5, 0.5, 0.4], index=assets)
    _assert_valid_weights(weights, lower, upper)
    np.testing.assert_allclose(
        weights["weights"].to_numpy(), [0.3, 0.3, 0.4], atol=1e-12
    )


def test_infeasible_w_min_terminates_cleanly_without_nan(sample_returns):
    # Sum of lower bounds > 1 is infeasible; loop must terminate cleanly.
    w_min = 0.15
    port = rp.HCPortfolio(returns=sample_returns, w_min=w_min)
    weights = port.optimization(model="HRP", rm="MV")

    w = weights["weights"].to_numpy()
    assert np.all(np.isfinite(w))
    np.testing.assert_allclose(w, w_min, atol=1e-12)
