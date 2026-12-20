import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def returns():
    rng = np.random.default_rng(0)
    data = rng.standard_normal((500, 4)) * [0.01, 0.02, 0.03, 0.04]
    return pd.DataFrame(data, columns=list("ABCD"))


@pytest.mark.parametrize("model", ["HRP", "HERC", "HERC2", "NCO"])
@pytest.mark.parametrize(
    "floors, caps",
    [
        ([0.70, 0, 0, 0], [1, 0.05, 0.05, 0.05]),
        ([0.10, 0.30, 0.30, 0.30], [0.30, 0.50, 0.50, 0.50]),
    ],
)
def test_fully_invested_at_weight_bounds(returns, model, floors, caps):
    # Clipping alone leaves 85% or 120% invested, with no interior asset.
    lower = pd.Series(floors, index=returns.columns)
    upper = pd.Series(caps, index=returns.columns)
    port = rp.HCPortfolio(returns=returns, w_min=lower, w_max=upper)
    weights = port.optimization(model=model)["weights"]

    assert weights.sum() == pytest.approx(1.0, abs=1e-12)
    assert (weights >= lower).all()
    assert (weights <= upper).all()


def test_infeasible_minimum_weights(returns):
    port = rp.HCPortfolio(returns=returns, w_min=0.30)
    with pytest.raises(NameError, match="Sum of lower bounds"):
        port.optimization()


def test_infeasible_maximum_weights(returns):
    port = rp.HCPortfolio(returns=returns, w_max=0.20)
    with pytest.raises(NameError, match="Sum of upper bounds"):
        port.optimization()


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_fixed_weights_are_unchanged(returns, dtype):
    fixed = pd.Series([0.7, 0.1, 0.1, 0.1], index=returns.columns, dtype=dtype)
    port = rp.HCPortfolio(returns=returns, w_min=fixed, w_max=fixed)
    weights = port.optimization()["weights"]
    np.testing.assert_array_equal(weights, fixed)


def test_all_at_bounds_use_remaining_capacity(returns):
    lower = pd.Series([0, 0, 0.1, 0.2], index=returns.columns)
    upper = pd.Series([0.4, 0.15, 0.4, 0.7], index=returns.columns)
    weights = rp.HCPortfolio(returns=returns, w_min=lower, w_max=upper).optimization()

    # C and D can absorb 0.30 and 0.50, so they split the missing 0.15 in a 3:5 ratio.
    expected = [0.4, 0.15, 0.15625, 0.29375]
    np.testing.assert_allclose(weights["weights"], expected, rtol=0, atol=1e-12)


def test_free_assets_keep_relative_weights(returns):
    initial = rp.HCPortfolio(returns=returns).optimization()["weights"]
    caps = pd.Series([0.50, 1, 1, 1], index=returns.columns)
    weights = rp.HCPortfolio(returns=returns, w_max=caps).optimization()["weights"]

    free = initial.loc[["B", "C", "D"]]
    expected = 0.5 * free / free.sum()
    np.testing.assert_allclose(weights.loc[free.index], expected, rtol=0, atol=1e-12)
    assert weights["A"] == 0.5
