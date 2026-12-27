import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def sample_returns_and_loadings():
    returns = pd.DataFrame(
        [[0.01, -0.02], [-0.01, 0.02], [0.02, 0.01]],
        columns=["A", "B"],
    )
    loadings = pd.DataFrame(
        [[1.0, 0.2], [0.5, -0.3]],
        index=["A", "B"],
        columns=["F1", "F2"],
    )
    return returns, loadings


def test_portfolio_init_preserves_B(sample_returns_and_loadings):
    returns, loadings = sample_returns_and_loadings

    port = rp.Portfolio(returns=returns, B=loadings)

    assert port.B is loadings
    pd.testing.assert_frame_equal(port.B, loadings)


def test_portfolio_init_preserves_B_without_returns(sample_returns_and_loadings):
    _, loadings = sample_returns_and_loadings

    port = rp.Portfolio(B=loadings)

    assert port.B is loadings
    pd.testing.assert_frame_equal(port.B, loadings)


@pytest.mark.parametrize("B_arg", [None])
def test_portfolio_init_defaults_B_to_none(sample_returns_and_loadings, B_arg):
    returns, _ = sample_returns_and_loadings

    assert rp.Portfolio(returns=returns).B is None
    assert rp.Portfolio(returns=returns, B=B_arg).B is None


def test_portfolio_init_validates_B(sample_returns_and_loadings):
    returns, loadings = sample_returns_and_loadings

    with pytest.raises(TypeError, match="Loadings matrix must be None or a DataFrame"):
        rp.Portfolio(returns=returns, B=loadings.to_numpy())

    bad_nan = loadings.copy()
    bad_nan.iloc[0, 0] = np.nan
    with pytest.raises(ValueError, match="NaN or infinite"):
        rp.Portfolio(returns=returns, B=bad_nan)

    bad_inf = loadings.copy()
    bad_inf.iloc[1, 1] = np.inf
    with pytest.raises(ValueError, match="NaN or infinite"):
        rp.Portfolio(returns=returns, B=bad_inf)


def test_portfolio_reset_all_clears_B(sample_returns_and_loadings):
    returns, loadings = sample_returns_and_loadings

    port = rp.Portfolio(returns=returns, B=loadings)
    assert port.B is loadings

    port.reset_all()
    assert port.B is None
