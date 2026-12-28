import numpy as np
import pandas as pd
import pytest

import riskfolio.src.RiskFunctions as rk


@pytest.fixture
def single_asset_returns():
    rng = np.random.default_rng(42)
    values = rng.normal(0.001, 0.02, size=50)
    series = pd.Series(values, name="AssetA")
    df = series.to_frame()
    raw_probs = rng.uniform(0.5, 1.5, size=len(values))
    probs = raw_probs / raw_probs.sum()
    return series, df, probs


@pytest.mark.parametrize("use_probs", [False, True])
def test_risk_margin_mv_series_matches_dataframe_and_numpy(
    single_asset_returns, use_probs
):
    series, df, probs = single_asset_returns
    probs_arg = probs if use_probs else None
    w = np.array([[1.0]])

    rm_series = rk.Risk_Margin(w=w, returns=series, rm="MV", probs=probs_arg)
    rm_df = rk.Risk_Margin(w=w, returns=df, rm="MV", probs=probs_arg)
    rm_np = rk.Risk_Margin(w=w, returns=df.to_numpy(), rm="MV", probs=probs_arg)
    rc_series = rk.Risk_Contribution(w=w, returns=series, rm="MV", probs=probs_arg)

    assert isinstance(rm_series, np.ndarray)
    assert rm_series.shape == (1,)
    np.testing.assert_allclose(rm_series, rm_df, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(rm_series, rm_np, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(rm_series, rc_series, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("rm", ["MV", "MAD", "MSV", "VaR", "CVaR", "KT", "ADD", "UCI"])
@pytest.mark.parametrize("use_probs", [False, True])
def test_risk_margin_series_dataframe_parity_across_measures(
    single_asset_returns, rm, use_probs
):
    series, df, probs = single_asset_returns
    probs_arg = probs if use_probs else None
    w = np.array([[1.0]])

    rm_series = rk.Risk_Margin(w=w, returns=series, rm=rm, probs=probs_arg)
    rm_df = rk.Risk_Margin(w=w, returns=df, rm=rm, probs=probs_arg)

    np.testing.assert_allclose(rm_series, rm_df, rtol=1e-10, atol=1e-12)
