import numpy as np
import pandas as pd
import pytest

import riskfolio.src.RiskFunctions as rk


@pytest.fixture
def factor_risk_data():
    rng = np.random.default_rng(42)
    dates = pd.date_range("2020-01-01", periods=100, freq="B")
    factor_values = rng.normal(0.0005, 0.01, size=len(dates))
    factors_series = pd.Series(factor_values, index=dates, name="MKT")
    returns = pd.DataFrame(
        {
            "A": 0.8 * factor_values + rng.normal(0.0, 0.005, size=len(dates)),
            "B": 1.2 * factor_values + rng.normal(0.0, 0.005, size=len(dates)),
            "C": 0.5 * factor_values + rng.normal(0.0, 0.005, size=len(dates)),
        },
        index=dates,
    )
    weights = np.array([[0.4], [0.3], [0.3]])
    B_no_const = pd.DataFrame({"MKT": [0.8, 1.2, 0.5]}, index=["A", "B", "C"])
    B_with_const = pd.DataFrame(
        {"const": [0.0, 0.0, 0.0], "MKT": [0.8, 1.2, 0.5]},
        index=["A", "B", "C"],
    )
    return returns, factors_series, weights, B_no_const, B_with_const


@pytest.mark.parametrize("series_name", ["MKT", None])
def test_series_factors_matches_dataframe_estimated_loadings(
    factor_risk_data, series_name
):
    returns, factors_series, weights, _, _ = factor_risk_data
    factors = factors_series.rename(series_name)
    factors_df = factors.to_frame()

    res_series = rk.Factors_Risk_Contribution(weights, returns, factors)
    res_df = rk.Factors_Risk_Contribution(weights, returns, factors_df)

    np.testing.assert_allclose(res_series, res_df, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(
    ("use_const_col", "const"),
    [
        (False, False),
        (True, False),
        (True, True),
    ],
)
def test_series_factors_matches_dataframe_explicit_loadings(
    factor_risk_data, use_const_col, const
):
    returns, factors_series, weights, B_no_const, B_with_const = factor_risk_data
    B = B_with_const if use_const_col else B_no_const
    factors_df = factors_series.to_frame()

    res_series = rk.Factors_Risk_Contribution(
        weights, returns, factors_series, B=B, const=const
    )
    res_df = rk.Factors_Risk_Contribution(
        weights, returns, factors_df, B=B, const=const
    )

    np.testing.assert_allclose(res_series, res_df, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("pass_B", [False, True])
def test_series_factors_matches_dataframe_pcr(factor_risk_data, pass_B):
    returns, factors_series, weights, _, B_with_const = factor_risk_data
    factors_df = factors_series.to_frame()
    kwargs = {"feature_selection": "PCR", "n_components": 1}
    if pass_B:
        kwargs["B"] = B_with_const
        kwargs["const"] = True

    res_series = rk.Factors_Risk_Contribution(
        weights, returns, factors_series, **kwargs
    )
    res_df = rk.Factors_Risk_Contribution(weights, returns, factors_df, **kwargs)

    np.testing.assert_allclose(res_series, res_df, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("rm", ["MV", "CVaR"])
@pytest.mark.parametrize("factors_as_series", [False, True])
def test_series_returns_matches_dataframe(factor_risk_data, rm, factors_as_series):
    returns, factors_series, _, _, _ = factor_risk_data
    returns_series = returns["A"]
    returns_df = returns_series.to_frame()
    factors_df = factors_series.to_frame()
    factors_input = factors_series if factors_as_series else factors_df
    w_single = np.array([[1.0]])

    res_series = rk.Factors_Risk_Contribution(
        w_single, returns_series, factors_input, rm=rm
    )
    res_df = rk.Factors_Risk_Contribution(w_single, returns_df, factors_df, rm=rm)

    np.testing.assert_allclose(res_series, res_df, rtol=1e-12, atol=1e-12)


def test_series_mismatched_dates_raises_value_error(factor_risk_data):
    returns, factors_series, weights, _, _ = factor_risk_data
    shifted_factors = factors_series.copy()
    shifted_factors.index = pd.date_range(
        "2021-01-01", periods=len(factors_series), freq="B"
    )

    with pytest.raises(ValueError, match="same dates"):
        rk.Factors_Risk_Contribution(weights, returns, shifted_factors)


def test_non_pandas_inputs_raise_type_error(factor_risk_data):
    returns, factors_series, weights, _, _ = factor_risk_data

    with pytest.raises(TypeError, match="dataframes"):
        rk.Factors_Risk_Contribution(weights, returns, factors_series.to_numpy())
