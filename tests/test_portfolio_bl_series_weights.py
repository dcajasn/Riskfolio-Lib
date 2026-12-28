import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def bl_test_data():
    rng = np.random.default_rng(12345)
    n_obs = 120
    dates = pd.date_range("2020-01-01", periods=n_obs, freq="B")
    factors = pd.DataFrame(
        rng.normal(0.0005, 0.015, size=(n_obs, 2)),
        index=dates,
        columns=["F1", "F2"],
    )
    true_loadings = np.array(
        [
            [0.8, 0.2],
            [0.3, 0.9],
            [1.1, -0.4],
            [0.5, 0.5],
        ]
    )
    noise = rng.normal(0.0002, 0.01, size=(n_obs, 4))
    returns = pd.DataFrame(
        factors.to_numpy() @ true_loadings.T + noise,
        index=dates,
        columns=["A", "B", "C", "D"],
    )
    loadings = pd.DataFrame(
        np.column_stack([np.full(4, 0.0002), true_loadings]),
        index=returns.columns,
        columns=["const", "F1", "F2"],
    )
    weights = [0.4, 0.3, 0.2, 0.1]
    w_series = pd.Series(weights, index=returns.columns, name="weights")
    w_col_df = pd.DataFrame(weights, index=returns.columns, columns=["weights"])
    w_row_df = pd.DataFrame([weights], columns=returns.columns)

    P = np.array([[1.0, -1.0, 0.0, 0.0], [0.0, 0.0, 1.0, -1.0]])
    Q = np.array([[0.01], [0.005]])
    P_f = np.array([[1.0, 0.0]])
    Q_f = np.array([[0.008]])

    return {
        "returns": returns,
        "factors": factors,
        "B": loadings,
        "w_series": w_series,
        "w_col_df": w_col_df,
        "w_row_df": w_row_df,
        "P": P,
        "Q": Q,
        "P_f": P_f,
        "Q_f": Q_f,
    }


def _make_portfolio(returns, factors=None):
    port = rp.Portfolio(returns=returns)
    port.assets_stats(method_mu="hist", method_cov="hist")
    if factors is not None:
        port.factors = factors
    return port


@pytest.mark.parametrize("delta", [None, 2.5])
@pytest.mark.parametrize("eq", [True, False])
def test_blacklitterman_stats_series_weights_match_dataframe(bl_test_data, delta, eq):
    port_series = _make_portfolio(bl_test_data["returns"])
    port_col_df = _make_portfolio(bl_test_data["returns"])
    port_row_df = _make_portfolio(bl_test_data["returns"])

    kwargs = {
        "P": bl_test_data["P"],
        "Q": bl_test_data["Q"],
        "delta": delta,
        "eq": eq,
    }
    port_series.blacklitterman_stats(w=bl_test_data["w_series"], **kwargs)
    port_col_df.blacklitterman_stats(w=bl_test_data["w_col_df"], **kwargs)
    port_row_df.blacklitterman_stats(w=bl_test_data["w_row_df"], **kwargs)

    pd.testing.assert_frame_equal(port_series.mu_bl, port_col_df.mu_bl)
    pd.testing.assert_frame_equal(port_series.cov_bl, port_col_df.cov_bl)
    pd.testing.assert_frame_equal(port_series.mu_bl, port_row_df.mu_bl)
    pd.testing.assert_frame_equal(port_series.cov_bl, port_row_df.cov_bl)


@pytest.mark.parametrize("delta", [None, 2.5])
def test_blfactors_stats_abl_series_weights_match_dataframe(bl_test_data, delta):
    port_series = _make_portfolio(bl_test_data["returns"], bl_test_data["factors"])
    port_col_df = _make_portfolio(bl_test_data["returns"], bl_test_data["factors"])
    port_row_df = _make_portfolio(bl_test_data["returns"], bl_test_data["factors"])

    kwargs = {
        "flavor": "ABL",
        "B": bl_test_data["B"],
        "P": bl_test_data["P"],
        "Q": bl_test_data["Q"],
        "P_f": bl_test_data["P_f"],
        "Q_f": bl_test_data["Q_f"],
        "delta": delta,
        "const": True,
    }
    port_series.blfactors_stats(w=bl_test_data["w_series"], **kwargs)
    port_col_df.blfactors_stats(w=bl_test_data["w_col_df"], **kwargs)
    port_row_df.blfactors_stats(w=bl_test_data["w_row_df"], **kwargs)

    pd.testing.assert_frame_equal(port_series.mu_bl_fm, port_col_df.mu_bl_fm)
    pd.testing.assert_frame_equal(port_series.cov_bl_fm, port_col_df.cov_bl_fm)
    pd.testing.assert_frame_equal(port_series.mu_bl_fm, port_row_df.mu_bl_fm)
    pd.testing.assert_frame_equal(port_series.cov_bl_fm, port_row_df.cov_bl_fm)


@pytest.mark.parametrize("delta", [None, 2.5])
def test_blfactors_stats_blb_series_weights_match_dataframe(bl_test_data, delta):
    port_series = _make_portfolio(bl_test_data["returns"], bl_test_data["factors"])
    port_col_df = _make_portfolio(bl_test_data["returns"], bl_test_data["factors"])
    port_row_df = _make_portfolio(bl_test_data["returns"], bl_test_data["factors"])

    kwargs = {
        "flavor": "BLB",
        "B": bl_test_data["B"],
        "P_f": bl_test_data["P_f"],
        "Q_f": bl_test_data["Q_f"],
        "delta": delta,
        "const": True,
    }
    port_series.blfactors_stats(w=bl_test_data["w_series"], **kwargs)
    port_col_df.blfactors_stats(w=bl_test_data["w_col_df"], **kwargs)
    port_row_df.blfactors_stats(w=bl_test_data["w_row_df"], **kwargs)

    pd.testing.assert_frame_equal(port_series.mu_bl_fm, port_col_df.mu_bl_fm)
    pd.testing.assert_frame_equal(port_series.cov_bl_fm, port_col_df.cov_bl_fm)
    pd.testing.assert_frame_equal(port_series.mu_bl_fm, port_row_df.mu_bl_fm)
    pd.testing.assert_frame_equal(port_series.cov_bl_fm, port_row_df.cov_bl_fm)


def test_blacklitterman_stats_single_asset_series_matches_dataframe(bl_test_data):
    single_returns = bl_test_data["returns"][["A"]]
    port_series = _make_portfolio(single_returns)
    port_df = _make_portfolio(single_returns)

    P = np.array([[1.0]])
    Q = np.array([[0.01]])
    w_series = pd.Series([1.0], index=["A"])
    w_df = pd.DataFrame([1.0], index=["A"], columns=["weights"])

    port_series.blacklitterman_stats(P=P, Q=Q, w=w_series)
    port_df.blacklitterman_stats(P=P, Q=Q, w=w_df)

    pd.testing.assert_frame_equal(port_series.mu_bl, port_df.mu_bl)
    pd.testing.assert_frame_equal(port_series.cov_bl, port_df.cov_bl)


@pytest.mark.parametrize(
    "bad_series",
    [
        pd.Series([], dtype=float),
        pd.Series([1.0]),
        pd.Series([0.5, 0.5]),
        pd.Series([0.2, 0.2, 0.2, 0.2, 0.2]),
    ],
)
def test_bl_stats_invalid_series_length_raises_value_error(bl_test_data, bad_series):
    port = _make_portfolio(bl_test_data["returns"], bl_test_data["factors"])

    with pytest.raises(ValueError, match=r"w must have a size of shape \(n_assets,1\)"):
        port.blacklitterman_stats(
            P=bl_test_data["P"],
            Q=bl_test_data["Q"],
            w=bad_series,
        )

    with pytest.raises(ValueError, match=r"w must have a size of shape \(n_assets,1\)"):
        port.blfactors_stats(
            flavor="ABL",
            B=bl_test_data["B"],
            P=bl_test_data["P"],
            Q=bl_test_data["Q"],
            P_f=bl_test_data["P_f"],
            Q_f=bl_test_data["Q_f"],
            w=bad_series,
        )


def test_bl_stats_invalid_dataframe_shape_and_type(bl_test_data):
    port = _make_portfolio(bl_test_data["returns"], bl_test_data["factors"])
    bad_df = pd.DataFrame(np.ones((4, 2)))

    with pytest.raises(ValueError, match=r"w must have a size of shape \(n_assets,1\)"):
        port.blacklitterman_stats(P=bl_test_data["P"], Q=bl_test_data["Q"], w=bad_df)

    with pytest.raises(ValueError, match=r"w must have a size of shape \(n_assets,1\)"):
        port.blfactors_stats(
            flavor="BLB",
            B=bl_test_data["B"],
            P_f=bl_test_data["P_f"],
            Q_f=bl_test_data["Q_f"],
            w=bad_df,
        )

    with pytest.raises(TypeError, match="w must be a Series or DataFrame"):
        port.blacklitterman_stats(
            P=bl_test_data["P"],
            Q=bl_test_data["Q"],
            w=np.array([0.25, 0.25, 0.25, 0.25]),
        )

    with pytest.raises(TypeError, match="w must be a Series or DataFrame"):
        port.blfactors_stats(
            flavor="BLB",
            B=bl_test_data["B"],
            P_f=bl_test_data["P_f"],
            Q_f=bl_test_data["Q_f"],
            w=[0.25, 0.25, 0.25, 0.25],
        )
