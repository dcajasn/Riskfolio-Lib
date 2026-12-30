import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.src.RiskFunctions as rk


def _get_drawdown_axis(fig):
    matches = [
        axis
        for axis in fig.axes
        if axis.get_title() == "Historical Uncompounded Drawdown"
    ]
    assert len(matches) == 1
    return matches[0]


def test_plot_drawdown_initial_loss_matches_risk_functions():
    index = pd.date_range("2024-01-01", periods=5, freq="B")
    returns = pd.DataFrame({"A": [-0.10, -0.05, 0.02, 0.15, -0.03]}, index=index)
    weights = pd.Series([1.0], index=["A"])
    portfolio_returns = returns.to_numpy() @ weights.to_numpy().reshape(-1, 1)

    fig, ax = plt.subplots()
    try:
        result = rp.plot_drawdown(returns=returns, w=weights, ax=ax)
        assert result is ax

        dd_ax = _get_drawdown_axis(fig)
        plotted_dd = dd_ax.lines[0].get_ydata()
        expected_dd = np.array([-0.10, -0.15, -0.13, 0.0, -0.03])

        np.testing.assert_allclose(plotted_dd, expected_dd, atol=1e-12)
        np.testing.assert_allclose(
            plotted_dd, -rk._uncompounded_drawdowns(portfolio_returns), atol=1e-12
        )

        mdd_expected = -rk.MDD_Abs(portfolio_returns)
        assert plotted_dd.min() == pytest.approx(mdd_expected, abs=1e-12)
        fill_verts = dd_ax.collections[0].get_paths()[0].vertices
        assert fill_verts[:, 1].min() == pytest.approx(mdd_expected, abs=1e-12)

        mdd_line = [
            line
            for line in dd_ax.lines[1:]
            if line.get_label().startswith("Maximum Drawdown:")
        ]
        assert len(mdd_line) == 1
        mdd_y = mdd_line[0].get_ydata()[0]
        assert mdd_y == pytest.approx(mdd_expected, abs=1e-12)

        ymin, ymax = dd_ax.get_ylim()
        assert ymin <= mdd_expected * 1.6 + 1e-12
        assert ymax >= 0.0
        for line in dd_ax.lines[1:]:
            y_val = line.get_ydata()[0]
            assert ymin <= y_val <= ymax
    finally:
        plt.close(fig)


def test_plot_drawdown_initial_loss_partial_recovery_not_flat_zero():
    index = pd.date_range("2024-01-01", periods=5, freq="B")
    returns = pd.DataFrame({"A": [-0.10, 0.02, 0.02, 0.02, 0.02]}, index=index)
    weights = pd.Series([1.0], index=["A"])
    portfolio_returns = returns.to_numpy() @ weights.to_numpy().reshape(-1, 1)

    fig, ax = plt.subplots()
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            rp.plot_drawdown(returns=returns, w=weights, ax=ax)

        dd_ax = _get_drawdown_axis(fig)
        plotted_dd = dd_ax.lines[0].get_ydata()
        expected_dd = np.array([-0.10, -0.08, -0.06, -0.04, -0.02])

        np.testing.assert_allclose(plotted_dd, expected_dd, atol=1e-12)
        assert plotted_dd.min() == pytest.approx(
            -rk.MDD_Abs(portfolio_returns), abs=1e-12
        )

        ymin, ymax = dd_ax.get_ylim()
        assert ymin <= -0.16 + 1e-12
        assert ymax >= 0.0
        for line in dd_ax.lines[1:]:
            assert ymin <= line.get_ydata()[0] <= ymax
        assert not any("identical low and high ylims" in str(w.message) for w in caught)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("weight_kind", ["series", "col_df", "row_df"])
def test_plot_drawdown_multi_asset_weight_orientations(weight_kind):
    index = pd.date_range("2024-01-01", periods=6, freq="B")
    returns = pd.DataFrame(
        {
            "A": [-0.10, -0.04, 0.03, 0.08, -0.02, 0.01],
            "B": [0.05, -0.02, 0.01, 0.04, -0.03, 0.02],
        },
        index=index,
    )
    raw_weights = [0.6, 0.4]
    if weight_kind == "series":
        weights = pd.Series(raw_weights, index=["A", "B"])
    elif weight_kind == "col_df":
        weights = pd.DataFrame({"weights": raw_weights}, index=["A", "B"])
    else:
        weights = pd.DataFrame([raw_weights], columns=["A", "B"])

    portfolio_returns = returns.to_numpy() @ np.array(raw_weights).reshape(-1, 1)
    assert portfolio_returns[0, 0] < 0

    fig, ax = plt.subplots()
    try:
        rp.plot_drawdown(returns=returns, w=weights, ax=ax)
        dd_ax = _get_drawdown_axis(fig)
        plotted_dd = dd_ax.lines[0].get_ydata()

        np.testing.assert_allclose(
            plotted_dd, -rk._uncompounded_drawdowns(portfolio_returns), atol=1e-12
        )
        assert plotted_dd.min() == pytest.approx(
            -rk.MDD_Abs(portfolio_returns), abs=1e-12
        )
    finally:
        plt.close(fig)


def test_plot_drawdown_initial_gain_regression():
    index = pd.date_range("2024-01-01", periods=5, freq="B")
    returns = pd.DataFrame({"A": [0.05, -0.02, -0.04, 0.03, -0.01]}, index=index)
    weights = pd.Series([1.0], index=["A"])
    portfolio_returns = returns.to_numpy() @ weights.to_numpy().reshape(-1, 1)

    fig, ax = plt.subplots()
    try:
        rp.plot_drawdown(returns=returns, w=weights, ax=ax)
        dd_ax = _get_drawdown_axis(fig)
        plotted_dd = dd_ax.lines[0].get_ydata()
        expected_dd = np.array([0.0, -0.02, -0.06, -0.03, -0.04])

        np.testing.assert_allclose(plotted_dd, expected_dd, atol=1e-12)
        assert plotted_dd.min() == pytest.approx(
            -rk.MDD_Abs(portfolio_returns), abs=1e-12
        )
    finally:
        plt.close(fig)


def test_plot_drawdown_default_axes_and_market_data_slice():
    prices_path = Path(__file__).with_name("stock_prices.csv")
    prices = pd.read_csv(prices_path, index_col=0, parse_dates=True)
    returns = prices.pct_change().dropna()
    weights = pd.Series(1.0 / returns.shape[1], index=returns.columns)
    port_series = returns @ weights
    first_neg_pos = int(np.flatnonzero(port_series.to_numpy() < 0)[0])
    sliced = returns.iloc[first_neg_pos : first_neg_pos + 30]
    portfolio_returns = sliced.to_numpy() @ weights.to_numpy().reshape(-1, 1)

    plt.close("all")
    try:
        ax = rp.plot_drawdown(returns=sliced, w=weights, ax=None)
        fig = ax.get_figure()
        dd_ax = _get_drawdown_axis(fig)
        plotted_dd = dd_ax.lines[0].get_ydata()

        np.testing.assert_allclose(
            plotted_dd, -rk._uncompounded_drawdowns(portfolio_returns), atol=1e-12
        )
        mdd_expected = -rk.MDD_Abs(portfolio_returns)
        assert plotted_dd.min() == pytest.approx(mdd_expected, abs=1e-12)
        fill_verts = dd_ax.collections[0].get_paths()[0].vertices
        assert fill_verts[:, 1].min() == pytest.approx(mdd_expected, abs=1e-12)
        ymin, ymax = dd_ax.get_ylim()
        assert ymin <= mdd_expected <= ymax
    finally:
        plt.close("all")


def test_plot_drawdown_with_non_uniform_probs():
    index = pd.date_range("2024-01-01", periods=5, freq="B")
    returns = pd.DataFrame({"A": [-0.08, -0.04, 0.03, 0.02, -0.01]}, index=index)
    weights = pd.Series([1.0], index=["A"])
    probs = np.array([0.1, 0.2, 0.3, 0.2, 0.2]).reshape(-1, 1)
    portfolio_returns = returns.to_numpy() @ weights.to_numpy().reshape(-1, 1)

    fig, ax = plt.subplots()
    try:
        rp.plot_drawdown(returns=returns, w=weights, probs=probs, ax=ax)
        dd_ax = _get_drawdown_axis(fig)
        plotted_dd = dd_ax.lines[0].get_ydata()

        np.testing.assert_allclose(
            plotted_dd, -rk._uncompounded_drawdowns(portfolio_returns), atol=1e-12
        )
        ymin, ymax = dd_ax.get_ylim()
        for line in dd_ax.lines[1:]:
            assert ymin <= line.get_ydata()[0] <= ymax
    finally:
        plt.close(fig)
