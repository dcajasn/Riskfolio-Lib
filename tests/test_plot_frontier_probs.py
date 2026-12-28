import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio.src.PlotFunctions as plf
import riskfolio.src.RiskFunctions as rk


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def _sample_data():
    rng = np.random.default_rng(42)
    T, N = 80, 3
    returns = pd.DataFrame(
        rng.normal(0.001, 0.02, size=(T, N)),
        columns=["A", "B", "C"],
    )
    # Amplify volatility and shift returns on the first 10 rows so skewed
    # scenario probabilities produce clearly distinct risk/return vs uniform.
    returns.iloc[:10] = returns.iloc[:10] * 5.0 - 0.01

    probs_1d = np.full(T, 0.001)
    probs_1d[:10] = (1.0 - probs_1d[10:].sum()) / 10.0

    w_frontier = pd.DataFrame(
        {
            "p1": [1.0, 0.0, 0.0],
            "p2": [0.5, 0.5, 0.0],
            "p3": [0.0, 0.5, 0.5],
            "p4": [0.0, 0.0, 1.0],
        },
        index=["A", "B", "C"],
    )
    return returns, probs_1d, w_frontier


@pytest.mark.parametrize("shape_kind", ["col_2d", "row_2d", "1d", "dataframe"])
def test_plot_frontier_mu_none_accepts_2d_and_1d_probs(shape_kind):
    returns, probs_1d, w_frontier = _sample_data()
    if shape_kind == "col_2d":
        probs = probs_1d.reshape(-1, 1)
    elif shape_kind == "row_2d":
        probs = probs_1d.reshape(1, -1)
    elif shape_kind == "1d":
        probs = probs_1d
    else:
        probs = pd.DataFrame(probs_1d, columns=["p"])

    t_factor = 252
    ax = plf.plot_frontier(
        w_frontier=w_frontier,
        returns=returns,
        mu=None,
        rm="CVaR",
        probs=probs,
        t_factor=t_factor,
    )

    plot_ax = ax.get_figure().axes[1]
    offsets = np.asarray(plot_ax.collections[0].get_offsets())
    assert offsets.shape == (w_frontier.shape[1], 2)

    expected_mu = np.average(returns, axis=0, weights=probs_1d)
    for i in range(w_frontier.shape[1]):
        weights = w_frontier.iloc[:, i].to_numpy().reshape(-1, 1)
        expected_risk = (
            rk.Sharpe_Risk(returns=returns, w=weights, rm="CVaR", probs=probs)
            * t_factor**0.5
        )
        expected_ret = float((expected_mu @ weights).item()) * t_factor
        assert offsets[i, 0] == pytest.approx(expected_risk)
        assert offsets[i, 1] == pytest.approx(expected_ret)


@pytest.mark.parametrize("rm", ["CVaR", "MV"])
def test_plot_frontier_overlay_uses_probs(rm):
    returns, probs_1d, w_frontier = _sample_data()
    probs_2d = probs_1d.reshape(-1, 1)
    w = pd.DataFrame(
        {"PortA": [0.5, 0.5, 0.0], "PortB": [0.0, 0.5, 0.5]},
        index=["A", "B", "C"],
    )
    t_factor = 1

    ax = plf.plot_frontier(
        w_frontier=w_frontier,
        returns=returns,
        mu=None,
        cov=None,
        rm=rm,
        probs=probs_2d,
        w=w,
        label=["PortA", "PortB"],
        t_factor=t_factor,
    )

    plot_ax = ax.get_figure().axes[1]
    frontier_offsets = np.asarray(plot_ax.collections[0].get_offsets())
    # PortA matches frontier column 1 (p2); PortB matches frontier column 2 (p3).
    overlay_a = np.asarray(plot_ax.collections[1].get_offsets())[0]
    overlay_b = np.asarray(plot_ax.collections[2].get_offsets())[0]

    for idx, (overlay_pt, frontier_pt) in enumerate(
        [(overlay_a, frontier_offsets[1]), (overlay_b, frontier_offsets[2])]
    ):
        weights = w.iloc[:, idx].to_numpy().reshape(-1, 1)
        weighted_risk = rk.Sharpe_Risk(
            returns=returns, w=weights, cov=None, rm=rm, probs=probs_2d
        )
        uniform_risk = rk.Sharpe_Risk(
            returns=returns, w=weights, cov=None, rm=rm, probs=None
        )
        assert not np.isclose(weighted_risk, uniform_risk)
        assert overlay_pt[0] == pytest.approx(weighted_risk)
        assert overlay_pt[0] == pytest.approx(frontier_pt[0])
        assert overlay_pt[1] == pytest.approx(frontier_pt[1])
