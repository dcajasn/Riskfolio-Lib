import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.src.RiskFunctions as rk


@pytest.fixture
def skewed_returns_and_weights():
    rng = np.random.default_rng(42)
    returns = pd.DataFrame(
        rng.normal(0.001, 0.02, size=(200, 2)),
        columns=["A", "B"],
    )
    # Inject a severe tail loss so -WR clearly differs from -RLVaR
    returns.iloc[0] = [-0.25, -0.25]
    weights = pd.DataFrame([0.5, 0.5], index=["A", "B"], columns=["weights"])
    return returns, weights


def test_plot_hist_worst_realization_legend_uses_wr_not_rlvar(
    skewed_returns_and_weights,
):
    returns, weights = skewed_returns_and_weights
    alpha = 0.05
    tau = 0.05
    kappa = 0.30
    solver = "CLARABEL"

    a = returns.to_numpy() @ weights.to_numpy()
    expected_wr = -rk.WR(a)
    expected_rlvar = -rk.RLVaR_Hist(a, alpha=alpha, kappa=kappa, solver=solver)
    assert f"{expected_wr:.2%}" != f"{expected_rlvar:.2%}"

    fig, ax = plt.subplots()
    try:
        result = rp.plot_hist(
            returns=returns,
            w=weights,
            alpha=alpha,
            tau=tau,
            kappa=kappa,
            solver=solver,
            ax=ax,
        )
        assert result is ax

        legend = ax.get_legend()
        assert legend is not None
        labels = [text.get_text() for text in legend.get_texts()]

        wr_labels = [lbl for lbl in labels if lbl.startswith("Worst Realization:")]
        rlvar_labels = [lbl for lbl in labels if "Confidence RLVaR(" in lbl]
        assert wr_labels == [f"Worst Realization: {expected_wr:.2%}"]
        assert rlvar_labels == [
            f"{1 - alpha:.1%} Confidence RLVaR({kappa:.2}): {expected_rlvar:.2%}"
        ]

        wr_lines = [line for line in ax.get_lines() if line.get_label() == wr_labels[0]]
        assert len(wr_lines) == 1
        assert wr_lines[0].get_xdata()[0] == pytest.approx(expected_wr)
    finally:
        plt.close(fig)


@pytest.mark.parametrize(
    ("alpha", "tau"),
    [
        (0.05, 0.20),
        (0.10, 0.05),
        (0.05, 0.15),
    ],
)
def test_plot_hist_expectile_legend_uses_tau_confidence(
    skewed_returns_and_weights, alpha, tau
):
    returns, weights = skewed_returns_and_weights
    a = returns.to_numpy() @ weights.to_numpy()
    expected_expectile = -rk.Expectile(a, tau=tau)

    fig, ax = plt.subplots()
    try:
        rp.plot_hist(
            returns=returns,
            w=weights,
            alpha=alpha,
            tau=tau,
            ax=ax,
        )
        labels = [text.get_text() for text in ax.get_legend().get_texts()]

        expectile_labels = [lbl for lbl in labels if "Confidence Expectile:" in lbl]
        assert expectile_labels == [
            f"{1 - tau:.1%} Confidence Expectile: {expected_expectile:.2%}"
        ]

        # Alpha-parameterized risk measures still use (1 - alpha)
        alpha_prefix = f"{1 - alpha:.1%} Confidence "
        for measure in ("VaR:", "CVaR:", "Tail Gini:", "EVaR:", "RLVaR("):
            matched = [lbl for lbl in labels if f"Confidence {measure}" in lbl]
            assert len(matched) == 1
            assert matched[0].startswith(alpha_prefix)
    finally:
        plt.close(fig)


def test_plot_hist_all_risk_legend_entries_match_values_and_lines(
    skewed_returns_and_weights,
):
    returns, weights = skewed_returns_and_weights
    alpha = 0.05
    a_sim = 100
    tau = 0.20
    kappa = 0.30
    solver = "CLARABEL"

    a = returns.to_numpy() @ weights.to_numpy()
    n_obs = a.shape[0]
    mu = np.average(a, axis=0).item()
    sigma = (np.average((a - mu) ** 2, axis=0).item() * n_obs / (n_obs - 1)) ** 0.5
    expected_risks = [
        mu,
        mu - sigma,
        mu - rk.MAD(a),
        mu - rk.GMD(a),
        -rk.Expectile(a, tau=tau),
        -rk.VaR_Hist(a, alpha=alpha),
        -rk.CVaR_Hist(a, alpha=alpha),
        -rk.TG(a, alpha=alpha, a_sim=a_sim),
        -rk.EVaR_Hist(a, alpha=alpha)[0],
        -rk.RLVaR_Hist(a, alpha=alpha, kappa=kappa, solver=solver),
        -rk.WR(a),
    ]
    expected_labels = [
        f"Mean: {expected_risks[0]:.2%}",
        f"Mean - Std. Dev.({-expected_risks[1] + mu:.2%}): {expected_risks[1]:.2%}",
        f"Mean - MAD({-expected_risks[2] + mu:.2%}): {expected_risks[2]:.2%}",
        f"Mean - GMD({-expected_risks[3] + mu:.2%}): {expected_risks[3]:.2%}",
        f"{1 - tau:.1%} Confidence Expectile: {expected_risks[4]:.2%}",
        f"{1 - alpha:.1%} Confidence VaR: {expected_risks[5]:.2%}",
        f"{1 - alpha:.1%} Confidence CVaR: {expected_risks[6]:.2%}",
        f"{1 - alpha:.1%} Confidence Tail Gini: {expected_risks[7]:.2%}",
        f"{1 - alpha:.1%} Confidence EVaR: {expected_risks[8]:.2%}",
        f"{1 - alpha:.1%} Confidence RLVaR({kappa:.2}): {expected_risks[9]:.2%}",
        f"Worst Realization: {expected_risks[10]:.2%}",
    ]

    fig, ax = plt.subplots()
    try:
        rp.plot_hist(
            returns=returns,
            w=weights.squeeze(),
            alpha=alpha,
            a_sim=a_sim,
            tau=tau,
            kappa=kappa,
            solver=solver,
            ax=ax,
        )
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        assert labels[: len(expected_labels)] == expected_labels

        lines = ax.get_lines()
        for expected_x, expected_label, line in zip(
            expected_risks, expected_labels, lines
        ):
            assert line.get_label() == expected_label
            assert line.get_xdata()[0] == pytest.approx(expected_x)
    finally:
        plt.close(fig)
