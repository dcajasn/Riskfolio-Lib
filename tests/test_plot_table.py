import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.src.RiskFunctions as rk


def _extract_table_rows(ax):
    table = ax.tables[0]
    cells = table.get_celld()
    nrows = max(row for row, _ in cells)
    rows = {}
    for row in range(1, nrows + 1):
        label = cells[(row, 0)].get_text().get_text()
        if label:
            rows[label] = (
                cells[(row, 1)].get_text().get_text(),
                cells[(row, 2)].get_text().get_text(),
            )
    return rows


def _sample_returns_and_weights():
    rng = np.random.default_rng(42)
    dates = pd.bdate_range("2024-01-01", periods=30)
    returns = pd.DataFrame(
        rng.normal(0.002, 0.015, size=(len(dates), 2)),
        index=dates,
        columns=["A", "B"],
    )
    weights = pd.Series([0.6, 0.4], index=["A", "B"])
    return returns, weights


def test_plot_table_ratios_use_mean_return_and_mar():
    returns, weights = _sample_returns_and_weights()
    mar = 0.0005
    t_factor = 252
    alpha = 0.05

    fig, ax = plt.subplots()
    try:
        result = rp.plot_table(
            returns=returns,
            w=weights,
            MAR=mar,
            alpha=alpha,
            t_factor=t_factor,
            ax=ax,
        )
        assert result is ax
        rows = _extract_table_rows(ax)
    finally:
        plt.close(fig)

    portfolio_returns = returns.to_numpy() @ weights.to_numpy().reshape(-1, 1)
    mu = float(np.mean(portfolio_returns))
    t_len = len(portfolio_returns)
    std = float(np.sqrt(np.mean((portfolio_returns - mu) ** 2) * t_len / (t_len - 1)))

    ann_return = mu * t_factor
    ann_mar = mar * t_factor
    excess_return = ann_return - ann_mar

    expected_risks = {
        "Standard Deviation (2)": std * t_factor**0.5,
        "Mean Absolute Deviation (MAD) (2)": rk.MAD(portfolio_returns) * t_factor**0.5,
        "Semi Standard Deviation (2)": rk.SemiDeviation(portfolio_returns)
        * t_factor**0.5,
        "Value at Risk (VaR) (2)": rk.VaR_Hist(portfolio_returns, alpha=alpha)
        * t_factor**0.5,
        "Conditional Value at Risk (CVaR) (2)": rk.CVaR_Hist(
            portfolio_returns, alpha=alpha
        )
        * t_factor**0.5,
        "Ulcer Index (UCI)": rk.UCI_Abs(portfolio_returns),
        "Average Drawdown (ADD)": rk.ADD_Abs(portfolio_returns),
        "Max Drawdown (MDD)": rk.MDD_Abs(portfolio_returns),
    }

    assert rows["Mean Return (1)"][0] == f"{ann_return:.4%}"
    assert rows["Minimum Acceptable Return (MAR) (1)"][0] == f"{ann_mar:.4%}"

    for label, risk_value in expected_risks.items():
        value_text, ratio_text = rows[label]
        assert value_text == f"{risk_value:.4%}"
        expected_ratio = excess_return / risk_value
        assert float(ratio_text) == pytest.approx(expected_ratio, abs=1e-6)

    for no_ratio_label in [
        "Total Days (Based on trading days)",
        "Mean Return (1)",
        "Compound Annual Growth Rate (CAGR)",
        "Minimum Acceptable Return (MAR) (1)",
        "Significance Level",
        "Skewness",
        "Kurtosis",
    ]:
        assert rows[no_ratio_label][1] == ""


def test_plot_table_ratios_zero_when_mar_equals_mean_return():
    returns, weights = _sample_returns_and_weights()
    portfolio_returns = returns.to_numpy() @ weights.to_numpy().reshape(-1, 1)
    mean_return = float(np.mean(portfolio_returns))

    fig, ax = plt.subplots()
    try:
        rp.plot_table(returns=returns, w=weights, MAR=mean_return, ax=ax)
        rows = _extract_table_rows(ax)
    finally:
        plt.close(fig)

    for label in [
        "Standard Deviation (2)",
        "Mean Absolute Deviation (MAD) (2)",
        "Max Drawdown (MDD)",
    ]:
        assert float(rows[label][1]) == pytest.approx(0.0, abs=1e-6)
