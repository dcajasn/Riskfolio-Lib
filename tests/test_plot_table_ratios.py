import numpy as np
import pandas as pd
import pytest
from matplotlib.figure import Figure

import riskfolio as rp


@pytest.mark.parametrize("mar, t_factor", [(0.04 / 12, 12), (0, 12), (0.04 / 12, 1)])
def test_plot_table_excess_return_ratios(mar, t_factor):
    # The annual mean is 3%, below a 4% annual target.
    deviations = [[-0.01, 0.003], [0.015, 0.004], [0.005, -0.002], [-0.01, -0.005]]
    returns = pd.DataFrame(
        np.tile(deviations, (30, 1)) + 0.03 / 12,
        columns=["A", "B"],
        index=pd.date_range("2000-01-31", periods=120, freq="ME"),
    )
    weights = pd.Series([0.5, 0.5], index=returns.columns)

    ax = rp.plot_table(
        returns, weights, MAR=mar, t_factor=t_factor, ax=Figure().subplots()
    )
    cells = ax.tables[0].get_celld()
    ratios = {
        cell.get_text().get_text(): cells[row, 2].get_text().get_text()
        for (row, col), cell in cells.items()
        if col == 0
    }

    portfolio = returns @ weights
    excess_return = (portfolio.mean() - mar) * t_factor
    volatility = portfolio.std() * np.sqrt(t_factor)
    cumulative = np.cumsum(np.r_[0, portfolio])
    max_drawdown = (np.maximum.accumulate(cumulative) - cumulative).max()
    assert ratios["Standard Deviation (2)"] == f"{excess_return / volatility:.6f}"
    assert ratios["Max Drawdown (MDD)"] == f"{excess_return / max_drawdown:.6f}"
