import numpy as np
import pandas as pd
import pytest

from riskfolio.src.RiskFunctions import BrinsonAttribution


@pytest.fixture
def inputs():
    prices = pd.DataFrame(
        [[100., 100., 100., 100.], [110., 95., 103., 108.]],
        index=pd.to_datetime(["2025-01-03", "2025-01-06"]),
        columns=["A", "B", "C", "D"],
    )
    w = pd.Series([0.4, 0.3, 0.2, 0.1], index=prices.columns)
    wb = pd.Series([0.25] * 4, index=prices.columns)
    classes = pd.DataFrame(
        {"Assets": prices.columns, "Sector": ["Tech", "Tech", "Health", "Health"]}
    )
    return prices, w, wb, classes


def attribution(prices, w, wb, classes, **kwargs):
    return BrinsonAttribution(
        prices, w, wb, kwargs.pop("start", "2025-01-03"),
        kwargs.pop("end", "2025-01-06"), classes, "Sector", **kwargs
    )


@pytest.mark.parametrize("reverse", [False, True])
def test_unheld_sector_reconciles_to_active_return(inputs, reverse):
    prices, _, wb, classes = inputs
    w = pd.Series([0.5, 0.5, 0., 0.], index=prices.columns)
    if reverse:
        w, wb = wb, w
    result, _ = attribution(prices, w, wb, classes)
    returns = prices.iloc[-1] / prices.iloc[0] - 1
    expected = float((w - wb) @ returns)
    assert result.loc["Total Excess Return", "Total"] == pytest.approx(expected)
    assert result.loc["Asset Allocation", "Total"] == pytest.approx(expected)
    assert result.loc["Security Selection", "Total"] == pytest.approx(0.0)
    assert result.loc["Interaction", "Total"] == pytest.approx(0.0)
    allocation = [0.0, 0.015] if reverse else [-0.0075, -0.0075]
    np.testing.assert_allclose(
        result.loc["Asset Allocation", ["Tech", "Health"]], allocation,
        atol=1e-14,
    )
    np.testing.assert_allclose(
        result.loc[["Security Selection", "Interaction"], ["Tech", "Health"]],
        0.0,
        atol=1e-14,
    )


def test_sector_absent_from_both_sides(inputs):
    prices, _, _, classes = inputs
    w = pd.Series([0.6, 0.4, 0., 0.], index=prices.columns)
    wb = pd.Series([0.5, 0.5, 0., 0.], index=prices.columns)
    result, _ = attribution(prices, w, wb, classes)
    np.testing.assert_allclose(result["Health"], 0.0)
    assert result.loc["Total Excess Return", "Total"] == pytest.approx(0.015)


def test_ordinary_sector_returns_are_unchanged(inputs):
    prices, w, wb, classes = inputs
    result, _ = attribution(prices, w, wb, classes)
    assert result.loc["Total Excess Return", "Total"] == pytest.approx(-0.001)
    np.testing.assert_allclose(
        result[["Tech", "Health"]],
        [
            [-0.003, -0.003],
            [0.5 * (0.025 / 0.7 - 0.025), 0.5 * (0.014 / 0.3 - 0.055)],
            [0.2 * (0.025 / 0.7 - 0.025), -0.2 * (0.014 / 0.3 - 0.055)],
            [0.0045, -0.0055],
        ],
        atol=1e-14,
    )


@pytest.mark.parametrize("reverse", [False, True])
def test_net_zero_sector_with_offsetting_positions_is_undefined(inputs, reverse):
    prices, _, wb, classes = inputs
    w = pd.Series([0.5, 0.5, 0.1, -0.1], index=prices.columns)
    if reverse:
        w, wb = wb, w
    with pytest.raises(ValueError, match="undefined for net-zero positions"):
        attribution(prices, w, wb, classes)
