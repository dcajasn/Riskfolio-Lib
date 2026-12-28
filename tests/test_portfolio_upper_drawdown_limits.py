import os

import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.src.RiskFunctions as rk

ASSETS = sorted(
    ["JCI", "TGT", "CMCSA", "CPB", "MO", "AMZN", "APA", "MMC", "JPM", "ZION"]
)


def _scalar(value):
    return float(value[0]) if isinstance(value, tuple) else float(value)


def _compute_drawdown_risk(rm, port_returns, port):
    if rm == "EDaR":
        return _scalar(rk.EDaR_Abs(port_returns, alpha=port.alpha))
    if rm == "RLDaR":
        return _scalar(rk.RLDaR_Abs(port_returns, alpha=port.alpha, kappa=port.kappa))
    if rm == "EDD":
        return _scalar(rk.EDD_Abs(port_returns, tau=port.tau))
    if rm == "MDD":
        return _scalar(rk.MDD_Abs(port_returns))
    if rm == "ADD":
        return _scalar(rk.ADD_Abs(port_returns))
    if rm == "CDaR":
        return _scalar(rk.CDaR_Abs(port_returns, alpha=port.alpha))
    if rm == "UCI":
        return _scalar(rk.UCI_Abs(port_returns))
    raise ValueError(f"Unsupported risk measure: {rm}")


@pytest.fixture(scope="module")
def sample_returns():
    prices_path = os.path.join(
        os.path.abspath(os.path.dirname(__file__)), "stock_prices.csv"
    )
    prices = pd.read_csv(prices_path, parse_dates=True, index_col=0)
    return prices[ASSETS].pct_change().dropna().iloc[-120:]


def _build_portfolio(returns):
    port = rp.Portfolio(returns=returns)
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.solvers = ["CLARABEL", "SCS"]
    return port


@pytest.mark.parametrize(
    ("rm", "upper_attr"),
    [
        ("EDaR", "upperEDaR"),
        ("RLDaR", "upperRLDaR"),
        ("EDD", "upperedd"),
        ("MDD", "uppermdd"),
        ("ADD", "upperadd"),
        ("CDaR", "upperCDaR"),
        ("UCI", "upperuci"),
    ],
)
@pytest.mark.parametrize("obj", ["MinRisk", "Sharpe"])
def test_mv_respects_upper_drawdown_limits(sample_returns, rm, upper_attr, obj):
    base_port = _build_portfolio(sample_returns)
    w_base = base_port.optimization(model="Classic", rm="MV", obj=obj)
    assert w_base is not None
    base_risk = _compute_drawdown_risk(
        rm, (sample_returns @ w_base).to_numpy().ravel(), base_port
    )

    min_port = _build_portfolio(sample_returns)
    w_min = min_port.optimization(model="Classic", rm=rm, obj="MinRisk")
    assert w_min is not None
    min_risk = _compute_drawdown_risk(
        rm, (sample_returns @ w_min).to_numpy().ravel(), min_port
    )
    assert base_risk > min_risk + 1e-4

    limit = 0.5 * (base_risk + min_risk)
    constrained_port = _build_portfolio(sample_returns)
    setattr(constrained_port, upper_attr, limit)
    w_constrained = constrained_port.optimization(model="Classic", rm="MV", obj=obj)

    assert w_constrained is not None
    values = w_constrained.to_numpy().ravel()
    assert values.sum() == pytest.approx(1.0, abs=1e-6)
    assert np.all(values >= -1e-6)

    actual_risk = _compute_drawdown_risk(
        rm, (sample_returns @ w_constrained).to_numpy().ravel(), constrained_port
    )
    assert actual_risk <= limit + 1e-4


@pytest.mark.parametrize(
    ("rm", "upper_attr"),
    [
        ("EDaR", "upperEDaR"),
        ("RLDaR", "upperRLDaR"),
        ("EDD", "upperedd"),
    ],
)
def test_mv_infeasible_upper_drawdown_limit_returns_none(
    sample_returns, rm, upper_attr
):
    min_port = _build_portfolio(sample_returns)
    w_min = min_port.optimization(model="Classic", rm=rm, obj="MinRisk")
    assert w_min is not None
    min_risk = _compute_drawdown_risk(
        rm, (sample_returns @ w_min).to_numpy().ravel(), min_port
    )

    infeasible_port = _build_portfolio(sample_returns)
    setattr(infeasible_port, upper_attr, 0.5 * min_risk)
    w_infeasible = infeasible_port.optimization(model="Classic", rm="MV", obj="MinRisk")

    assert w_infeasible is None
