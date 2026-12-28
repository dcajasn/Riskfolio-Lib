import cvxpy as cp
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def kelly_approx_portfolio():
    """Two-asset portfolio where LowVol dominates HighVol under approximate Kelly."""
    rng = np.random.default_rng(42)
    t_obs = 60
    raw = rng.standard_normal((t_obs, 2))
    raw -= raw.mean(axis=0)
    # Orthogonalize columns with unit sample standard deviation
    q, _ = np.linalg.qr(raw)
    z = q * np.sqrt(t_obs - 1)

    returns = pd.DataFrame(
        {
            "LowVol": 0.05 + 0.05 * z[:, 0],
            "HighVol": 0.08 + 0.60 * z[:, 1],
        }
    )
    factors = returns.copy()
    factors.columns = ["F1", "F2"]

    port = rp.Portfolio(returns=returns)
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.factors = factors
    port.B = pd.DataFrame(np.eye(2), index=returns.columns, columns=factors.columns)
    return port


def test_kelly_approx_utility_l0_matches_mv(kelly_approx_portfolio):
    port = kelly_approx_portfolio

    w_mv = port.optimization(
        model="Classic", rm="MV", obj="Utility", kelly="approx", l=0.0
    )
    w_mad = port.optimization(
        model="Classic", rm="MAD", obj="Utility", kelly="approx", l=0.0
    )
    w_frc = port.frc_optimization(model="Classic", obj="Utility", kelly="approx", l=0.0)
    w_owa = port.owa_optimization(obj="Utility", kelly="approx", l=0.0)

    assert w_mv is not None
    assert w_mv.loc["LowVol", "weights"] > 0.8

    for label, weights in [("MAD", w_mad), ("FRC", w_frc), ("OWA", w_owa)]:
        assert weights is not None, f"{label} optimization returned None"
        assert weights.loc["LowVol", "weights"] > 0.8
        np.testing.assert_allclose(
            weights.to_numpy().ravel(),
            w_mv.to_numpy().ravel(),
            atol=1e-3,
            err_msg=f"{label} Utility (l=0, kelly='approx') diverged from MV",
        )


def test_kelly_approx_maxret_matches_mv(kelly_approx_portfolio):
    port = kelly_approx_portfolio

    w_mv = port.optimization(model="Classic", rm="MV", obj="MaxRet", kelly="approx")
    w_mad = port.optimization(model="Classic", rm="MAD", obj="MaxRet", kelly="approx")
    w_frc = port.frc_optimization(model="Classic", obj="MaxRet", kelly="approx")
    w_owa = port.owa_optimization(obj="MaxRet", kelly="approx")

    assert w_mv is not None
    assert w_mv.loc["LowVol", "weights"] > 0.8

    for label, weights in [("MAD", w_mad), ("FRC", w_frc), ("OWA", w_owa)]:
        assert weights is not None, f"{label} MaxRet optimization returned None"
        assert weights.loc["LowVol", "weights"] > 0.8
        np.testing.assert_allclose(
            weights.to_numpy().ravel(),
            w_mv.to_numpy().ravel(),
            atol=1e-3,
            err_msg=f"{label} MaxRet (kelly='approx') diverged from MV",
        )


def test_kelly_approx_minrisk_enforces_variance_penalty_in_lowerret(
    kelly_approx_portfolio,
):
    port = kelly_approx_portfolio
    # Below arithmetic max return (0.08), above max approx Kelly return (~0.050)
    port.lowerret = 0.06

    assert (
        port.optimization(model="Classic", rm="MV", obj="MinRisk", kelly="approx")
        is None
    )
    assert (
        port.optimization(model="Classic", rm="MAD", obj="MinRisk", kelly="approx")
        is None
    )
    assert port.frc_optimization(model="Classic", obj="MinRisk", kelly="approx") is None
    assert port.owa_optimization(obj="MinRisk", kelly="approx") is None


@pytest.mark.parametrize(
    ("rm", "obj", "upperdev"),
    [
        ("MV", "Utility", None),
        ("MV", "MaxRet", None),
        ("MV", "Sharpe", None),
        ("MV", "Utility", 0.5),
        ("MAD", "Utility", None),
        ("MAD", "MaxRet", None),
        ("MAD", "Sharpe", None),
        ("MAD", "Utility", 0.5),
        ("MAD", "Sharpe", 0.5),
    ],
)
def test_kelly_approx_adds_single_soc_constraint(
    kelly_approx_portfolio, monkeypatch, rm, obj, upperdev
):
    port = kelly_approx_portfolio
    port.upperdev = upperdev

    soc_counts = []
    original_problem = cp.Problem

    def capturing_problem(objective, constraints=None):
        soc_counts.append(
            sum(isinstance(c, cp.constraints.second_order.SOC) for c in constraints)
        )
        return original_problem(objective, constraints)

    monkeypatch.setattr(cp, "Problem", capturing_problem)

    weights = port.optimization(model="Classic", rm=rm, obj=obj, kelly="approx", l=0.0)

    assert weights is not None
    assert soc_counts == [1]
