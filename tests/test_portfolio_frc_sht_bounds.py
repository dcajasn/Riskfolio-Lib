import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def frc_sht_portfolio():
    rng = np.random.default_rng(42)
    n_obs = 200
    f0 = rng.normal(0.004, 0.006, n_obs)
    f1 = 1.2 * (f0 - f0.mean()) + rng.normal(-0.002, 0.004, n_obs)
    f2 = rng.normal(0.001, 0.025, n_obs)
    f3 = rng.normal(0.0005, 0.030, n_obs)

    returns = pd.DataFrame({"A0": f0, "A1": f1, "A2": f2, "A3": f3})
    factors = pd.DataFrame({"F0": f0, "F1": f1, "F2": f2, "F3": f3})

    port = rp.Portfolio(
        returns=returns,
        sht=True,
        uppersht=0.1,
        upperlng=0.5,
        budget=1.0,
        budgetsht=0.4,
    )
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.factors = factors
    port.factors_stats(method_mu="hist", method_cov="hist")
    return port


@pytest.mark.parametrize("obj", ["MaxRet", "MinRisk", "Sharpe"])
def test_frc_optimization_sht_respects_individual_weight_bounds(
    frc_sht_portfolio, obj
):
    weights = frc_sht_portfolio.frc_optimization(model="Classic", obj=obj)

    assert weights is not None
    values = weights["weights"].to_numpy()
    tol = 1e-5

    lower_bound = -min(frc_sht_portfolio.uppersht, frc_sht_portfolio.budgetsht)
    upper_bound = min(
        frc_sht_portfolio.upperlng,
        frc_sht_portfolio.budget + frc_sht_portfolio.budgetsht,
    )

    assert np.all(values >= lower_bound - tol), (
        f"obj={obj}: min weight {values.min():.6f} violates lower bound {lower_bound}"
    )
    assert np.all(values <= upper_bound + tol), (
        f"obj={obj}: max weight {values.max():.6f} violates upper bound {upper_bound}"
    )
    assert values.sum() == pytest.approx(frc_sht_portfolio.budget, abs=tol)
    assert np.sum(np.maximum(-values, 0.0)) <= frc_sht_portfolio.budgetsht + tol
    assert (
        np.sum(np.maximum(values, 0.0))
        <= frc_sht_portfolio.budget + frc_sht_portfolio.budgetsht + tol
    )


@pytest.mark.parametrize("obj", ["MaxRet", "MinRisk", "Sharpe"])
def test_frc_optimization_sht_tight_uppersht_and_upperlng_bounds(
    frc_sht_portfolio, obj
):
    frc_sht_portfolio.uppersht = 0.05
    frc_sht_portfolio.upperlng = 0.45
    frc_sht_portfolio.budgetsht = 0.25

    weights = frc_sht_portfolio.frc_optimization(model="Classic", obj=obj)

    assert weights is not None
    values = weights["weights"].to_numpy()
    tol = 1e-5

    assert values.min() >= -0.05 - tol
    assert values.max() <= 0.45 + tol
    assert values.sum() == pytest.approx(1.0, abs=tol)
