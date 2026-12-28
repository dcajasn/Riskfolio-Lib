import cvxpy as cp
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def sample_returns():
    rng = np.random.default_rng(42)
    data = rng.normal(loc=0.001, scale=0.02, size=(60, 3))
    return pd.DataFrame(data, columns=["A", "B", "C"])


def _build_portfolio(returns, include_higher_moments=False):
    port = rp.Portfolio(returns=returns)
    if include_higher_moments:
        port.assets_stats(
            method_mu="hist",
            method_cov="hist",
            method_kurt="hist",
        )
    else:
        port.assets_stats(method_mu="hist", method_cov="hist")
    port.solvers = ["CLARABEL", "SCS"]
    return port


def test_optimization_partial_sol_params_does_not_raise_keyerror(sample_returns):
    port = _build_portfolio(sample_returns)
    port.sol_params = {"SCS": {"max_iters": 2500}}

    weights = port.optimization(model="Classic", rm="MV", obj="MinRisk")

    assert weights is not None
    assert weights.index.tolist() == ["A", "B", "C"]
    assert weights.to_numpy().sum() == pytest.approx(1.0, abs=1e-5)


def test_rp_optimization_partial_sol_params_does_not_raise_keyerror(sample_returns):
    port = _build_portfolio(sample_returns)
    port.sol_params = {"SCS": {"max_iters": 2500}}

    weights = port.rp_optimization(model="Classic", rm="MV")

    assert weights is not None
    assert weights.index.tolist() == ["A", "B", "C"]
    assert weights.to_numpy().sum() == pytest.approx(1.0, abs=1e-5)


def test_rrp_optimization_partial_sol_params_does_not_raise_keyerror(sample_returns):
    port = _build_portfolio(sample_returns)
    port.sol_params = {"SCS": {"max_iters": 2500}}

    weights = port.rrp_optimization(model="Classic", version="A", l=1)

    assert weights is not None
    assert weights.index.tolist() == ["A", "B", "C"]
    assert weights.to_numpy().sum() == pytest.approx(1.0, abs=1e-5)


def test_wc_optimization_partial_sol_params_does_not_raise_keyerror(sample_returns):
    port = _build_portfolio(sample_returns)
    port.wc_stats(box="s", ellip="s", dmu=0.1, dcov=0.1, seed=0)
    port.sol_params = {"SCS": {"max_iters": 2500}}

    weights = port.wc_optimization(obj="MinRisk", Umu="box", Ucov="box")

    assert weights is not None
    assert weights.index.tolist() == ["A", "B", "C"]
    assert weights.to_numpy().sum() == pytest.approx(1.0, abs=1e-5)


def test_frc_optimization_partial_sol_params_does_not_raise_keyerror(sample_returns):
    port = _build_portfolio(sample_returns)
    port.factors = sample_returns[["A", "B"]].copy()
    port.factors_stats(method_mu="hist", method_cov="hist")
    port.sol_params = {"SCS": {"max_iters": 2500}}

    weights = port.frc_optimization(model="Classic", obj="MinRisk")

    assert weights is not None
    assert weights.index.tolist() == ["A", "B", "C"]
    assert weights.to_numpy().sum() == pytest.approx(1.0, abs=1e-5)


def test_owa_optimization_partial_sol_params_does_not_raise_keyerror(sample_returns):
    port = _build_portfolio(sample_returns)
    port.sol_params = {"SCS": {"max_iters": 2500}}
    owa_w = rp.owa_gmd(len(sample_returns))

    weights = port.owa_optimization(obj="MinRisk", owa_w=owa_w)

    assert weights is not None
    assert weights.index.tolist() == ["A", "B", "C"]
    assert weights.to_numpy().sum() == pytest.approx(1.0, abs=1e-5)


def test_mvsk_optimization_partial_sol_params_does_not_raise_keyerror(sample_returns):
    port = _build_portfolio(sample_returns, include_higher_moments=True)
    port.sol_params = {"ECOS": {"max_iters": 500}}

    weights = port.mvsk_optimization(
        model="Classic", obj="MinRisk", solvers=["SCS"]
    )

    assert weights is not None
    assert weights.index.tolist() == ["A", "B", "C"]
    assert weights.to_numpy().sum() == pytest.approx(1.0, abs=1e-5)


def test_sol_params_passed_only_to_matching_solver_on_fallback(
    sample_returns, monkeypatch
):
    port = _build_portfolio(sample_returns)
    port.solvers = ["CLARABEL", "SCS"]
    port.sol_params = {"SCS": {"max_iters": 2500}}

    recorded_calls = []
    orig_solve = cp.Problem.solve

    def spy_solve(self, *args, **kwargs):
        recorded_calls.append(dict(kwargs))
        if kwargs.get("solver") == "CLARABEL":
            raise cp.SolverError("forced fallback")
        return orig_solve(self, *args, **kwargs)

    monkeypatch.setattr(cp.Problem, "solve", spy_solve)

    weights = port.optimization(model="Classic", rm="MV", obj="MinRisk")

    assert weights is not None
    assert recorded_calls == [
        {"solver": "CLARABEL"},
        {"solver": "SCS", "max_iters": 2500},
    ]
