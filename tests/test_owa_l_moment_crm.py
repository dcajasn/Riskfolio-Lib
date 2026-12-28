import cvxpy as cp
import numpy as np
import pytest

import riskfolio.src.OwaWeights as owa
import riskfolio.src.RiskFunctions as rk


@pytest.mark.parametrize("method", ["CRRA", "ME", "MSS", "MSD"])
@pytest.mark.parametrize("T", [2, 10, 50])
def test_owa_l_moment_crm_k2_matches_second_l_moment(method, T):
    w = owa.owa_l_moment_crm(T, k=2, method=method)
    expected = owa.owa_l_moment(T, k=2)

    assert w.shape == (T, 1)
    np.testing.assert_allclose(w, expected, atol=1e-12)
    assert np.all(np.diff(w.ravel()) >= 0)


@pytest.mark.parametrize("method", ["CRRA", "ME", "MSS", "MSD"])
def test_l_moment_crm_k2_matches_l_moment(method):
    rng = np.random.default_rng(42)
    returns = rng.normal(0.001, 0.02, (50, 1))

    assert rk.L_Moment_CRM(returns, k=2, method=method) == pytest.approx(
        rk.L_Moment(returns, k=2), abs=1e-12
    )


@pytest.mark.parametrize("method", ["ME", "MSS", "MSD"])
@pytest.mark.parametrize(("k", "max_phi"), [(3, 0.4), (4, 0.2), (5, 0.2)])
def test_owa_l_moment_crm_rejects_max_phi_below_lower_bound(method, k, max_phi):
    with pytest.raises(ValueError, match="max_phi"):
        owa.owa_l_moment_crm(20, k=k, method=method, max_phi=max_phi)


@pytest.mark.parametrize("method", ["ME", "MSS", "MSD"])
def test_owa_l_moment_crm_infeasible_monotonicity_raises_value_error(method):
    with pytest.raises(ValueError, match="feasible"):
        owa.owa_l_moment_crm(20, k=3, method=method, max_phi=0.5)


def test_owa_l_moment_crm_none_phi_value_raises_value_error(monkeypatch):
    def fake_solve(self, *args, **kwargs):
        self._status = cp.SOLVER_ERROR
        return None

    monkeypatch.setattr(cp.Problem, "solve", fake_solve)

    with pytest.raises(ValueError, match="feasible"):
        owa.owa_l_moment_crm(50, k=4, method="MSD", max_phi=0.5)


@pytest.mark.parametrize("method", ["CRRA", "ME", "MSS", "MSD"])
def test_owa_l_moment_crm_feasible_higher_k(method):
    w = owa.owa_l_moment_crm(50, k=4, method=method, max_phi=0.6)

    assert w.shape == (50, 1)
    assert np.all(np.isfinite(w))
    assert abs(w.sum()) < 1e-10
    assert np.all(np.diff(w.ravel()) >= -1e-5)


def test_owa_l_moment_crm_crra_ignores_max_phi_lower_bound():
    w = owa.owa_l_moment_crm(20, k=4, method="CRRA", max_phi=0.2)

    assert w.shape == (20, 1)
    assert np.all(np.isfinite(w))
    assert np.all(np.diff(w.ravel()) >= -1e-12)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"method": "INVALID"},
        {"g": 0.0},
        {"g": 1.0},
        {"max_phi": 0.0},
        {"max_phi": 1.0},
    ],
)
def test_owa_l_moment_crm_k2_still_validates_inputs(kwargs):
    with pytest.raises(ValueError):
        owa.owa_l_moment_crm(10, k=2, **kwargs)
