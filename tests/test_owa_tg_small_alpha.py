import numpy as np
import pytest

import riskfolio.src.OwaWeights as owa
import riskfolio.src.RiskFunctions as rk


def test_owa_tg_small_alpha_preserves_monotonicity_and_worst_loss():
    # With T * alpha == 1 the entire tail consists of the worst observation.
    returns = np.concatenate([[-0.50], np.full(19999, 0.01)]).reshape(-1, 1)

    weights = owa.owa_tg(len(returns), alpha=5e-5, a_sim=10)

    assert weights.shape == (len(returns), 1)
    assert np.all(np.diff(weights.ravel()) >= -1e-12)
    assert weights.sum() == pytest.approx(-1.0)
    assert weights[0, 0] == pytest.approx(-1.0)
    np.testing.assert_allclose(weights[1:], 0.0, atol=1e-12)
    assert rk.TG(returns, alpha=5e-5, a_sim=10) == pytest.approx(0.50)


def test_owa_tg_scenarios_small_alpha_preserves_monotonicity_and_worst_loss():
    returns = np.array([[-0.50], [-0.01], [0.05], [0.10]])
    probs = np.array([[5e-5], [5e-5], [0.4999], [0.5]])

    weights = owa.owa_tg_scenarios(returns, probs, alpha=5e-5, a_sim=10)

    assert weights.shape == (len(returns), 1)
    assert np.all(np.diff(weights.ravel()) >= -1e-12)
    assert weights.sum() == pytest.approx(-1.0)
    assert weights[0, 0] == pytest.approx(-1.0)
    np.testing.assert_allclose(weights[1:], 0.0, atol=1e-12)
    assert rk.TG(returns, alpha=5e-5, a_sim=10, probs=probs) == pytest.approx(0.50)


@pytest.mark.parametrize("alpha", [5e-5, 1e-170, np.float32(1e-28)])
def test_small_tail_grid_weights(alpha):
    returns = np.array([[-0.5], [-0.1], [0.1]])
    mass = float(alpha) / 2
    probs = np.array([mass, mass, 1 - 2 * mass])
    weights = owa.owa_tg_scenarios(returns, probs, alpha=alpha, a_sim=10)
    np.testing.assert_allclose(weights.ravel(), [-0.75, -0.25, 0.0], atol=1e-12)
    np.testing.assert_allclose(owa.owa_tg(3, alpha, 10).ravel(), [-1.0, 0.0, 0.0])


@pytest.mark.parametrize("alpha", [1e-8, 5e-5, 0.05])
def test_owa_tg_single_point_matches_owa_cvar(alpha):
    returns = np.array([[-0.50], [-0.01], [0.05], [0.20]])
    probs = np.array([[0.1], [0.2], [0.3], [0.4]])

    w_unif = owa.owa_tg(len(returns), alpha=alpha, a_sim=1)
    np.testing.assert_allclose(w_unif, owa.owa_cvar(len(returns), alpha=alpha))

    w_prob = owa.owa_tg_scenarios(returns, probs, alpha=alpha, a_sim=1)
    np.testing.assert_allclose(
        w_prob, owa.owa_cvar_scenarios(returns, probs, alpha=alpha)
    )


@pytest.mark.parametrize("a_sim", [0, -5])
def test_owa_tg_rejects_non_positive_a_sim(a_sim):
    returns = np.array([[-0.10], [0.05]])
    probs = np.array([[0.5], [0.5]])

    with pytest.raises(ValueError, match="a_sim"):
        owa.owa_tg(len(returns), alpha=0.05, a_sim=a_sim)
    with pytest.raises(ValueError, match="a_sim"):
        owa.owa_tg_scenarios(returns, probs, alpha=0.05, a_sim=a_sim)


@pytest.mark.parametrize("alpha", [0.0, -0.05, 1.05])
def test_owa_tg_rejects_out_of_range_alpha(alpha):
    returns = np.array([[-0.10], [0.05]])
    probs = np.array([[0.5], [0.5]])

    with pytest.raises(ValueError, match="alpha"):
        owa.owa_tg(len(returns), alpha=alpha, a_sim=10)
    with pytest.raises(ValueError, match="alpha"):
        owa.owa_tg_scenarios(returns, probs, alpha=alpha, a_sim=10)
