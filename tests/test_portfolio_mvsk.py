import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.external.cppfunctions as cf


@pytest.fixture
def sample_returns_and_factors():
    rng = np.random.default_rng(42)
    T, N = 120, 4
    dates = pd.date_range("2020-01-01", periods=T, freq="B")
    returns = pd.DataFrame(
        rng.normal(loc=0.002, scale=0.02, size=(T, N)),
        index=dates,
        columns=["A", "B", "C", "D"],
    )
    factors = pd.DataFrame(
        rng.normal(loc=0.001, scale=0.015, size=(T, 2)),
        index=dates,
        columns=["F1", "F2"],
    )
    return returns, factors


def test_portfolio_init_sets_duplication_matrices_to_none(sample_returns_and_factors):
    returns, _ = sample_returns_and_factors
    port = rp.Portfolio(returns=returns)

    assert port.L_2 is None
    assert port.D_2 is None
    assert port.S_2 is None


@pytest.mark.parametrize("model", ["Classic", "FM", "EP"])
def test_mvsk_raises_value_error_when_comoments_missing(
    sample_returns_and_factors, model
):
    returns, factors = sample_returns_and_factors
    port = rp.Portfolio(returns=returns)

    if model == "Classic":
        port.assets_stats(method_mu="hist", method_cov="hist")
    elif model == "FM":
        port.factors = factors
        port.factors_stats(higher_comoments=False)
    elif model == "EP":
        P_eq = returns[["A"]].T.to_numpy()
        Q_eq = np.array([[0.003]])
        port.entropy_pooling_stats(P_eq=P_eq, Q_eq=Q_eq, higher_comoments=False)

    with pytest.raises(ValueError, match="You need to estimate cokurtosis matrix"):
        port.mvsk_optimization(model=model, obj="MinRisk")


@pytest.mark.parametrize("missing_attr", ["skew", "kurt"])
def test_mvsk_raises_value_error_when_either_skew_or_kurt_is_none(
    sample_returns_and_factors, missing_attr
):
    returns, _ = sample_returns_and_factors
    port = rp.Portfolio(returns=returns)
    port.assets_stats(method_mu="hist", method_cov="hist", method_kurt="hist")
    setattr(port, missing_attr, None)

    with pytest.raises(ValueError, match="You need to estimate cokurtosis matrix"):
        port.mvsk_optimization(model="Classic", obj="MinRisk")


@pytest.mark.parametrize("obj", ["MinRisk", "Sharpe"])
def test_mvsk_fm_with_higher_comoments(sample_returns_and_factors, obj):
    returns, factors = sample_returns_and_factors
    N = returns.shape[1]
    port = rp.Portfolio(returns=returns)
    port.factors = factors
    port.factors_stats(higher_comoments=True)

    np.testing.assert_array_equal(
        port.L_2.toarray(), cf.duplication_elimination_matrix(N).toarray()
    )
    np.testing.assert_array_equal(
        port.D_2.toarray(), cf.duplication_matrix(N).toarray()
    )
    np.testing.assert_array_equal(
        port.S_2.toarray(), cf.duplication_summation_matrix(N).toarray()
    )

    weights = port.mvsk_optimization(model="FM", obj=obj)

    assert weights is not None
    assert weights.index.tolist() == returns.columns.tolist()
    values = weights.to_numpy().ravel()
    assert np.all(np.isfinite(values))
    assert values.sum() == pytest.approx(1.0, abs=1e-4)
    assert np.all(values >= -1e-6)


@pytest.mark.parametrize("obj", ["MinRisk", "Sharpe"])
def test_mvsk_ep_with_higher_comoments(sample_returns_and_factors, obj):
    returns, _ = sample_returns_and_factors
    N = returns.shape[1]
    port = rp.Portfolio(returns=returns)
    P_eq = returns[["A"]].T.to_numpy()
    Q_eq = np.array([[0.003]])
    port.entropy_pooling_stats(P_eq=P_eq, Q_eq=Q_eq, higher_comoments=True)

    np.testing.assert_array_equal(
        port.L_2.toarray(), cf.duplication_elimination_matrix(N).toarray()
    )
    np.testing.assert_array_equal(
        port.D_2.toarray(), cf.duplication_matrix(N).toarray()
    )
    np.testing.assert_array_equal(
        port.S_2.toarray(), cf.duplication_summation_matrix(N).toarray()
    )

    weights = port.mvsk_optimization(model="EP", obj=obj)

    assert weights is not None
    assert weights.index.tolist() == returns.columns.tolist()
    values = weights.to_numpy().ravel()
    assert np.all(np.isfinite(values))
    assert values.sum() == pytest.approx(1.0, abs=1e-4)
    assert np.all(values >= -1e-6)


def test_mvsk_lazily_initializes_duplication_matrices_if_reset(
    sample_returns_and_factors,
):
    returns, factors = sample_returns_and_factors
    N = returns.shape[1]
    port = rp.Portfolio(returns=returns)
    port.factors = factors
    port.factors_stats(higher_comoments=True)
    expected = port.mvsk_optimization(model="FM", obj="MinRisk")

    # assets_stats(method_kurt=None) resets L_2/D_2/S_2 to None
    port.assets_stats(method_mu="hist", method_cov="hist")
    assert port.L_2 is None
    assert port.D_2 is None
    assert port.S_2 is None

    actual = port.mvsk_optimization(model="FM", obj="MinRisk")

    assert actual is not None
    np.testing.assert_array_equal(
        port.L_2.toarray(), cf.duplication_elimination_matrix(N).toarray()
    )
    np.testing.assert_array_equal(
        port.D_2.toarray(), cf.duplication_matrix(N).toarray()
    )
    np.testing.assert_array_equal(
        port.S_2.toarray(), cf.duplication_summation_matrix(N).toarray()
    )
    np.testing.assert_allclose(actual.to_numpy(), expected.to_numpy(), atol=1e-5)


@pytest.mark.parametrize("constraint_attr", ["network_sdp", "cluster_sdp"])
def test_mvsk_sharpe_enforces_sdp_constraints(
    sample_returns_and_factors, constraint_attr
):
    returns, _ = sample_returns_and_factors
    N = returns.shape[1]

    base_port = rp.Portfolio(returns=returns)
    base_port.assets_stats(method_mu="hist", method_cov="hist", method_kurt="hist")
    w_base = base_port.mvsk_optimization(model="Classic", obj="Sharpe")
    assert w_base is not None
    base_vals = w_base.to_numpy().ravel()
    assert np.sum(base_vals > 0.05) >= 2

    # Complete off-diagonal adjacency matrix forbids holding any pair simultaneously.
    all_pairs = np.ones((N, N)) - np.eye(N)
    constrained_port = rp.Portfolio(returns=returns)
    constrained_port.assets_stats(
        method_mu="hist", method_cov="hist", method_kurt="hist"
    )
    setattr(constrained_port, constraint_attr, all_pairs)
    w_all = constrained_port.mvsk_optimization(model="Classic", obj="Sharpe")
    assert w_all is not None
    all_vals = w_all.to_numpy().ravel()
    assert all_vals.sum() == pytest.approx(1.0, abs=1e-4)
    assert np.max(np.abs(all_vals - base_vals)) > 0.1
    assert np.max(all_vals) > 0.99
    outer = np.outer(all_vals, all_vals)
    np.testing.assert_allclose(all_pairs * outer, 0.0, atol=1e-4)

    # Single-pair adjacency matrix between the top two unconstrained assets.
    top_two = np.argsort(base_vals)[-2:]
    pair_matrix = np.zeros((N, N))
    pair_matrix[top_two[0], top_two[1]] = 1.0
    pair_matrix[top_two[1], top_two[0]] = 1.0
    pair_port = rp.Portfolio(returns=returns)
    pair_port.assets_stats(method_mu="hist", method_cov="hist", method_kurt="hist")
    setattr(pair_port, constraint_attr, pair_matrix)
    w_pair = pair_port.mvsk_optimization(model="Classic", obj="Sharpe")
    assert w_pair is not None
    pair_vals = w_pair.to_numpy().ravel()
    assert pair_vals.sum() == pytest.approx(1.0, abs=1e-4)
    assert pair_vals[top_two[0]] * pair_vals[top_two[1]] < 1e-4


@pytest.mark.parametrize("constraint_attr", ["network_sdp", "cluster_sdp"])
def test_mvsk_minrisk_enforces_sdp_constraints(
    sample_returns_and_factors, constraint_attr
):
    returns, _ = sample_returns_and_factors
    N = returns.shape[1]
    all_pairs = np.ones((N, N)) - np.eye(N)

    port = rp.Portfolio(returns=returns)
    port.assets_stats(method_mu="hist", method_cov="hist", method_kurt="hist")
    w_base = port.mvsk_optimization(model="Classic", obj="MinRisk")
    setattr(port, constraint_attr, all_pairs)
    w_constrained = port.mvsk_optimization(model="Classic", obj="MinRisk")

    assert w_base is not None
    assert w_constrained is not None
    assert np.max(np.abs(w_constrained.to_numpy() - w_base.to_numpy())) > 0.05
