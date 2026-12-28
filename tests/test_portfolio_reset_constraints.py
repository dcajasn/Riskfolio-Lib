import cvxpy as cp
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp

ALL_RISK_CONSTRAINT_ATTRS = (
    "lowerret",
    "upperdev",
    "lowerskew",
    "upperkt",
    "uppermad",
    "uppergmd",
    "uppersdev",
    "upperskt",
    "upperflpm",
    "upperslpm",
    "upperCVaR",
    "uppertg",
    "upperEVaR",
    "upperRLVaR",
    "upperwr",
    "uppercvrg",
    "uppertgrg",
    "upperevrg",
    "upperrvrg",
    "upperrg",
    "uppermdd",
    "upperadd",
    "upperCDaR",
    "upperEDaR",
    "upperRLDaR",
    "upperuci",
    "upperem",
    "upperesm",
    "upperexpt",
    "upperedd",
)


@pytest.fixture
def three_asset_portfolio():
    rng = np.random.default_rng(42)
    returns = pd.DataFrame(
        rng.normal(
            loc=[0.01, 0.008, 0.005],
            scale=[0.03, 0.025, 0.02],
            size=(60, 3),
        ),
        columns=["A", "B", "C"],
    )
    factors = pd.DataFrame(
        rng.normal(loc=[0.005, 0.002], scale=[0.02, 0.015], size=(60, 2)),
        index=returns.index,
        columns=["F1", "F2"],
    )
    portfolio = rp.Portfolio(returns=returns, factors=factors)
    portfolio.assets_stats(method_mu="hist", method_cov="hist")
    portfolio.solvers = ["CLARABEL"]
    return portfolio


def test_reset_risk_constraints_clears_lowerskew_and_all_risk_limits(
    three_asset_portfolio,
):
    portfolio = three_asset_portfolio
    for idx, attr in enumerate(ALL_RISK_CONSTRAINT_ATTRS, start=1):
        setattr(portfolio, attr, 0.01 * idx)
        assert getattr(portfolio, attr) == pytest.approx(0.01 * idx)

    portfolio.reset_risk_constraints()

    for attr in ALL_RISK_CONSTRAINT_ATTRS:
        assert getattr(portfolio, attr) is None


@pytest.mark.parametrize("graph_mode", ["sdp", "ip"])
def test_reset_linear_constraints_clears_cluster_and_all_linear_limits(
    three_asset_portfolio, graph_mode
):
    portfolio = three_asset_portfolio
    portfolio.ainequality = np.array([[1.0, 0.0, 0.0]])
    portfolio.binequality = np.array([[0.5]])
    portfolio.arcinequality = np.array([[1.0, 0.0, 0.0]])
    portfolio.brcinequality = np.array([[0.5]])
    portfolio.afrcinequality = np.array([[1.0, 0.0]])
    portfolio.bfrcinequality = np.array([[0.5]])
    portfolio.aintinequality = {"k": np.array([[1.0, 1.0, 0.0]])}
    portfolio.bintinequality = {"k": np.array([[1.0]])}
    portfolio.cintinequality = {"k": np.array([[1.0, 0.0, 0.0]])}
    portfolio.dintinequality = {"k": np.array([[1.0]])}
    portfolio.eintinequality = {"k": np.array([[1.0, 1.0]])}
    portfolio.fintinequality = {"k": np.array([[1.0]])}
    portfolio.b = np.array([[0.3], [0.3], [0.4]])
    portfolio.acentrality = np.array([[1.0, 0.0, 0.0]])
    portfolio.bcentrality = np.array([[0.5]])
    portfolio.graph_penalty = 0.25

    cluster_mat = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    if graph_mode == "sdp":
        portfolio.network_sdp = cluster_mat
        portfolio.cluster_sdp = cluster_mat
        assert portfolio.network_sdp is not None
        assert portfolio.cluster_sdp is not None
    else:
        portfolio.network_ip = cluster_mat
        portfolio.cluster_ip = cluster_mat
        assert portfolio.network_ip is not None
        assert portfolio.cluster_ip is not None

    portfolio.reset_linear_constraints()

    for attr in (
        "ainequality",
        "binequality",
        "arcinequality",
        "brcinequality",
        "afrcinequality",
        "bfrcinequality",
        "aintinequality",
        "bintinequality",
        "cintinequality",
        "dintinequality",
        "eintinequality",
        "fintinequality",
        "b",
        "network_sdp",
        "cluster_sdp",
        "network_ip",
        "cluster_ip",
        "acentrality",
        "bcentrality",
    ):
        assert getattr(portfolio, attr) is None
    assert portfolio.graph_penalty == pytest.approx(0.05)


@pytest.mark.parametrize("graph_mode", ["sdp", "ip"])
def test_reset_all_clears_lowerskew_and_cluster_constraints(
    three_asset_portfolio, graph_mode
):
    portfolio = three_asset_portfolio
    cluster_mat = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    portfolio.lowerskew = 0.25
    if graph_mode == "sdp":
        portfolio.cluster_sdp = cluster_mat
    else:
        portfolio.cluster_ip = cluster_mat

    portfolio.reset_all()

    assert portfolio.lowerskew is None
    assert portfolio.cluster_sdp is None
    assert portfolio.cluster_ip is None


def test_reset_risk_constraints_removes_active_lowerskew_in_mvsk_optimization(
    three_asset_portfolio,
):
    portfolio = three_asset_portfolio
    portfolio.assets_stats(method_mu="hist", method_cov="hist", method_kurt="hist")
    baseline = portfolio.mvsk_optimization(model="Classic", obj="MinRisk")
    assert baseline is not None

    portfolio.lowerskew = 1e6
    assert portfolio.mvsk_optimization(model="Classic", obj="MinRisk") is None

    portfolio.reset_risk_constraints()
    assert portfolio.lowerskew is None

    recovered = portfolio.mvsk_optimization(model="Classic", obj="MinRisk")
    assert recovered is not None
    np.testing.assert_allclose(
        recovered.to_numpy(), baseline.to_numpy(), atol=1e-4
    )


def test_reset_linear_constraints_removes_active_cluster_sdp_in_optimization(
    three_asset_portfolio,
):
    portfolio = three_asset_portfolio
    baseline = portfolio.optimization(model="Classic", rm="MV", obj="MinRisk")
    assert baseline is not None
    base_vals = baseline.to_numpy().ravel()
    assert base_vals[0] > 0.05 and base_vals[1] > 0.05

    portfolio.cluster_sdp = np.array(
        [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    )
    constrained = portfolio.optimization(model="Classic", rm="MV", obj="MinRisk")
    assert constrained is not None
    constrained_vals = constrained.to_numpy().ravel()
    assert min(constrained_vals[0], constrained_vals[1]) < 1e-4
    assert not np.allclose(constrained_vals, base_vals, atol=1e-2)

    portfolio.reset_linear_constraints()
    assert portfolio.cluster_sdp is None

    recovered = portfolio.optimization(model="Classic", rm="MV", obj="MinRisk")
    assert recovered is not None
    np.testing.assert_allclose(recovered.to_numpy().ravel(), base_vals, atol=1e-4)


@pytest.mark.skipif(
    "HIGHS" not in cp.installed_solvers(),
    reason="HIGHS MIP solver is required for cluster_ip optimization test",
)
def test_reset_linear_constraints_removes_active_cluster_ip_in_optimization(
    three_asset_portfolio,
):
    portfolio = three_asset_portfolio
    portfolio.solvers = ["HIGHS"]

    baseline = portfolio.optimization(model="Classic", rm="MAD", obj="MinRisk")
    assert baseline is not None
    base_vals = baseline.to_numpy().ravel()
    assert base_vals[0] > 0.05 and base_vals[1] > 0.05

    portfolio.cluster_ip = np.array(
        [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    )
    constrained = portfolio.optimization(model="Classic", rm="MAD", obj="MinRisk")
    assert constrained is not None
    constrained_vals = constrained.to_numpy().ravel()
    assert min(constrained_vals[0], constrained_vals[1]) < 1e-4
    assert not np.allclose(constrained_vals, base_vals, atol=1e-2)

    portfolio.reset_linear_constraints()
    assert portfolio.cluster_ip is None

    recovered = portfolio.optimization(model="Classic", rm="MAD", obj="MinRisk")
    assert recovered is not None
    np.testing.assert_allclose(recovered.to_numpy().ravel(), base_vals, atol=1e-4)
