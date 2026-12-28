import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def wc_portfolio():
    rng = np.random.default_rng(42)
    returns = pd.DataFrame(
        rng.normal(0.002, 0.02, size=(120, 4)),
        columns=["A", "B", "C", "D"],
    )
    port = rp.Portfolio(returns=returns)
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.wc_stats(box="n", ellip="n", q=0.05, dmu=0.1, dcov=0.1, seed=0)
    port.solvers = ["CLARABEL", "SCS"]
    return port


@pytest.mark.parametrize("sdp_attr", ["network_sdp", "cluster_sdp"])
@pytest.mark.parametrize("obj", ["MinRisk", "Utility", "MaxRet", "Sharpe"])
def test_wc_optimization_sdp_with_ucov_none_solves(wc_portfolio, sdp_attr, obj):
    adj = np.array(
        [
            [0.0, 1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )
    setattr(wc_portfolio, sdp_attr, adj)

    weights = wc_portfolio.wc_optimization(obj=obj, Umu="box", Ucov=None)

    assert weights is not None
    assert weights.index.tolist() == ["A", "B", "C", "D"]
    values = weights.to_numpy().ravel()
    assert np.all(np.isfinite(values))
    assert values.sum() == pytest.approx(1.0, abs=1e-5)
    assert np.all(values >= -1e-6)


@pytest.mark.parametrize("sdp_attr", ["network_sdp", "cluster_sdp"])
@pytest.mark.parametrize("obj", ["MinRisk", "Utility"])
@pytest.mark.parametrize("Umu", ["box", "ellip", None])
def test_wc_optimization_zero_sdp_matches_non_sdp_when_ucov_none(
    wc_portfolio, sdp_attr, obj, Umu
):
    baseline = wc_portfolio.wc_optimization(obj=obj, Umu=Umu, Ucov=None)
    assert baseline is not None

    setattr(wc_portfolio, sdp_attr, np.zeros((4, 4)))
    sdp_weights = wc_portfolio.wc_optimization(obj=obj, Umu=Umu, Ucov=None)
    assert sdp_weights is not None

    np.testing.assert_allclose(sdp_weights.to_numpy(), baseline.to_numpy(), atol=1e-4)


@pytest.mark.parametrize("sdp_attr", ["network_sdp", "cluster_sdp"])
def test_wc_optimization_nonzero_sdp_matches_classic_mv_sdp_when_ucov_none(
    wc_portfolio, sdp_attr
):
    adj = np.array(
        [
            [0.0, 1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )
    unconstrained = wc_portfolio.wc_optimization(obj="MinRisk", Umu=None, Ucov=None)
    assert unconstrained is not None

    setattr(wc_portfolio, sdp_attr, adj)
    wc_weights = wc_portfolio.wc_optimization(obj="MinRisk", Umu=None, Ucov=None)
    classic_weights = wc_portfolio.optimization(model="Classic", rm="MV", obj="MinRisk")

    assert wc_weights is not None
    assert classic_weights is not None
    np.testing.assert_allclose(
        wc_weights.to_numpy(), classic_weights.to_numpy(), atol=1e-5
    )
    assert not np.allclose(wc_weights.to_numpy(), unconstrained.to_numpy(), atol=1e-3)
