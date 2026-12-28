import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def sample_returns():
    rng = np.random.default_rng(42)
    data = rng.normal(loc=0.002, scale=0.02, size=(15, 4))
    return pd.DataFrame(data, columns=["A", "B", "C", "D"])


@pytest.mark.parametrize("obj", ["MinRisk", "MaxRet", "Utility", "Sharpe"])
def test_owa_optimization_cardinality_with_lowerlng(sample_returns, obj):
    port = rp.Portfolio(
        returns=sample_returns,
        card=2,
        lowerlng=0.1,
        upperlng=0.7,
    )
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.solvers = ["SCIPY"]

    weights = port.owa_optimization(obj=obj)

    assert weights is not None
    assert weights.index.tolist() == ["A", "B", "C", "D"]
    vals = weights["weights"].to_numpy()
    assert np.isclose(vals.sum(), 1.0, atol=1e-4)
    selected = vals > 1e-4
    assert 1 <= selected.sum() <= 2
    assert np.all(vals[selected] >= 0.1 - 1e-4)
    assert np.all(vals[selected] <= 0.7 + 1e-4)
    assert np.all(np.abs(vals[~selected]) <= 1e-4)


def test_owa_optimization_network_ip_with_lowerlng(sample_returns):
    # Network IP constraint forces assets A and B not to be selected together,
    # triggering flag_int=True without setting card.
    network_ip = np.array(
        [
            [0, 1, 0, 0],
            [1, 0, 0, 0],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
        ]
    )
    port = rp.Portfolio(
        returns=sample_returns,
        lowerlng=0.15,
        upperlng=0.6,
        network_ip=network_ip,
    )
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.solvers = ["SCIPY"]

    weights = port.owa_optimization(obj="MinRisk")

    assert weights is not None
    vals = weights["weights"].to_numpy()
    assert np.isclose(vals.sum(), 1.0, atol=1e-4)
    selected = vals > 1e-4
    # A and B cannot both be selected
    assert not (selected[0] and selected[1])
    assert np.all(vals[selected] >= 0.15 - 1e-4)
    assert np.all(vals[selected] <= 0.6 + 1e-4)
    assert np.all(np.abs(vals[~selected]) <= 1e-4)


def test_owa_optimization_without_flag_int_enforces_lowerlng_and_upperlng(
    sample_returns,
):
    port = rp.Portfolio(
        returns=sample_returns,
        lowerlng=0.15,
        upperlng=0.4,
    )
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.solvers = ["SCIPY"]

    weights = port.owa_optimization(obj="MinRisk")

    assert weights is not None
    vals = weights["weights"].to_numpy()
    assert np.isclose(vals.sum(), 1.0, atol=1e-4)
    assert np.all(vals >= 0.15 - 1e-4)
    assert np.all(vals <= 0.4 + 1e-4)


def test_owa_optimization_gmd_matches_optimization_with_card_and_lowerlng(
    sample_returns,
):
    port = rp.Portfolio(
        returns=sample_returns,
        card=2,
        lowerlng=0.1,
    )
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.solvers = ["SCIPY"]

    w_opt = port.optimization(model="Classic", rm="GMD", obj="MinRisk")
    w_owa = port.owa_optimization(obj="MinRisk")

    assert w_opt is not None
    assert w_owa is not None
    np.testing.assert_allclose(
        w_owa["weights"].to_numpy(),
        w_opt["weights"].to_numpy(),
        atol=1e-3,
    )
