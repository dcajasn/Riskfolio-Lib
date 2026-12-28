import os

import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.src.RiskFunctions as rk


def _load_returns(n_rows=120, n_assets=6):
    path = os.path.join(os.path.dirname(__file__), "stock_prices.csv")
    prices = pd.read_csv(path, parse_dates=True, index_col=0)
    return prices.pct_change().dropna().iloc[:n_rows, :n_assets]


@pytest.fixture(scope="module")
def returns_2():
    return _load_returns(n_rows=120, n_assets=2)


@pytest.fixture(scope="module")
def returns_6():
    return _load_returns(n_rows=120, n_assets=6)


def _expected_two_asset_weights(returns, rm, **risk_kwargs):
    r0 = rk.Sharpe_Risk(
        returns.iloc[:, [0]], w=np.array([[1.0]]), rm=rm, **risk_kwargs
    )
    r1 = rk.Sharpe_Risk(
        returns.iloc[:, [1]], w=np.array([[1.0]]), rm=rm, **risk_kwargs
    )
    return np.array([r1 / (r0 + r1), r0 / (r0 + r1)])


@pytest.mark.parametrize("rm", ["EXPT", "EDD", "EDD_Rel"])
def test_naive_risk_forwards_tau(returns_6, rm):
    cov = returns_6.cov()
    weights_by_tau = {}
    for tau in (0.05, 0.20):
        port = rp.HCPortfolio(returns=returns_6, tau=tau)
        weights = port._naive_risk(returns_6, cov, rm=rm).ravel()
        risks = np.array(
            [
                rk.Sharpe_Risk(
                    returns_6.iloc[:, [i]],
                    w=np.array([[1.0]]),
                    rm=rm,
                    tau=tau,
                )
                for i in range(returns_6.shape[1])
            ]
        )
        inv_risk = 1.0 / risks
        expected = inv_risk / inv_risk.sum()
        np.testing.assert_allclose(weights, expected, rtol=1e-6, atol=1e-8)
        weights_by_tau[tau] = weights

    assert not np.allclose(weights_by_tau[0.05], weights_by_tau[0.20], atol=1e-4)


@pytest.mark.parametrize(
    ("rm", "params_a", "params_b"),
    [
        ("EXPT", {"tau": 0.05}, {"tau": 0.20}),
        ("EDD", {"tau": 0.05}, {"tau": 0.20}),
        ("EDD_Rel", {"tau": 0.05}, {"tau": 0.20}),
        ("EM", {"p_em": 2}, {"p_em": 5}),
        ("ESM", {"p_esm": 2}, {"p_esm": 5}),
        ("RVRG", {"kappa": 0.3, "kappa_g": 0.1}, {"kappa": 0.3, "kappa_g": 0.8}),
    ],
)
def test_hrp_cluster_risk_forwards_params(returns_2, rm, params_a, params_b):
    w_a = (
        rp.HCPortfolio(returns=returns_2, **params_a)
        .optimization(model="HRP", rm=rm, linkage="ward")
        .to_numpy()
        .ravel()
    )
    w_b = (
        rp.HCPortfolio(returns=returns_2, **params_b)
        .optimization(model="HRP", rm=rm, linkage="ward")
        .to_numpy()
        .ravel()
    )

    expected_a = _expected_two_asset_weights(returns_2, rm, **params_a)
    expected_b = _expected_two_asset_weights(returns_2, rm, **params_b)

    np.testing.assert_allclose(w_a, expected_a, rtol=1e-6, atol=1e-8)
    np.testing.assert_allclose(w_b, expected_b, rtol=1e-6, atol=1e-8)
    assert not np.allclose(w_a, w_b, atol=1e-4)


@pytest.mark.parametrize("model", ["HERC", "HERC2"])
@pytest.mark.parametrize(
    ("rm", "params_a", "params_b"),
    [
        ("EXPT", {"tau": 0.05}, {"tau": 0.20}),
        ("EDD", {"tau": 0.05}, {"tau": 0.20}),
        ("EDD_Rel", {"tau": 0.05}, {"tau": 0.20}),
        ("EM", {"p_em": 2}, {"p_em": 5}),
        ("ESM", {"p_esm": 2}, {"p_esm": 5}),
    ],
)
def test_herc_cluster_risk_forwards_params(returns_2, model, rm, params_a, params_b):
    w_a = (
        rp.HCPortfolio(returns=returns_2, **params_a)
        .optimization(model=model, rm=rm, linkage="ward", k=2)
        .to_numpy()
        .ravel()
    )
    w_b = (
        rp.HCPortfolio(returns=returns_2, **params_b)
        .optimization(model=model, rm=rm, linkage="ward", k=2)
        .to_numpy()
        .ravel()
    )

    expected_a = _expected_two_asset_weights(returns_2, rm, **params_a)
    expected_b = _expected_two_asset_weights(returns_2, rm, **params_b)

    np.testing.assert_allclose(w_a, expected_a, rtol=1e-6, atol=1e-8)
    np.testing.assert_allclose(w_b, expected_b, rtol=1e-6, atol=1e-8)
    assert not np.allclose(w_a, w_b, atol=1e-4)


@pytest.mark.parametrize("obj", ["MinRisk", "ERC"])
@pytest.mark.parametrize("rm", ["EXPT", "EDD"])
def test_nco_forwards_tau(returns_6, obj, rm):
    hc_low = rp.HCPortfolio(returns=returns_6, tau=0.05)
    w_low = hc_low.optimization(model="NCO", obj=obj, rm=rm, linkage="ward", k=2)

    hc_high = rp.HCPortfolio(returns=returns_6, tau=0.20)
    w_high = hc_high.optimization(model="NCO", obj=obj, rm=rm, linkage="ward", k=2)

    assert w_low["weights"].sum() == pytest.approx(1.0, abs=1e-6)
    assert w_high["weights"].sum() == pytest.approx(1.0, abs=1e-6)
    assert not np.allclose(w_low.to_numpy(), w_high.to_numpy(), atol=1e-3)

    # Confirm _opt_w matches direct rp.Portfolio with the same tau.
    mu = returns_6.mean().to_frame().T
    cov = returns_6.cov()
    opt_w = hc_high._opt_w(returns_6, mu, cov, obj=obj, rm=rm).ravel()

    direct_port = rp.Portfolio(returns=returns_6, tau=0.20)
    direct_port.assets_stats(method_mu="hist", method_cov="hist")
    direct_port.solvers = hc_high.solvers
    direct_port.mu = mu
    direct_port.cov = cov
    if obj == "ERC":
        expected = direct_port.rp_optimization(
            model="Classic", rm=rm, rf=0, b=None, hist=True
        ).to_numpy().ravel()
    else:
        expected = direct_port.optimization(
            model="Classic", rm=rm, obj=obj, rf=0, l=2, hist=True
        ).to_numpy().ravel()

    np.testing.assert_allclose(opt_w, expected, rtol=1e-5, atol=1e-6)


@pytest.mark.parametrize("model", ["HRP", "HERC", "HERC2"])
@pytest.mark.parametrize("rm", ["vol", "EXPT"])
def test_all_sharpe_risk_calls_receive_risk_params(monkeypatch, returns_6, model, rm):
    seen_calls = []
    orig_sharpe_risk = rk.Sharpe_Risk

    def spy_sharpe_risk(*args, **kwargs):
        seen_calls.append(kwargs)
        return orig_sharpe_risk(*args, **kwargs)

    monkeypatch.setattr(rk, "Sharpe_Risk", spy_sharpe_risk)

    port = rp.HCPortfolio(
        returns=returns_6,
        tau=0.17,
        kappa=0.35,
        kappa_g=0.45,
        p_em=4,
        p_esm=3,
    )
    weights = port.optimization(model=model, rm=rm, linkage="ward", k=2)

    assert weights["weights"].sum() == pytest.approx(1.0, abs=1e-6)
    assert len(seen_calls) > 0
    for call_kwargs in seen_calls:
        assert call_kwargs["tau"] == 0.17
        assert call_kwargs["kappa"] == 0.35
        assert call_kwargs["kappa_g"] == 0.45
        assert call_kwargs["p_em"] == 4
        assert call_kwargs["p_esm"] == 3


@pytest.mark.parametrize("obj", ["MinRisk", "ERC"])
def test_nco_portfolio_calls_receive_risk_params(monkeypatch, returns_6, obj):
    seen_calls = []
    orig_portfolio = rp.Portfolio

    def spy_portfolio(*args, **kwargs):
        seen_calls.append(kwargs)
        return orig_portfolio(*args, **kwargs)

    monkeypatch.setattr(rp, "Portfolio", spy_portfolio)

    port = rp.HCPortfolio(
        returns=returns_6,
        tau=0.17,
        kappa=0.35,
        kappa_g=0.45,
        p_em=4,
        p_esm=3,
    )
    weights = port.optimization(model="NCO", obj=obj, rm="EXPT", linkage="ward", k=2)

    assert weights["weights"].sum() == pytest.approx(1.0, abs=1e-6)
    assert len(seen_calls) > 0
    for call_kwargs in seen_calls:
        assert call_kwargs["tau"] == 0.17
        assert call_kwargs["kappa"] == 0.35
        assert call_kwargs["kappa_g"] == 0.45
        assert call_kwargs["p_em"] == 4
        assert call_kwargs["p_esm"] == 3
