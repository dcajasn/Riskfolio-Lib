import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.src.ParamsEstimation as pe


@pytest.fixture
def sample_returns():
    rng = np.random.default_rng(42)
    return pd.DataFrame(
        rng.normal(0.001, 0.02, size=(60, 4)),
        columns=["A", "B", "C", "D"],
    )


@pytest.mark.parametrize(
    ("method_k_mu", "method_k_sigma", "expected_mu", "expected_sigma"),
    [
        (1, 2, 1.0, 2.0),
        (1.5, 0.75, 1.5, 0.75),
        (np.int64(3), np.float32(1.25), 3.0, 1.25),
    ],
)
def test_wc_stats_accepts_int_float_and_numpy_k_params(
    sample_returns, method_k_mu, method_k_sigma, expected_mu, expected_sigma
):
    port = rp.Portfolio(returns=sample_returns)
    port.wc_stats(
        box="d",
        ellip="s",
        n_sim=20,
        method_k_mu=method_k_mu,
        method_k_sigma=method_k_sigma,
        seed=0,
    )

    assert isinstance(port.k_mu, float)
    assert isinstance(port.k_sigma, float)
    assert port.k_mu == pytest.approx(expected_mu)
    assert port.k_sigma == pytest.approx(expected_sigma)


def test_wc_stats_general_k_params(sample_returns):
    q = 0.1
    port = rp.Portfolio(returns=sample_returns)
    port.wc_stats(
        box="d",
        ellip="s",
        q=q,
        n_sim=20,
        method_k_mu="general",
        method_k_sigma="general",
        seed=0,
    )

    expected = np.sqrt((1 - q) / q)
    assert port.k_mu == pytest.approx(expected)
    assert port.k_sigma == pytest.approx(expected)


@pytest.mark.parametrize("bad_value", [True, False, np.bool_(True), "invalid", None])
def test_wc_stats_rejects_bool_and_invalid_method_k_mu(sample_returns, bad_value):
    port = rp.Portfolio(returns=sample_returns)
    with pytest.raises(ValueError, match="method_k_mu"):
        port.wc_stats(
            box="d",
            ellip="s",
            n_sim=20,
            method_k_mu=bad_value,
            method_k_sigma=1,
            seed=0,
        )


@pytest.mark.parametrize("bad_value", [True, False, np.bool_(False), "invalid", None])
def test_wc_stats_rejects_bool_and_invalid_method_k_sigma(sample_returns, bad_value):
    port = rp.Portfolio(returns=sample_returns)
    with pytest.raises(ValueError, match="method_k_sigma"):
        port.wc_stats(
            box="d",
            ellip="s",
            n_sim=20,
            method_k_mu=1,
            method_k_sigma=bad_value,
            seed=0,
        )


@pytest.mark.parametrize(
    ("code", "expected_kind"),
    [("s", "stationary"), ("c", "circular"), ("m", "moving")],
)
def test_wc_stats_forwards_diag_and_threshold_to_bootstrapping(
    sample_returns, monkeypatch, code, expected_kind
):
    calls = []
    real_bootstrapping = pe.bootstrapping

    def spy_bootstrapping(*args, **kwargs):
        calls.append(kwargs)
        return real_bootstrapping(*args, **kwargs)

    monkeypatch.setattr(pe, "bootstrapping", spy_bootstrapping)

    port = rp.Portfolio(returns=sample_returns)
    port.wc_stats(
        box=code,
        ellip=code,
        q=0.05,
        n_sim=20,
        window=3,
        diag=True,
        threshold=1e-6,
        seed=0,
    )

    assert len(calls) == 2
    for call in calls:
        assert call["kind"] == expected_kind
        assert call["diag"] is True
        assert call["threshold"] == 1e-6


def test_wc_stats_diag_true_zeroes_off_diagonals_in_bootstrapping(sample_returns):
    port = rp.Portfolio(returns=sample_returns)
    port.wc_stats(
        box="s",
        ellip="s",
        n_sim=25,
        diag=True,
        threshold=1e-6,
        seed=0,
    )

    cov_mu = port.cov_mu.to_numpy()
    cov_sigma = port.cov_sigma.to_numpy()
    np.testing.assert_allclose(cov_mu, np.diag(np.diag(cov_mu)), atol=0.0)
    np.testing.assert_allclose(cov_sigma, np.diag(np.diag(cov_sigma)), atol=0.0)

    _, _, cov_l, cov_u, exp_cov_mu, exp_cov_sigma, exp_k_mu, exp_k_sigma = (
        pe.bootstrapping(
            sample_returns,
            kind="stationary",
            q=0.05,
            n_sim=25,
            window=3,
            diag=True,
            threshold=1e-6,
            seed=0,
        )
    )
    pd.testing.assert_frame_equal(port.cov_l, cov_l)
    pd.testing.assert_frame_equal(port.cov_u, cov_u)
    pd.testing.assert_frame_equal(port.cov_mu, exp_cov_mu)
    pd.testing.assert_frame_equal(port.cov_sigma, exp_cov_sigma)
    assert port.k_mu == pytest.approx(exp_k_mu)
    assert port.k_sigma == pytest.approx(exp_k_sigma)


def test_wc_stats_threshold_affects_bootstrapping_cov_sigma(sample_returns):
    port_default = rp.Portfolio(returns=sample_returns)
    port_default.wc_stats(
        box="s",
        ellip="s",
        n_sim=20,
        threshold=1e-15,
        seed=0,
    )

    port_large = rp.Portfolio(returns=sample_returns)
    port_large.wc_stats(
        box="s",
        ellip="s",
        n_sim=20,
        threshold=1e-3,
        seed=0,
    )

    assert not np.allclose(
        port_default.cov_sigma.to_numpy(),
        port_large.cov_sigma.to_numpy(),
        atol=0.0,
        rtol=1e-6,
    )
    assert port_default.k_sigma != pytest.approx(port_large.k_sigma)

    _, _, _, _, _, exp_cov_sigma, _, exp_k_sigma = pe.bootstrapping(
        sample_returns,
        kind="stationary",
        q=0.05,
        n_sim=20,
        window=3,
        diag=False,
        threshold=1e-3,
        seed=0,
    )
    pd.testing.assert_frame_equal(port_large.cov_sigma, exp_cov_sigma)
    assert port_large.k_sigma == pytest.approx(exp_k_sigma)
