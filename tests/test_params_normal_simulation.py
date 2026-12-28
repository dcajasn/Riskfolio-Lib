import numpy as np
import pandas as pd
import pytest
import scipy.stats as st

import riskfolio as rp
import riskfolio.src.ParamsEstimation as pe


@pytest.fixture
def sample_returns():
    rng = np.random.default_rng(42)
    cov_true = np.array(
        [
            [0.0004, 0.0001, -0.00005],
            [0.0001, 0.0009, 0.00008],
            [-0.00005, 0.00008, 0.00025],
        ]
    )
    mean_true = np.array([0.05, 0.10, -0.02])
    data = rng.multivariate_normal(mean_true, cov_true, size=200)
    return pd.DataFrame(data, columns=["A", "B", "C"])


def test_normal_simulation_cov_bounds_bracket_sample_covariance(sample_returns):
    sample_cov = sample_returns.cov()

    _, _, cov_l_95, cov_u_95, _, _, _, _ = pe.normal_simulation(
        sample_returns, q=0.05, n_sim=6000, seed=0
    )
    _, _, cov_l_80, cov_u_80, _, _, _, _ = pe.normal_simulation(
        sample_returns, q=0.20, n_sim=6000, seed=0
    )

    # Lower/upper covariance box bounds must bracket the sample covariance
    assert np.all(cov_l_95.to_numpy() <= sample_cov.to_numpy())
    assert np.all(sample_cov.to_numpy() <= cov_u_95.to_numpy())
    assert np.all(cov_l_80.to_numpy() <= sample_cov.to_numpy())
    assert np.all(sample_cov.to_numpy() <= cov_u_80.to_numpy())

    # Higher confidence (smaller q) must produce strictly wider covariance intervals
    assert np.all(cov_l_95.to_numpy() < cov_l_80.to_numpy())
    assert np.all(cov_u_95.to_numpy() > cov_u_80.to_numpy())


@pytest.mark.parametrize("q", [0.05, 0.20])
def test_normal_simulation_k_mu_centered_and_matches_chi2(sample_returns, q):
    n_assets = sample_returns.shape[1]

    _, _, _, _, _, _, k_mu, _ = pe.normal_simulation(
        sample_returns, q=q, n_sim=6000, seed=0
    )
    expected_k_mu = np.sqrt(st.chi2.ppf(1 - q, df=n_assets))
    assert k_mu == pytest.approx(expected_k_mu, rel=0.05)

    # Shifting all returns by a constant changes mu but not estimation-error
    # distribution A_mu - mu, so k_mu must be invariant to mean shifts.
    shifted = sample_returns + 1.0
    _, _, _, _, _, _, k_mu_shifted, _ = pe.normal_simulation(
        shifted, q=q, n_sim=6000, seed=0
    )
    assert k_mu_shifted == pytest.approx(k_mu, abs=1e-10)


@pytest.mark.parametrize("diag", [False, True])
def test_normal_simulation_k_sigma_uses_0_to_100_percentile_scale(
    sample_returns, diag
):
    n_assets = sample_returns.shape[1]

    _, _, _, _, _, _, k_mu_95, k_sigma_95 = pe.normal_simulation(
        sample_returns, q=0.05, n_sim=6000, diag=diag, seed=0
    )
    _, _, _, _, _, _, k_mu_80, k_sigma_80 = pe.normal_simulation(
        sample_returns, q=0.20, n_sim=6000, diag=diag, seed=0
    )

    assert k_mu_95 > k_mu_80
    assert k_sigma_95 > k_sigma_80

    if not diag:
        # Symmetric n x n matrix has n*(n+1)/2 free entries
        df_sigma = n_assets * (n_assets + 1) // 2
        assert k_sigma_95 == pytest.approx(
            np.sqrt(st.chi2.ppf(0.95, df=df_sigma)), rel=0.10
        )
        assert k_sigma_80 == pytest.approx(
            np.sqrt(st.chi2.ppf(0.80, df=df_sigma)), rel=0.10
        )


def test_portfolio_wc_stats_normal_simulation_bounds(sample_returns):
    port = rp.Portfolio(returns=sample_returns)
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.wc_stats(box="n", ellip="n", q=0.05, n_sim=2000, seed=0)

    assert np.all(port.cov_l.to_numpy() <= port.cov.to_numpy())
    assert np.all(port.cov.to_numpy() <= port.cov_u.to_numpy())
    assert port.k_mu == pytest.approx(np.sqrt(st.chi2.ppf(0.95, df=3)), rel=0.08)
    assert port.k_sigma > 2.5
