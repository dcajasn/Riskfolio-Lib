import numpy as np
import pandas as pd
import pytest

import riskfolio.src.ParamsEstimation as pe


@pytest.mark.parametrize("kind", ["stationary", "circular", "moving", "normal"])
@pytest.mark.parametrize("diag", [False, True])
def test_single_asset_uncertainty(kind, diag):
    rng = np.random.default_rng(42)
    returns = pd.DataFrame({"A": rng.normal(0.001, 0.02, 40)})
    if kind == "normal":
        result = pe.normal_simulation(returns, n_sim=200, diag=diag, seed=0)
    else:
        result = pe.bootstrapping(
            returns, kind=kind, n_sim=200, window=3, diag=diag, seed=0
        )

    mu_l, mu_u, cov_l, cov_u, cov_mu, cov_sigma, k_mu, k_sigma = result
    for frame in (mu_l, mu_u, cov_l, cov_u, cov_mu, cov_sigma):
        assert frame.shape == (1, 1)
        assert np.isfinite(frame.iloc[0, 0])
    assert cov_mu.index.tolist() == cov_mu.columns.tolist() == ["A"]
    assert cov_sigma.index.tolist() == cov_sigma.columns.tolist() == ["A-A"]
    assert mu_l.iloc[0, 0] < mu_u.iloc[0, 0]
    assert cov_l.iloc[0, 0] < cov_u.iloc[0, 0]
    assert np.isfinite(k_mu) and k_mu > 0.0
    assert np.isfinite(k_sigma) and k_sigma > 0.0
    if kind == "normal":
        assert cov_mu.iloc[0, 0] == pytest.approx(returns.var().iloc[0] / len(returns))
