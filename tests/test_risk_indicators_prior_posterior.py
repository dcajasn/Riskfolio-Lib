import numpy as np
import pandas as pd
import pytest

import riskfolio.src.RiskFunctions as rk


@pytest.fixture
def sample_data():
    rng = np.random.default_rng(42)
    T = 60
    returns = rng.normal(0.001, 0.02, (T, 1))
    prior = np.full(T, 1.0 / T)
    posterior = rng.dirichlet(np.ones(T))
    return returns, prior, posterior


def test_scalar_alpha_matches_direct_indicators(sample_data):
    returns, prior, posterior = sample_data
    alpha = 0.05
    kappa = 0.30

    df = rk.indicators_prior_posterior(
        X=returns,
        prior=prior,
        posterior=posterior,
        alpha=alpha,
        kappa=kappa,
    )

    assert list(df.columns) == ["A", "B", "C"]
    assert df.shape == (8, 3)

    prior_col = prior.reshape(-1, 1)
    post_col = posterior.reshape(-1, 1)

    for col_name, probs in [("B", prior_col), ("C", post_col)]:
        vals = df[col_name].to_numpy()
        expected_mean = np.average(returns, axis=0, weights=probs).item()
        expected_std = rk.Sharpe_Risk(
            returns=returns, w=np.ones((1, 1)), rm="MV", alpha=alpha, probs=probs
        )
        expected_skew = (
            np.average((returns - expected_mean) ** 3, axis=0, weights=probs).item()
            / expected_std**3
        )
        expected_kurt = (
            np.average((returns - expected_mean) ** 4, axis=0, weights=probs).item()
            / expected_std**4
            - 3
        )
        expected_var = rk.Sharpe_Risk(
            returns=returns, w=np.ones((1, 1)), rm="VaR", alpha=alpha, probs=probs
        )
        expected_cvar = rk.Sharpe_Risk(
            returns=returns, w=np.ones((1, 1)), rm="CVaR", alpha=alpha, probs=probs
        )
        expected_evar = rk.Sharpe_Risk(
            returns=returns, w=np.ones((1, 1)), rm="EVaR", alpha=alpha, probs=probs
        )
        expected_rlvar = rk.Sharpe_Risk(
            returns=returns,
            w=np.ones((1, 1)),
            rm="RLVaR",
            alpha=alpha,
            kappa=kappa,
            probs=probs,
        )

        expected = np.array(
            [
                expected_mean,
                expected_std,
                expected_skew,
                expected_kurt,
                expected_var,
                expected_cvar,
                expected_evar,
                expected_rlvar,
            ]
        )
        np.testing.assert_allclose(vals, expected, rtol=1e-6, atol=1e-8)


def test_list_alpha_uses_matching_scalar_per_risk_measure(sample_data):
    returns, prior, posterior = sample_data
    alphas = [0.01, 0.05, 0.10, 0.15]
    kappa = 0.30

    df = rk.indicators_prior_posterior(
        X=returns,
        prior=prior,
        posterior=posterior,
        alpha=alphas,
        kappa=kappa,
    )

    assert "1.00%" in df.loc[4, "A"]
    assert "5.00%" in df.loc[5, "A"]
    assert "10.00%" in df.loc[6, "A"]
    assert "15.00%" in df.loc[7, "A"]

    prior_col = prior.reshape(-1, 1)
    post_col = posterior.reshape(-1, 1)

    for col_name, probs in [("B", prior_col), ("C", post_col)]:
        assert df.loc[4, col_name] == pytest.approx(
            rk.Sharpe_Risk(
                returns=returns,
                w=np.ones((1, 1)),
                rm="VaR",
                alpha=alphas[0],
                probs=probs,
            )
        )
        assert df.loc[5, col_name] == pytest.approx(
            rk.Sharpe_Risk(
                returns=returns,
                w=np.ones((1, 1)),
                rm="CVaR",
                alpha=alphas[1],
                probs=probs,
            )
        )
        assert df.loc[6, col_name] == pytest.approx(
            rk.Sharpe_Risk(
                returns=returns,
                w=np.ones((1, 1)),
                rm="EVaR",
                alpha=alphas[2],
                probs=probs,
            )
        )
        assert df.loc[7, col_name] == pytest.approx(
            rk.Sharpe_Risk(
                returns=returns,
                w=np.ones((1, 1)),
                rm="RLVaR",
                alpha=alphas[3],
                kappa=kappa,
                probs=probs,
            )
        )


def test_uniform_list_alpha_equals_scalar_alpha(sample_data):
    returns, prior, posterior = sample_data
    df_scalar = rk.indicators_prior_posterior(
        X=returns, prior=prior, posterior=posterior, alpha=0.05
    )
    df_list = rk.indicators_prior_posterior(
        X=returns, prior=prior, posterior=posterior, alpha=[0.05, 0.05, 0.05, 0.05]
    )

    assert df_list["A"].tolist() == df_scalar["A"].tolist()
    np.testing.assert_allclose(
        df_list["B"].to_numpy(), df_scalar["B"].to_numpy(), rtol=1e-7, atol=1e-8
    )
    np.testing.assert_allclose(
        df_list["C"].to_numpy(), df_scalar["C"].to_numpy(), rtol=1e-7, atol=1e-8
    )


@pytest.mark.parametrize("bad_alpha", [[0.05, 0.10], [0.01, 0.02, 0.03, 0.04, 0.05]])
def test_invalid_list_alpha_length_raises(sample_data, bad_alpha):
    returns, _, _ = sample_data
    with pytest.raises(ValueError, match="4 elements"):
        rk.indicators_prior_posterior(X=returns, alpha=bad_alpha)


@pytest.mark.parametrize(
    "shape_fn",
    [
        lambda w: w,
        lambda w: w.tolist(),
        lambda w: w.reshape(-1, 1),
        lambda w: w.reshape(1, -1),
        lambda w: pd.Series(w),
        lambda w: pd.DataFrame(w),
        lambda w: pd.DataFrame(w.reshape(1, -1)),
    ],
    ids=[
        "1d_ndarray",
        "list",
        "2d_col",
        "2d_row",
        "series",
        "df_col",
        "df_row",
    ],
)
@pytest.mark.parametrize(
    "alpha", [0.05, [0.01, 0.05, 0.10, 0.15]], ids=["scalar", "list"]
)
def test_prior_posterior_input_shapes_match_1d(sample_data, shape_fn, alpha):
    returns, prior, posterior = sample_data
    baseline = rk.indicators_prior_posterior(
        X=returns, prior=prior, posterior=posterior, alpha=alpha
    )
    actual = rk.indicators_prior_posterior(
        X=returns,
        prior=shape_fn(prior),
        posterior=shape_fn(posterior),
        alpha=alpha,
    )

    assert actual["A"].tolist() == baseline["A"].tolist()
    np.testing.assert_allclose(
        actual["B"].to_numpy(), baseline["B"].to_numpy(), rtol=1e-7, atol=1e-8
    )
    np.testing.assert_allclose(
        actual["C"].to_numpy(), baseline["C"].to_numpy(), rtol=1e-7, atol=1e-8
    )


def test_none_prior_or_posterior_with_list_alpha(sample_data):
    returns, _, posterior = sample_data
    df_none = rk.indicators_prior_posterior(
        X=returns, prior=None, posterior=None, alpha=[0.01, 0.05, 0.10, 0.15]
    )
    np.testing.assert_allclose(
        df_none["B"].to_numpy(), df_none["C"].to_numpy(), rtol=1e-7, atol=1e-8
    )

    df_mixed = rk.indicators_prior_posterior(
        X=returns,
        prior=None,
        posterior=pd.DataFrame(posterior.reshape(1, -1)),
        alpha=[0.01, 0.05, 0.10, 0.15],
    )
    np.testing.assert_allclose(
        df_mixed["B"].to_numpy(), df_none["B"].to_numpy(), rtol=1e-7, atol=1e-8
    )
    assert np.all(np.isfinite(df_mixed["C"].to_numpy()))
