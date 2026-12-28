import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm

import riskfolio.external.cppfunctions as cf
import riskfolio.src.ParamsEstimation as pe


@pytest.fixture
def factor_model_data():
    rng = np.random.default_rng(42)
    n_samples = 200
    factors = pd.DataFrame(
        rng.normal(0.001, 0.02, (n_samples, 4)),
        columns=["F1", "F2", "F3", "F4"],
    )
    loadings = np.array(
        [
            [0.5, 0.2, 0.0, -0.1],
            [0.1, 0.7, 0.3, 0.0],
            [0.0, -0.2, 0.6, 0.4],
            [0.3, 0.1, 0.2, 0.5],
            [-0.1, 0.4, 0.1, 0.2],
        ]
    )
    alpha = np.array([0.001, -0.0005, 0.002, 0.0002, -0.001])
    noise = rng.normal(0.0, 0.005, (n_samples, 5))
    assets = pd.DataFrame(
        alpha + factors.to_numpy() @ loadings.T + noise,
        columns=[f"A{i}" for i in range(5)],
    )
    B_no_const = pd.DataFrame(
        loadings, index=assets.columns, columns=factors.columns
    )
    return factors, assets, B_no_const


@pytest.mark.parametrize(
    "method_cov",
    [
        "hist",
        "semi",
        "ewma1",
        "ewma2",
        "ledoit",
        "oas",
        "shrunk",
        "gl",
        "jlogo",
        "fixed",
        "spectral",
        "shrink",
        "gerber1",
        "gerber2",
    ],
)
def test_risk_factors_const_true_all_cov_methods(factor_model_data, method_cov):
    X, Y, _ = factor_model_data
    mu, cov, returns, B, skew, kurt = pe.risk_factors(
        X=X, Y=Y, const=True, method_cov=method_cov
    )

    assert "const" in B.columns
    assert np.all(np.isfinite(mu.to_numpy()))
    assert np.all(np.isfinite(cov.to_numpy()))
    assert np.all(np.isfinite(returns.to_numpy()))
    assert skew is None and kurt is None
    np.testing.assert_allclose(cov.to_numpy(), cov.to_numpy().T, atol=1e-12)

    S_f = pe.covar_matrix(X, method=method_cov).to_numpy()
    B_f = B.iloc[:, 1:].to_numpy()
    residuals = Y.to_numpy() - returns.to_numpy()
    expected_cov = B_f @ S_f @ B_f.T + np.diag(np.var(residuals, ddof=1, axis=0))
    np.testing.assert_allclose(cov.to_numpy(), expected_cov, atol=1e-12)


@pytest.mark.parametrize("method_kurt", ["hist", "semi", "fixed", "spectral", "shrink"])
def test_risk_factors_const_true_higher_comoments_all_kurt_methods(
    factor_model_data, method_kurt
):
    X, Y, _ = factor_model_data
    mu, cov, returns, B, skew, kurt = pe.risk_factors(
        X=X,
        Y=Y,
        const=True,
        method_cov="fixed",
        method_kurt=method_kurt,
        higher_comoments=True,
    )

    n_assets = Y.shape[1]
    assert cov.shape == (n_assets, n_assets)
    assert skew.shape == (n_assets, n_assets**2)
    assert kurt.shape == (n_assets**2, n_assets**2)
    assert np.all(np.isfinite(mu.to_numpy()))
    assert np.all(np.isfinite(cov.to_numpy()))
    assert np.all(np.isfinite(skew.to_numpy()))
    assert np.all(np.isfinite(kurt.to_numpy()))


@pytest.mark.parametrize("method_kurt", ["hist", "semi"])
def test_risk_factors_hist_exact_parity_with_padded_constant(
    factor_model_data, method_kurt
):
    X, Y, _ = factor_model_data
    mu, cov, returns, B, skew, kurt = pe.risk_factors(
        X=X,
        Y=Y,
        const=True,
        method_cov="hist",
        method_kurt=method_kurt,
        higher_comoments=True,
    )

    X1 = sm.add_constant(X)
    B_ = B.to_numpy()
    S_f_padded = pe.covar_matrix(X1, method="hist").to_numpy()
    e = Y.to_numpy() - X1.to_numpy() @ B_.T
    expected_cov = B_ @ S_f_padded @ B_.T + np.diag(np.var(e, ddof=1, axis=0))
    expected_skew = (
        B_ @ cf.coskewness_matrix(X1).to_numpy() @ np.kron(B_, B_).T
        + cf.residuals_coskewness_fm(e)
    )
    expected_kurt = (
        np.kron(B_, B_)
        @ pe.cokurt_matrix(X1, method=method_kurt).to_numpy()
        @ np.kron(B_, B_).T
        + cf.residuals_cokurtosis_fm(B_, S_f_padded, e)
    )

    np.testing.assert_allclose(cov.to_numpy(), expected_cov, atol=1e-14)
    np.testing.assert_allclose(skew.to_numpy(), expected_skew, atol=1e-14)
    np.testing.assert_allclose(kurt.to_numpy(), expected_kurt, atol=1e-14)


@pytest.mark.parametrize(
    "method_cov",
    ["hist", "ledoit", "oas", "shrunk", "gl", "jlogo", "fixed", "spectral", "shrink"],
)
def test_risk_factors_const_false_matches_zero_intercept_const_true(
    factor_model_data, method_cov
):
    X, Y, B_no_const = factor_model_data
    B_zero_const = B_no_const.copy()
    B_zero_const.insert(0, "const", 0.0)

    res_no_const = pe.risk_factors(
        X=X,
        Y=Y,
        B=B_no_const,
        const=False,
        method_cov=method_cov,
        method_kurt="fixed",
        higher_comoments=True,
    )
    res_with_const = pe.risk_factors(
        X=X,
        Y=Y,
        B=B_zero_const,
        const=True,
        method_cov=method_cov,
        method_kurt="fixed",
        higher_comoments=True,
    )

    for idx in (0, 1, 2, 4, 5):
        np.testing.assert_allclose(
            res_with_const[idx].to_numpy(),
            res_no_const[idx].to_numpy(),
            atol=1e-14,
        )


def test_risk_factors_nonzero_intercept_does_not_affect_factor_covariance(
    factor_model_data,
):
    X, Y, B_no_const = factor_model_data
    alpha = np.array([0.05, -0.03, 0.02, 0.01, -0.04])
    Y_shifted = Y + alpha

    B_zero = B_no_const.copy()
    B_zero.insert(0, "const", 0.0)
    B_shifted = B_no_const.copy()
    B_shifted.insert(0, "const", alpha)

    for method_cov in ("hist", "ledoit", "shrunk", "fixed"):
        mu0, cov0, _, _, _, _ = pe.risk_factors(
            X=X, Y=Y, B=B_zero, const=True, method_cov=method_cov
        )
        mu1, cov1, _, _, _, _ = pe.risk_factors(
            X=X, Y=Y_shifted, B=B_shifted, const=True, method_cov=method_cov
        )
        np.testing.assert_allclose(cov1.to_numpy(), cov0.to_numpy(), atol=1e-14)
        np.testing.assert_allclose(
            mu1.to_numpy() - mu0.to_numpy(), alpha.reshape(1, -1), atol=1e-14
        )


def test_risk_factors_const_false_with_const_column_in_B(factor_model_data):
    X, Y, _ = factor_model_data
    B = pe.loadings_matrix(X=X, Y=Y)
    mu, cov, returns, B_out, _, _ = pe.risk_factors(
        X=X, Y=Y, B=B, const=False, method_cov="fixed"
    )
    assert "const" in B_out.columns
    assert np.all(np.isfinite(mu.to_numpy()))
    assert np.all(np.isfinite(cov.to_numpy()))
    assert np.all(np.isfinite(returns.to_numpy()))


def test_risk_factors_single_factor_with_const(factor_model_data):
    X, Y, _ = factor_model_data
    X_single = X[["F1"]]
    mu, cov, returns, B, skew, kurt = pe.risk_factors(
        X=X_single, Y=Y, const=True, method_cov="hist", higher_comoments=True
    )
    n_assets = Y.shape[1]
    assert B.shape == (n_assets, 2)
    assert cov.shape == (n_assets, n_assets)
    assert skew.shape == (n_assets, n_assets**2)
    assert kurt.shape == (n_assets**2, n_assets**2)
    assert np.all(np.isfinite(mu.to_numpy()))
    assert np.all(np.isfinite(cov.to_numpy()))
    assert np.all(np.isfinite(returns.to_numpy()))
    assert np.all(np.isfinite(skew.to_numpy()))
    assert np.all(np.isfinite(kurt.to_numpy()))
