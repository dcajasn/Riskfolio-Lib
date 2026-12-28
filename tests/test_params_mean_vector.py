import warnings

import numpy as np
import pandas as pd
import pytest

import riskfolio.src.ParamsEstimation as pe


@pytest.fixture
def single_asset_df():
    rng = np.random.default_rng(42)
    return pd.DataFrame({"A": rng.normal(0.01, 0.02, 50)})


@pytest.fixture
def multi_asset_df():
    rng = np.random.default_rng(7)
    return pd.DataFrame(
        {
            "A": rng.normal(0.01, 0.02, 100),
            "B": rng.normal(0.02, 0.03, 100),
            "C": rng.normal(-0.005, 0.015, 100),
        }
    )


@pytest.mark.parametrize("method", ["JS", "BS", "BOP"])
@pytest.mark.parametrize("target", ["b1", "b2", "b3"])
def test_single_asset_shrinkage_methods(single_asset_df, method, target):
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        res = pe.mean_vector(single_asset_df, method=method, target=target)

    assert isinstance(res, pd.DataFrame)
    assert res.shape == (1, 1)
    assert list(res.columns) == ["A"]
    assert np.isfinite(res.iloc[0, 0])

    sample_mean = float(single_asset_df["A"].mean())
    if method == "BS" and target == "b3":
        T = len(single_asset_df)
        var = float(np.cov(single_asset_df["A"], ddof=1))
        b = var / T
        alpha = 3.0 / (3.0 + T * (sample_mean - b) ** 2 / var)
        expected = (1.0 - alpha) * sample_mean + alpha * b
        assert res.iloc[0, 0] == pytest.approx(expected)
    else:
        assert res.iloc[0, 0] == pytest.approx(sample_mean)


def test_js_zero_denominator_multi_asset_no_nan():
    # Two orthogonal assets with identical sample mean and equal variance so that
    # both (mu - b).T @ (mu - b) == 0 and n * mean(eigvals) - 2 * max(eigvals) == 0.
    base = np.array([1.0, -1.0, 1.0, -1.0] * 10)
    orth = np.array([1.0, 1.0, -1.0, -1.0] * 10)
    df = pd.DataFrame({"A": 0.01 + 0.02 * base, "B": 0.01 + 0.02 * orth})

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        for target in ("b1", "b2"):
            res = pe.mean_vector(df, method="JS", target=target)
            assert np.all(np.isfinite(res.to_numpy()))
            np.testing.assert_allclose(res.to_numpy(), [[0.01, 0.01]], atol=1e-12)


def test_bop_collinear_and_zero_target_multi_asset():
    base = np.array([1.0, -1.0, 1.0, -1.0] * 10)
    orth = np.array([1.0, 1.0, -1.0, -1.0] * 10)

    # Identical means -> mu is collinear with b1/b2/b3.
    df_same_mean = pd.DataFrame({"A": 0.01 + 0.02 * base, "B": 0.01 + 0.03 * orth})
    # Zero grand mean (exact in binary float) -> b1 == 0.
    df_zero_grand = pd.DataFrame({"A": 0.25 + 0.5 * base, "B": -0.25 + 0.75 * orth})

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        for target in ("b1", "b2", "b3"):
            res = pe.mean_vector(df_same_mean, method="BOP", target=target)
            assert np.all(np.isfinite(res.to_numpy()))
            np.testing.assert_allclose(res.to_numpy(), [[0.01, 0.01]], atol=1e-12)

        res_zero = pe.mean_vector(df_zero_grand, method="BOP", target="b1")
        assert np.all(np.isfinite(res_zero.to_numpy()))
        np.testing.assert_allclose(res_zero.to_numpy(), [[0.25, -0.25]], atol=1e-12)


@pytest.mark.parametrize("method", ["hist", "ewma1", "ewma2", "JS", "BS", "BOP"])
def test_multi_asset_all_methods(multi_asset_df, method):
    res = pe.mean_vector(multi_asset_df, method=method)
    assert isinstance(res, pd.DataFrame)
    assert res.shape == (1, 3)
    assert list(res.columns) == ["A", "B", "C"]
    assert np.all(np.isfinite(res.to_numpy()))


def test_ewma_methods_match_pandas(multi_asset_df):
    d = 0.9
    res1 = pe.mean_vector(multi_asset_df, method="ewma1", d=d)
    res2 = pe.mean_vector(multi_asset_df, method="ewma2", d=d)
    exp1 = multi_asset_df.ewm(alpha=1 - d).mean().iloc[[-1]].reset_index(drop=True)
    exp2 = (
        multi_asset_df.ewm(alpha=1 - d, adjust=False)
        .mean()
        .iloc[[-1]]
        .reset_index(drop=True)
    )
    pd.testing.assert_frame_equal(res1, exp1)
    pd.testing.assert_frame_equal(res2, exp2)


def test_bop_multi_asset_matches_formula(multi_asset_df):
    T, n = multi_asset_df.shape
    ones = np.ones((n, 1))
    mu = multi_asset_df.mean().to_numpy().reshape(-1, 1)
    Sigma = np.cov(multi_asset_df, rowvar=False)
    Sigma_inv = np.linalg.inv(Sigma)
    b = ones.T @ mu / n * ones

    num = (mu.T @ Sigma_inv @ mu - n / (T - n)) * (b.T @ Sigma_inv @ b) - (
        mu.T @ Sigma_inv @ b
    ) ** 2
    den = (mu.T @ Sigma_inv @ mu) * (b.T @ Sigma_inv @ b) - (
        mu.T @ Sigma_inv @ b
    ) ** 2
    alpha_1 = num / den
    beta_1 = (1 - alpha_1) * (mu.T @ Sigma_inv @ b) / (b.T @ Sigma_inv @ b)
    expected = (alpha_1 * mu + beta_1 * b).T

    res = pe.mean_vector(multi_asset_df, method="BOP", target="b1")
    np.testing.assert_allclose(res.to_numpy(), expected, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("bad_method", ["unknown", "HIST", "", None])
def test_invalid_method_raises_value_error(multi_asset_df, bad_method):
    with pytest.raises(ValueError, match="Invalid method"):
        pe.mean_vector(multi_asset_df, method=bad_method)


@pytest.mark.parametrize("method", ["JS", "BS", "BOP"])
@pytest.mark.parametrize("bad_target", ["b4", "B1", "", None])
def test_invalid_target_raises_value_error(multi_asset_df, method, bad_target):
    with pytest.raises(ValueError, match="Invalid target"):
        pe.mean_vector(multi_asset_df, method=method, target=bad_target)


def test_non_dataframe_raises_type_error():
    with pytest.raises(TypeError, match="DataFrame"):
        pe.mean_vector(np.array([[0.01], [0.02]]))
