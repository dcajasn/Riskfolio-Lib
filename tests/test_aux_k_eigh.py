import numpy as np
import pandas as pd
import pytest
from scipy import linalg as LA

import riskfolio as rp


@pytest.mark.parametrize("k", [1, 2, 4])
def test_k_eigh_matches_dense_eigh_descending(k):
    rng = np.random.default_rng(42)
    base = rng.normal(size=(10, 10))
    matrix = 0.5 * (base + base.T)

    e_val, e_vec = rp.k_eigh(matrix, k=k)

    full_val, full_vec = LA.eigh(matrix)
    expected_val = full_val[::-1][:k]

    assert e_val.shape == (k,)
    assert e_vec.shape == (matrix.shape[0], k)
    assert e_val.dtype == full_val.dtype
    assert e_vec.dtype == full_vec.dtype
    assert np.all(np.diff(e_val) <= 0)
    np.testing.assert_allclose(e_val, expected_val, atol=1e-10)
    np.testing.assert_allclose(matrix @ e_vec, e_vec * e_val, atol=1e-10)
    np.testing.assert_allclose(e_vec.T @ e_vec, np.eye(k), atol=1e-10)


def test_k_eigh_accepts_dataframe_and_integer_matrix():
    diag_vals = np.array([-3, 1, 5, 2, 9], dtype=np.int64)
    df = pd.DataFrame(np.diag(diag_vals))

    e_val, e_vec = rp.k_eigh(df, k=3)
    full_val, full_vec = LA.eigh(df.to_numpy())

    assert e_val.dtype == full_val.dtype
    assert e_vec.dtype == full_vec.dtype
    np.testing.assert_allclose(e_val, [9.0, 5.0, 2.0], atol=1e-12)
    np.testing.assert_allclose(df.to_numpy() @ e_vec, e_vec * e_val, atol=1e-12)


@pytest.mark.parametrize("rm", ["KT", "SKT"])
def test_portfolio_kurtosis_large_n_uses_k_eigh(rm):
    rng = np.random.default_rng(7)
    returns = pd.DataFrame(
        rng.normal(loc=0.001, scale=0.02, size=(60, 4)),
        columns=["A", "B", "C", "D"],
    )

    port = rp.Portfolio(returns=returns)
    port.assets_stats(method_mu="hist", method_cov="hist", method_kurt="hist")
    port.n_max_kurt = 3
    port.solvers = ["CLARABEL"]

    weights = port.optimization(model="Classic", rm=rm, obj="MinRisk")

    assert weights is not None
    values = weights.to_numpy().ravel()
    assert values.shape == (4,)
    assert np.all(np.isfinite(values))
    assert values.sum() == pytest.approx(1.0, abs=1e-4)
    assert np.all(values >= -1e-4)
