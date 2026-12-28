import numpy as np
import pandas as pd
import pytest

import riskfolio.src.ParamsEstimation as pe


def _sample_returns() -> pd.DataFrame:
    rng = np.random.default_rng(42)
    return pd.DataFrame(
        rng.normal(0.001, 0.01, (60, 3)),
        columns=["A", "B", "C"],
    )


def test_entropy_pooling_feasible_equality_view():
    X = _sample_returns()
    target = float(X["A"].mean() + 0.002)
    P_eq = X["A"].to_numpy().reshape(1, -1)
    Q_eq = np.array([[target]])

    mu, cov, skew, kurt, Z = pe.entropy_pooling(X, P_eq=P_eq, Q_eq=Q_eq)

    assert Z.shape == (len(X), 1)
    assert np.all(Z >= 0)
    assert np.isclose(Z.sum(), 1.0)
    assert mu.shape == (1, X.shape[1])
    assert np.isclose(mu["A"].iloc[0], target, atol=1e-5)
    assert cov.shape == (X.shape[1], X.shape[1])
    assert np.allclose(cov.to_numpy(), cov.to_numpy().T, atol=1e-10)
    assert skew is None
    assert kurt is None


def test_entropy_pooling_feasible_inequality_view_with_higher_comoments():
    X = _sample_returns()
    target = float(X["B"].mean() + 0.002)
    P_in = X["B"].to_numpy().reshape(1, -1)
    Q_in = np.array([[target]])

    mu, cov, skew, kurt, Z = pe.entropy_pooling(
        X, P_in=P_in, Q_in=Q_in, higher_comoments=True
    )

    assert Z.shape == (len(X), 1)
    assert np.all(Z >= 0)
    assert np.isclose(Z.sum(), 1.0)
    assert mu["B"].iloc[0] >= target - 1e-5
    assert cov.shape == (X.shape[1], X.shape[1])
    assert skew is not None
    assert kurt is not None


def test_entropy_pooling_contradictory_equality_views_raise_value_error():
    X = _sample_returns()
    P_eq = np.vstack([X["A"].to_numpy(), X["A"].to_numpy()])
    Q_eq = np.array([[0.01], [-0.01]])

    with pytest.raises(ValueError, match="Views are incompatible"):
        pe.entropy_pooling(X, P_eq=P_eq, Q_eq=Q_eq)


def test_entropy_pooling_contradictory_inequality_views_raise_value_error():
    X = _sample_returns()
    P_in = np.vstack([X["A"].to_numpy(), -X["A"].to_numpy()])
    Q_in = np.array([[0.005], [0.005]])

    with pytest.raises(ValueError, match="Views are incompatible"):
        pe.entropy_pooling(X, P_in=P_in, Q_in=Q_in)


def test_entropy_pooling_unattainable_view_raises_value_error():
    X = _sample_returns()
    P_eq = X["A"].to_numpy().reshape(1, -1)
    Q_eq = np.array([[float(X["A"].max() + 1.0)]])

    with pytest.raises(ValueError, match="Views are incompatible"):
        pe.entropy_pooling(X, P_eq=P_eq, Q_eq=Q_eq)
