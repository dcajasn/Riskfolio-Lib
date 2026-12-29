import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


def test_gerber_zero_counts_only_joint_threshold_crossings():
    returns = pd.DataFrame(
        [[2, 2], [-2, -2], [2, -2], [-2, 0], [0, 2]], columns=["A", "B"]
    ) / 100

    # Two concordant moves, one discordant move and two one-sided moves.
    result = rp.gerber_cov_stat0(returns)
    assert result.index.equals(returns.columns)
    assert result.columns.equals(returns.columns)
    expected = 0.02**2 * np.array([[1, 1 / 3], [1 / 3, 1]])
    np.testing.assert_allclose(result, expected)
    assert rp.gerber_cov_stat1(returns).iloc[0, 1] == pytest.approx(0.02**2 / 5)


def test_gerber_zero_preserves_zero_covariance_without_joint_crossings():
    returns = np.array([[2, 0], [-2, 0], [0, 2], [0, -2]]) / 100

    expected = np.diag(returns.var(axis=0, ddof=1))
    np.testing.assert_allclose(rp.gerber_cov_stat0(returns), expected)


def test_gerber_zero_repairs_indefinite_pairwise_estimate():
    # Each pair has one joint move, with signs that cannot all hold together.
    returns = np.array([[1, 1, 0], [1, 0, 1], [0, 1, -1]]) / 100
    signs = np.array([[1, 1, 1], [1, 1, -1], [1, -1, 1]])
    std = returns.std(axis=0, ddof=1)
    expected = rp.cov_fix(signs * np.outer(std, std), method="clipped")

    np.testing.assert_allclose(rp.gerber_cov_stat0(returns), expected)


def test_gerber_zero_rejects_an_asset_without_threshold_crossings():
    returns = np.array([[1, 0], [-1, 2]])

    with pytest.raises(ValueError):
        rp.gerber_cov_stat0(returns, threshold=0.9)
