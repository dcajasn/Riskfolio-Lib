import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def sample_loadings():
    return pd.DataFrame(
        {
            "const": [0.0004, 0.0002, 0.0000, 0.0006],
            "MTUM": [0.2, 1.0, 0.8, 2.0],
            "USMV": [-0.8, -1.6, -1.0, -1.4],
            "VLUE": [1.5, -0.7, -0.4, 0.1],
        },
        index=["A", "B", "C", "D"],
    )


@pytest.mark.parametrize("value", [0.5, 0.0, -0.3])
def test_factors_constraints_relative_le_sign(sample_loadings, value):
    constraints = pd.DataFrame(
        {
            "Disabled": [False],
            "Factor": ["MTUM"],
            "Sign": ["<="],
            "Value": [value],
            "Relative Factor": ["VLUE"],
        }
    )

    c_mat, d_vec = rp.factors_constraints(constraints, sample_loadings)

    expected_diff = (
        sample_loadings["MTUM"].to_numpy() - sample_loadings["VLUE"].to_numpy()
    )
    np.testing.assert_allclose(c_mat, [expected_diff])
    np.testing.assert_allclose(d_vec, [[value]])

    w_a = np.array([[1.0], [0.0], [0.0], [0.0]])  # MTUM - VLUE = 0.2 - 1.5 = -1.3
    w_d = np.array([[0.0], [0.0], [0.0], [1.0]])  # MTUM - VLUE = 2.0 - 0.1 = 1.9
    assert bool((c_mat @ w_a <= d_vec).item()) is (-1.3 <= value)
    assert bool((c_mat @ w_d <= d_vec).item()) is (1.9 <= value)


@pytest.mark.parametrize("value", [0.5, 0.0, -0.3])
def test_factors_constraints_relative_ge_sign(sample_loadings, value):
    constraints = pd.DataFrame(
        {
            "Disabled": [False],
            "Factor": ["MTUM"],
            "Sign": [">="],
            "Value": [value],
            "Relative Factor": ["VLUE"],
        }
    )

    c_mat, d_vec = rp.factors_constraints(constraints, sample_loadings)

    expected_diff = (
        sample_loadings["MTUM"].to_numpy() - sample_loadings["VLUE"].to_numpy()
    )
    np.testing.assert_allclose(c_mat, [-expected_diff])
    np.testing.assert_allclose(d_vec, [[-value]])

    w_a = np.array([[1.0], [0.0], [0.0], [0.0]])  # MTUM - VLUE = -1.3
    w_d = np.array([[0.0], [0.0], [0.0], [1.0]])  # MTUM - VLUE = 1.9
    assert bool((c_mat @ w_a <= d_vec).item()) is (-1.3 >= value)
    assert bool((c_mat @ w_d <= d_vec).item()) is (1.9 >= value)


@pytest.mark.parametrize("sign", ["<=", ">="])
def test_factors_constraints_relative_matches_assets_constraints_sign(sign):
    loadings = pd.DataFrame(
        {
            "F1": [1.0, 0.0, 0.0],
            "F2": [0.0, 1.0, 0.0],
            "F3": [0.0, 0.0, 1.0],
        }
    )
    factor_constraints = pd.DataFrame(
        {
            "Disabled": [False],
            "Factor": ["F1"],
            "Sign": [sign],
            "Value": [0.0],
            "Relative Factor": ["F2"],
        }
    )
    asset_classes = pd.DataFrame(
        {
            "Assets": ["A", "B", "C"],
            "Class": ["X", "Y", "Z"],
        }
    )
    asset_constraints = pd.DataFrame(
        {
            "Disabled": [False],
            "Type": ["Assets"],
            "Set": [""],
            "Position": ["A"],
            "Sign": [sign],
            "Weight": [""],
            "Type Relative": ["Assets"],
            "Relative Set": [""],
            "Relative": ["B"],
            "Factor": [1.0],
        }
    )

    c_mat, d_vec = rp.factors_constraints(factor_constraints, loadings)
    a_mat, b_vec = rp.assets_constraints(asset_constraints, asset_classes)

    np.testing.assert_allclose(c_mat, a_mat)
    np.testing.assert_allclose(d_vec, b_vec)


def test_factors_constraints_absolute_and_disabled(sample_loadings):
    constraints = pd.DataFrame(
        {
            "Disabled": [False, False, True],
            "Factor": ["MTUM", "VLUE", "USMV"],
            "Sign": ["<=", ">=", "<="],
            "Value": [0.9, 0.3, -1.2],
            "Relative Factor": ["", np.nan, "MTUM"],
        }
    )

    c_mat, d_vec = rp.factors_constraints(constraints, sample_loadings)

    np.testing.assert_allclose(
        c_mat,
        [
            sample_loadings["MTUM"].to_numpy(),
            -sample_loadings["VLUE"].to_numpy(),
        ],
    )
    np.testing.assert_allclose(d_vec, [[0.9], [-0.3]])


@pytest.mark.parametrize(
    ("sign", "value"),
    [("<=", 0.1), (">=", 0.6)],
)
def test_factors_constraints_relative_enforced_in_optimization(sign, value):
    returns = pd.DataFrame(
        [[0.01, -0.02], [-0.01, 0.02], [0.02, 0.01], [-0.02, -0.01]],
        columns=["A", "B"],
    )
    loadings = pd.DataFrame(
        {"F1": [1.0, 0.0], "F2": [0.0, 1.0]},
        index=["A", "B"],
    )
    constraints = pd.DataFrame(
        {
            "Disabled": [False],
            "Factor": ["F1"],
            "Sign": [sign],
            "Value": [value],
            "Relative Factor": ["F2"],
        }
    )
    c_mat, d_vec = rp.factors_constraints(constraints, loadings)

    portfolio = rp.Portfolio(returns=returns)
    portfolio.mu = pd.DataFrame([[0.01, 0.01]], columns=returns.columns)
    portfolio.cov = pd.DataFrame(
        [[0.04, 0.0], [0.0, 0.09]], index=returns.columns, columns=returns.columns
    )
    portfolio.ainequality = c_mat
    portfolio.binequality = d_vec
    portfolio.solvers = ["CLARABEL"]

    weights = portfolio.optimization(model="Classic", rm="MV", obj="MinRisk")
    assert weights is not None

    w = weights.to_numpy().ravel()
    diff = float(loadings["F1"].to_numpy() @ w - loadings["F2"].to_numpy() @ w)
    if sign == "<=":
        assert diff <= value + 1e-5
    else:
        assert diff >= value - 1e-5
