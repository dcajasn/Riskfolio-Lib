import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.external.cppfunctions as cpp
from riskfolio.src.RiskFunctions import CVaR_Hist


@pytest.fixture
def two_asset_portfolio():
    returns = pd.DataFrame(
        [[0.01, -0.02], [-0.01, 0.02], [0.02, 0.01], [-0.02, -0.01]],
        columns=["A", "B"],
    )
    portfolio = rp.Portfolio(returns=returns)
    portfolio.mu = pd.DataFrame([[0.01, 0.01]], columns=returns.columns)
    portfolio.cov = pd.DataFrame(
        [[0.04, 0.0], [0.0, 0.09]], index=returns.columns, columns=returns.columns
    )
    portfolio.solvers = ["CLARABEL"]
    return portfolio


@pytest.mark.parametrize(
    ("upper_bound", "expected"),
    [(None, [9 / 13, 4 / 13]), (0.5, [0.5, 0.5])],
)
def test_minimum_variance_weights_and_constraints(
    two_asset_portfolio, upper_bound, expected
):
    portfolio = two_asset_portfolio
    if upper_bound is not None:
        portfolio.ainequality = np.array([[1.0, 0.0]])
        portfolio.binequality = np.array([[upper_bound]])

    weights = portfolio.optimization(model="Classic", rm="MV", obj="MinRisk")

    assert weights is not None
    assert weights.index.tolist() == ["A", "B"]
    values = weights.to_numpy().ravel()
    np.testing.assert_allclose(values, expected, atol=1e-4)
    assert values.sum() == pytest.approx(1.0, abs=1e-6)
    assert np.all(values >= -1e-6)
    if upper_bound is not None:
        assert values[0] <= upper_bound + 1e-6


def test_minimum_variance_with_conflicting_constraints_has_no_solution(
    two_asset_portfolio,
):
    portfolio = two_asset_portfolio
    portfolio.ainequality = np.array([[1.0, 0.0], [-1.0, 0.0]])
    portfolio.binequality = np.array([[0.2], [-0.8]])

    assert portfolio.optimization(model="Classic", rm="MV", obj="MinRisk") is None


@pytest.mark.parametrize(
    ("returns", "alpha", "probabilities", "expected"),
    [
        ([-0.10, -0.04, 0.05, 0.08], 0.5, None, 0.07),
        ([-0.10, -0.04, 0.05], 0.2, [0.1, 0.2, 0.7], 0.07),
    ],
)
def test_cvar_matches_hand_calculated_tail(returns, alpha, probabilities, expected):
    assert CVaR_Hist(returns, alpha=alpha, probs=probabilities) == pytest.approx(
        expected
    )


@pytest.mark.parametrize("alpha", [0.0, 1.0])
def test_cvar_rejects_invalid_alpha(alpha):
    with pytest.raises(ValueError, match="alpha"):
        CVaR_Hist([-0.1, 0.1], alpha=alpha)


@pytest.fixture
def moment_data():
    return np.array([[1.0, 2.0], [2.0, -1.0], [-1.0, 3.0], [0.0, 1.0]])


@pytest.mark.parametrize("weighted", [False, True])
@pytest.mark.parametrize("as_dataframe", [False, True])
def test_cpp_covariance_matches_numpy(moment_data, weighted, as_dataframe):
    probs = np.array([0.1, 0.2, 0.3, 0.4]) if weighted else None
    weights = probs if weighted else np.full(len(moment_data), 1 / len(moment_data))
    centered = moment_data - np.average(moment_data, axis=0, weights=weights)
    expected = centered.T @ (weights[:, None] * centered)
    data = (
        pd.DataFrame(moment_data, columns=["A", "B"]) if as_dataframe else moment_data
    )

    result = cpp.covariance_matrix(data, P=probs)

    np.testing.assert_allclose(result, expected, atol=1e-12)
    if as_dataframe:
        assert result.index.tolist() == ["A", "B"]
        assert result.columns.tolist() == ["A", "B"]


@pytest.mark.parametrize("weighted", [False, True])
@pytest.mark.parametrize("as_dataframe", [False, True])
def test_cpp_semi_covariance_matches_numpy(moment_data, weighted, as_dataframe):
    probs = np.array([0.1, 0.2, 0.3, 0.4]) if weighted else None
    weights = probs if weighted else np.full(len(moment_data), 1 / len(moment_data))
    centered = moment_data - np.average(moment_data, axis=0, weights=weights)
    lower = np.minimum(centered, 0.0)
    expected = lower.T @ (weights[:, None] * lower)
    data = (
        pd.DataFrame(moment_data, columns=["A", "B"]) if as_dataframe else moment_data
    )

    result = cpp.semi_covariance_matrix(data, P=probs)

    np.testing.assert_allclose(result, expected, atol=1e-12)
    if as_dataframe:
        assert isinstance(result, pd.DataFrame)
        assert result.index.tolist() == ["A", "B"]
        assert result.columns.tolist() == ["A", "B"]


def test_cpp_semi_covariance_single_asset_dataframe(moment_data):
    single = pd.DataFrame(moment_data[:, :1], columns=["A"])
    centered = moment_data[:, :1] - np.mean(moment_data[:, :1], axis=0)
    lower = np.minimum(centered, 0.0)
    expected = (lower.T @ lower) / len(moment_data)

    result = cpp.semi_covariance_matrix(single)

    assert isinstance(result, pd.DataFrame)
    assert result.index.tolist() == ["A"]
    assert result.columns.tolist() == ["A"]
    np.testing.assert_allclose(result, expected, atol=1e-12)


@pytest.mark.parametrize("weighted", [False, True])
def test_cpp_higher_moments_match_numpy(moment_data, weighted):
    probs = np.array([0.1, 0.2, 0.3, 0.4]) if weighted else None
    weights = probs if weighted else np.full(len(moment_data), 1 / len(moment_data))
    centered = moment_data - np.average(moment_data, axis=0, weights=weights)
    expected_skew = np.einsum(
        "ti,tj,tk,t->ijk", centered, centered, centered, weights
    ).reshape(2, 4)
    expected_kurtosis = np.einsum(
        "ti,tj,tk,tl,t->ijkl", centered, centered, centered, centered, weights
    ).reshape(4, 4)

    np.testing.assert_allclose(
        cpp.coskewness_matrix(moment_data, P=probs), expected_skew, atol=1e-12
    )
    np.testing.assert_allclose(
        cpp.cokurtosis_matrix(moment_data, P=probs), expected_kurtosis, atol=1e-12
    )


def test_distance_correlation_matrix_matches_pairwise_calculation():
    data = np.array(
        [
            [1.0, 4.0, 1.0, 2.0],
            [2.0, 1.0, 1.0, 4.0],
            [3.0, 3.0, 1.0, 1.0],
            [4.0, 2.0, 1.0, 3.0],
        ]
    )
    expected = np.eye(data.shape[1])
    for i in range(data.shape[1]):
        for j in range(i + 1, data.shape[1]):
            expected[i, j] = expected[j, i] = rp.dcorr(data[:, i], data[:, j])

    np.testing.assert_allclose(
        rp.dcorr_matrix(data, block_size=2), expected, atol=1e-12
    )


def test_asset_constraints_encode_limits_and_ignore_disabled_rows():
    asset_classes = pd.DataFrame(
        {"Assets": ["A", "B", "C"], "Class": ["Equity", "Equity", "Bond"]}
    )
    constraints = pd.DataFrame(
        [
            [False, "Assets", "", "A", "<=", 0.4, "", "", "", ""],
            [False, "Classes", "Class", "Equity", ">=", 0.5, "", "", "", ""],
            [True, "Assets", "", "C", "<=", 0.0, "", "", "", ""],
        ],
        columns=[
            "Disabled",
            "Type",
            "Set",
            "Position",
            "Sign",
            "Weight",
            "Type Relative",
            "Relative Set",
            "Relative",
            "Factor",
        ],
    )

    a, b = rp.assets_constraints(constraints, asset_classes)

    np.testing.assert_allclose(a, [[1, 0, 0], [-1, -1, 0]])
    np.testing.assert_allclose(b, [[0.4], [-0.5]])
    assert np.all(a @ np.array([[0.3], [0.3], [0.4]]) <= b)
    assert np.any(a @ np.array([[0.5], [0.1], [0.4]]) > b)


@pytest.fixture
def risk_plot_data():
    names = ["A", "B", "C"]
    returns = pd.DataFrame(
        [[0.01, -0.02, 0.03], [-0.01, 0.02, -0.01], [0.02, 0.01, 0.01]],
        columns=names,
    )
    weights = pd.Series([0.4, 0.3, 0.3], index=names)
    cov = pd.DataFrame(np.diag([0.04, 0.09, 0.16]), index=names, columns=names)
    classes = pd.DataFrame({"Assets": names, "Sector": ["Equity", "Equity", "Bond"]})
    return returns, weights, cov, classes


@pytest.mark.parametrize("classes_col", ["Sector", 1])
def test_risk_contribution_plot_groups_assets(risk_plot_data, classes_col):
    returns, weights, cov, classes = risk_plot_data
    fig, ax = plt.subplots()
    try:
        result = rp.plot_risk_con(
            weights,
            returns,
            cov=cov,
            asset_classes=classes,
            classes_col=classes_col,
            t_factor=1,
            erc_line=False,
            ax=ax,
        )
        contributions = weights.to_numpy() * (cov.to_numpy() @ weights.to_numpy())
        contributions /= np.sqrt(
            weights.to_numpy() @ cov.to_numpy() @ weights.to_numpy()
        )
        expected = {"Bond": contributions[2], "Equity": sum(contributions[:2])}
        labels = [tick.get_text() for tick in ax.get_xticklabels()]
        observed = {label: bar.get_height() for label, bar in zip(labels, ax.patches)}
        assert result is ax
        assert observed == pytest.approx(expected)
    finally:
        plt.close(fig)


def test_risk_contribution_plot_rejects_invalid_class(risk_plot_data):
    returns, weights, cov, classes = risk_plot_data
    with pytest.raises(ValueError, match="classes_col"):
        rp.plot_risk_con(
            weights, returns, cov=cov, asset_classes=classes, classes_col="Unknown"
        )


def test_risk_contribution_plot_rejects_mismatched_asset_labels(risk_plot_data):
    returns, weights, cov, _ = risk_plot_data
    with pytest.raises(ValueError, match="same assets"):
        rp.plot_risk_con(weights, returns[["B", "A", "C"]], cov=cov)
