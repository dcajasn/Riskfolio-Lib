import numpy as np
import pandas as pd
import pytest

import riskfolio as rp

VIEW_COLUMNS = [
    "Disabled",
    "Kind",
    "Type",
    "Set",
    "Position",
    "Sign",
    "Return",
    "Type Relative",
    "Relative Set",
    "Relative",
    "Factor",
]


@pytest.fixture
def ep_inputs():
    asset_classes = pd.DataFrame(
        {
            "Assets": ["A", "B", "C"],
            "Class 1": ["Equity", "Equity", "Fixed Income"],
        }
    )
    returns = pd.DataFrame(
        [
            [0.01, 0.02, -0.01],
            [0.02, -0.01, 0.01],
            [-0.01, 0.01, 0.02],
            [0.015, 0.005, 0.0],
        ],
        columns=["A", "B", "C"],
    )
    return asset_classes, returns


def test_entropy_pooling_views_inequality_only(ep_inputs):
    asset_classes, returns = ep_inputs
    views = pd.DataFrame(
        [
            [False, "Mean", "Assets", "", "A", ">=", 0.005, "", "", "", ""],
            [False, "Mean", "Assets", "", "B", "<=", 0.01, "", "", "", ""],
        ],
        columns=VIEW_COLUMNS,
    )

    p_eq, q_eq, p_in, q_in = rp.entropy_pooling_views(views, asset_classes, returns)

    assert p_eq is None
    assert q_eq is None
    assert p_in is not None
    assert q_in is not None
    expected_p_in = np.vstack(
        [
            returns["A"].to_numpy(),
            -returns["B"].to_numpy(),
        ]
    )
    expected_q_in = np.array([[0.005], [-0.01]])
    np.testing.assert_allclose(p_in, expected_p_in)
    np.testing.assert_allclose(q_in, expected_q_in)


def test_entropy_pooling_views_inequality_only_relative_and_class(ep_inputs):
    asset_classes, returns = ep_inputs
    views = pd.DataFrame(
        [
            [False, "Mean", "Assets", "", "A", ">=", 0.002, "Assets", "", "B", ""],
            [False, "Mean", "Classes", "Class 1", "Equity", "<=", 0.01, "", "", "", ""],
        ],
        columns=VIEW_COLUMNS,
    )

    p_eq, q_eq, p_in, q_in = rp.entropy_pooling_views(views, asset_classes, returns)

    assert p_eq is None
    assert q_eq is None
    expected_p_in = np.vstack(
        [
            returns["A"].to_numpy() - returns["B"].to_numpy(),
            -returns[["A", "B"]].mean(axis=1).to_numpy(),
        ]
    )
    expected_q_in = np.array([[0.002], [-0.01]])
    np.testing.assert_allclose(p_in, expected_p_in)
    np.testing.assert_allclose(q_in, expected_q_in)


def test_entropy_pooling_views_equality_only(ep_inputs):
    asset_classes, returns = ep_inputs
    views = pd.DataFrame(
        [
            [False, "Mean", "Assets", "", "A", "==", 0.008, "", "", "", ""],
        ],
        columns=VIEW_COLUMNS,
    )

    p_eq, q_eq, p_in, q_in = rp.entropy_pooling_views(views, asset_classes, returns)

    assert p_in is None
    assert q_in is None
    assert p_eq is not None
    assert q_eq is not None
    np.testing.assert_allclose(p_eq, returns["A"].to_numpy().reshape(1, -1))
    np.testing.assert_allclose(q_eq, np.array([[0.008]]))


def test_entropy_pooling_views_mixed_equality_and_inequality(ep_inputs):
    asset_classes, returns = ep_inputs
    views = pd.DataFrame(
        [
            [False, "Mean", "Assets", "", "A", "==", 0.008, "", "", "", ""],
            [False, "Mean", "Assets", "", "B", ">=", 0.003, "", "", "", ""],
            [False, "Mean", "Assets", "", "C", "<=", 0.012, "", "", "", ""],
            [True, "Mean", "Assets", "", "C", "==", 0.999, "", "", "", ""],
        ],
        columns=VIEW_COLUMNS,
    )

    p_eq, q_eq, p_in, q_in = rp.entropy_pooling_views(views, asset_classes, returns)

    assert p_eq is not None
    assert q_eq is not None
    assert p_in is not None
    assert q_in is not None
    np.testing.assert_allclose(p_eq, returns["A"].to_numpy().reshape(1, -1))
    np.testing.assert_allclose(q_eq, np.array([[0.008]]))
    expected_p_in = np.vstack(
        [
            returns["B"].to_numpy(),
            -returns["C"].to_numpy(),
        ]
    )
    expected_q_in = np.array([[0.003], [-0.012]])
    np.testing.assert_allclose(p_in, expected_p_in)
    np.testing.assert_allclose(q_in, expected_q_in)


def test_entropy_pooling_views_all_disabled_returns_none(ep_inputs):
    asset_classes, returns = ep_inputs
    views = pd.DataFrame(
        [
            [True, "Mean", "Assets", "", "A", ">=", 0.005, "", "", "", ""],
        ],
        columns=VIEW_COLUMNS,
    )

    p_eq, q_eq, p_in, q_in = rp.entropy_pooling_views(views, asset_classes, returns)

    assert p_eq is None
    assert q_eq is None
    assert p_in is None
    assert q_in is None
