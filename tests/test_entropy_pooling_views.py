import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def sample_ep_data():
    asset_classes = pd.DataFrame(
        {
            "Assets": ["A", "B", "C"],
            "Class": ["Equity", "Equity", "Bond"],
        }
    )
    returns = pd.DataFrame(
        [
            [0.01, 0.03, 0.005],
            [0.02, 0.04, 0.010],
            [-0.01, 0.01, 0.002],
        ],
        columns=["A", "B", "C"],
    )
    return asset_classes, returns


def test_entropy_pooling_views_mean_class_relative_to_asset_equality(sample_ep_data):
    asset_classes, returns = sample_ep_data
    views = pd.DataFrame(
        [
            {
                "Disabled": False,
                "Kind": "Mean",
                "Type": "Classes",
                "Set": "Class",
                "Position": "Equity",
                "Sign": "==",
                "Return": 0.01,
                "Type Relative": "Assets",
                "Relative Set": "",
                "Relative": "C",
                "Factor": "",
            }
        ]
    )

    P_eq, Q_eq, P_in, Q_in = rp.entropy_pooling_views(views, asset_classes, returns)

    expected_p = returns[["A", "B"]].mean(axis=1).to_numpy() - returns["C"].to_numpy()
    np.testing.assert_allclose(P_eq, [expected_p])
    np.testing.assert_allclose(Q_eq, [[0.01]])
    assert P_in is None
    assert Q_in is None


def test_entropy_pooling_views_mean_class_relative_to_asset_with_factor(sample_ep_data):
    asset_classes, returns = sample_ep_data
    views = pd.DataFrame(
        [
            {
                "Disabled": False,
                "Kind": "Mean",
                "Type": "Classes",
                "Set": "Class",
                "Position": "Equity",
                "Sign": "==",
                "Return": 0.005,
                "Type Relative": "Assets",
                "Relative Set": "",
                "Relative": "C",
                "Factor": 2.0,
            }
        ]
    )

    P_eq, Q_eq, P_in, Q_in = rp.entropy_pooling_views(views, asset_classes, returns)

    expected_p = (
        returns[["A", "B"]].mean(axis=1).to_numpy() - 2.0 * returns["C"].to_numpy()
    )
    np.testing.assert_allclose(P_eq, [expected_p])
    np.testing.assert_allclose(Q_eq, [[0.005]])
    assert P_in is None
    assert Q_in is None


def test_entropy_pooling_views_mean_class_relative_to_asset_inequalities(
    sample_ep_data,
):
    asset_classes, returns = sample_ep_data
    views = pd.DataFrame(
        [
            {
                "Disabled": False,
                "Kind": "Mean",
                "Type": "Assets",
                "Set": "",
                "Position": "C",
                "Sign": "==",
                "Return": 0.004,
                "Type Relative": "",
                "Relative Set": "",
                "Relative": "",
                "Factor": "",
            },
            {
                "Disabled": False,
                "Kind": "Mean",
                "Type": "Classes",
                "Set": "Class",
                "Position": "Equity",
                "Sign": ">=",
                "Return": 0.01,
                "Type Relative": "Assets",
                "Relative Set": "",
                "Relative": "C",
                "Factor": "",
            },
            {
                "Disabled": False,
                "Kind": "Mean",
                "Type": "Classes",
                "Set": "Class",
                "Position": "Equity",
                "Sign": "<=",
                "Return": 0.03,
                "Type Relative": "Assets",
                "Relative Set": "",
                "Relative": "C",
                "Factor": "",
            },
        ]
    )

    P_eq, Q_eq, P_in, Q_in = rp.entropy_pooling_views(views, asset_classes, returns)

    diff = returns[["A", "B"]].mean(axis=1).to_numpy() - returns["C"].to_numpy()
    np.testing.assert_allclose(P_eq, [returns["C"].to_numpy()])
    np.testing.assert_allclose(Q_eq, [[0.004]])
    np.testing.assert_allclose(P_in, [diff, -diff])
    np.testing.assert_allclose(Q_in, [[0.01], [-0.03]])
