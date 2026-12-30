import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.mark.parametrize("column", ["rb", "rb_x", "rb_y", "Industry"])
@pytest.mark.parametrize("by_position", [False, True])
def test_class_risk_budgets_are_independent_of_column_name(column, by_position):
    asset_classes = pd.DataFrame(
        {"Assets": ["A", "B", "C"], column: ["Equity", "Bond", "Equity"]}
    )
    classes_col = 1 if by_position else column

    weights = rp.risk_constraint(asset_classes, kind="classes", classes_col=classes_col)

    np.testing.assert_allclose(weights, [[0.25], [0.5], [0.25]])


@pytest.mark.filterwarnings("error::FutureWarning")
@pytest.mark.parametrize(
    "classes",
    [
        [np.nan, np.nan],
        [None, None],
        [pd.NA, pd.NA],
        [pd.NaT, pd.NaT],
        pd.Categorical([np.nan, np.nan]),
        pd.Categorical([np.nan, np.nan], categories=["Equity"]),
    ],
    ids=["nan", "none", "NA", "NaT", "no-categories", "unused-category"],
)
def test_all_missing_classes_return_nan_budgets(classes):
    asset_classes = pd.DataFrame({"Assets": ["A", "B"], "Industry": classes})

    weights = rp.risk_constraint(asset_classes, kind="classes", classes_col="Industry")

    np.testing.assert_array_equal(weights, np.full((2, 1), np.nan), strict=True)


@pytest.mark.filterwarnings("error::FutureWarning")
@pytest.mark.parametrize(
    ("labels", "expected"),
    [
        (["Equity", "Bond", "Equity"], [0.25, 0.5, 0.25]),
        (["Equity", "Bond", "Equity", "Bond"], [0.25] * 4),
    ],
)
def test_unused_categories_receive_no_risk_budget(labels, expected):
    classes = pd.Categorical(labels, categories=["Equity", "Bond", "Cash"])
    asset_classes = pd.DataFrame({"Assets": range(len(labels)), "Industry": classes})

    weights = rp.risk_constraint(asset_classes, kind="classes", classes_col="Industry")

    np.testing.assert_array_equal(weights, np.array(expected)[:, None], strict=True)
