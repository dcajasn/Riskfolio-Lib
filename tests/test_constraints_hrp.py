import pandas as pd
import pandas.testing as pdt

import riskfolio.src.ConstraintsFunctions as cf


def _make_asset_classes(asset_col="Assets"):
    return pd.DataFrame(
        {
            asset_col: ["META", "GOOGL", "NFLX", "BAC", "WFC", "TLT", "SHV"],
            "Class 1": [
                "Equity",
                "Equity",
                "Equity",
                "Equity",
                "Equity",
                "Fixed Income",
                "Fixed Income",
            ],
            "Class 2": [
                "Technology",
                "Technology",
                "Technology",
                "Financial",
                "Financial",
                "Treasury",
                "Treasury",
            ],
        }
    )


def _make_constraints():
    return pd.DataFrame(
        {
            "Disabled": [False, False, False, False, False, False],
            "Type": [
                "Assets",
                "Assets",
                "All Assets",
                "All Assets",
                "Each asset in a class",
                "Each asset in a class",
            ],
            "Set": ["", "", "", "", "Class 1", "Class 2"],
            "Position": ["BAC", "META", "", "", "Equity", "Treasury"],
            "Sign": [">=", "<=", "<=", ">=", "<=", "<="],
            "Weight": [0.02, 0.085, 0.09, 0.01, 0.07, 0.06],
        }
    )


def test_hrp_constraints_custom_asset_column_name():
    asset_classes_default = _make_asset_classes("Assets")
    asset_classes_custom = _make_asset_classes("Ticker")
    constraints = _make_constraints()

    w_max_default, w_min_default = cf.hrp_constraints(
        constraints, asset_classes_default
    )
    w_max_custom, w_min_custom = cf.hrp_constraints(
        constraints, asset_classes_custom
    )

    pdt.assert_series_equal(w_max_custom, w_max_default)
    pdt.assert_series_equal(w_min_custom, w_min_default)

    expected_max = pd.Series(
        {
            "META": 0.07,
            "GOOGL": 0.07,
            "NFLX": 0.07,
            "BAC": 0.07,
            "WFC": 0.07,
            "TLT": 0.06,
            "SHV": 0.06,
        }
    )
    expected_min = pd.Series(
        {
            "META": 0.01,
            "GOOGL": 0.01,
            "NFLX": 0.01,
            "BAC": 0.02,
            "WFC": 0.01,
            "TLT": 0.01,
            "SHV": 0.01,
        }
    )
    pdt.assert_series_equal(w_max_custom, expected_max)
    pdt.assert_series_equal(w_min_custom, expected_min)


def test_hrp_constraints_custom_asset_column_lower_bound_in_class():
    asset_classes = _make_asset_classes("Symbol")
    constraints = pd.DataFrame(
        {
            "Disabled": [False, False, True],
            "Type": [
                "Each asset in a class",
                "Each asset in a class",
                "Each asset in a class",
            ],
            "Set": ["Class 2", "Class 1", "Class 1"],
            "Position": ["Technology", "Fixed Income", "Equity"],
            "Sign": [">=", "<=", ">="],
            "Weight": [0.05, 0.25, 0.99],
        }
    )

    w_max, w_min = cf.hrp_constraints(constraints, asset_classes)

    expected_max = pd.Series(
        {
            "META": 1.0,
            "GOOGL": 1.0,
            "NFLX": 1.0,
            "BAC": 1.0,
            "WFC": 1.0,
            "TLT": 0.25,
            "SHV": 0.25,
        }
    )
    expected_min = pd.Series(
        {
            "META": 0.05,
            "GOOGL": 0.05,
            "NFLX": 0.05,
            "BAC": 0.0,
            "WFC": 0.0,
            "TLT": 0.0,
            "SHV": 0.0,
        }
    )
    pdt.assert_series_equal(w_max, expected_max)
    pdt.assert_series_equal(w_min, expected_min)


def test_hrp_constraints_filtered_non_range_index():
    asset_classes = _make_asset_classes("Ticker").sort_values(by=["Ticker"])
    full_constraints = _make_constraints()
    filtered = full_constraints[full_constraints["Type"] != "All Assets"]
    original_index = filtered.index.copy()

    w_max, w_min = cf.hrp_constraints(filtered, asset_classes)

    # Ensure caller's DataFrame index is preserved
    pdt.assert_index_equal(filtered.index, original_index)

    expected_max = pd.Series(
        {
            "BAC": 0.07,
            "GOOGL": 0.07,
            "META": 0.07,
            "NFLX": 0.07,
            "SHV": 0.06,
            "TLT": 0.06,
            "WFC": 0.07,
        }
    )
    expected_min = pd.Series(
        {
            "BAC": 0.02,
            "GOOGL": 0.0,
            "META": 0.0,
            "NFLX": 0.0,
            "SHV": 0.0,
            "TLT": 0.0,
            "WFC": 0.0,
        }
    )
    pdt.assert_series_equal(w_max, expected_max)
    pdt.assert_series_equal(w_min, expected_min)


def test_hrp_constraints_string_index():
    asset_classes = _make_asset_classes("Ticker")
    constraints = _make_constraints()
    constraints.index = [f"rule_{i}" for i in range(len(constraints))]

    w_max, w_min = cf.hrp_constraints(constraints, asset_classes)
    w_max_ref, w_min_ref = cf.hrp_constraints(
        _make_constraints(), _make_asset_classes("Assets")
    )

    pdt.assert_series_equal(w_max, w_max_ref)
    pdt.assert_series_equal(w_min, w_min_ref)


def test_hrp_constraints_empty_dataframe():
    asset_classes = _make_asset_classes("Ticker")
    empty_constraints = pd.DataFrame(
        columns=["Disabled", "Type", "Set", "Position", "Sign", "Weight"]
    )

    w_max, w_min = cf.hrp_constraints(empty_constraints, asset_classes)

    expected_max = pd.Series(1.0, index=asset_classes["Ticker"].tolist())
    expected_min = pd.Series(0.0, index=asset_classes["Ticker"].tolist())
    pdt.assert_series_equal(w_max, expected_max)
    pdt.assert_series_equal(w_min, expected_min)
