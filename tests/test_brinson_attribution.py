import pandas as pd
import pytest

import riskfolio.src.RiskFunctions as rk


@pytest.fixture
def sample_brinson_inputs():
    # Business days spanning two weeks, with Wed 2020-01-08 omitted (holiday)
    # and weekends 2020-01-04..05, 2020-01-11..12 absent.
    dates = pd.to_datetime(
        [
            "2020-01-02",
            "2020-01-03",
            "2020-01-06",
            "2020-01-07",
            "2020-01-09",
            "2020-01-10",
            "2020-01-13",
        ]
    )
    prices = pd.DataFrame(
        {
            "A": [100.0, 102.0, 105.0, 104.0, 108.0, 110.0, 112.0],
            "B": [50.0, 51.0, 52.0, 53.0, 55.0, 54.0, 56.0],
            "C": [200.0, 198.0, 202.0, 205.0, 204.0, 210.0, 212.0],
        },
        index=dates,
    )
    w = pd.DataFrame({"weights": [0.5, 0.2, 0.3]}, index=["A", "B", "C"])
    wb = pd.DataFrame({"weights": [0.3, 0.4, 0.3]}, index=["A", "B", "C"])
    asset_classes = pd.DataFrame(
        {"Assets": ["A", "B", "C"], "Sector": ["Tech", "Tech", "Finance"]}
    )
    return prices, w, wb, asset_classes


@pytest.mark.parametrize("method", ["nearest", "ffill", "bfill", None])
def test_exact_dates_match_across_methods(sample_brinson_inputs, method):
    prices, w, wb, asset_classes = sample_brinson_inputs

    attr, (start_str, end_str) = rk.BrinsonAttribution(
        prices=prices,
        w=w,
        wb=wb,
        start="2020-01-03",
        end="2020-01-10",
        asset_classes=asset_classes,
        classes_col="Sector",
        method=method,
    )

    assert (start_str, end_str) == ("2020-01-03", "2020-01-10")
    returns = prices.loc["2020-01-10"] / prices.loc["2020-01-03"] - 1.0
    expected_excess = (returns @ w["weights"]) - (returns @ wb["weights"])
    assert attr.loc["Total Excess Return", "Total"] == pytest.approx(expected_excess)


@pytest.mark.parametrize(
    ("start", "end", "method", "expected_dates"),
    [
        # Saturday start: Fri 2020-01-03 is 1 day away, Mon 2020-01-06 is 2 days away
        ("2020-01-04", "2020-01-10", "nearest", ("2020-01-03", "2020-01-10")),
        ("2020-01-04", "2020-01-10", "ffill", ("2020-01-03", "2020-01-10")),
        ("2020-01-04", "2020-01-10", "bfill", ("2020-01-06", "2020-01-10")),
        # Sunday start: Mon 2020-01-06 is 1 day away, Fri 2020-01-03 is 2 days away
        ("2020-01-05", "2020-01-10", "nearest", ("2020-01-06", "2020-01-10")),
        ("2020-01-05", "2020-01-10", "ffill", ("2020-01-03", "2020-01-10")),
        ("2020-01-05", "2020-01-10", "bfill", ("2020-01-06", "2020-01-10")),
        # Mid-week holiday end (Wed 2020-01-08 missing between Tue 07 and Thu 09)
        ("2020-01-02", "2020-01-08", "ffill", ("2020-01-02", "2020-01-07")),
        ("2020-01-02", "2020-01-08", "bfill", ("2020-01-02", "2020-01-09")),
        # Both start and end on weekends
        ("2020-01-04", "2020-01-11", "nearest", ("2020-01-03", "2020-01-10")),
        ("2020-01-04", "2020-01-12", "nearest", ("2020-01-03", "2020-01-13")),
        ("2020-01-04", "2020-01-11", "ffill", ("2020-01-03", "2020-01-10")),
        ("2020-01-04", "2020-01-11", "bfill", ("2020-01-06", "2020-01-13")),
        # Boundary holiday right before first trading day (New Year's Day 2020-01-01)
        ("2020-01-01", "2020-01-10", "nearest", ("2020-01-02", "2020-01-10")),
        ("2020-01-01", "2020-01-10", "bfill", ("2020-01-02", "2020-01-10")),
    ],
)
def test_non_exact_dates_resolve_via_get_indexer(
    sample_brinson_inputs, start, end, method, expected_dates
):
    prices, w, wb, asset_classes = sample_brinson_inputs

    attr, resolved = rk.BrinsonAttribution(
        prices=prices,
        w=w,
        wb=wb,
        start=start,
        end=end,
        asset_classes=asset_classes,
        classes_col="Sector",
        method=method,
    )
    expected_attr, _ = rk.BrinsonAttribution(
        prices=prices,
        w=w,
        wb=wb,
        start=expected_dates[0],
        end=expected_dates[1],
        asset_classes=asset_classes,
        classes_col="Sector",
        method=None,
    )

    assert resolved == expected_dates
    pd.testing.assert_frame_equal(attr, expected_attr)


@pytest.mark.parametrize(
    ("start", "end", "method"),
    [
        # Non-exact dates with method=None
        ("2020-01-04", "2020-01-10", None),
        ("2020-01-03", "2020-01-08", None),
        # Out-of-range dates with method=None
        ("2019-12-31", "2020-01-10", None),
        ("2020-01-03", "2020-01-20", None),
        # Out-of-range dates where directional fill has no match (-1)
        ("2020-01-01", "2020-01-10", "ffill"),
        ("2020-01-01", "2020-01-10", "pad"),
        ("2020-01-03", "2020-01-20", "bfill"),
        ("2020-01-03", "2020-01-20", "backfill"),
        # Missing / NaT date
        (pd.NaT, "2020-01-10", "nearest"),
        ("2020-01-03", pd.NaT, "nearest"),
    ],
)
def test_unmatched_or_out_of_range_dates_raise_value_error(
    sample_brinson_inputs, start, end, method
):
    prices, w, wb, asset_classes = sample_brinson_inputs

    with pytest.raises(ValueError, match="within the prices index"):
        rk.BrinsonAttribution(
            prices=prices,
            w=w,
            wb=wb,
            start=start,
            end=end,
            asset_classes=asset_classes,
            classes_col="Sector",
            method=method,
        )


@pytest.mark.parametrize(
    ("start", "end", "method"),
    [
        ("2020-01-10", "2020-01-03", "nearest"),
        ("2020-01-10", "2020-01-03", None),
        # Reversed weekend dates that map to the same trading day under ffill
        ("2020-01-05", "2020-01-04", "ffill"),
    ],
)
def test_start_after_end_raises_value_error(sample_brinson_inputs, start, end, method):
    prices, w, wb, asset_classes = sample_brinson_inputs

    with pytest.raises(ValueError, match="start"):
        rk.BrinsonAttribution(
            prices=prices,
            w=w,
            wb=wb,
            start=start,
            end=end,
            asset_classes=asset_classes,
            classes_col="Sector",
            method=method,
        )


def test_equal_dates_and_tz_aware_inputs(sample_brinson_inputs):
    prices, w, wb, asset_classes = sample_brinson_inputs

    attr_eq, resolved_eq = rk.BrinsonAttribution(
        prices=prices,
        w=w,
        wb=wb,
        start="2020-01-06",
        end="2020-01-06",
        asset_classes=asset_classes,
        classes_col="Sector",
        method="nearest",
    )
    assert resolved_eq == ("2020-01-06", "2020-01-06")
    assert attr_eq.to_numpy().sum() == pytest.approx(0.0)

    tz_prices = prices.copy()
    tz_prices.index = tz_prices.index.tz_localize("UTC")
    attr_tz, resolved_tz = rk.BrinsonAttribution(
        prices=tz_prices,
        w=w,
        wb=wb,
        start=pd.Timestamp("2020-01-04", tz="UTC"),
        end=pd.Timestamp("2020-01-11", tz="UTC"),
        asset_classes=asset_classes,
        classes_col="Sector",
        method="nearest",
    )
    assert resolved_tz == ("2020-01-03", "2020-01-10")
    assert attr_tz.notna().all().all()
