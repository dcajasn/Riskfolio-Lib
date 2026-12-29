"""Descriptive checks only. No parameter selection uses these slices."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .market import Market


def macro_regimes(market: Market, index: pd.DatetimeIndex) -> dict:
    """Classify a close-to-close return using only previous-session information."""
    rules = market.cfg.model
    result = {}

    def known(key, dates):
        if key not in market.macro:
            return pd.Series(np.nan, index=dates)
        values = market.macro[key].copy()
        values.index = market.releases[key]
        age = 45 if key in ("pmi", "cpi_yoy", "gpr") else 12
        return values.reindex(dates, method="ffill", tolerance=pd.Timedelta(days=age))

    pmi = known("pmi", index)
    rates = known("cn10", index)
    old = known("cn10", index - pd.Timedelta(days=90))
    rising = (rates - old.to_numpy()) * 100 >= rules["macro_rate_rise_bp"]
    for name, flag in [
        ("pmi_under_50", pmi < rules["macro_pmi"]),
        ("pmi_at_least_50", pmi >= rules["macro_pmi"]),
        ("cpi_at_least_3pct", known("cpi_yoy", index) >= rules["macro_cpi_pct"]),
        ("cn10_rising", rising),
        ("vix_at_least_30", known("vix", index) >= rules["macro_vix"]),
        ("gpr_at_least_200", known("gpr", index) >= rules["macro_gpr"]),
    ]:
        result[name] = flag.shift(1, fill_value=False)
    return result


def describe(nav, masks):
    returns = nav.pct_change(fill_method=None)
    monthly = nav.groupby(nav.index.to_period("M")).last()
    # Exclude the first partial month as a return and the unfinished final month.
    monthly = monthly.iloc[:-1]
    rolling = {}
    for n in (12, 36):
        values = monthly.pct_change(n, fill_method=None).dropna()
        if len(values):
            rolling[f"{n}m"] = {
                "windows": len(values),
                "minimum": float(values.min()),
                "maximum": float(values.max()),
                "worst_end": str(values.idxmin()),
                "loss_fraction": float((values < 0).mean()),
            }
    groups = {}
    for name, mask in masks.items():
        observed = returns[mask].dropna()
        if len(observed):
            groups[name] = {
                "sessions": len(observed),
                "mean_daily_bp": float(observed.mean() * 10000),
                "std_daily_bp": float(observed.std(ddof=0) * 10000),
                "worst_day": float(observed.min()),
            }
    return {"rolling": rolling, "regimes": groups}
