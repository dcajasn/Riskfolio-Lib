"""Performance measures shared by cash-flow-adjusted ledgers and simulations."""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from .config import Problem
from .market import Market


def annualized(growth: float, days: int):
    if days <= 0 or growth <= 0:
        return None
    exponent = math.log(growth) * 365.2425 / days
    return math.expm1(exponent) if exponent < 700 else None


def inflation(nav: pd.Series, market: Market) -> dict | None:
    """Chain monthly MoM data only through the latest usable full month."""
    if "cpi_mom" not in market.macro:
        return None
    end = nav.index[-1]
    cpi = market.macro["cpi_mom"][market.releases["cpi_mom"] <= end]
    start_month = nav.index[0].to_period("M")
    if not len(cpi) or cpi.index[-1].to_period("M") <= start_month:
        return None
    last_month = cpi.index[-1].to_period("M")
    dates = pd.period_range(start_month + 1, last_month, freq="M").to_timestamp()
    series = cpi.reindex(dates)
    if series.isna().any():
        return None
    covered = nav.loc[: last_month.end_time]
    if len(covered) < 2:
        return None
    factor = float((1 + series / 100).prod())
    ratio = float(covered.iloc[-1] / covered.iloc[0]) / factor
    days = (covered.index[-1] - covered.index[0]).days
    return {
        "last_month": str(last_month),
        "months": len(series),
        "portfolio_through": str(covered.index[-1].date()),
        "cumulative_cpi": factor - 1,
        "real_total_return": ratio - 1,
        "real_cagr_approx": annualized(ratio, days) if days >= 365 else None,
    }


def summarize(nav: pd.Series, market: Market) -> dict:
    """Input is a positive unit NAV including the initial mark, net of costs."""
    import riskfolio as rp

    if (
        len(nav) < 2
        or nav.min() <= 0
        or not np.isfinite(nav.to_numpy()).all()
        or not nav.index.is_monotonic_increasing
    ):
        raise Problem("净值序列不足或异常，无法计算业绩。")
    first, last = nav.index[0], nav.index[-1]
    days = int((last - first).days)
    change = nav.pct_change(fill_method=None).iloc[1:]
    dd = nav / nav.cummax() - 1
    bottom = dd.idxmin()
    peak = nav.loc[:bottom].idxmax()
    recover = nav.loc[bottom:][nav.loc[bottom:] >= nav.loc[peak]]
    recovered = recover.index[0] if len(recover) else None
    growth = float(nav.iloc[-1] / nav.iloc[0])
    # Riskfolio requires at least two returns. A first-day fee can still cause loss.
    drawdown = (
        -float(rp.MDD_Rel(change.to_numpy())) if len(change) >= 2 else float(dd.min())
    )
    if not math.isclose(drawdown, float(dd.min()), abs_tol=1e-8):
        raise Problem("最大回撤双重核验未通过。")
    years = (1 + change).groupby(change.index.year).prod() - 1
    return {
        "start": str(first.date()),
        "end": str(last.date()),
        "observations": len(change),
        "total_return": growth - 1,
        "cagr": annualized(growth, days) if days >= 365 else None,
        "annual_vol": float(
            change.std() * math.sqrt(market.cfg.model["annual_sessions"])
        )
        if len(change) > 1
        else None,
        "max_drawdown": drawdown,
        "peak": str(peak.date()),
        "trough": str(bottom.date()),
        "recovery": str(recovered.date()) if recovered is not None else None,
        "current_drawdown": float(dd.iloc[-1]),
        "cvar95_daily": float(rp.CVaR_Hist(change.to_numpy()))
        if len(change) >= 20
        else None,
        "worst_day": float(change.min()),
        "worst_year_including_partial": float(years.min()),
        "by_year": {str(k): float(v) for k, v in years.items()},
        "inflation": inflation(nav, market),
    }


def xirr(flows, end_day, final_value):
    """Return no estimate for short, ambiguous or unsolved money-weighted series."""
    if not flows or (end_day - flows[0][0]).days < 365:
        return None
    dates, amounts = zip(*[*flows, (end_day, -final_value)], strict=True)
    years = np.array([(d - dates[0]).days / 365.2425 for d in dates])
    values = np.array(amounts)

    def npv(log_growth):
        return float(values @ np.exp(-years * log_growth))

    roots = []
    grid = np.linspace(-9, 9, 361)
    for a, b in zip(grid[:-1], grid[1:]):
        if npv(a) == 0:
            roots.append(a)
        elif npv(a) * npv(b) < 0:
            roots.append(brentq(npv, a, b))
    return math.expm1(roots[0]) if len(roots) == 1 else None
