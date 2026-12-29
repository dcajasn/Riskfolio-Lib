"""Pre-specified comparison. No weights or hyperparameters are fitted here."""

from __future__ import annotations

from .backtest import Backtest
from .config import STRATEGIES, Problem
from .diagnostics import describe, macro_regimes
from .market import Market

DEVELOPMENT_END = "2021-12-31"
SELECTION_START = "2022-01-01"
SELECTION_END = "2023-12-31"
HOLDOUT = "2024-01-01"


def choose(windows: dict) -> dict:
    """Apply protocol v1 only to the two pre-2024 windows."""
    base = windows["permanent"]
    if any(s["combined"]["end"] > SELECTION_END for s in windows.values()):
        raise Problem("选型窗口越过保留期。")
    check = {}
    for name, result in windows.items():
        if name in ("permanent", "macro"):
            continue
        a, b, c = result["development"], result["selection"], result["combined"]
        real = c["inflation"]
        passed = {
            "development_drawdown": a["max_drawdown"]
            >= base["development"]["max_drawdown"],
            "selection_drawdown": b["max_drawdown"]
            >= base["selection"]["max_drawdown"],
            "positive_selection_return": b["total_return"] > 0,
            "beat_cpi": bool(
                real
                and real["last_month"] >= "2023-11"
                and real["real_total_return"] > 0
            ),
        }
        check[name] = {
            "criteria": passed,
            "eligible": all(passed.values()),
            "worst_drawdown": min(a["max_drawdown"], b["max_drawdown"]),
            "turnover": c["gross_turnover_annual"],
        }
    eligible = [k for k in check if check[k]["eligible"]]
    chosen = "permanent"
    if eligible:
        best = max(check[k]["worst_drawdown"] for k in eligible)
        close = [k for k in eligible if best - check[k]["worst_drawdown"] < 0.01]
        chosen = min(
            close, key=lambda k: (k not in {"wide", "steady"}, check[k]["turnover"], k)
        )
    return {
        "selected": chosen,
        "audit": check,
        "excluded": ["macro"],
        "selection_end": SELECTION_END,
        "holdout_start": HOLDOUT,
    }


def selection(engine: Backtest) -> dict:
    if str(engine.market.end.date()) < "2023-12-29":
        raise Problem("历史数据不足以完成预设选型。")
    windows = {}
    for name in STRATEGIES:
        sim = engine.run(name, end=SELECTION_END)
        windows[name] = {
            "development": sim.measures(engine.market, end=DEVELOPMENT_END),
            "selection": sim.measures(engine.market, start=SELECTION_START),
            "combined": sim.measures(engine.market),
        }
    return {"decision": choose(windows), "windows": windows}


def study(market: Market, *, select_only=False) -> dict:
    engine = Backtest(market)
    results = selection(engine)
    if select_only:
        return results
    chosen = results["decision"]["selected"]
    names = list(dict.fromkeys(["permanent", "steady", "erc", "guard", chosen]))
    results.update(full={}, holdout={}, sensitivity={}, diagnostics={})
    masks = macro_regimes(market, market.calendar[market.calendar >= engine.earliest])
    for name in STRATEGIES:
        sim = engine.run(name)
        results["full"][name] = {
            "metrics": sim.measures(market),
            "constraints": dict(sim.constraints),
        }
        results["holdout"][name] = sim.measures(market, start=HOLDOUT)
        results["diagnostics"][name] = describe(sim.nav, masks)
    for label, args in [
        ("holdout_from_cash", {"start": HOLDOUT}),
        ("monthly_10000", {"capital": 10000, "monthly": 10000}),
        ("small_10000", {"capital": 10000}),
        ("retail_100000", {"capital": 100000}),
        ("large_1000000", {"capital": 1000000}),
        ("double_cost", {"cost_multiplier": 2}),
        ("delay_3_sessions", {"delay": 3}),
        ("money_fund_proxy", {"sweep": True}),
    ]:
        try:
            results["sensitivity"][label] = engine.compare(names, **args)
        except Problem as exc:
            if label != "money_fund_proxy":
                raise
            results["sensitivity"][label] = {"skipped": str(exc)}
    for profile in ("five_year", "short_bond", "thirty_year", "extended"):
        if set(market.cfg.profiles[profile]) <= market.frames.keys():
            results["sensitivity"][profile] = Backtest(market, profile).compare(names)
        else:
            results["sensitivity"][profile] = {"skipped": "缺少该产品组合的行情"}
    return results
