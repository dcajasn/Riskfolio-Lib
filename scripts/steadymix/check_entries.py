"""Descriptive cold starts, separate from the fixed strategy selection.

From the repository root, run
.venv/bin/python -m scripts.steadymix.check_entries /path/to/market.json.gz
The published experiment uses all monthly first-session starts after warmup,
two capital sizes and 12/36/60-month horizons. This analysis never sets policy.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from steadymix.backtest import Backtest
from steadymix.config import STRATEGIES, configure, encode, engine_id, private_path
from steadymix.market import Market
from steadymix.store import unpack


def entry_windows(engine, capital, start):
    market = engine.market
    calendar = market.calendar
    months = calendar.to_period("M")
    first = max(engine.earliest, pd.Timestamp(start)) if start else engine.earliest
    starts = calendar[(calendar >= first) & ~months.duplicated()]
    horizons = (12, 36, 60)
    stats = {n: {k: [] for k in STRATEGIES} for n in horizons}
    for i, at in enumerate(starts[: -min(horizons)]):
        end = starts[min(len(starts) - 1, i + max(horizons))]
        for k in STRATEGIES:
            sim = engine.run(k, capital=capital, start=at, end=end)
            running = sim.nav / sim.nav.cummax() - 1
            for n in horizons:
                if i + n >= len(starts):
                    continue
                last = starts[i + n]
                if (last.to_period("M") - at.to_period("M")).n != n:
                    raise ValueError("Missing whole calendar months")
                gain = sim.nav.loc[last] / capital - 1
                trades = sum(f["date"] <= last.date().isoformat() for f in sim.fills)
                bonds = any(
                    f["date"] <= last.date().isoformat()
                    and market.cfg.products[f["code"]].sleeve == "bond"
                    for f in sim.fills
                )
                stats[n][k].append((gain, running.loc[:last].min(), trades, bonds))
    results = {}
    for n, records in stats.items():
        if not records["permanent"]:
            continue
        base = np.array(records["permanent"])
        rows = {}
        for k, observations in records.items():
            g, dd, orders, bonds = np.array(observations).T
            worst = int(np.argmin(g))
            rows[k] = {
                "losses": int((g < 0).sum()),
                "median_total_return": float(np.median(g)),
                "worst_total_return": float(g[worst]),
                "worst_start": starts[worst].date().isoformat(),
                "worst_end": starts[worst + n].date().isoformat(),
                "worst_drawdown": float(dd.min()),
                "median_drawdown": float(np.median(dd)),
                "drawdown_better_than_permanent": int((dd > base[:, 1] + 1e-12).sum()),
                "return_better_than_permanent": int((g > base[:, 0] + 1e-12).sum()),
                "without_bond_fill": int((bonds == 0).sum()),
                "median_orders": float(np.median(orders)),
            }
        results[str(n)] = {
            "windows": len(base),
            "first_start": starts[0].date().isoformat(),
            "last_start": starts[-n - 1].date().isoformat(),
            "last_end": starts[-1].date().isoformat(),
            "strategies": rows,
        }
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    cfg = configure()
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--profile", choices=cfg.profiles, default="core")
    parser.add_argument("--start", default="2018-09-04")
    args = parser.parse_args()
    m = Market(unpack(private_path(args.snapshot).read_bytes()), cfg)
    engine = Backtest(m, args.profile)
    report = {
        "as_of": str(m.end.date()),
        "snapshot": m.id,
        "policy": cfg.fingerprint,
        "engine": engine_id(),
        "profile": args.profile,
        "start": args.start,
        "description": "月初空仓建仓，至第 12、36、60 个月后首个交易日。"
        "金额单位为元，收益为扣除成本后的累计收益。重叠窗口只作诊断。",
        "capital": {
            str(c): entry_windows(engine, c, args.start) for c in (10000, 300000)
        },
    }
    print(encode(report).decode())
