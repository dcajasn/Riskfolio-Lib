"""Walk-forward, cash-and-shares simulation with a separate order/fill timeline."""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass, replace

import numpy as np
import pandas as pd

from .book import Book, money, position_value
from .config import STRATEGIES, Costs, Problem
from .funds import request
from .market import Market
from .metrics import summarize, xirr
from .strategy import Model, Strategy
from .trading import plan, size_order


@dataclass
class Simulation:
    name: str
    nav: pd.Series
    fills: list[dict]
    decisions: list[dict]
    constraints: Counter
    cash_weights: pd.Series
    deposits: pd.Series

    def units(self, series):
        contributions = self.deposits.loc[series.index]
        if not contributions.any():
            return series
        # Deposits arrive after the day's mark, before submitting orders.
        return ((series - contributions) / series.shift(1)).fillna(1).cumprod()

    def measures(self, market: Market, start=None, end=None) -> dict:
        series = self.nav.loc[:end] if end else self.nav
        if start:
            i = series.index.searchsorted(pd.Timestamp(start))
            series = series.iloc[max(0, i - 1) :]
        metrics = summarize(self.units(series), market)
        deposits = self.deposits.loc[series.index].iloc[1:]
        if deposits.any():
            flows = [(series.index[0].date(), float(series.iloc[0]))]
            flows.extend((d.date(), float(v)) for d, v in deposits.items() if v)
            total = money(sum(v for _, v in flows))
            metrics.update(
                paid_in=total,
                contributions=len(flows) - 1,
                profit=money(series.iloc[-1] - total),
                xirr=xirr(flows, series.index[-1].date(), float(series.iloc[-1])),
            )
        fills = [
            f for f in self.fills if metrics["start"] < f["date"] <= metrics["end"]
        ]
        days = (series.index[-1] - series.index[0]).days
        trading = {f["date"] for f in fills}
        settled = self.cash_weights.reindex(series.index)
        metrics.update(
            ending_value=float(series.iloc[-1]),
            orders=len(fills),
            trading_days=len(trading),
            cost=money(sum(x["slippage"] + x["commission"] for x in fills)),
            gross_turnover_annual=float(
                sum(x["amount"] for x in fills) / series.mean() * 365.2425 / days
            ),
            mean_cash_weight=float(settled.mean()),
            min_cash_weight=float(settled.min()),
        )
        return metrics


def execute(book, scheduled, quotes, day, cfg, costs, actions, constraints):
    """ETF orders fix units. Open-end subscriptions fix gross CNY, not units."""
    fills = []
    # Commit the previously sized applications before exchange execution.
    # Today's exchange close must not change a pre-cutoff subscription.
    for order in sorted(
        scheduled["orders"], key=lambda o: o["code"] not in cfg.open_end
    ):
        code, side = order["code"], order["side"]
        q = quotes[code]
        if any(a.code == code and a.split != 1 for a in actions):
            constraints["拆分日取消"] += 1
            continue
        if code in cfg.open_end:
            submitted = order["subscription_total"] or 0.0
            if submitted and submitted > money(book.cash - costs.cash_floor):
                constraints["场外申购前可转现金不足"] += 1
                continue
            fund_order, why = request(
                book,
                code,
                side,
                day,
                q,
                cfg.open_end[code],
                costs,
                budget=submitted,
                units=order["shares"],
                committed=True,
            )
            if not fund_order:
                constraints["执行日" + why] += 1
                continue
            ref = fund_order.post(book, day)
            fills.append(
                {
                    "date": day,
                    "signal": scheduled["signal"],
                    **asdict(fund_order),
                    "settlement_ref": ref,
                }
            )
            continue
        if (
            q.volume <= 0
            or (q.upper_locked and side == "buy")
            or (q.lower_locked and side == "sell")
        ):
            constraints["停牌或涨跌停取消"] += 1
            continue
        cap = min(order["shares"], int(q.volume * costs.participation))
        if side == "sell":
            cap = min(cap, book.shares.get(code, 0))
        budget = money(book.cash - costs.cash_floor) if side == "buy" else np.inf
        fill, why = size_order(
            code, side, cap, q.close, cfg.products[code].lot, costs, budget
        )
        if not fill:
            constraints["执行日" + why] += 1
            continue
        if fill.shares < order["shares"]:
            constraints["执行日缩量"] += 1
        fill.post(book)
        fills.append({"date": day, "signal": scheduled["signal"], **asdict(fill)})
    return fills


class Backtest:
    def __init__(self, market: Market, profile="core", model: Strategy | None = None):
        self.market = market
        self.cfg, self.profile = market.cfg, profile
        self.model = model or Model(market, profile)
        self.codes = self.cfg.profiles[profile].keys()
        r = market.returns(profile)
        if len(r) < self.cfg.model["lookback"] + 2:
            raise Problem("共同样本不足以预热及成交。")
        self.earliest = r.index[self.cfg.model["lookback"] - 1]
        self.quote_cache = {}
        self.prices = pd.concat({c: market.frames[c].close for c in self.codes}, axis=1)

    def _quotes(self, at):
        if at not in self.quote_cache:
            self.quote_cache[at] = self.market.quotes(at, self.codes)
        return self.quote_cache[at]

    def run(
        self,
        name: str,
        *,
        start=None,
        end=None,
        capital=None,
        costs: Costs | None = None,
        delay=1,
        sweep=False,
        monthly=0.0,
    ) -> Simulation:
        costs = costs or self.cfg.costs
        if capital is None:
            capital = costs.default_capital
        if not (np.isfinite(capital) and 0 < capital <= 1e11) or not 1 <= delay <= 10:
            raise Problem("回测本金或成交延迟不合法。")
        if (
            not 0 <= monthly <= 1e10
            or round(monthly, 2) != monthly
            or round(capital, 2) != capital
        ):
            raise Problem("资金须精确至分，追加金额不能为负。")
        start = max(self.earliest, pd.Timestamp(start)) if start else self.earliest
        prices = self.prices.loc[start:end]
        dates = prices.index
        if len(dates) <= delay + 1:
            raise Problem("回测区间不足，需留出预热及成交时间。")
        rates = np.ones(len(dates))
        if sweep:
            if "money" not in self.market.macro:
                raise Problem("缺少货币基金收益。")
            cash = self.market.macro["money"]
            if cash.index[0] > dates[0] or cash.index[-1] < dates[-1]:
                raise Problem("货币基金样本未覆盖回测区间。")
            idx = (1 + cash / 10000).cumprod().reindex(dates, method="ffill")
            rates = (idx / idx.shift(1)).fillna(1).to_numpy()
        book = Book(cash=money(capital))
        values, cash_weights, fills, decisions = [], [], [], []
        deposits = np.zeros(len(dates))
        pending, constraints, settlements = {}, Counter(), {}
        tape = prices.to_numpy()
        for i, at in enumerate(dates):
            day = str(at.date())
            if sweep:
                book.cash = money(book.cash * rates[i])
            actions = self.market.actions.get(day, [])
            book.open_day(day, actions, simulated=True)
            for ref in settlements.pop(i, []):
                book.settle(ref, day)
            if i in pending:
                executed = execute(
                    book,
                    pending.pop(i),
                    self._quotes(at),
                    day,
                    self.cfg,
                    costs,
                    actions,
                    constraints,
                )
                for fill in executed:
                    if ref := fill.get("settlement_ref"):
                        j = i + self.cfg.open_end[fill["code"]].settlement_sessions
                        settlements.setdefault(j, []).append(ref)
                        fill["cash_available_on"] = (
                            str(dates[j].date()) if j < len(dates) else None
                        )
                fills.extend(executed)
            if i and monthly and at.month != dates[i - 1].month:
                deposits[i] = monthly
                book.cash = money(book.cash + monthly)
            value = money(
                book.liquid_sleeve
                + sum(
                    position_value(book.shares.get(c, 0), tape[i, j])
                    if c in self.cfg.open_end
                    else book.shares.get(c, 0) * tape[i, j]
                    for j, c in enumerate(self.codes)
                )
            )
            values.append(value)
            cash_weights.append(book.liquid_sleeve / value)
            if i and at.month == dates[i - 1].month:
                continue
            if i + delay >= len(dates):
                continue
            target = self.model.target(at, name)
            if not target.get("macro_ready", True):
                constraints["宏观信号缺失，沿用guard"] += 1
            proposal = plan(
                book,
                self._quotes(at),
                self.cfg,
                target,
                day,
                costs=costs,
                historical=True,
            )
            # At the monthly review use accumulated CNY if outside the band.
            # Inside the band, use only this month's deposit, with no sales.
            if (
                deposits[i]
                and max(map(abs, proposal["drift"].values())) < proposal["band"]
            ):
                before = replace(book, cash=money(book.cash - monthly))
                proposal = plan(
                    before,
                    self._quotes(at),
                    self.cfg,
                    target,
                    day,
                    costs=costs,
                    contribution=monthly,
                    historical=True,
                )
            for reasons in proposal["blocked"].values():
                constraints.update(reasons)
            decision = {
                "signal": day,
                "execute_on": str(dates[i + delay].date()),
                "weights": target["weights"],
                "orders": proposal["orders"],
                "reason": proposal["reason"],
                "blocked": proposal["blocked"],
            }
            decisions.append(decision)
            if proposal["orders"]:
                pending[i + delay] = decision
        return Simulation(
            name,
            pd.Series(values, index=dates),
            fills,
            decisions,
            constraints,
            pd.Series(cash_weights, index=dates),
            pd.Series(deposits, index=dates),
        )

    def compare(self, names=STRATEGIES, *, detail=False, cost_multiplier=1, **kwargs):
        costs = self.cfg.costs
        if not 0 <= cost_multiplier <= 10:
            raise Problem("费用倍率需在 0 至 10 范围内。")
        costs = replace(
            costs,
            commission_bp=costs.commission_bp * cost_multiplier,
            min_commission=costs.min_commission * cost_multiplier,
            slippage_bp=costs.slippage_bp * cost_multiplier,
            fund_cost_multiplier=cost_multiplier,
        )
        results = {}
        for name in names:
            sim = self.run(name, costs=costs, **kwargs)
            results[name] = {
                "metrics": sim.measures(self.market),
                "constraints": dict(sim.constraints),
            }
            if detail:
                results[name].update(
                    fills=sim.fills,
                    decisions=sim.decisions,
                    nav={str(k.date()): float(v) for k, v in sim.nav.items()},
                    monthly_inflows={
                        str(d.date()): float(v) for d, v in sim.deposits.items() if v
                    },
                    unit_nav={
                        str(d.date()): float(v)
                        for d, v in (
                            sim.units(sim.nav) / sim.nav.iloc[0]
                            if not sim.deposits.any()
                            else sim.units(sim.nav)
                        ).items()
                    },
                )
        return {
            "profile": self.profile,
            "earliest": str(self.earliest.date()),
            "settings": {
                **kwargs,
                "costs": asdict(costs),
                "cost_multiplier": cost_multiplier,
                "fund_terms": {
                    c: asdict(self.cfg.open_end[c])
                    for c in self.codes
                    if c in self.cfg.open_end
                },
            },
            "strategies": results,
        }
