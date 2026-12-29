"""Settled CNY, ETF shares and accrued cash distributions."""

from __future__ import annotations

from dataclasses import dataclass, field
from decimal import ROUND_HALF_UP, Decimal

from .config import SLEEVES, Config, Problem
from .market import Action, Quote


def money(x) -> float:
    return float(Decimal(str(x)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


@dataclass(frozen=True)
class Due:
    code: str
    ex_date: str
    pay_date: str
    amount: float


@dataclass
class Book:
    cash: float = 0.0
    shares: dict[str, int] = field(default_factory=dict)
    money_fund: float = 0.0
    pending: dict[str, Due] = field(default_factory=dict)

    @property
    def accrued(self) -> float:
        return money(sum(d.amount for d in self.pending.values()))

    @property
    def liquid_sleeve(self) -> float:
        return money(self.cash + self.money_fund + self.accrued)

    def open_day(self, day: str, actions: list[Action], *, simulated=False):
        for action in actions:
            qty = self.shares.get(action.code, 0)
            if not qty:
                continue
            if action.split != 1:
                new = qty * action.split
                if abs(new - round(new)) > 1e-7:
                    raise Problem("拆分产生非整数场内份额，请先与券商核对。")
                self.shares[action.code] = round(new)
            if action.dividend:
                key = f"{action.code}@{day}"
                self.pending[key] = Due(
                    action.code,
                    day,
                    action.pay,
                    money(qty * Decimal(str(round(action.dividend, 10)))),
                )
        if simulated:
            for key, due in list(self.pending.items()):
                if due.pay_date <= day:
                    self.cash = money(self.cash + due.amount)
                    del self.pending[key]

    def trade(self, code, qty, price, fee):
        """Signed quantity. The caller validates fills and trading permissions."""
        value = money(Decimal(str(price)) * qty)
        new_cash = money(self.cash - value - fee)
        new_qty = self.shares.get(code, 0) + qty
        if new_cash < 0 or new_qty < 0:
            raise Problem("可用现金或份额不足，拒绝融资或卖空。")
        self.cash = new_cash
        if new_qty:
            self.shares[code] = new_qty
        else:
            self.shares.pop(code, None)

    def values(self, quotes: dict[str, Quote]) -> dict[str, float]:
        return {c: money(qty * quotes[c].close) for c, qty in self.shares.items()}

    def breakdown(self, cfg: Config, quotes: dict[str, Quote]) -> dict:
        amounts = dict.fromkeys(SLEEVES, 0.0)
        values = self.values(quotes)
        for c, val in values.items():
            amounts[cfg.products[c].sleeve] += val
        amounts["cash"] = self.liquid_sleeve
        amounts = {k: money(x) for k, x in amounts.items()}
        total = money(sum(amounts.values()))
        return {
            "total": total,
            "settled_cash": self.cash,
            "money_fund": self.money_fund,
            "receivables": self.accrued,
            "etf_values": values,
            "amounts": amounts,
            "weights": {k: x / total if total else 0.0 for k, x in amounts.items()},
        }
