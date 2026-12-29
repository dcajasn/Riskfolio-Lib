"""Settled CNY, fund holdings, pending cash distributions and redemptions."""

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


@dataclass(frozen=True)
class Redemption:
    code: str
    trade_date: str
    net: float


@dataclass
class Book:
    cash: float = 0.0
    shares: dict[str, int | float] = field(default_factory=dict)
    money_fund: float = 0.0
    pending: dict[str, Due] = field(default_factory=dict)
    # OTC bond-fund units are kept in FIFO lots. Proceeds are never cash
    # until credited on a later date.
    lots: dict[str, list[tuple[str, float]]] = field(default_factory=dict)
    redemptions: dict[str, Redemption] = field(default_factory=dict)

    @property
    def accrued(self) -> float:
        return money(
            sum(d.amount for d in self.pending.values())
            + sum(r.net for r in self.redemptions.values())
        )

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
                    money(Decimal(str(qty)) * Decimal(str(round(action.dividend, 10)))),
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

    def subscribe(self, code, day, units, debit):
        if debit > self.cash or units <= 0 or debit <= 0:
            raise Problem("申购金额、可用现金或确认份额异常。")
        self.cash = money(self.cash - debit)
        self.receive_units(code, day, units)

    def receive_units(self, code, day, units):
        self.shares[code] = money(self.shares.get(code, 0) + units)
        self.lots.setdefault(code, []).append((day, units))

    def redeem(self, code, day, units, credit, ref):
        if (
            units <= 0
            or units > self.shares.get(code, 0)
            or credit <= 0
            or ref in self.redemptions
        ):
            raise Problem("可赎回份额或赎回款异常。")
        left = units
        lots = self.lots[code]
        while left:
            bought, held = lots[0]
            used = min(left, held)
            left = money(left - used)
            if used == held:
                lots.pop(0)
            else:
                lots[0] = (bought, money(held - used))
        if lots:
            self.shares[code] = money(self.shares[code] - units)
        else:
            del self.shares[code]
            del self.lots[code]
        self.redemptions[ref] = Redemption(code, day, credit)

    def settle(self, ref: str, day: str):
        due = self.redemptions.get(ref)
        if not due or day <= due.trade_date:
            raise Problem("赎回款不存在、已确认或尚未到可确认日期。")
        self.cash = money(self.cash + due.net)
        del self.redemptions[ref]

    def values(self, quotes: dict[str, Quote]) -> dict[str, float]:
        return {
            c: position_value(qty, quotes[c].close) for c, qty in self.shares.items()
        }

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
            "pending_redemption_cash": money(
                sum(v.net for v in self.redemptions.values())
            ),
            "product_values": values,
            "etf_values": {c: v for c, v in values.items() if c not in cfg.open_end},
            "open_end_values": {c: v for c, v in values.items() if c in cfg.open_end},
            "amounts": amounts,
            "weights": {k: x / total if total else 0.0 for k, x in amounts.items()},
        }


def position_value(quantity, price):
    return money(Decimal(str(price)) * Decimal(str(quantity)))
