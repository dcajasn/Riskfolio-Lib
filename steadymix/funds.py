"""Amount-based open-end fund subscriptions and FIFO, delayed redemptions."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date
from decimal import Decimal

from .book import Book, money, position_value
from .config import Costs, FundTerms
from .market import Quote


@dataclass(frozen=True)
class FundOrder:
    code: str
    side: str
    shares: float
    reference: float
    amount: float
    commission: float
    cash_change: float
    subscription_total: float | None
    redemption_receivable: float
    instruction: str
    venue: str = "open_end"
    slippage: float = 0.0

    @property
    def cost(self):
        return self.commission

    def post(self, book: Book, day: str):
        if self.side == "buy":
            book.subscribe(self.code, day, self.shares, self.subscription_total)
            return None
        key = f"{self.code}@{day}"
        book.redeem(self.code, day, self.shares, self.redemption_receivable, key)
        return key


def eligible_lots(book: Book, code, day, terms: FundTerms):
    when = date.fromisoformat(day)
    for purchased, held in book.lots.get(code, []):
        days = (when - date.fromisoformat(purchased)).days - terms.confirmation_buffer
        if days < terms.min_age_days:
            break
        rate = next(
            bp for threshold, bp in reversed(terms.redemption_bp) if days >= threshold
        )
        yield held, rate


def request(
    book: Book,
    code: str,
    side: str,
    day: str,
    quote: Quote,
    terms: FundTerms,
    costs: Costs,
    *,
    budget: float = 0.0,
    units: float = 0.0,
    committed: bool = False,
) -> tuple[FundOrder | None, str]:
    """A subscription commits CNY. A redemption commits units, with no same-day cash."""
    if quote.nav_date != day or not quote.nav:
        return None, "场外基金当日净值尚未确认"
    price = quote.nav
    if side == "buy":
        gross = money(min(budget, terms.max_subscription, book.cash))
        if gross < max(terms.min_subscription, costs.min_order):
            return None, "低于基金申购起点、个人最低金额或余额不足"
        bp = Decimal(str(terms.subscription_bp)) * Decimal(
            str(costs.fund_cost_multiplier)
        )
        fee = money(Decimal(str(gross)) * bp / (10000 + bp))
        amount = money(gross - fee)
        shares = money(Decimal(str(amount)) / Decimal(str(price)))
        if shares <= 0:
            return None, "申购金额不足一个最小份额"
        order = FundOrder(
            code, side, shares, price, amount, fee, -gross, gross, 0.0, "amount"
        )
    else:
        lots = list(eligible_lots(book, code, day, terms))
        shares = min(money(units), money(sum(q for q, _ in lots)))
        remainder = money(book.shares.get(code, 0) - shares)
        if 0 < remainder < terms.min_residual_units:
            shares = money(shares - (terms.min_residual_units - remainder))
        if shares < terms.min_redeem_units:
            return None, "不足可赎回份额，需满足最低保留份额与持有期缓冲"
        amount = position_value(shares, price)
        if not committed and amount < costs.min_order:
            return None, "低于个人最低交易金额"
        left, fee = shares, 0.0
        for held, rate in lots:
            used = min(held, left)
            fee += money(
                Decimal(str(position_value(used, price)))
                * rate
                * Decimal(str(costs.fund_cost_multiplier))
                / 10000
            )
            left = money(left - used)
            if not left:
                break
        fee = money(fee)
        order = FundOrder(
            code,
            side,
            shares,
            price,
            amount,
            fee,
            0.0,
            None,
            money(amount - fee),
            "units",
        )
    if not committed and order.cost * 10000 > costs.max_cost_bp * (
        order.subscription_total or order.amount
    ):
        return None, "估算基金申赎成本占比过高"
    return order, ""
