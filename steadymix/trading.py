"""Plan whole lots with settled cash. No broker interface exists."""

from __future__ import annotations

import math
from copy import deepcopy
from dataclasses import asdict, dataclass, field
from datetime import date
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal

from .book import Book, money
from .config import SLEEVES, Config, Costs, Problem, Product
from .funds import request
from .market import Quote


@dataclass(frozen=True)
class Restrictions:
    no_buy: frozenset[str] = frozenset()
    no_sell: frozenset[str] = frozenset()
    buy_caps: dict[str, float] = field(default_factory=dict)


@dataclass(frozen=True)
class Order:
    code: str
    side: str
    shares: int
    reference: float
    price_with_slippage: float
    amount: float
    commission: float
    slippage: float
    cash_change: float

    @property
    def cost(self):
        return money(self.commission + self.slippage)

    def post(self, book: Book):
        qty = self.shares if self.side == "buy" else -self.shares
        book.trade(self.code, qty, self.price_with_slippage, self.commission)


def ticket(code: str, side: str, qty: int, price: float, costs: Costs) -> Order:
    buy = side == "buy"
    factor = Decimal(1) + (1 if buy else -1) * Decimal(str(costs.slippage_bp)) / 10000
    fill = (Decimal(str(price)) * factor).quantize(
        Decimal("0.001"), rounding=ROUND_CEILING if buy else ROUND_FLOOR
    )
    amount = money(fill * qty)
    fee = money(
        max(
            Decimal(str(costs.min_commission)),
            fill * qty * Decimal(str(costs.commission_bp)) / 10000,
        )
    )
    slip = money(abs(amount - money(qty * price)))
    return Order(
        code,
        side,
        qty,
        price,
        float(fill),
        amount,
        fee,
        slip,
        money((-amount if buy else amount) - fee),
    )


def gate(
    code: str,
    product: Product,
    q: Quote,
    side: str,
    day: str,
    restrictions: Restrictions,
    historical: bool,
) -> list[str]:
    reasons = []
    buy = side == "buy"
    if code in (restrictions.no_buy if buy else restrictions.no_sell):
        reasons.append("账户交易限制")
    if product.lot == 0:
        if not q.nav or q.nav_date != day or q.mark != "fund_nav":
            reasons.append("场外基金当日净值尚未确认")
        if not historical:
            if buy and q.subscription != "开放申购":
                reasons.append("场外申购状态、费用或限额未确认")
            if not buy and q.redemption != "开放赎回":
                reasons.append("场外赎回状态或费用未确认")
        return reasons
    if q.volume <= 0 or q.median_amount <= 0:
        reasons.append("停牌、无成交或流动性记录不足")
    if (buy and q.upper_locked) or (not buy and q.lower_locked):
        reasons.append("接近涨跌停")
    if q.nav_date is None or q.premium is None:
        reasons.append("缺少可核验净值")
    else:
        lag = (date.fromisoformat(day) - date.fromisoformat(q.nav_date)).days
        if not 0 <= lag <= (5 if product.cross_border else 0):
            reasons.append("净值滞后或日期异常")
        if (q.premium if buy else -q.premium) > product.max_premium:
            reasons.append("溢价超限" if buy else "折价超限")
    if buy and product.cross_border and not historical:
        if q.subscription != "开放申购":
            reasons.append("跨境申购受限或状态未确认，谨防溢价")
        if code not in restrictions.buy_caps:
            reasons.append("需当日确认跨境可买额度")
    return reasons


def size_order(
    code: str,
    side: str,
    max_qty: int,
    price: float,
    lot: int,
    costs: Costs,
    budget: float = math.inf,
) -> tuple[Order | None, str]:
    """Find the largest affordable lot, then test the minimum ticket and friction."""
    n = max_qty // lot
    if side == "buy" and n > 0:
        lo, hi = 0, n
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if -ticket(code, side, mid * lot, price, costs).cash_change <= budget:
                lo = mid
            else:
                hi = mid - 1
        n = lo
    if n < 1:
        return None, "资金、交易单位、额度或成交量不足"
    order = ticket(code, side, n * lot, price, costs)
    if order.amount < costs.min_order:
        return None, "小于最小交易金额"
    if order.cost * 10000 > costs.max_cost_bp * order.amount:
        return None, "估算单笔成本占比过高"
    return order, ""


def apportion(amount, weights):
    """Largest remainders with a deterministic tie break, in integer fen."""
    cents = round(amount * 100)
    raw = {k: cents * w / sum(weights.values()) for k, w in weights.items()}
    parts = {k: int(v) for k, v in raw.items()}
    remainder = cents - sum(parts.values())
    for k in sorted(raw, key=lambda k: (parts[k] - raw[k], k))[:remainder]:
        parts[k] += 1
    return {k: v / 100 for k, v in parts.items()}


def plan(
    book: Book,
    quotes: dict[str, Quote],
    cfg: Config,
    target: dict,
    day: str,
    *,
    costs: Costs | None = None,
    restrictions: Restrictions = Restrictions(),
    contribution: float = 0.0,
    deploy_cash: float = 0.0,
    review=True,
    historical=False,
    stop: str | None = None,
) -> dict:
    """Buy-only scenarios can use prospective money or existing cash, never both."""
    costs = costs or cfg.costs
    if contribution and deploy_cash:
        raise Problem("模拟追加与使用已入账现金不能同时指定。")
    if deploy_cash > book.cash:
        raise Problem("再投资预算高于账本可用现金，请先核实入金或分红到账。")
    buy_budget = contribution or deploy_cash
    state = deepcopy(book)
    state.cash = money(state.cash + contribution)
    before = state.breakdown(cfg, quotes)
    total = before["total"]
    reserve = money(
        min(
            total,
            max(
                costs.cash_floor + state.money_fund + state.accrued,
                total * target["weights"]["cash"],
            ),
        )
    )
    desired = apportion(
        money(total - reserve), {s: target["weights"][s] for s in SLEEVES[:-1]}
    )
    desired["cash"] = reserve
    product_goal = {}
    for s in SLEEVES[:-1]:
        ratios = {
            c: w
            for c, w in cfg.profiles[target["profile"]].items()
            if cfg.products[c].sleeve == s
        }
        product_goal.update(apportion(desired[s], ratios))
    drift = {
        s: (before["amounts"][s] - desired[s]) / total if total else 0.0
        for s in SLEEVES
    }
    band = costs.wide_band if target["strategy"] == "wide" else costs.band
    eligible = max(map(abs, drift.values())) + 1e-12 >= band
    floor_shortfall = max(0, money(costs.cash_floor - state.cash))
    reason = None
    if stop:
        reason = stop
    elif total <= 0:
        reason = "没有持仓或可配置资金，仅提供模型比例"
    elif 0 < floor_shortfall <= state.money_fund:
        reason = "可用现金不足，先核实货基赎回限额和到账时间，确认到账后再评估"
    elif 0 < floor_shortfall < costs.min_order and (not review or not eligible):
        reason = "现金底线缺口小于最低单笔金额，先补足现金，暂缓场内交易"
    elif not buy_budget and not floor_shortfall:
        if not eligible:
            reason = "偏差在容忍区间内，保持现有持仓"
        elif not review and state.shares:
            reason = "尚未到月度复核日，保持现有持仓"
    orders, blocked = [], {}
    # The cash floor is for *settled* CNY. Pending dividends and fund units are
    # not available for spending. Do not assume a money-fund redemption.
    keep = max(costs.cash_floor, money(reserve - state.money_fund - state.accrued))
    # Exchange sale proceeds may be usable on the exchange but cannot be
    # transferred to a distributor for the same day's fund subscription.
    transferable = max(0.0, money(state.cash - keep))
    buy_left = buy_budget or math.inf
    if reason is None:
        for side in ["buy"] if buy_budget else ["sell", "buy"]:
            buy = side == "buy"
            direction = 1 if buy else -1
            candidates = product_goal if buy else state.shares
            start_vals = state.values(quotes)
            ranked = sorted(
                candidates,
                key=lambda c: (
                    # Price-indivisible ETF lots take priority. Subscriptions
                    # can use the residual to the cent.
                    c in cfg.open_end,
                    -direction * (product_goal.get(c, 0) - start_vals.get(c, 0)),
                    c,
                ),
            )
            for c in ranked:
                if any(o["code"] == c for o in orders):
                    continue
                q, spec = quotes[c], cfg.products[c]
                s, lot = spec.sleeve, spec.lot
                current = state.breakdown(cfg, quotes)
                sleeve_gap = direction * (desired[s] - current["amounts"][s])
                code_gap = direction * (product_goal.get(c, 0) - start_vals.get(c, 0))
                gap = min(sleeve_gap, code_gap)
                need = money(costs.cash_floor - state.cash) if not buy and lot else 0
                if need > 0:
                    gap = max(gap, min(start_vals[c], need))
                if gap <= 0:
                    continue
                reasons = gate(c, spec, q, side, day, restrictions, historical)
                if reasons:
                    blocked[c] = reasons
                    continue
                if buy:
                    budget = min(
                        buy_left,
                        money(state.cash - keep),
                        restrictions.buy_caps.get(c, math.inf),
                    )
                else:
                    budget = math.inf
                if c in cfg.open_end:
                    if buy and transferable < cfg.open_end[c].min_subscription:
                        blocked[c] = [
                            "无可转出的非储备现金，场内卖出回款不用于同日申购"
                        ]
                        continue
                    order, why = request(
                        state,
                        c,
                        side,
                        day,
                        q,
                        cfg.open_end[c],
                        costs,
                        budget=min(gap, budget, transferable),
                        units=gap / q.close,
                    )
                    if not order:
                        blocked[c] = [why]
                        continue
                    order.post(state, day)
                    orders.append(asdict(order))
                    if buy:
                        transferable = money(transferable + order.cash_change)
                        if buy_budget:
                            buy_left = money(buy_left + order.cash_change)
                    continue
                # A nearest-lot round-up must still improve tracking after costs.
                nearest = math.floor(gap / (q.close * lot) + 0.5) * lot
                if need > 0:
                    # A hard liquidity floor takes priority over nearest tracking.
                    # Include the fee and adverse tick when sizing a forced sale.
                    lo, hi = 1, state.shares[c] // lot
                    while lo < hi:
                        mid = (lo + hi) // 2
                        trial = ticket(c, "sell", mid * lot, q.close, costs)
                        if (
                            trial.cash_change >= need
                            and trial.amount >= costs.min_order
                            and trial.cost * 10000 <= costs.max_cost_bp * trial.amount
                        ):
                            hi = mid
                        else:
                            lo = mid + 1
                    nearest = max(nearest, hi * lot)
                qty = min(nearest, int(q.median_amount * costs.participation / q.close))
                if not buy:
                    qty = min(qty, state.shares[c])
                order, why = size_order(c, side, qty, q.close, lot, costs, budget)
                if (
                    order
                    and need <= 0
                    and gap - abs(gap - order.shares * q.close) <= order.cost
                ):
                    order, why = None, "整手交易不能有效改善偏离"
                if not order:
                    blocked[c] = [why]
                    continue
                order.post(state)
                orders.append(asdict(order))
                if buy and buy_budget:
                    buy_left = money(buy_left + order.cash_change)
        if not orders:
            reason = "整手、成本、流动性或可用资金限制，保留现金并等待复核"
        else:
            reason = (
                "仅用新增资金补足低配资产，不卖出"
                if contribution
                else "仅用已入账的可用现金补足低配资产，不卖出"
                if deploy_cash
                else "现金底线不足"
                if floor_shortfall
                else "偏差达到调仓阈值"
            )
    return {
        "action": (
            "blocked"
            if stop
            else "unfunded"
            if total <= 0
            else "review_orders"
            if orders
            else "hold"
        ),
        "reason": reason,
        "contribution": contribution,
        "deploy_cash": deploy_cash,
        "band": band,
        "drift": drift,
        "target_amounts": desired,
        "shortfall": {s: money(desired[s] - before["amounts"][s]) for s in SLEEVES},
        "product_targets": {c: money(v) for c, v in product_goal.items()},
        "before": before,
        "orders": orders,
        "blocked": blocked,
        "estimated_cost": money(sum(o["slippage"] + o["commission"] for o in orders)),
        "contribution_unused": buy_left if contribution else None,
        "deploy_cash_unused": buy_left if deploy_cash else None,
        "projected": state.breakdown(cfg, quotes),
        "settled_reserve": money(keep),
        "cash_floor_gap_before": floor_shortfall,
        "fund_redemption_to_review": (
            0.0
            if stop
            else money(min(state.money_fund, max(0, costs.cash_floor - state.cash)))
        ),
        "unmet_cash_floor": money(max(0, costs.cash_floor - state.cash)),
    }
