"""Append-only transaction journal. All mutations require explicit, unique IDs."""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import asdict, dataclass
from datetime import date

import pandas as pd

from .book import Book, money, position_value
from .config import STRATEGIES, Config, Problem, now
from .market import Market
from .metrics import summarize, xirr
from .trading import Restrictions

FIELDS = {
    "opening": {"cash", "shares", "money_fund"},
    "buy": {"code", "shares", "price", "fee"},
    "sell": {"code", "shares", "price", "fee"},
    "subscribe": {"code", "shares", "amount", "fee"},
    "redeem": {"code", "shares", "amount", "fee"},
    "reinvest": {"code", "shares", "amount"},
    "settle": {"ref"},
    "deposit": {"amount"},
    "withdraw": {"amount"},
    "interest": {"amount"},
    "expense": {"amount"},
    "fund_in": {"amount"},
    "fund_out": {"amount"},
    "fund_income": {"amount"},
    "dividend": {"amount", "code", "ex_date"},
    "void": {"ref"},
}


def number(x, *, zero=False, cents=True):
    if (
        type(x) not in (int, float)
        or not 0 <= x <= 1e12
        or (not zero and x == 0)
        or (cents and money(x) != x)
    ):
        raise Problem("数值须在允许范围内，人民币金额精确到分。")
    return float(x)


def iso_day(value):
    if type(value) is not str or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", value):
        raise Problem("日期应为 YYYY-MM-DD。")
    try:
        return date.fromisoformat(value)
    except ValueError:
        raise Problem("无效日期。") from None


def validate_event(evt, cfg: Config):
    if not isinstance(evt, dict) or type(evt.get("kind")) is not str:
        raise Problem("每条流水均须为包含 kind 的 JSON 对象。")
    k = evt["kind"]
    if k not in FIELDS or set(evt) != FIELDS[k] | {"kind", "id", "date"}:
        raise Problem("流水类型或字段不正确，请按 ledger schema 提供完整字段。")
    if not isinstance(evt["id"], str) or not re.fullmatch(
        "[A-Za-z0-9_.-]{1,80}", evt["id"]
    ):
        raise Problem("流水 id 仅允许 1 到 80 位英文字母、数字及 _.-。")
    if iso_day(evt["date"]) > now().date():
        raise Problem("拒绝未来流水。")
    if "amount" in evt:
        number(evt["amount"])
    if "code" in evt and evt["code"] not in cfg.assets:
        raise Problem("未知产品，货基应使用 fund_in/fund_out/fund_income。")
    if k == "opening":
        number(evt["cash"], zero=True)
        number(evt["money_fund"], zero=True)
        if not isinstance(evt["shares"], dict) or set(evt["shares"]) - set(cfg.assets):
            raise Problem("期初持仓必须是已配置的产品代码到份额的映射。")
        for code, qty in evt["shares"].items():
            if code in cfg.open_end:
                number(qty)
            elif type(qty) is not int or not 0 < qty <= 1e10:
                raise Problem("场内份额须为正整数。")
    if k in ("buy", "sell"):
        if evt["code"] not in cfg.etfs:
            raise Problem("场外基金请使用 subscribe/redeem。")
        number(evt["fee"], zero=True)
        number(evt["price"], cents=False)
        if type(evt["shares"]) is not int or not 0 < evt["shares"] <= 1e10:
            raise Problem("场内份额须为正整数。")
    if k == "dividend":
        iso_day(evt["ex_date"])
    if k in ("subscribe", "redeem", "reinvest"):
        if evt["code"] not in cfg.open_end:
            raise Problem("申赎及红利转份额仅适用于已配置的场外基金。")
        number(evt["shares"])
    if k in ("subscribe", "redeem"):
        number(evt["fee"], zero=True)
        if evt["amount"] <= evt["fee"]:
            raise Problem("申赎金额与费用不符。")
    if k in ("void", "settle") and not isinstance(evt["ref"], str):
        raise Problem("须指定原始流水 id。")


def merge(existing, incoming, cfg):
    if isinstance(incoming, dict):
        incoming = [incoming]
    if not isinstance(incoming, list) or not incoming:
        raise Problem("须提供一条流水或非空流水数组。")
    by_id = {x["id"]: x for x in existing}
    for evt in incoming:
        validate_event(evt, cfg)
        if evt["id"] in by_id:
            if evt != by_id[evt["id"]]:
                raise Problem("流水 id 已存在但内容不同。请使用新的冲正流水。")
            # Preserve the original serialized event and revision for 1 vs 1.0.
            continue
        by_id[evt["id"]] = evt
    return list(by_id.values())


def settings(cfg: Config, preferences: dict):
    keys = {"strategy", "profile", "trading", "no_buy", "no_sell"}
    if (
        not isinstance(preferences, dict)
        or not preferences.keys() <= keys
        or not isinstance(preferences.get("trading", {}), dict)
    ):
        raise Problem("偏好设置格式错误。")
    strategy = preferences.get("strategy", cfg.model["default"])
    profile = preferences.get("profile", "core")
    if (
        strategy not in STRATEGIES
        or not isinstance(profile, str)
        or profile not in cfg.profiles
    ):
        raise Problem("策略或产品组合不存在。")
    costs = cfg.costs.personalized(preferences.get("trading", {}))
    for key in ("no_buy", "no_sell"):
        value = preferences.get(key, [])
        if not isinstance(value, list) or any(c not in cfg.assets for c in value):
            raise Problem("限制清单仅接受配置内的产品代码。")
    limits = Restrictions(
        frozenset(preferences.get("no_buy", [])),
        frozenset(preferences.get("no_sell", [])),
    )
    return strategy, profile, costs, limits


def active_events(events, cfg):
    seen, voided = {}, set()
    for event in events:
        validate_event(event, cfg)
        if event["id"] in seen:
            raise Problem("账本包含重复的流水 id。")
        if event["kind"] == "void":
            ref = event["ref"]
            if (
                ref not in seen
                or seen[ref]["kind"] == "void"
                or ref in voided
                or seen[ref]["date"] > event["date"]
            ):
                raise Problem("冲正的目标不存在、已冲正或日期不正确。")
            voided.add(ref)
        seen[event["id"]] = event
    # Correct the series going forward. Saved reports stay immutable.
    active = [v for k, v in seen.items() if k not in voided and v["kind"] != "void"]
    return sorted(active, key=lambda v: v["date"])


def post(book, item, market, at):
    """Apply a single confirmed event and return external flow into the account."""
    kind, value = item["kind"], item.get("amount", 0)
    if kind == "opening":
        book.cash, book.money_fund = item["cash"], item["money_fund"]
        book.shares = item["shares"].copy()
        if book.shares and str(at.date()) != item["date"]:
            raise Problem("有持仓时请用已有收盘行情的交易日作为期初日。")
        quotes = market.quotes(at, book.shares)
        for code, qty in book.shares.items():
            if code in market.cfg.open_end:
                if quotes[code].nav_date != item["date"]:
                    raise Problem("期初日场外净值未确认。")
                book.lots[code] = [(item["date"], qty)]
        return book.breakdown(market.cfg, quotes)["total"]
    if kind in ("buy", "sell"):
        code, price = item["code"], item["price"]
        market.require([code])
        if str(at.date()) != item["date"] or at not in market.frames[code].index:
            raise Problem("成交须在已核实收盘的交易日内。")
        bar = market.frames[code].loc[at]
        if (
            item["shares"] > bar.volume
            or not bar.low - 0.0005 <= price <= bar.high + 0.0005
        ):
            raise Problem("成交量或价格超出当日行情，请核对代码、单位及日期。")
        qty = item["shares"] * (1 if kind == "buy" else -1)
        book.trade(code, qty, price, item["fee"])
    elif kind in ("subscribe", "redeem", "reinvest"):
        code, qty, day = item["code"], item["shares"], item["date"]
        quote = market.quotes(at, [code])[code]
        if quote.nav_date != day or not quote.nav:
            raise Problem("基金申赎请用已公布净值的申请计价日。")
        nav_amount = value + (-1 if kind == "subscribe" else 1) * item.get("fee", 0)
        if abs(money(position_value(qty, quote.nav) - nav_amount)) > 0.02:
            raise Problem("申赎金额、份额、净值与费用不符，请核对计价日及含费口径。")
        if kind == "subscribe":
            book.subscribe(code, day, qty, value)
        elif kind == "reinvest":
            due = book.pending.pop(f"{code}@{day}", None)
            if not due or abs(money(value - due.amount)) > 0.01:
                raise Problem("红利转份额必须与同日的未确认应收分红匹配。")
            book.receive_units(code, day, qty)
        else:
            if qty > money(sum(n for d, n in book.lots.get(code, []) if d < day)):
                raise Problem("可赎回份额不足，不能赎回当日申购的份额。")
            book.redeem(code, day, qty, value, item["id"])
    elif kind == "settle":
        book.settle(item["ref"], item["date"])
    elif kind in ("deposit", "withdraw", "expense", "interest"):
        flow = -value if kind in ("withdraw", "expense") else value
        book.cash = money(book.cash + flow)
    elif kind.startswith("fund_"):
        transfer = -value if kind == "fund_out" else value
        if kind != "fund_income":
            book.cash = money(book.cash - transfer)
        book.money_fund = money(book.money_fund + transfer)
    elif kind == "dividend":
        due = book.pending.pop(item["code"] + "@" + item["ex_date"], None)
        if not due or due.pay_date > item["date"]:
            raise Problem("找不到对应应收分红、尚未到发放日或已经确认入账。")
        if money(value - due.amount) > 0.01:
            raise Problem("到账额超过应收分红，请核实持仓份额、除息日和金额单位。")
        book.cash = money(book.cash + value)
    if min(book.cash, book.money_fund) < 0:
        raise Problem("该流水将产生负余额。")
    if kind == "deposit":
        return value
    return -value if kind == "withdraw" else 0.0


@dataclass
class AccountView:
    book: Book
    flows: list
    units: pd.Series
    end: date
    total: float
    last_event: str | None
    fees: float

    def performance(self, market, detail=False):
        invested = money(sum(x for _, x in self.flows))
        result = {
            "status": "tracked" if self.flows else "empty",
            "net_contributions": invested,
            "value": self.total,
            "profit": money(self.total - invested),
            "recorded_costs": self.fees,
            "pending_distributions": {
                k: asdict(d) for k, d in self.book.pending.items()
            },
            "pending_redemptions": {
                k: asdict(d) for k, d in self.book.redemptions.items()
            },
            "time_weighted": None,
            "xirr": xirr(self.flows, self.end, self.total),
            "method": "入金按日初、出金按日末，期初按收盘市值。分红到账须确认。"
            "持有不足一年不年化，XIRR 无唯一数值解时留空。",
        }
        if len(self.units) >= 2 and self.units.min() > 0:
            result["time_weighted"] = summarize(self.units, market)
        if detail:
            result["unit_history"] = {
                d.isoformat(): float(v) for d, v in self.units.items()
            }
        return result


def reconcile(market: Market, events: list, statement: dict) -> dict:
    """Check a private end-of-day statement, without turning gaps into transactions."""
    if not isinstance(statement, dict) or set(statement) != FIELDS["opening"] | {
        "date"
    }:
        raise Problem("对账需提交 date、cash、money_fund 和完整 shares 映射。")
    validate_event(dict(statement, kind="opening", id="statement"), market.cfg)
    at = market.asof(statement["date"])
    if str(at.date()) != statement["date"]:
        raise Problem("请使用行情覆盖的收盘日对账。")
    view = replay(market, events, at.date())
    if not view.flows:
        raise Problem("该日没有有效个人账本，无法对账。")
    book = view.book
    shares = statement["shares"]
    quantities = {
        c: money(shares.get(c, 0) - book.shares.get(c, 0))
        for c in sorted(set(shares) | set(book.shares))
        if shares.get(c, 0) != book.shares.get(c, 0)
    }
    cash = money(statement["cash"] - book.cash)
    fund = money(statement["money_fund"] - book.money_fund)
    return {
        "as_of": statement["date"],
        "matched": not (quantities or cash or fund),
        "difference": {"cash": cash, "money_fund": fund, "shares": quantities},
        "pending_distributions": [asdict(d) for d in book.pending.values()],
        "pending_redemptions": {k: asdict(d) for k, d in book.redemptions.items()},
        "note": "差额为对账单减账本。仅核对可用现金、货基及基金份额。"
        "未确认分红和赎回款单列。请核对冻结资金和在途交易，未自动修改流水。",
    }


def replay(market: Market, events: list, cutoff: date | None = None) -> AccountView:
    """Reconstruct one account through the requested cutoff."""
    end = cutoff or now().date()
    active = [e for e in active_events(events, market.cfg) if iso_day(e["date"]) <= end]
    book = Book()
    if not active:
        return AccountView(book, [], pd.Series(dtype=float), end, 0.0, None, 0.0)
    start = iso_day(active[0]["date"])
    if start < market.calendar[0].date():
        raise Problem("流水早于市场记录，请使用可估值日的期初持仓。")
    grouped = defaultdict(list)
    for evt in active:
        grouped[iso_day(evt["date"])].append(evt)
    openings = [evt for evt in active if evt["kind"] == "opening"]
    if openings and (openings != [active[0]] or len(grouped[start]) != 1):
        raise Problem("期初持仓仅可作为首日唯一的收盘快照。")
    calendar = market.calendar
    days = sorted(
        set(
            calendar[
                (calendar >= pd.Timestamp(start)) & (calendar <= pd.Timestamp(end))
            ].date
        )
        | set(grouped)
    )
    flows, units, total, fees, unit = [], {}, 0.0, 0.0, 1.0
    for day in days:
        at = market.asof(day.isoformat())
        book.open_day(str(day), market.actions.get(str(day), []))
        deposits, withdrawals = 0.0, 0.0
        for evt in grouped[day]:
            value = post(book, evt, market, at)
            if value:
                flows.append((day, value))
                deposits += max(value, 0)
                withdrawals -= min(value, 0)
            fees += evt.get("fee", 0) + (
                evt["amount"] if evt["kind"] == "expense" else 0
            )
        base = money(total + deposits)
        total = money(
            book.liquid_sleeve
            + sum(
                position_value(q, market.frames[c].at[at, "close"])
                for c, q in book.shares.items()
            )
        )
        if base > 0:
            if not units:
                units[pd.Timestamp(day)] = 1.0
            unit *= money(total + withdrawals) / base
        elif total > 0:
            raise Problem("首笔资金必须由期初或入金提供。")
        if units and (at.date() == day or grouped[day]):
            units[pd.Timestamp(day) + pd.Timedelta(hours=15)] = unit
    return AccountView(
        book,
        flows,
        pd.Series(units, dtype=float),
        days[-1],
        total,
        active[-1]["date"],
        money(fees),
    )
