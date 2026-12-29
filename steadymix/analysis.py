"""Assemble the investor's view from a market snapshot and one ledger revision."""

from __future__ import annotations

from dataclasses import asdict, replace
from datetime import date, timedelta

from .book import money
from .config import STRATEGIES, Problem, now
from .ledger import iso_day, number, replay, settings
from .market import Market
from .strategy import Model, risk_view
from .trading import gate, plan, ticket


def freshness(day: date, max_age: int):
    current = now()
    expected = current.date() - timedelta(days=int(current.hour < 16))
    while expected.weekday() > 4:
        expected -= timedelta(days=1)
    if day > expected:
        return "行情日期晚于可用收盘日，请检查快照及系统时钟"
    if day < expected or (current.date() - day).days > max_age:
        return "缺少最近工作日完整收盘数据，节假日也暂停委托建议"
    return None


def quote_view(market, quotes, day, restrictions, costs):
    info = {}
    for c, q in quotes.items():
        product = market.cfg.products[c]
        returns = market.frames[c]["return"].loc[:day].dropna()
        info[c] = {
            "name": product.name,
            "sleeve": product.sleeve,
            "lot": product.lot,
            "one_lot_value": money(q.close * product.lot) if product.lot else None,
            "one_lot_cash_estimate": -ticket(
                c, "buy", product.lot, q.close, costs
            ).cash_change
            if product.lot
            else None,
            "total_return_63d": float((1 + returns.tail(63)).prod() - 1)
            if len(returns) >= 63
            else None,
            **asdict(q),
            "premium_estimate": q.premium,
            "premium_limit": product.max_premium if product.lot else None,
            "venue": "exchange" if product.lot else "open_end",
            "buy_blocks": gate(c, product, q, "buy", day, restrictions, False),
            "sell_blocks": gate(c, product, q, "sell", day, restrictions, False),
        }
        if c in market.cfg.open_end:
            info[c]["terms"] = asdict(market.cfg.open_end[c])
            info[c]["volume"] = info[c]["median_amount"] = None
            info[c]["lot"] = None
    return info


def analyze(
    market: Market,
    account: dict,
    *,
    strategy=None,
    profile=None,
    as_of=None,
    contribution=0.0,
    deploy_cash=0.0,
    review_now=False,
    limits=None,
    cash_floor=None,
    compare=False,
    stop=None,
) -> dict:
    cfg = market.cfg
    prefs = account["preferences"]
    default, universe, costs, limits_base = settings(cfg, prefs)
    profile, name = profile or universe, strategy or default
    if cash_floor is not None:
        costs = costs.personalized({"cash_floor": number(cash_floor, zero=True)})
    contribution = number(contribution, zero=True)
    deploy_cash = number(deploy_cash, zero=True)
    cutoff = iso_day(as_of) if as_of else now().date()
    if cutoff > now().date():
        raise Problem("分析日期不能晚于今天。")
    at = market.asof(str(cutoff))
    day = str(at.date())
    if limits is not None:
        if (
            not isinstance(limits, dict)
            or set(limits) != {"date", "buy_caps"}
            or limits["date"] != str(now().date())
            or not isinstance(limits["buy_caps"], dict)
            or set(limits["buy_caps"]) - set(cfg.assets)
        ):
            raise Problem("交易额度须含当天日期及 buy_caps 产品金额映射。")
        caps = {k: number(v, zero=True) for k, v in limits["buy_caps"].items()}
        limits_base = replace(limits_base, buy_caps=caps)
    view = replay(market, account["events"], cutoff)
    book = view.book
    model = Model(market, profile)
    model.window(at)
    target = model.target(at, name)
    quotes = market.quotes(at, {c for c, f in market.frames.items() if at in f.index})
    if market.data["fetched_at"][:10] != str(now().date()):
        for c, quote in quotes.items():
            if cfg.products[c].cross_border or c in cfg.open_end:
                quotes[c] = replace(quote, subscription=None, redemption=None)
    actual = book.breakdown(cfg, quotes)
    reasons = list(market.data["warnings"])
    stop = stop or freshness(at.date(), costs.max_quote_age_days)
    if cutoff != now().date():
        stop = "历史分析只提供当时目标及偏离，不生成当前交易建议"
    if not target.get("macro_ready", True):
        stop = "宏观序列不足，仅展示未叠加宏观调整的风险预算"
    if stop:
        reasons.append(stop)
    if not view.flows:
        reasons.append("未录入有效个人账本。新增资金只能按空仓情景测算。")
    if book.pending:
        reasons.append("估值含应收分红，请对照券商记录确认到账，未确认资金不用于买入。")
    if book.redemptions:
        reasons.append(
            "估值含在途赎回款。确认实际到账后用 settle 入账，之前不用于买入。"
        )
    if cfg.open_end.keys() & (set(book.shares) | set(cfg.profiles[profile])):
        reasons.append(
            "场外国开债基金有政策性银行信用风险与久期风险。申赎按未知净值确认，"
            "份额与费用为估算，须核实平台费率、限额、截止时间及到账日。"
        )
    if book.money_fund:
        reasons.append(
            "货币基金按已记份额计入现金类，未赎回前不用于场内买入或满足现金底线。"
        )
    for c in sorted(set(book.shares) | set(cfg.profiles[profile])):
        quote = quotes[c]
        if quote.volume == 0 and c in cfg.etfs:
            reasons.append(
                f"{c} 当日无可用成交，按 {quote.mark} 估值，暂停该产品交易建议。"
            )
        if not cfg.products[c].cross_border and quote.nav_date != day:
            reasons.append(
                f"{c} 本日净值未确认，暂停该产品交易建议，请在净值更新后复核。"
            )
    if view.last_event:
        reasons.append("账本只反映已录入的流水。交易前请核对未成交委托、现金和持仓。")
    if profile == "extended" or "513500" in book.shares:
        reasons.append(
            "跨境净值有时差，汇率已反映在人民币价格中。申购限制与场内交易不同。"
        )
    if profile != "core":
        reasons.append("非核心产品组合单独评估，默认策略的选型结论不能直接外推。")
    if target.get("vol_target_exceeded"):
        reasons.append("受最低仓位或现金上限约束，估算波动率仍超过目标。")
    i = market.calendar.get_loc(at)
    due = i == 0 or market.calendar[i - 1].month != at.month
    proposal = plan(
        book,
        quotes,
        cfg,
        target,
        day,
        costs=costs,
        restrictions=limits_base,
        contribution=contribution,
        deploy_cash=deploy_cash,
        review=due or review_now,
        stop=stop,
    )
    if proposal["unmet_cash_floor"]:
        reasons.append("可用现金未达到指定底线，请优先检查流动性缺口。")
    if proposal["cash_floor_gap_before"] and proposal["orders"]:
        reasons.append(
            "现金底线优先于资产比例。卖出需满足整手与最低费用约束，请先评估赎回货基或补入现金。"
        )
    if any(o["side"] == "sell" for o in proposal["orders"]):
        reasons.append("先核实卖出回款和可用余额，实际成交变化后重新计算买入。")
    projected = proposal["projected"]
    instruments = quote_view(market, quotes, day, limits_base, costs)
    for c, desired in proposal["product_targets"].items():
        if desired > 0 and not projected["product_values"].get(c):
            minimum = instruments[c]["one_lot_cash_estimate"]
            hint = f"一手约需 {minimum:,.2f} 元（含估计费用）。" if minimum else ""
            reasons.append(
                f"{c} 目标 {desired:,.2f} 元，预计仍未持有。{hint}请关注实际配置偏差。"
            )
    actual_mix = {c: v / actual["total"] for c, v in actual["product_values"].items()}
    projected_mix = {
        c: v / projected["total"] for c, v in projected["product_values"].items()
    }
    target_mix = cfg.by_code(profile, target["weights"])
    risk = {
        "target": risk_view(market, at, target_mix),
        "actual": risk_view(market, at, actual_mix) if view.flows else None,
        "projected": risk_view(market, at, projected_mix)
        if proposal["orders"]
        else None,
    }
    for role, stats in risk.items():
        if not stats or "variance_share" not in stats:
            continue
        top = max(stats["variance_share"], key=stats["variance_share"].get)
        share = stats["variance_share"][top]
        if share >= 0.50:
            subject = {"target": "模型", "actual": "持仓", "projected": "预计成交后"}[
                role
            ]
            reasons.append(f"{subject}风险集中于 {top}，估计方差贡献 {share:.1%}。")
    missing = sorted(set(book.shares) - cfg.profiles[profile].keys())
    if missing:
        reasons.append(
            "组合外持仓按同类资产计入偏差，未强制换品种。请复核久期或风格差异。"
        )
    environment = market.environment(at)
    if environment["missing_or_stale"]:
        reasons.append("部分宏观指标缺失或过期，见 macro.missing_or_stale。")
    if name != "macro":
        environment["used_for_weights"] = False
    else:
        environment["used_for_weights"] = target["macro_ready"]
    result = {
        "as_of": day,
        "ledger_through": str(cutoff),
        "last_event": view.last_event,
        "account_status": "tracked" if view.flows else "empty",
        "scenario": "new_money_only"
        if contribution
        else "settled_cash_only"
        if deploy_cash
        else "rebalance",
        "review": {
            "monthly_due": due,
            "manual": review_now,
            "rule": "每月首个交易日收盘后复核。新增资金、初次建仓和现金底线单独处理。",
        },
        "strategy": target,
        "actual": {**actual, "shares": book.shares},
        "plan": proposal,
        "trading_policy": asdict(costs),
        "macro": environment,
        "risk": risk,
        "performance": view.performance(market),
        "instruments": instruments,
        "warnings": reasons,
        "execution": "人工复核。收盘估算不保证成交，交易前核实实时价格、溢价及限额。"
        "不使用杠杆，不做空，不下单。",
    }
    if compare:
        result["alternatives"] = {n: model.target(at, n) for n in STRATEGIES}
    return result
