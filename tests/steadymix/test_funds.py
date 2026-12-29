"""OTC rules on controlled numbers. The real series is never in the repository."""

from copy import deepcopy
from dataclasses import replace
from datetime import date, datetime

import pandas as pd
import pytest

from steadymix.analysis import analyze
from steadymix.backtest import Backtest
from steadymix.book import Book, money
from steadymix.config import CN, Problem
from steadymix.feeds import open_end_status
from steadymix.funds import request
from steadymix.ledger import reconcile, replay, validate_event
from steadymix.market import Market, Quote
from steadymix.trading import Restrictions, gate, plan

CODE = "003376"
DAY = "2021-05-03"
PRICE = Quote(
    1.0, 1.0, DAY, 0, 0, subscription="开放申购", redemption="开放赎回", mark="fund_nav"
)
ACCOUNT = {"events": [], "preferences": {}}
TARGET = dict(
    profile="retail",
    strategy="steady",
    weights=dict(equity=0.15, bond=0.35, gold=0.15, cash=0.35),
)


@pytest.fixture
def otc(data, cfg):
    normal = data["funds"]["511260"]["nav"]
    nav = {day: float(x / 100) for day, x in normal.items()}
    nav["2020-01-03"] = 1.0
    nav["2020-04-17"] = 1.0
    data["funds"][CODE] = {"nav": nav, "dividends": {}, "splits": {}}
    data["subscription"][CODE] = PRICE.subscription
    data["redemption"] = {CODE: PRICE.redemption}
    data["fetched_at"] = max(nav) + "T20:00:00+08:00"
    return Market(data, cfg)


def test_status_reads_fee_schedule_and_checks_both_pages(cfg):
    terms = cfg.open_end[CODE]
    title = "<title>基金(" + CODE + ")</title>"
    fees = (
        title
        + """
    申购状态 开放申购 赎回状态 开放赎回
    申购起点 10.00元 日累计申购限额 无限额
    首次购买 10.00元 追加购买 10.00元 持仓上限 无限额
    最小赎回份额 1.00份 部分赎回最低保留份额 1.00份 买入确认日 T+1 卖出确认日 T+1
    申购费率 适用金额 原费率 | 天天基金优惠费率 小于100万元 0.50%
    赎回费率 适用期限 赎回费率 小于7天 1.50% 大于等于7天，小于30天 0.50%
    大于等于30天，小于365天 0.10% 大于等于365天，小于730天 0.05%
    大于等于730天 0.00% 先进先出
    """
    )
    summary = title + "交易状态： 开放申购 开放赎回"

    def status(f, s):
        return open_end_status(
            CODE, terms, lambda url: (f if "jjfl" in url else s).encode()
        )

    assert status(fees, summary) == {
        "subscription": "开放申购",
        "redemption": "开放赎回",
    }
    for old, new in (
        ("10.00", "100.00"),
        ("0.50%", "0.60%"),
        ("小于365", "小于366"),
        ("无限额", "100元"),
        ("T+1", "T+2"),
        ("先进先出", "后进先出"),
        (CODE, "123456"),
    ):
        with pytest.raises(Problem):
            status(fees.replace(old, new), summary)
    with pytest.raises(Problem):
        status(fees, summary.replace("开放申购", "暂停申购"))


def test_nav_only_on_session_and_missing_day(otc, cfg):
    data = deepcopy(otc.data)
    nav = data["funds"][CODE]["nav"]
    day = str(otc.end.date())
    del nav[day]
    q = Market(data, cfg).quotes(otc.end, [CODE])[CODE]
    assert q.mark == "previous_nav" and q.nav_date != day
    assert q.premium is None and q.volume == 0
    for historical in (True, False):
        assert gate(
            CODE, cfg.products[CODE], q, "sell", day, Restrictions(), historical
        )
    nav["2020-01-04"] = 1
    with pytest.raises(Problem, match="无法映射"):
        Market(data, cfg)
    del nav["2020-01-04"]
    data["funds"][CODE]["splits"][day] = 2
    with pytest.raises(Problem, match="折算"):
        Market(data, cfg)


def test_cash_only_plan_has_fee_inside_budget(otc, monkeypatch):
    def clock():
        return datetime.fromisoformat(otc.data["fetched_at"])

    monkeypatch.setattr("steadymix.analysis.now", clock)
    limits = {"date": str(otc.end.date()), "buy_caps": {CODE: 2000}}
    report = analyze(otc, ACCOUNT, profile="retail", contribution=10000, limits=limits)
    proposal = report["plan"]
    fund = proposal["orders"][-1]
    assert fund["code"] == CODE and fund["side"] == "buy"
    assert fund["instruction"] == "amount"
    assert fund["subscription_total"] == 2000 and fund["commission"] == 9.95
    assert fund["amount"] == 1990.05
    assert proposal["projected"]["settled_cash"] >= 3500
    assert proposal["contribution_unused"] == proposal["projected"]["settled_cash"]
    assert CODE in report["risk"]["projected"]["variance_share"]
    assert CODE not in proposal["projected"]["etf_values"]
    assert report["instruments"][CODE]["one_lot_cash_estimate"] is None
    limits["buy_caps"][CODE] = 900
    second = analyze(otc, ACCOUNT, profile="retail", contribution=10000, limits=limits)
    assert CODE in second["plan"]["blocked"]


def test_old_status_fails_closed(otc, cfg, monkeypatch):
    at = otc.end
    monkeypatch.setattr(
        "steadymix.analysis.now",
        lambda: datetime(at.year, at.month, at.day, 20, tzinfo=CN),
    )
    prior = deepcopy(otc.data)
    prior["fetched_at"] = "2020-12-02T20:00:00+08:00"
    result = analyze(Market(prior, cfg), ACCOUNT, profile="retail", contribution=10000)
    assert CODE in result["plan"]["blocked"]
    assert result["instruments"][CODE]["sell_blocks"]
    for side in ("buy", "sell"):
        assert gate(
            CODE,
            cfg.products[CODE],
            PRICE,
            side,
            DAY,
            Restrictions(frozenset({CODE}), frozenset({CODE})),
            False,
        )
    assert not gate(CODE, cfg.products[CODE], PRICE, "sell", DAY, Restrictions(), False)


def test_fifo_ages_fees_and_settlement(cfg):
    b = Book(10000)
    for d in ("2018-01-01", "2020-01-01", "2021-01-01", "2021-04-02"):
        b.subscribe(CODE, d, 2000, 2000)
    terms = cfg.open_end[CODE]
    o, _ = request(b, CODE, "sell", DAY, PRICE, terms, cfg.costs, units=8000)
    assert o.shares == 6000 and o.commission == 3 and o.cash_change == 0
    key = o.post(b, DAY)
    assert b.cash == 2000 and b.accrued == 5997 and b.shares[CODE] == 2000
    assert b.lots[CODE] == [("2021-04-02", 2000)]
    assert request(b, CODE, "sell", DAY, PRICE, terms, cfg.costs, units=2000)[0] is None
    with pytest.raises(Problem):
        b.settle(key, DAY)
    b.settle(key, "2021-05-06")
    assert b.cash == 7997 and not b.accrued
    with pytest.raises(Problem):
        b.settle(key, "2021-05-07")


def test_minimal_holding_minimum_fee_and_cap(cfg):
    b = Book(2e6)
    terms = cfg.open_end[CODE]
    costs = replace(cfg.costs, min_order=0)

    def buy(amount, costs=costs):
        return request(b, CODE, "buy", DAY, PRICE, terms, costs, budget=amount)[0]

    assert not buy(9.99) and buy(10).commission == 0.05
    assert not buy(1000, replace(costs, max_cost_bp=20))
    assert buy(2e6).subscription_total == 999999.99
    b.subscribe(CODE, "2020-01-01", 1000.25, 1000.25)
    partial = request(b, CODE, "sell", DAY, PRICE, terms, costs, units=1000)[0]
    assert partial.shares == 999.25
    full = request(b, CODE, "sell", DAY, PRICE, terms, costs, units=1000.25)[0]
    assert full.shares == 1000.25


def test_no_spend_of_anticipated_redemption(otc, cfg):
    b = Book(10000)
    b.subscribe(CODE, "2020-01-01", 10000, 10000)
    quotes = otc.quotes(otc.end, cfg.profiles["retail"])
    p = plan(b, quotes, cfg, TARGET, str(otc.end.date()))
    assert len(p["orders"]) == 1 and p["orders"][0]["side"] == "sell"
    assert p["projected"]["pending_redemption_cash"] > 6000
    assert p["projected"]["settled_cash"] == 0 and b.accrued == 0


def test_confirmed_ledger_flows_and_duplicates(otc):
    events = [
        dict(id="a", kind="deposit", date="2020-01-03", amount=5000),
        dict(
            id="b",
            kind="subscribe",
            date="2020-01-03",
            code=CODE,
            amount=3000,
            fee=14.93,
            shares=2985.07,
        ),
        dict(
            id="c",
            kind="redeem",
            date="2020-04-17",
            code=CODE,
            amount=1998,
            fee=2,
            shares=2000,
        ),
        dict(id="d", kind="settle", date="2020-04-22", ref="c"),
    ]
    pending = replay(otc, events, date(2020, 4, 17))
    assert pending.book.cash == 2000 and pending.total == 4983.07
    assert pending.performance(otc)["pending_redemptions"]["c"]["net"] == 1998
    check = reconcile(
        otc,
        events,
        dict(date="2020-04-17", cash=2000, money_fund=0, shares={CODE: 985.07}),
    )
    assert check["matched"] and check["pending_redemptions"]
    view = replay(otc, events, date(2020, 4, 22))
    assert not view.book.redemptions and view.book.cash == 3998
    assert view.fees == 16.93 and view.flows == [(date(2020, 1, 3), 5000)]
    for x in (
        [*events, {**events[-1], "id": "e"}],
        [events[0], {**events[1], "amount": 2998}],
        [events[0], {**events[1], "date": "2020-01-04"}],
        [*events[:-1], {**events[-1], "date": events[-2]["date"]}],
        [*events, {**events[3], "id": "v", "kind": "void", "ref": "c"}],
    ):
        with pytest.raises(Problem):
            replay(otc, x)


def test_opening_and_wrong_channel(otc, cfg):
    event = dict(
        id="a",
        kind="opening",
        cash=0,
        money_fund=0,
        shares={CODE: 105.29},
        date="2020-01-03",
    )
    v = replay(otc, [event], date(2020, 1, 3))
    assert v.book.lots[CODE] == [("2020-01-03", 105.29)] and v.total == 105.29
    for e in [
        dict(event, shares={CODE: 1.001}),
        dict(
            id="a",
            kind="subscribe",
            date="2020-01-03",
            amount=200,
            fee=0,
            code="510300",
            shares=200,
        ),
        dict(
            id="a", kind="buy", date="2020-01-03", price=1, fee=0, code=CODE, shares=200
        ),
    ]:
        with pytest.raises(Problem):
            validate_event(e, cfg)


def test_execution_commits_cny_not_the_next_nav(otc, cfg):
    first = Backtest(otc, "retail").run("steady", capital=10000)
    changed = deepcopy(otc.data)
    for day in changed["funds"][CODE]["nav"]:
        if day > first.decisions[0]["signal"]:
            changed["funds"][CODE]["nav"][day] *= 0.92
    second = Backtest(Market(changed, cfg), "retail").run("steady", capital=10000)
    assert first.decisions[0] == second.decisions[0]
    x, y = [next(o for o in sim.fills if o["code"] == CODE) for sim in (first, second)]
    assert (
        x["subscription_total"] == y["subscription_total"] and x["shares"] < y["shares"]
    )
    assert y["date"] > y["signal"] and y["cash_change"] == -y["subscription_total"]
    assert money(y["shares"] * y["reference"]) == pytest.approx(y["amount"], abs=0.01)


def test_simulated_redemptions_settle_after_three_sessions(otc, cfg):
    class Switch:
        def target(self, at, name):
            w = (
                [0.05, 0.80, 0.05, 0.10]
                if at < pd.Timestamp("2021-03-01")
                else [0.35, 0.10, 0.35, 0.20]
            )
            return {**TARGET, "weights": dict(zip(TARGET["weights"], w))}

    result = Backtest(otc, "retail", Switch()).run("steady", capital=100000)
    sale = next(o for o in result.fills if o["code"] == CODE and o["side"] == "sell")
    idx = otc.calendar.get_loc(pd.Timestamp(sale["date"]))
    assert sale["cash_available_on"] == str(otc.calendar[idx + 3].date())
    assert sale["cash_change"] == 0 and sale["redemption_receivable"] > 60000
    assert not [
        x for x in result.fills if x["date"] == sale["date"] and x["side"] == "buy"
    ]
    assert any(
        x["date"] > sale["cash_available_on"] and x["side"] == "buy"
        for x in result.fills
    )


def test_fund_must_not_spend_exchange_sale_receipts(otc, cfg):
    b = Book(0, {"510300": 20000})
    quotes = otc.quotes(otc.end, cfg.profiles["retail"])
    p = plan(b, quotes, cfg, TARGET, str(otc.end.date()))
    assert any(o["side"] == "sell" for o in p["orders"])
    assert p["projected"]["settled_cash"] > 0
    assert not any(o["code"] == CODE for o in p["orders"])
    assert "回款" in p["blocked"][CODE][0]


def test_exchange_price_cannot_resize_precommitted_fund(otc, cfg):
    engine = Backtest(otc, "retail")
    costs = cfg.costs.personalized({"cash_floor": 3500})
    result = engine.run("steady", capital=10000, costs=costs)
    y = deepcopy(otc.data)
    for code in ("510300", "518880"):
        for row in y["funds"][code]["bars"]:
            if row[0] > result.decisions[0]["signal"]:
                row[1:5] = [v * 1.1 for v in row[1:5]]
                y["funds"][code]["nav"][row[0]] *= 1.1
    other = Backtest(Market(y, cfg), "retail").run("steady", capital=10000, costs=costs)
    for run in (result, other):
        assert run.fills[0]["code"] == CODE
        assert (
            run.fills[0]["subscription_total"]
            == result.decisions[0]["orders"][-1]["subscription_total"]
        )
        assert money(run.nav.iloc[1] * run.cash_weights.iloc[1]) >= 3500
    assert result.fills[0] == other.fills[0]


def test_unknown_nav_cannot_cancel_small_redemption(cfg):
    b = Book(2000)
    b.subscribe(CODE, "2020-01-01", 2000, 2000)
    terms = cfg.open_end[CODE]
    order, _ = request(b, CODE, "sell", DAY, PRICE, terms, cfg.costs, units=1000)
    later = replace(PRICE, close=0.99, nav=0.99)
    committed, _ = request(
        b,
        CODE,
        "sell",
        DAY,
        later,
        terms,
        cfg.costs,
        units=order.shares,
        committed=True,
    )
    assert committed.amount == 990 and committed.shares == order.shares


def test_reinvestment_uses_pending_distribution_once(otc, cfg):
    raw = deepcopy(otc.data)
    raw["funds"][CODE]["dividends"] = {"2020-04-17": [0.015, "2020-04-20"]}
    market = Market(raw, cfg)
    open_event = dict(
        id="x",
        date="2020-01-03",
        kind="opening",
        cash=0,
        money_fund=0,
        shares={CODE: 1000},
    )
    reinvest = dict(
        id="units", date="2020-04-17", kind="reinvest", code=CODE, shares=15, amount=15
    )
    cash = dict(
        id="cash",
        date="2020-04-20",
        ex_date="2020-04-17",
        kind="dividend",
        code=CODE,
        amount=15,
    )
    result = replay(market, [open_event, reinvest], date(2020, 4, 17))
    assert result.flows == [(date(2020, 1, 3), 1000)] and result.total == 1015
    assert result.book.cash == 0 and not result.book.pending
    assert result.book.shares[CODE] == 1015 and result.book.lots[CODE][-1] == (
        "2020-04-17",
        15,
    )
    for events in (
        [open_event, reinvest, cash],
        [open_event, dict(reinvest, amount=14, shares=14)],
        [open_event, reinvest, dict(reinvest, id="duplicate")],
    ):
        with pytest.raises(Problem):
            replay(market, events)
