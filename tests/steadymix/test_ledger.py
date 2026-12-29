from datetime import date

import pytest

from steadymix.config import Problem
from steadymix.ledger import active_events, merge, replay, settings
from steadymix.market import Market
from steadymix.metrics import xirr

OPEN = dict(
    id="A", kind="opening", cash=10000, shares={}, money_fund=0, date="2020-01-02"
)
DEP = dict(id="B", kind="deposit", date="2020-01-03", amount=10000)


def test_flows_are_not_profit(market):
    events = [OPEN, DEP, dict(id="C", kind="withdraw", amount=5000, date="2020-07-24")]
    result = replay(market, events).performance(market)
    assert result["value"] == 15000 and result["profit"] == 0
    assert result["time_weighted"]["total_return"] == 0
    assert result["time_weighted"]["max_drawdown"] == 0
    assert result["time_weighted"]["inflation"]["real_total_return"] < 0
    assert result["xirr"] == pytest.approx(0)
    cutoff = replay(market, events, date(2020, 1, 2))
    assert cutoff.total == 10000 and cutoff.performance(market)["xirr"] is None


def test_true_capital_growth_and_payout(market):
    events = [
        OPEN,
        {"id": "I", "kind": "interest", "amount": 1000, "date": "2020-01-03"},
        DEP,
        {"id": "W", "kind": "withdraw", "amount": 10000, "date": "2020-04-20"},
    ]
    result = replay(market, events).performance(market)
    assert result["profit"] == 1000
    assert result["time_weighted"]["total_return"] == pytest.approx(0.05)
    assert result["xirr"] > 0
    assert xirr(
        [(date(2018, 4, 10), 10000)], date(2019, 4, 10), 11000
    ) == pytest.approx(0.1, abs=0.0001)


def test_actual_fills_and_mm_fund(market):
    entries = [
        dict(id="1", date="2020-01-02", kind="deposit", amount=5000),
        dict(
            id="2",
            date="2020-01-02",
            kind="buy",
            code="510300",
            shares=500,
            price=4.00,
            fee=5,
        ),
        dict(id="3", date="2020-01-02", kind="fund_in", amount=1000),
        dict(id="4", date="2020-01-03", kind="fund_income", amount=1.01),
        dict(id="5", date="2020-01-03", kind="fund_out", amount=500),
        dict(
            id="6",
            date="2020-01-03",
            kind="sell",
            code="510300",
            shares=500,
            price=4.03,
            fee=5,
        ),
    ]
    view = replay(market, entries, date(2020, 1, 3))
    assert view.book.cash == 4505 and view.book.money_fund == 501.01
    assert view.performance(market)["profit"] == 6.01
    assert view.performance(market)["time_weighted"]["max_drawdown"] == pytest.approx(
        -0.001
    )
    with pytest.raises(Problem, match="行情"):
        replay(market, [entries[0], {**entries[1], "price": 4.2}])
    with pytest.raises(Problem):
        replay(market, entries[:1] + [entries[-1]])


def test_receivable_and_actual_confirmation(data, cfg):
    f = data["funds"]["510300"]
    f["dividends"]["2020-01-03"] = [0.1, "2020-01-06"]
    f["bars"][1][4] = 3.9
    m = Market(data, cfg)
    opening = {**OPEN, "shares": {"510300": 1000}}
    before = replay(m, [opening], date(2020, 1, 3))
    assert before.book.accrued == 100 and before.book.cash == 10000
    assert before.total == 14000
    confirm = dict(
        id="pay",
        code="510300",
        date="2020-01-06",
        kind="dividend",
        ex_date="2020-01-03",
        amount=100,
    )
    after = replay(m, [opening, confirm])
    assert after.book.accrued == 0 and after.book.cash == 10100
    with pytest.raises(Problem):
        replay(m, [opening, confirm, {**confirm, "id": "again"}])
    with pytest.raises(Problem):
        replay(m, [opening, {**confirm, "date": "2020-01-03"}])


def test_idempotency_and_correction(cfg, market):
    items = merge([OPEN], [DEP, DEP], cfg)
    assert len(items) == 2
    with pytest.raises(Problem):
        merge(items, {**DEP, "amount": 5000}, cfg)
    void = dict(id="C", kind="void", ref="B", date="2020-01-05")
    assert active_events([*items, void], cfg) == [OPEN]
    assert replay(market, [*items, void]).total == 10000
    with pytest.raises(Problem):
        active_events([*items, void, {**void, "id": "D"}], cfg)
    with pytest.raises(Problem):
        replay(market, [OPEN, {**DEP, "date": OPEN["date"]}])


@pytest.mark.parametrize(
    "change",
    [
        {"amount": float("nan")},
        {"amount": True},
        {"amount": 0},
        {"amount": 0.009},
        {"amount": -1},
        {"amount": 1e13},
        {"kind": "margin"},
        {"id": "invalid id"},
        {"date": "2020-02-30"},
        {"date": "2099-12-28"},
        {"account_number": "forbidden"},
    ],
)
def test_reject_invalid_entries(cfg, change):
    with pytest.raises(Problem):
        merge([], {**DEP, **change}, cfg)


@pytest.mark.parametrize(
    "invalid",
    [
        {"strategy": "not-a-strategy"},
        {"trading": {"cash_floor": 0.005}},
        {"trading": {"commission_bp": 600}},
        {"trading": {"extra": 5}},
        {"no_buy": ["unknown"]},
        {"private_identifier": "abc"},
    ],
)
def test_bad_preferences_rejected(cfg, invalid):
    with pytest.raises(Problem):
        settings(cfg, invalid)


def test_external_statement_check_preserves_book(market):
    from copy import deepcopy

    from steadymix.ledger import reconcile

    events = [OPEN, DEP]
    before = deepcopy(events)
    statement = dict(date="2020-01-03", cash=20000, money_fund=0, shares={})
    result = reconcile(market, events, statement)
    assert result["matched"]
    mismatch = reconcile(
        market,
        events,
        dict(statement, cash=19999.99, money_fund=1, shares={"510300": 200}),
    )
    assert not mismatch["matched"]
    assert mismatch["difference"] == {
        "cash": -0.01,
        "money_fund": 1,
        "shares": {"510300": 200},
    }
    assert events == before
    for invalid in [
        dict(statement, extra=5),
        dict(statement, date="2020-01-05"),
        dict(statement, cash=-1),
    ]:
        with pytest.raises(Problem):
            reconcile(market, events, invalid)
    with pytest.raises(Problem):
        reconcile(market, [], statement)


def test_non_trading_open_and_repeat_number_representation(market, cfg):
    from steadymix.store import revision

    with pytest.raises(Problem):
        replay(market, [{**OPEN, "shares": {"510300": 100}, "date": "2020-01-04"}])
    before = [OPEN, DEP]
    after = merge(before, {**DEP, "amount": 10000.0}, cfg)
    assert revision(before) == revision(after)
