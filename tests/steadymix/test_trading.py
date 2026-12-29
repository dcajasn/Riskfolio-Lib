import random
from copy import deepcopy
from dataclasses import replace

import pytest

from steadymix.book import Book, Due
from steadymix.config import Problem
from steadymix.market import Quote
from steadymix.strategy import allocation
from steadymix.trading import Restrictions, gate, plan, size_order, ticket

DAY = "2023-02-06"
TARGET = {"weights": allocation([0.25] * 4), "profile": "core", "strategy": "permanent"}


@pytest.fixture
def quotes():
    return {
        c: Quote(p, p, DAY, 10_000_000, 100_000_000)
        for c, p in {"510300": 5, "511260": 100, "518880": 10, "513500": 2}.items()
    }


def test_costs_and_limits(cfg):
    buy = ticket("510300", "buy", 200, 5, cfg.costs)
    assert buy.amount == 1000.60
    assert buy.commission == 5 and buy.cost == 5.60
    assert buy.cash_change == -1005.60
    sell = ticket("510300", "sell", 200, 5, cfg.costs)
    assert sell.cash_change == 994.40
    order, why = size_order("510300", "buy", 400, 5, 100, cfg.costs, 1005.59)
    assert order is None and "最小" in why
    order, why = size_order("510300", "buy", 400, 5, 100, cfg.costs, 1005.6)
    assert order.shares == 200 and not why
    order, why = size_order(
        "510300", "buy", 200, 5, 100, replace(cfg.costs, max_cost_bp=40)
    )
    assert order is None and "成本" in why


def test_band_and_calendar(cfg, quotes):
    b = Book(10000, {"510300": 2000, "511260": 100, "518880": 1000})
    assert plan(b, quotes, cfg, TARGET, DAY)["action"] == "hold"
    b.cash += 7000
    assert "复核" in plan(b, quotes, cfg, TARGET, DAY, review=False)["reason"]
    assert plan(b, quotes, cfg, TARGET, DAY, stop="过期")["action"] == "blocked"
    assert plan(Book(), quotes, cfg, TARGET, DAY)["action"] == "unfunded"


def test_sells_first_without_leverage(cfg, quotes):
    b = Book(2000, {"510300": 18000})
    result = plan(b, quotes, cfg, TARGET, DAY)
    orders = result["orders"]
    assert orders[0]["side"] == "sell" and orders[-1]["side"] == "buy"
    assert sum(o["side"] == "sell" for o in orders) == 1
    assert result["projected"]["settled_cash"] >= result["settled_reserve"]
    assert b.cash == 2000 and b.shares == {"510300": 18000}
    with pytest.raises(Problem):
        b.trade("510300", -18001, 5, 5)
    with pytest.raises(Problem):
        b.trade("518880", 1000, 10, 5)


def test_equivalent_cash_is_not_instant(cfg, quotes):
    b = Book(0, {}, 50000, {"a": Due("510300", DAY, DAY, 50000)})
    advice = plan(b, quotes, cfg, TARGET, DAY)
    assert not advice["orders"]
    assert advice["before"]["amounts"]["cash"] == 100000


def test_personal_floor_and_restrictions(cfg, quotes):
    costs = cfg.costs.personalized({"cash_floor": 90000})
    restrictions = Restrictions(no_buy=frozenset(["510300"]), buy_caps={"518880": 2100})
    advice = plan(
        Book(100000), quotes, cfg, TARGET, DAY, costs=costs, restrictions=restrictions
    )
    assert advice["target_amounts"]["cash"] == 90000
    assert advice["projected"]["settled_cash"] >= 90000
    assert all(o["code"] != "510300" and o["amount"] <= 2100 for o in advice["orders"])
    assert "510300" in advice["blocked"]


def test_qdii_limits_and_premium_are_side_specific(cfg, quotes):
    c = "513500"
    p, q = cfg.products[c], quotes[c]
    q = replace(q, close=2.2, subscription="暂停申购")
    reasons = gate(c, p, q, "buy", DAY, Restrictions(), False)
    assert len(reasons) == 3 and "溢价超限" in reasons
    assert not gate(c, p, q, "sell", DAY, Restrictions(), False)
    assert "折价超限" in gate(
        c, p, replace(q, close=1.91), "sell", DAY, Restrictions(), False
    )
    q = replace(q, close=2.01, subscription="开放申购")
    assert not gate(c, p, q, "buy", DAY, Restrictions(buy_caps={c: 20000}), False)
    assert gate(
        c, p, replace(q, nav_date="2023-01-25"), "buy", DAY, Restrictions(), True
    )


@pytest.mark.parametrize(
    "overrides",
    [
        {"volume": 0},
        {"nav": None},
        {"upper_locked": True},
        {"median_amount": 1000},
        {"nav_date": "2023-02-05"},
    ],
)
def test_ineligible_instrument_never_bought(cfg, quotes, overrides):
    quotes["510300"] = replace(quotes["510300"], **overrides)
    result = plan(Book(200000), quotes, cfg, TARGET, DAY)
    assert result["blocked"]["510300"]
    assert "510300" not in {o["code"] for o in result["orders"]}


def test_cash_conservation_and_order_properties(cfg, quotes):
    rng = random.Random(72)
    for i in range(400):
        cash = rng.randrange(1000000) / 100
        b = Book(cash, {c: rng.randrange(1, 100) * 100 for c in cfg.profiles["core"]})
        original = deepcopy(b)
        extra = rng.randrange(0, 60000) if i % 2 else 0
        result = plan(b, quotes, cfg, TARGET, DAY, contribution=extra)
        assert sum(round(x * 100) for x in result["target_amounts"].values()) == round(
            result["before"]["total"] * 100
        )
        projected = result["projected"]
        orders = result["orders"]
        assert b == original
        assert len(orders) == len({o["code"] for o in orders})
        assert all(o["shares"] % 100 == 0 and o["shares"] > 0 for o in orders)
        assert projected["settled_cash"] >= 0
        assert projected["total"] + result["estimated_cost"] == pytest.approx(
            result["before"]["total"], abs=1e-6
        )
        if extra:
            assert all(o["side"] == "buy" for o in orders)
            assert 0 <= result["contribution_unused"] <= extra
            assert projected["settled_cash"] >= cash


def test_floor_uses_settled_cash_and_net_sale_not_nearest_lot(cfg, quotes):
    costs = cfg.costs.personalized({"cash_floor": 10000})
    b = Book(9999.99, {"510300": 4000, "511260": 200, "518880": 2000}, money_fund=10000)
    prefer_fund = plan(b, quotes, cfg, TARGET, DAY, costs=costs, review=False)
    assert not prefer_fund["orders"]
    assert prefer_fund["unmet_cash_floor"] == 0.01
    assert prefer_fund["fund_redemption_to_review"] == 0.01
    b = Book(9000, {"510300": 2200, "511260": 100, "518880": 1000})
    report = plan(b, quotes, cfg, TARGET, DAY, costs=costs, review=False)
    assert report["orders"][0]["side"] == "sell"
    assert report["orders"][0]["code"] == "510300"
    assert report["orders"][0]["shares"] == 300
    assert report["cash_floor_gap_before"] == 1000
    assert report["unmet_cash_floor"] == 0
    assert report["projected"]["settled_cash"] >= 10000
    blocked = plan(
        b,
        quotes,
        cfg,
        TARGET,
        DAY,
        costs=costs,
        restrictions=Restrictions(no_sell=frozenset(b.shares)),
    )
    assert blocked["unmet_cash_floor"] == 1000
    assert not blocked["orders"]
    b = Book(0, {"510300": 4000}, money_fund=20000)
    report = plan(b, quotes, cfg, TARGET, DAY, costs=costs)
    assert report["target_amounts"]["cash"] == 30000
    assert report["settled_reserve"] == 10000
