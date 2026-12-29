from datetime import datetime

import pytest

from steadymix.analysis import analyze, freshness
from steadymix.config import CN, Problem


def test_fresh_cases_and_cash_controls(market, monkeypatch):
    at = market.end

    def clock():
        return datetime(at.year, at.month, at.day, 20, tzinfo=CN)

    monkeypatch.setattr("steadymix.analysis.now", clock)
    account = {"events": [], "preferences": {}}
    initial = analyze(market, account)
    assert initial["account_status"] == "empty" and initial["risk"]["actual"] is None
    result = analyze(market, account, contribution=10000, compare=True, cash_floor=3700)
    assert result["plan"]["action"] == "review_orders"
    assert result["plan"]["projected"]["settled_cash"] >= 3700
    assert result["plan"]["target_amounts"]["cash"] == 3700
    assert result["alternatives"]["guard"]["method"].startswith("Riskfolio-Lib")
    assert not account["events"]
    macro = analyze(market, account, strategy="macro", contribution=100000)
    assert macro["plan"]["action"] == "blocked" and not macro["plan"]["orders"]
    with pytest.raises(Problem):
        analyze(market, account, limits={"date": "2020-01-01", "buy_caps": {}})
    with pytest.raises(Problem):
        analyze(market, account, contribution=float("nan"))


def test_scheduled_review_and_lag(market, monkeypatch):
    at = market.end
    monkeypatch.setattr(
        "steadymix.analysis.now",
        lambda: datetime(at.year, at.month, at.day, 20, tzinfo=CN),
    )
    account = {
        "events": [
            {
                "kind": "opening",
                "id": "a",
                "date": "2020-01-03",
                "cash": 50000,
                "shares": {"510300": 90000},
                "money_fund": 0,
            }
        ],
        "preferences": {"no_buy": ["511260"]},
    }
    status = analyze(market, account)
    assert status["plan"]["action"] == "hold"
    assert status["risk"]["actual"]["variance_share"]["510300"] == pytest.approx(1)
    urgent = analyze(market, account, review_now=True)
    assert any(o["side"] == "sell" for o in urgent["plan"]["orders"])
    assert not any(o["code"] == "511260" for o in urgent["plan"]["orders"])
    old = analyze(market, account, as_of="2021-03-15", review_now=True)
    assert old["plan"]["action"] == "blocked"
    assert old["performance"]["time_weighted"]["end"] == "2021-03-15"


def test_no_unclosed_quotes_or_holiday_assumption(monkeypatch):
    monkeypatch.setattr(
        "steadymix.analysis.now", lambda: datetime(2026, 12, 28, 12, tzinfo=CN)
    )
    assert freshness(datetime(2026, 12, 25).date(), 4) is None
    assert freshness(datetime(2026, 12, 24).date(), 4)
    assert freshness(datetime(2026, 12, 28).date(), 4)


def test_cash_already_in_the_ledger_not_counted_twice(market, monkeypatch):
    at = market.end
    monkeypatch.setattr(
        "steadymix.analysis.now",
        lambda: datetime(at.year, at.month, at.day, 20, tzinfo=CN),
    )
    account = {
        "events": [
            {"id": "a", "kind": "deposit", "date": "2020-01-03", "amount": 80000}
        ],
        "preferences": {},
    }
    settled = analyze(market, account, deploy_cash=10000)
    assert settled["scenario"] == "settled_cash_only"
    assert settled["plan"]["before"]["total"] == settled["actual"]["total"] == 80000
    assert settled["performance"]["net_contributions"] == 80000
    assert settled["plan"]["orders"]
    assert all(o["side"] == "buy" for o in settled["plan"]["orders"])
    assert 0 <= settled["plan"]["deploy_cash_unused"] < 10000
    assert settled["plan"]["projected"]["settled_cash"] >= 70000
    assert (
        analyze(market, account, contribution=10000)["plan"]["before"]["total"] == 90000
    )
    for options in (dict(deploy_cash=1, contribution=1), dict(deploy_cash=80000.01)):
        with pytest.raises(Problem):
            analyze(market, account, **options)
