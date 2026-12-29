"""Independently reconcile backtests and optionally the v1 pre-holdout decision.

Only the Python standard library is used. Inputs must be trusted exports from
market-export, backtest --detail, and (for core selection) study. Supports the
v1 core and retail universes without deposits or a sweep. No account is accessed.
"""

import argparse
import gzip
import hashlib
import json
import math
from collections import defaultdict
from datetime import date
from decimal import ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_UP, Decimal
from pathlib import Path

CODES = ("510300", "511260", "518880")
OTC = "003376"
SELECTION = Path(__file__).resolve().parents[2] / "docs/steadymix/selection.json"


def decimal(value):
    return Decimal(str(value))


def money(value):
    return decimal(value).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)


def check_fund(fill, order, price, days, lots, payments):
    """Reconstruct the v1 fee table, confirmation buffer and delayed cash."""
    day = fill["date"]
    qty = decimal(fill["shares"])
    if fill["side"] == "buy":
        gross = decimal(order["subscription_total"])
        assert (
            gross
            == decimal(fill["subscription_total"])
            == -decimal(fill["cash_change"])
        )
        assert 1000 <= gross < 1000000
        amount = money(gross / Decimal("1.005"))
        fee = gross - amount
        assert money(amount / price) == qty
        lots.append([day, qty])
    else:
        assert decimal(order["shares"]) == qty and fill["cash_change"] == 0
        amount = money(qty * price)
        remaining, fee = qty, Decimal(0)
        while remaining > 0:
            bought, held = lots[0]
            used = min(held, remaining)
            age = (date.fromisoformat(day) - date.fromisoformat(bought)).days - 15
            assert age >= 30
            bp = 10 if age < 365 else 5 if age < 730 else 0
            fee += money(money(used * price) * bp / 10000)
            remaining -= used
            if held == used:
                lots.pop(0)
            else:
                lots[0][1] -= used
        assert decimal(fill["redemption_receivable"]) == amount - fee
        i = days.index(day) + 3
        assert fill["cash_available_on"] == (days[i] if i < len(days) else None)
        payments.append((fill["cash_available_on"] or "9999-12-31", amount - fee))
    assert decimal(fill["commission"]) == fee and decimal(fill["amount"]) == amount
    return fee


def replay(result, market, settings, profile="core"):
    codes = CODES if profile == "core" else ("510300", OTC, "518880")
    lots = []
    m = result["metrics"]
    days = [
        b[0]
        for b in market["funds"]["510300"]["bars"]
        if m["start"] <= b[0] <= m["end"]
    ]
    assert days == sorted(result["nav"])
    assert len(days) == m["observations"] + 1
    tape = {
        code: {bar[0]: bar for bar in market["funds"][code].get("bars", [])}
        for code in codes
    }
    prices = {c: {d: decimal(b[4]) for d, b in tape[c].items()} for c in codes}
    for c in codes:
        for d in days:
            if d not in prices[c]:
                prices[c][d] = decimal(market["funds"][c]["nav"][d])
    plan_by_date = {}
    for signal in result["decisions"]:
        when = signal["signal"]
        assert math.isclose(sum(signal["weights"].values()), 1, abs_tol=1e-8)
        assert min(signal["weights"].values()) >= 0
        assert when == days[0] or days[days.index(when) - 1][:7] != when[:7]
        assert days[days.index(when) + settings["delay"]] == signal["execute_on"]
        for order in signal["orders"]:
            c = order["code"]
            assert (when, c) not in plan_by_date
            assert decimal(order["reference"]) == prices[c][when]
            assert c == OTC or tape[c][when][5] > 0
            plan_by_date[when, c] = order
    fills = defaultdict(list)
    for fill in result["fills"]:
        fills[fill["date"]].append(fill)
    assert fills.keys() <= set(days)
    cash = money(settings["capital"])
    shares = dict.fromkeys(codes, 0)
    fees = Decimal(0)
    payments = []
    high = cash
    worst = Decimal(0)
    costs = settings["costs"]
    assert not any(market["funds"][c]["splits"] for c in codes)
    for d in days:
        for code in codes:
            div = market["funds"][code]["dividends"].get(d)
            if div:
                cash_per_share = decimal(div[0]).quantize(Decimal("0.0000000001"))
                payments.append((div[1], money(cash_per_share * shares[code])))
        cash += sum(x for due, x in payments if due <= d)
        payments = [(due, x) for due, x in payments if due > d]
        for f in fills[d]:
            c, qty, when = f["code"], f["shares"], f["signal"]
            order = plan_by_date.pop((when, c))
            side, limit = order["side"], order["shares"]
            assert f["side"] == side
            assert d == days[days.index(when) + settings["delay"]] and when < d
            buy = side == "buy"
            price = prices[c][d]
            assert price == decimal(f["reference"])
            if c == OTC:
                assert fills[d][0] == f
                fees += check_fund(f, order, price, days, lots, payments)
                shares[c] += decimal(qty) if buy else -decimal(qty)
                assert shares[c] == sum(lot[1] for lot in lots)
                cash += decimal(f["cash_change"])
                assert cash >= 0 and shares[c] >= 0
                continue
            assert 0 < qty <= limit and qty % 100 == 0
            assert qty <= decimal(costs["participation"]) * tape[c][d][5]
            slip = decimal(costs["slippage_bp"]) / 10000
            expected = (price * (1 + slip if buy else 1 - slip)).quantize(
                Decimal("0.001"), rounding=ROUND_CEILING if buy else ROUND_FLOOR
            )
            gross = money(expected * qty)
            commission = money(
                max(
                    decimal(costs["min_commission"]),
                    gross * decimal(costs["commission_bp"]) / 10000,
                )
            )
            assert expected == decimal(f["price_with_slippage"])
            assert gross == decimal(f["amount"]) and commission == decimal(
                f["commission"]
            )
            assert decimal(f["slippage"]) == abs(gross - price * qty)
            net = (-gross if buy else gross) - commission
            assert decimal(f["cash_change"]) == net
            cash += net
            shares[c] += qty if buy else -qty
            assert cash >= 0 and min(shares.values()) >= 0
            fees += commission + abs(gross - price * qty)
        value = money(
            cash
            + sum(money(shares[c] * prices[c][d]) for c in codes)
            + sum(x for _, x in payments)
        )
        assert value == decimal(result["nav"][d]), f"valuation differs at {d}"
        high = max(value, high)
        worst = min(value / high - 1, worst)
    assert fees == decimal(m["cost"]) and value == decimal(m["ending_value"])
    assert math.isclose(float(worst), m["max_drawdown"], abs_tol=1e-10)
    age = (date.fromisoformat(days[-1]) - date.fromisoformat(days[0])).days
    if age >= 365:
        annual = float(value / decimal(settings["capital"])) ** (365.2425 / age) - 1
        assert math.isclose(annual, m["cagr"], abs_tol=1e-10)
    return {
        "days": len(days),
        "fills": len(result["fills"]),
        "cost": float(fees),
        "value": float(value),
        "max_drawdown": float(worst),
    }


def verify(snapshot, detail, study):
    if not __debug__:
        raise RuntimeError("Run without -O")
    raw = gzip.decompress(snapshot.read_bytes())
    market = json.loads(raw)
    serialized = json.dumps(
        market, ensure_ascii=False, sort_keys=True, separators=(",", ":")
    ).encode()
    identifier = hashlib.sha256(serialized).hexdigest()
    test = json.loads(detail.read_bytes())
    assert test["ok"] and test["command"] == "backtest"
    test = test["data"]
    settings = test["settings"]
    assert test["provenance"]["snapshot"] == identifier
    assert not settings["monthly"] and not settings["sweep"]
    if not study:
        assert test["profile"] in ("core", "retail")
        if test["profile"] == "retail":
            assert settings["cost_multiplier"] == 1
        checks = {
            k: replay(r, market, settings, test["profile"])
            for k, r in test["strategies"].items()
        }
        return {
            "ok": True,
            "snapshot": identifier,
            "as_of": test["as_of"],
            "profile": test["profile"],
            "capital": settings["capital"],
            "strategies": checks,
            "valuations": sum(r["days"] for r in checks.values()),
            "fills": sum(r["fills"] for r in checks.values()),
        }
    comparison = json.loads(study.read_bytes())
    assert comparison["ok"] and comparison["command"] == "study"
    comparison = comparison["data"]
    assert test["profile"] == "core"
    assert comparison["provenance"]["snapshot"] == identifier
    assert test["provenance"]["policy"] == comparison["provenance"]["policy"]
    locked = json.loads(SELECTION.read_bytes())
    assert comparison["decision"] == locked["decision"]
    if identifier == locked["source_snapshot"]:
        assert comparison["windows"] == locked["windows"]
    assert set(test["strategies"]) == set(comparison["full"])
    checks = {}
    for name, result in test["strategies"].items():
        assert result["metrics"] == comparison["full"][name]["metrics"]
        checks[name] = replay(result, market, settings)
    return {
        "ok": True,
        "snapshot": identifier,
        "as_of": comparison["as_of"],
        "selected": comparison["decision"]["selected"],
        "strategies": checks,
        "matched_preselection_windows": comparison["windows"] == locked["windows"],
        "valuations": sum(r["days"] for r in checks.values()),
        "fills": sum(r["fills"] for r in checks.values()),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot", type=Path)
    p.add_argument("detail", type=Path)
    p.add_argument("study", type=Path, nargs="?")
    a = p.parse_args()
    print(json.dumps(verify(a.snapshot, a.detail, a.study), indent=2))
