"""Run CLI processes against live feeds in a disposable, fictitious account only."""

import argparse
import json
import os
import subprocess
import tempfile
from contextlib import ExitStack
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

# Test-only fills at observed close prices. These are not investor transactions.
EVENTS = [
    dict(id="d", kind="deposit", date="2024-01-02", amount=250000),
    dict(
        id="e",
        kind="buy",
        date="2024-01-03",
        code="510300",
        price=3.443,
        shares=35000,
        fee=36.15,
    ),
    dict(
        id="b",
        kind="buy",
        date="2024-01-03",
        code="511260",
        price=124.411,
        shares=300,
        fee=11.2,
    ),
    dict(
        id="g",
        kind="buy",
        date="2024-01-03",
        code="518880",
        price=4.663,
        shares=1000,
        fee=5,
    ),
    dict(id="m", kind="fund_in", date="2024-01-05", amount=5000),
    dict(
        id="h",
        kind="dividend",
        date="2024-01-23",
        code="510300",
        ex_date="2024-01-18",
        amount=2415,
    ),
    dict(
        id="s",
        kind="sell",
        date="2025-02-05",
        code="510300",
        price=3.887,
        shares=1000,
        fee=5,
    ),
    dict(id="r", kind="fund_out", date="2025-03-01", amount=5000),
    dict(id="w", kind="withdraw", date="2025-06-15", amount=10000),
]


def verify(postgres=False):
    if not __debug__:
        raise RuntimeError("Run verification without python -O.")
    env = {
        k: v for k, v in os.environ.items() if not k.startswith(("STEADYMIX_", "PG"))
    }
    with ExitStack() as stack:
        base = Path(
            stack.enter_context(tempfile.TemporaryDirectory(prefix="sm-check-"))
        )
        env["STEADYMIX_HOME"] = str(base / "account")
        kind = "sqlite"
        if postgres:
            from pgserver import get_server

            db = get_server(base / "pg", cleanup_mode="stop")
            stack.callback(db.cleanup)
            env["STEADYMIX_DATABASE_URL"] = db.get_uri()
            env["STEADYMIX_REQUIRE_SHARED"] = "1"
            kind = "postgresql"

        def go(*args, payload=None):
            p = subprocess.run(
                [str(ROOT / "sm"), *args],
                env=env,
                text=True,
                capture_output=True,
                input=json.dumps(payload),
                timeout=240,
            )
            result = json.loads(p.stdout)
            assert result["ok"] and p.returncode == 0, result.get("error")
            assert result["storage"] == kind
            return result["data"]

        snapshot = base / "market.gz"
        backup = base / "backup.gz"
        status = go("update")
        go("market-export", str(snapshot))
        report = go("ledger", "add", "--offline", payload=EVENTS)
        assert report["shares"] == {"510300": 34000, "511260": 300, "518880": 1000}
        statement = dict(
            date=report["valuation_as_of"],
            cash=report["settled_cash"],
            money_fund=0,
            shares=report["shares"],
        )
        assert go("reconcile", "--offline", "--no-save", payload=statement)["matched"]
        statement["cash"] += 1
        mismatch = go("reconcile", "--offline", "--no-save", payload=statement)
        assert not mismatch["matched"] and mismatch["difference"]["cash"] == 1
        if postgres:
            env["STEADYMIX_HOME"] = str(base / "another-client")
        assert go("ledger", "add", "--offline", payload=EVENTS)["added"] == 0
        go(
            "preferences",
            "set",
            payload={"strategy": "steady", "trading": {"cash_floor": 20000}},
        )
        review = go("analyze", "--offline", "--review-now", "--compare")
        assert review["account_status"] == "tracked"
        assert review["performance"]["net_contributions"] == 240000
        assert review["performance"]["xirr"] is not None
        assert review["plan"]["projected"]["settled_cash"] >= 20000
        top = go("analyze", "--offline", "--contribution", "10000")
        assert all(o["side"] == "buy" for o in top["plan"]["orders"])
        perf = go("performance", "--offline", "--detail")
        assert perf["value"] == top["actual"]["total"]
        assert go("history", "--id", top["report_id"])["actual"] == top["actual"]
        assert go("ledger", "list")["events"] == EVENTS
        go("backup", str(backup))
        env.pop("STEADYMIX_DATABASE_URL", None)
        env.pop("STEADYMIX_REQUIRE_SHARED", None)
        env["STEADYMIX_HOME"] = str(base / "restored")
        kind = "sqlite"
        assert (
            go("restore", str(backup), "--market-file", str(snapshot))["reports"] == 3
        )
        assert go("ledger", "list")["events"] == EVENTS
        assert go("history", "--id", top["report_id"])["actual"] == top["actual"]
        print(
            json.dumps(
                {
                    "ok": True,
                    "fictitious_account": True,
                    "storage": "postgresql" if postgres else "sqlite",
                    "as_of": status["as_of"],
                    "valuations": len(perf["unit_history"]),
                    "plan": review["plan"]["action"],
                    "orders": len(review["plan"]["orders"]),
                    "warnings": status["warnings"],
                },
                ensure_ascii=False,
            )
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--postgres", action="store_true", help="Requires pgserver in this venv"
    )
    verify(parser.parse_args().postgres)
