import json
import subprocess
import sys

import pytest

from steadymix.cli import validate_account
from steadymix.config import ROOT, Problem, home, private_path
from steadymix.store import connect, unpack


def test_cache_history_and_compare_exchange(local, market, cfg):
    with connect() as first, connect() as second:
        rev, account = first.account()
        first.cache(market)
        assert second.market(cfg).id == market.id
        assert second.market(cfg, market.id).id == market.id
        with pytest.raises(Problem):
            second.market(cfg, "missing")
        report = {"as_of": "2020-01-03", "name": "hold"}
        key = first.save("analyze", report, rev)
        assert second.save("analyze", report, rev) == key
        assert second.show(key) == report
        assert len(first.history()) == 1
        account["preferences"] = {"strategy": "permanent"}
        new = second.change(rev, account)
        assert new != rev
        with pytest.raises(Problem):
            first.change(rev, account)
        with pytest.raises(Problem):
            first.save("analyze", report, rev)
        assert first.account() == (new, account)
    with connect() as third:
        assert third.account()[0] == new
        assert third.show(key) == report
    assert (home() / "steadymix.sqlite3").stat().st_mode & 0o077 == 0


def test_backup_roundtrip_and_restore_guards(local, monkeypatch, market, cfg):
    path = local / "private-backup.json.gz"
    with connect() as a:
        rev, account = a.account()
        account["events"].append(
            {"id": "a", "kind": "deposit", "amount": 10000, "date": "2020-01-03"}
        )
        a.change(rev, account)
        report = {"as_of": "2020-01-03", "test": True}
        key = a.save("analyze", report)
        a.export(path)
        with pytest.raises(FileExistsError):
            a.export(path)
        assert path.stat().st_mode & 0o077 == 0
    monkeypatch.setenv("STEADYMIX_HOME", str(local / "restored"))
    with connect() as b:

        def validate(a):
            validate_account(a, cfg, market)

        broken = unpack(path.read_bytes())
        broken["reports"][0]["report"]["test"] = False
        with pytest.raises(Problem):
            b.restore(broken, validate)
        assert b.account()[1]["events"] == []
        b.restore(unpack(path.read_bytes()), validate)
        assert b.account()[1] == account and b.show(key) == report
        with pytest.raises(Problem):
            b.restore(unpack(path.read_bytes()), validate)


def test_reject_public_and_insecure_storage(local, monkeypatch):
    with pytest.raises(Problem):
        private_path(ROOT / "test-backup.json.gz")
    path = local / "world"
    path.mkdir()
    path.chmod(0o755)
    monkeypatch.setenv("STEADYMIX_HOME", str(path))
    with pytest.raises(Problem):
        home()
    monkeypatch.setenv("STEADYMIX_REQUIRE_SHARED", "1")
    with pytest.raises(Problem, match="共享"):
        with connect():
            pass
    monkeypatch.setenv(
        "STEADYMIX_DATABASE_URL",
        "postgresql://test:do-not-echo@invalid/db?sslmode=disable",
    )
    with pytest.raises(Problem, match="未回退") as exc:
        with connect():
            pass
    assert "do-not-echo" not in str(exc.value)


def test_cli_atomicity_json_and_sanitized_errors(local, market):
    with connect() as db:
        db.cache(market)

    def invoke(*args, stdin=None, success=True):
        proc = subprocess.run(
            [str(ROOT / "sm"), *args],
            text=True,
            capture_output=True,
            input=json.dumps(stdin),
            timeout=50,
        )
        assert proc.returncode == (0 if success else 2), proc.stderr
        result = json.loads(proc.stdout)
        assert result["ok"] is success and result["schema_version"] == 1
        return result.get("data", result.get("error"))

    dep = {"id": "one", "date": "2020-01-03", "kind": "deposit", "amount": 100}
    withdrawal = {**dep, "kind": "withdraw", "id": "two", "amount": 150}
    invoke("ledger", "add", "--offline", stdin=[dep, withdrawal], success=False)
    assert not invoke("ledger", "list")["events"]
    assert invoke("ledger", "add", "--offline", "--dry-run", stdin=dep)["dry_run"]
    assert not invoke("ledger", "list")["events"]
    assert invoke("ledger", "add", "--offline", stdin=dep)["added"] == 1
    assert invoke("ledger", "add", "--offline", stdin=dep)["added"] == 0
    assert len(invoke("ledger", "list")["events"]) == 1
    data = invoke("analyze", "--offline", "--contribution", "10000")
    assert data["plan"]["action"] == "blocked"
    assert data["plan"]["orders"] == []
    assert invoke("history", "--id", data["report_id"])["plan"] == data["plan"]
    msg = invoke("unknown-sensitive-param", success=False)
    assert "sensitive" not in msg


@pytest.mark.parametrize(
    "raw", ['{"x":1,"x":1}', '{"shares":{"x":1,"x":1}}', "[NaN]", "Infinity"]
)
def test_strict_json_rejects_ambiguous_payloads(monkeypatch, raw):
    import io

    from steadymix.cli import read_stdin

    monkeypatch.setattr("sys.stdin", io.StringIO(raw))
    with pytest.raises(Problem):
        read_stdin()


def test_private_stdout_is_not_redirected_to_checkout(local):
    from tempfile import NamedTemporaryFile

    if not (ROOT / "sm").exists() or not sys.platform.startswith("linux"):
        pytest.skip("Linux checkout only")
    with NamedTemporaryFile(dir=ROOT) as out:
        proc = subprocess.run(
            [str(ROOT / "sm"), "ledger", "list"], stdout=out, timeout=30
        )
        out.seek(0)
        result = json.load(out)
        assert proc.returncode == 2
        assert "仓库外" in result["error"] and "data" not in result
