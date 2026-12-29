"""Short SQL transactions for a single-user portfolio, cache and immutable reports."""

from __future__ import annotations

import gzip
import json
import os
import sqlite3
from contextlib import contextmanager
from pathlib import Path
from typing import Protocol

from .config import Config, Problem, digest, encode, home, now, private_path
from .market import Market


class Repository(Protocol):
    def account(self) -> tuple[str, dict]: ...
    def change(self, expected: str, account: dict) -> str: ...
    def cache(self, market: Market) -> None: ...
    def market(self, cfg: Config, snapshot: str | None = None) -> Market: ...
    def save(self, kind: str, report: dict, revision: str | None = None) -> str: ...


def pack(value):
    return gzip.compress(encode(value), compresslevel=4, mtime=0)


def unpack(value):
    return json.loads(gzip.decompress(bytes(value)))


def revision(account):
    return digest(encode(account))


def _postgres(url):
    import psycopg
    from psycopg.conninfo import conninfo_to_dict

    info = conninfo_to_dict(url)
    host = info.get("host", "")
    if not host or "," in host or "hostaddr" in info or "service" in info:
        raise Problem("需要指定单个 PostgreSQL 主机。")
    if not host.startswith("/"):
        if info.get("sslmode", "verify-full") != "verify-full":
            raise Problem("远程 PostgreSQL 必须使用 sslmode=verify-full 和受信证书。")
        info["sslmode"] = "verify-full"
        info.setdefault("sslrootcert", "system")
    return psycopg.connect(
        **{**info, "connect_timeout": 10}, autocommit=True, prepare_threshold=None
    )


class SQLStore:
    def __init__(self, db, postgres=False):
        self.db, self.pg = db, postgres
        self.backend = "postgresql" if postgres else "sqlite"
        # Both engines accept BYTEA, with SQLite storing bound bytes as a BLOB.
        self.sql("""CREATE TABLE IF NOT EXISTS sm_account (
                   singleton INTEGER PRIMARY KEY, body BYTEA NOT NULL)""")
        self.sql("""CREATE TABLE IF NOT EXISTS sm_runs (
                   id TEXT PRIMARY KEY, kind TEXT NOT NULL, created TEXT NOT NULL,
                   as_of TEXT NOT NULL, body BYTEA NOT NULL)""")
        self.sql("""CREATE TABLE IF NOT EXISTS sm_markets (
                   id TEXT PRIMARY KEY, as_of TEXT NOT NULL,
                   fetched TEXT NOT NULL, body BYTEA NOT NULL)""")
        self.sql(
            "INSERT INTO sm_account VALUES (1, ?) ON CONFLICT DO NOTHING",
            (pack({"schema": 1, "events": [], "preferences": {}}),),
        )

    def sql(self, statement, args=()):
        return self.db.execute(
            statement.replace("?", "%s") if self.pg else statement, args
        )

    @contextmanager
    def locked(self):
        self.sql("BEGIN" if self.pg else "BEGIN IMMEDIATE")
        try:
            if self.pg:
                self.sql(
                    "SELECT singleton FROM sm_account WHERE singleton=1 FOR UPDATE"
                )
            yield
            self.sql("COMMIT")
        except BaseException:
            self.sql("ROLLBACK")
            raise

    def account(self):
        record = unpack(
            self.sql("SELECT body FROM sm_account WHERE singleton=1").fetchone()[0]
        )
        if record.get("schema") != 1:
            raise Problem("账本版本不兼容，未修改数据。")
        return revision(record), record

    def _match(self, expected):
        if expected is not None and expected != self.account()[0]:
            raise Problem("账本已由其他会话更新，请重新读取后再试。")

    def change(self, expected, account):
        with self.locked():
            self._match(expected)
            self.sql("UPDATE sm_account SET body=? WHERE singleton=1", (pack(account),))
        return revision(account)

    def cache(self, market):
        data = pack(market.data)
        day = str(market.end.date())
        with self.locked():
            latest = self.sql("SELECT MAX(as_of) FROM sm_markets").fetchone()[0]
            if latest and latest > day:
                raise Problem("新行情日期早于已保存快照，拒绝降级。")
            self.sql(
                "INSERT INTO sm_markets VALUES (?,?,?,?) ON CONFLICT DO NOTHING",
                (market.id, day, market.data["fetched_at"], data),
            )
            # Keep at most 32 compressed market vintages. Reports have no expiry.
            self.sql("""DELETE FROM sm_markets WHERE id NOT IN
                       (SELECT id FROM sm_markets
                        ORDER BY as_of DESC, fetched DESC, id DESC LIMIT 32)""")

    def market(self, cfg, snapshot=None):
        if snapshot:
            row = self.sql(
                "SELECT id,body FROM sm_markets WHERE id=?", (snapshot,)
            ).fetchone()
        else:
            row = self.sql("""SELECT id,body FROM sm_markets
                    ORDER BY as_of DESC, fetched DESC, id DESC LIMIT 1""").fetchone()
        if row is None:
            raise Problem("找不到市场快照，请联网运行 update 或指定仍保留的快照。")
        market = Market(unpack(row[1]), cfg)
        if market.id != row[0]:
            raise Problem("市场快照完整性检查失败。")
        return market

    def save(self, kind, report, revision=None):
        key = digest(encode([kind, report]))
        payload = pack(report)
        with self.locked():
            self._match(revision)
            self.sql(
                "INSERT INTO sm_runs VALUES (?,?,?,?,?) ON CONFLICT DO NOTHING",
                (key, kind, now().isoformat(), report["as_of"], payload),
            )
        return key

    def history(self, limit=20):
        if not 1 <= limit <= 500:
            raise Problem("记录条数须在 1 到 500 之间。")
        rows = self.sql(
            "SELECT id,kind,created,as_of FROM sm_runs ORDER BY created DESC LIMIT ?",
            (limit,),
        ).fetchall()
        return [
            dict(zip(("id", "kind", "created", "as_of"), r, strict=True)) for r in rows
        ]

    def show(self, key):
        row = self.sql("SELECT kind,body FROM sm_runs WHERE id=?", (key,)).fetchone()
        if row is None:
            raise Problem("未找到指定报告。")
        result = unpack(row[1])
        if digest(encode([row[0], result])) != key:
            raise Problem("报告完整性检查失败。")
        return result

    def export(self, target: Path):
        path = private_path(target)
        with self.locked():
            records = [
                {
                    **dict(zip(("id", "kind", "created", "as_of"), r[:4], strict=True)),
                    "report": unpack(r[4]),
                }
                for r in self.sql("SELECT id,kind,created,as_of,body FROM sm_runs")
            ]
            rev, account = self.account()
        content = pack({"account": account, "reports": records, "revision": rev})
        with os.fdopen(
            os.open(path, os.O_CREAT | os.O_WRONLY | os.O_EXCL, 0o600), "wb"
        ) as f:
            f.write(content)
        return {"revision": rev, "reports": len(records), "sha256": digest(content)}

    def restore(self, backup, validate):
        account, records = backup["account"], backup["reports"]
        if account.get("schema") != 1 or revision(account) != backup["revision"]:
            raise Problem("账本备份版本或校验不匹配。")
        validate(account)
        for r in records:
            if digest(encode([r["kind"], r["report"]])) != r["id"]:
                raise Problem("报告备份校验失败。")
        with self.locked():
            _, current = self.account()
            if current["events"] or current["preferences"] or self.history(1):
                raise Problem("仅可恢复至空账本和空报告库。")
            self.sql("UPDATE sm_account SET body=? WHERE singleton=1", (pack(account),))
            for r in records:
                self.sql(
                    "INSERT INTO sm_runs VALUES (?,?,?,?,?)",
                    (r["id"], r["kind"], r["created"], r["as_of"], pack(r["report"])),
                )
        return {"revision": revision(account), "reports": len(records)}


@contextmanager
def connect():
    url = os.environ.get("STEADYMIX_DATABASE_URL")
    if url is not None:
        try:
            db = _postgres(url)
        except Exception:
            raise Problem(
                "PostgreSQL 连接失败。请检查私有环境变量、网络及 TLS，未回退本地。"
            ) from None
    else:
        if os.environ.get("STEADYMIX_REQUIRE_SHARED") == "1":
            raise Problem("要求共享存储，请配置 STEADYMIX_DATABASE_URL，未写入本地。")
        path = home() / "steadymix.sqlite3"
        if path.is_symlink():
            raise Problem("拒绝写入符号链接。")
        db = sqlite3.connect(path, timeout=15, isolation_level=None)
        path.chmod(0o600)
    try:
        yield SQLStore(db, url is not None)
    finally:
        db.close()
