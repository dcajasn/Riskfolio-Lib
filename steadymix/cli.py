"""Batch entry points. stdout is exactly one JSON document unless --text or help."""

from __future__ import annotations

import argparse
import json
import os
import sys
from importlib.metadata import version
from pathlib import Path

from . import __version__
from .analysis import analyze, freshness
from .audit import impact, verify_market
from .backtest import Backtest
from .config import (
    ROOT,
    STRATEGIES,
    Problem,
    digest,
    engine_id,
    now,
    private_path,
)
from .feeds import collect
from .ledger import FIELDS, iso_day, merge, number, reconcile, replay, settings
from .market import Market
from .research import study
from .store import pack, unpack


class Parser(argparse.ArgumentParser):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, allow_abbrev=False, **kwargs)

    def error(self, message):
        raise Problem("命令行参数无效，请运行 ./sm --help 或相应子命令 --help。")


def arguments(cfg):
    p = Parser(
        prog="./sm",
        description="SteadyMix · 人民币组合分析、私人账本和历史回测",
        epilog="默认输出 JSON。任意位置可加 --text 输出易读摘要。仅供人工决策。",
    )
    p.add_argument("--version", action="version", version=__version__)
    commands = p.add_subparsers(dest="command", required=True)

    def market_opts(sub):
        g = sub.add_mutually_exclusive_group()
        g.add_argument(
            "--offline", action="store_true", help="使用最近的私有快照，不访问行情网络"
        )
        g.add_argument("--snapshot", help="使用指定快照 ID")
        g.add_argument("--market-file", type=Path, help="离线复核已导出的市场快照")

    def report(cmd, description):
        sub = commands.add_parser(cmd, help=description)
        market_opts(sub)
        sub.add_argument("--no-save", action="store_true", help="不保存本次分析报告")
        return sub

    commands.add_parser("doctor", help="检查运行环境、存储和数据时间")
    update = commands.add_parser("update", help="抓取并校验行情、净值、分红和宏观数据")
    update.add_argument(
        "--sources", action="store_true", help="返回来源 URL 及 SHA-256"
    )
    audit = commands.add_parser(
        "verify-market", help="联网交叉核验缓存收盘价（腾讯或 Yahoo Finance）"
    )
    audit_input = audit.add_mutually_exclusive_group()
    audit_input.add_argument("--snapshot")
    audit_input.add_argument("--market-file", type=Path)
    audit.add_argument("--source", choices=("tencent", "yahoo"), default="tencent")
    audit.add_argument(
        "--impact", action="store_true", help="以有差异的收盘价重算敏感性"
    )
    audit.add_argument("--profile", choices=cfg.profiles, default="core")
    audit.add_argument("--start", default="2013-01-01")
    export = commands.add_parser("market-export", help="仅导出市场快照，供可复现研究")
    export.add_argument("path", type=Path)
    export.add_argument("--snapshot")

    a = report("analyze", "分析市场、持仓、交易或新增资金情景")
    a.add_argument("--strategy", choices=STRATEGIES)
    a.add_argument("--profile", choices=cfg.profiles)
    funding = a.add_mutually_exclusive_group()
    funding.add_argument(
        "--contribution", type=float, default=None, help="模拟新增人民币，不入账不卖出"
    )
    funding.add_argument(
        "--deploy-cash",
        type=float,
        default=None,
        help="仅用已到账的现金预算买入，不重复计入本金",
    )
    a.add_argument("--cash-floor", type=float, help="最低可用现金，元")
    a.add_argument("--as-of", help="历史日期 YYYY-MM-DD")
    a.add_argument("--review-now", action="store_true", help="提前复核，仍遵守偏离阈值")
    a.add_argument(
        "--limits-stdin", action="store_true", help="从标准输入读取当日可买额度"
    )
    a.add_argument("--compare", action="store_true", help="附上候选策略和计算依据")
    perf = report("performance", "计算个人累计收益、年化、回撤和 XIRR")
    perf.add_argument("--as-of")
    perf.add_argument("--detail", action="store_true", help="包括逐日单位净值")
    report("reconcile", "用标准输入的收盘对账单核对账本，差异不会自动入账")
    b = report("backtest", "在同一市场样本上逐日模拟，默认比较全部策略")
    b.add_argument("--profile", choices=cfg.profiles, default="core")
    b.add_argument("--strategies", nargs="+", choices=STRATEGIES, default=STRATEGIES)
    b.add_argument(
        "--monthly", type=float, default=0, help="从次月起月初收盘后追加人民币"
    )
    b.add_argument("--start")
    b.add_argument("--end")
    b.add_argument("--capital", type=float, default=cfg.costs.default_capital)
    b.add_argument("--delay", type=int, default=1, help="延后 1 到 10 个交易日执行")
    b.add_argument("--cost-multiplier", type=float, default=1)
    b.add_argument(
        "--sweep", action="store_true", help="用 000198 每万份收益模拟现金管理"
    )
    b.add_argument("--detail", action="store_true", help="包括逐日净值、信号与成交")
    s = report("study", "按研究协议执行选型、保留期检验和敏感性分析")
    s.add_argument(
        "--select-only", action="store_true", help="仅使用截至 2023 年的数据选型"
    )
    j = commands.add_parser("ledger", help="按 ID 原子导入实际流水或查询私人账本")
    subs = j.add_subparsers(dest="op", required=True)
    subs.add_parser("schema", help="显示各流水字段")
    subs.add_parser("list", help="查看原始流水，含冲正记录")
    add = subs.add_parser("add", help="从标准输入读取一条或一批 JSON 流水")
    market_opts(add)
    add.add_argument("--dry-run", action="store_true", help="校验但不入账")
    add.add_argument("--revision", help="仅在账本版本仍匹配时写入")
    prefs = commands.add_parser("preferences", help="私人偏好和交易限制")
    prefs.add_argument(
        "op", choices=("show", "set"), help="set 从标准输入接收完整 JSON"
    )
    prefs.add_argument("--revision")
    h = commands.add_parser("history", help="列出历史计算或读取指定报告")
    h.add_argument("--id", help="按完整 ID 读取")
    h.add_argument("--limit", type=int, default=20)
    backup = commands.add_parser(
        "backup", help="导出账本、偏好及全部计算记录，拒绝覆盖"
    )
    backup.add_argument("path", type=Path)
    restore = commands.add_parser("restore", help="校验备份后仅恢复到空库")
    restore.add_argument("path", type=Path)
    market_opts(restore)
    return p


def read_stdin():
    if sys.stdin.isatty():
        raise Problem("请通过标准输入传递 JSON，不要把个人流水写入命令行。")

    def unique(pairs):
        obj = dict(pairs)
        if len(obj) != len(pairs):
            raise Problem("JSON 字段名重复，未执行。")
        return obj

    def non_finite(_):
        raise Problem("JSON 数字必须为有限值。")

    try:
        return json.load(sys.stdin, object_pairs_hook=unique, parse_constant=non_finite)
    except (ValueError, UnicodeError):
        raise Problem("标准输入不是有效 JSON。") from None


def obtain(args, db, cfg):
    if args.market_file:
        return Market(unpack(private_path(args.market_file).read_bytes()), cfg)
    if args.offline or args.snapshot:
        return db.market(cfg, args.snapshot)
    market = Market(collect(cfg), cfg)
    db.cache(market)
    return market


def validate_account(account, cfg, market):
    if set(account) != {"events", "preferences", "schema"} or account["schema"] != 1:
        raise Problem("账本结构不兼容。")
    settings(cfg, account["preferences"])
    return replay(market, account["events"])


def doctor(db, cfg):
    import cvxpy

    import riskfolio as rp

    if "CLARABEL" not in cvxpy.installed_solvers():
        raise Problem("缺少 CLARABEL 求解器。")
    local = Path(rp.__file__).resolve().is_relative_to(ROOT)
    data = {
        "system": __version__,
        "engine": engine_id(),
        "riskfolio": rp.__version__,
        "repository_build": local,
        "python": sys.version.split()[0],
        "solver": "CLARABEL",
        "policy": cfg.fingerprint,
        "default_strategy": cfg.model["default"],
        "ledger_initialized": bool(db.account()[1]["events"]),
        "cache": None,
    }
    try:
        data["cache"] = db.market(cfg).overview()
    except Problem as exc:
        data["cache_message"] = str(exc)
    return data


def handle(args, cfg, db):
    cmd = args.command
    if cmd == "doctor":
        return doctor(db, cfg)
    if cmd == "update":
        market = Market(collect(cfg), cfg)
        db.cache(market)
        result = market.overview()
        result["freshness_block"] = freshness(
            market.end.date(), cfg.costs.max_quote_age_days
        )
        if args.sources:
            result["sources"] = market.data["sources"]
        return result
    if cmd == "verify-market":
        iso_day(args.start)
        market = (
            Market(unpack(private_path(args.market_file).read_bytes()), cfg)
            if args.market_file
            else db.market(cfg, args.snapshot)
        )
        audit = verify_market(market, args.profile, args.start, source=args.source)
        if args.impact:
            audit["sensitivity"] = impact(market, audit)
        return audit
    if cmd == "market-export":
        market = db.market(cfg, args.snapshot)
        data = pack(market.data)
        with os.fdopen(
            os.open(
                private_path(args.path), os.O_EXCL | os.O_WRONLY | os.O_CREAT, 0o600
            ),
            "wb",
        ) as f:
            f.write(data)
        return {"snapshot": market.id, "sha256": digest(data)}
    if cmd == "history":
        return db.show(args.id) if args.id else {"records": db.history(args.limit)}
    if cmd == "backup":
        return db.export(args.path)
    if cmd == "restore":
        backup = unpack(private_path(args.path).read_bytes())
        market = obtain(args, db, cfg)
        return db.restore(backup, lambda state: validate_account(state, cfg, market))
    if cmd == "ledger" and args.op == "schema":
        return {
            "common": ["id", "date", "kind"],
            "required": {k: sorted(v) for k, v in FIELDS.items()},
            "date": "YYYY-MM-DD",
            "currency": "CNY",
            "products": cfg.assets,
            "etfs": cfg.etfs,
            "open_end": list(cfg.open_end),
            "subscription_amount": "含申购费的实际扣款",
            "redemption_amount": "扣赎回费后的待到账金额，到账后另记 settle",
            "reinvest_amount": "按除息日净值确认的红利再投资金额，不重复确认现金",
        }
    if cmd == "ledger" and args.op == "list":
        rev, account = db.account()
        return {"revision": rev, "events": account["events"]}
    if cmd == "preferences":
        rev, account = db.account()
        if args.op == "set":
            value = read_stdin()
            settings(cfg, value)
            account["preferences"] = value
            rev = db.change(args.revision or rev, account)
        return {"revision": rev, "preferences": account["preferences"]}
    market = obtain(args, db, cfg)
    rev = None
    if cmd in ("analyze", "performance", "ledger", "reconcile"):
        rev, account = db.account()
    if cmd == "ledger":
        if args.revision is not None and args.revision != rev:
            raise Problem("账本版本已变化，请重新核对流水。")
        old = len(account["events"])
        account["events"] = merge(account["events"], read_stdin(), cfg)
        view = validate_account(account, cfg, market)
        if not args.dry_run:
            rev = db.change(args.revision or rev, account)
        return {
            "revision": rev,
            "dry_run": args.dry_run,
            "added": len(account["events"]) - old,
            "valuation_as_of": str(market.end.date()),
            "value": view.total,
            "settled_cash": view.book.cash,
            "shares": view.book.shares,
        }
    if cmd == "analyze":
        data = analyze(
            market,
            account,
            strategy=args.strategy,
            profile=args.profile,
            contribution=0 if args.contribution is None else number(args.contribution),
            deploy_cash=0 if args.deploy_cash is None else number(args.deploy_cash),
            as_of=args.as_of,
            review_now=args.review_now,
            cash_floor=args.cash_floor,
            limits=read_stdin() if args.limits_stdin else None,
            compare=args.compare,
        )
    elif cmd == "reconcile":
        data = reconcile(market, account["events"], read_stdin())
    elif cmd == "performance":
        cutoff = iso_day(args.as_of) if args.as_of else now().date()
        if cutoff > now().date():
            raise Problem("业绩日期晚于今天。")
        data = replay(market, account["events"], cutoff).performance(
            market, args.detail
        )
        data["as_of"] = str(market.asof(str(cutoff)).date())
        data["ledger_through"] = str(cutoff)
        data["valuation_warning"] = (
            freshness(market.asof(str(cutoff)).date(), cfg.costs.max_quote_age_days)
            if cutoff == now().date()
            else None
        )
        if cutoff > market.end.date() and args.as_of:
            data["valuation_warning"] = "账本截止日没有当日行情，采用最近已收盘估值。"
    elif cmd == "backtest":
        for d in (args.start, args.end):
            if d:
                iso_day(d)
        data = Backtest(market, args.profile).compare(
            args.strategies,
            start=args.start,
            end=args.end,
            capital=args.capital,
            monthly=args.monthly,
            sweep=args.sweep,
            delay=args.delay,
            detail=args.detail,
            cost_multiplier=args.cost_multiplier,
        )
        data["as_of"] = data["strategies"][args.strategies[0]]["metrics"]["end"]
    elif cmd == "study":
        data = study(market, select_only=args.select_only)
        data["as_of"] = (
            data["windows"]["steady"]["combined"]["end"]
            if args.select_only
            else str(market.end.date())
        )
    else:
        raise Problem("未知命令。")
    from riskfolio.version import version as riskfolio_version

    data["provenance"] = {
        "currency": "CNY",
        "timezone": "Asia/Shanghai",
        "snapshot": market.id,
        "fetched_at": market.data["fetched_at"],
        "market_through": str(market.end.date()),
        "policy": cfg.fingerprint,
        "ledger_revision": rev,
        "system": __version__,
        "engine": engine_id(),
        "riskfolio": riskfolio_version,
        "packages": {
            n: version(n)
            for n in ("numpy", "pandas", "cvxpy", "clarabel", "scikit-learn", "scipy")
        },
        "warnings": market.data["warnings"],
    }
    if not args.no_save:
        data = {**data, "report_id": db.save(cmd, data, rev)}
    return data
