"""Keep machine output parseable even if a numerical dependency prints diagnostics."""

import json
import os
import sys
from contextlib import redirect_stdout

from .cli import arguments, handle
from .config import SLEEVES, Problem, configure, encode
from .store import connect


def percent(value):
    return f"{value:.2%}" if value is not None else "—"


def render(result):
    cmd, data = result["command"], result["data"]
    if cmd == "analyze":
        t, plan = data["strategy"], data["plan"]
        print(
            f"SteadyMix · {data['as_of']} 收盘 · CNY · {t['strategy']} / {t['profile']}"
        )
        print(
            f"账本市值 {data['actual']['total']:,.2f} 元　"
            f"模拟新增 {plan['contribution']:,.2f} 元"
        )
        labels = ("股票", "国债", "黄金", "现金类")
        for k, label in zip(SLEEVES, labels, strict=True):
            weight = plan["before"]["weights"][k]
            print(
                f"{label}　调仓前 {weight:6.2%}　模型 {t['weights'][k]:6.2%}　"
                f"资金约束后目标 {plan['target_amounts'][k]:,.2f} 元"
            )
        print(plan["reason"])
        for o in plan["orders"]:
            side = "买入" if o["side"] == "buy" else "卖出"
            print(
                f"  {side} {o['code']} {o['shares']} 份　估计 {o['amount']:,.2f} 元　"
                f"佣金 {o['commission']:.2f} 元"
            )
        for code, reasons in plan["blocked"].items():
            print("  暂缓", code, "，".join(reasons))
        print(
            f"估计总成本 {plan['estimated_cost']:.2f} 元　"
            f"操作后可用现金 {plan['projected']['settled_cash']:,.2f} 元"
        )
        for line in data["macro"]["flags"] + data["warnings"] + [data["execution"]]:
            print("·", line)
    elif cmd in ("backtest", "study"):
        rows = data.get("strategies", data.get("full", {}))
        if "decision" in data:
            print("预设选型", data["decision"]["selected"])
        if not rows:
            rows = {k: {"metrics": v["combined"]} for k, v in data["windows"].items()}
        for k, x in rows.items():
            m = x["metrics"]
            print(
                f"{k:<10}  {m['start']} 至 {m['end']}　年化 {percent(m['cagr'])}　"
                f"最大回撤 {percent(m['max_drawdown'])}　{m['orders']} 笔　"
                f"成本 {m['cost']:.2f} 元"
            )
    else:
        print(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False))
    if data.get("report_id") and cmd in ("backtest", "study", "analyze"):
        print("报告 ID", data["report_id"])


def main():
    os.umask(0o077)
    argv = sys.argv[1:]
    command = None
    try:
        cfg = configure()
        args = arguments(cfg).parse_args(
            [x for x in argv if x not in ("--text", "--json")]
        )
        command = args.command
        with redirect_stdout(sys.stderr), connect() as db:
            data = handle(args, cfg, db)
            result = {
                "ok": True,
                "schema_version": 1,
                "command": command,
                "storage": db.backend,
                "data": data,
            }
            output = encode(result)
        if "--text" in argv and "--json" not in argv:
            render(result)
        else:
            sys.stdout.buffer.write(output + b"\n")
        return 0
    except (Exception, KeyboardInterrupt) as exc:
        if isinstance(exc, Problem):
            message = str(exc)
        elif isinstance(exc, FileExistsError):
            message = "目标文件已存在。为保护数据，拒绝覆盖。"
        elif isinstance(exc, FileNotFoundError):
            message = "找不到所需文件或目录。"
        elif isinstance(exc, KeyboardInterrupt):
            message = "已取消。"
        else:
            # Never echo exception text from a driver, external feed or account payload.
            message = (
                f"无法完成操作（{type(exc).__name__}），请检查输入、行情及数据库。"
            )
        print(
            json.dumps(
                {
                    "ok": False,
                    "schema_version": 1,
                    "command": command,
                    "error": message,
                },
                ensure_ascii=False,
            )
        )
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
