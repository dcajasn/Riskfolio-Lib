"""Keep machine output parseable even if a numerical dependency prints diagnostics."""

import json
import os
import stat
import sys
from contextlib import redirect_stdout
from pathlib import Path

from .cli import arguments, handle
from .config import ROOT, SLEEVES, Problem, configure, encode
from .store import connect


def percent(value):
    return f"{value:.2%}" if value is not None else "—"


def performance_text(data):
    if data["status"] == "empty":
        print("尚无个人账本，无法计算实际收益。")
        return
    print(
        f"净投入 {data['net_contributions']:,.2f} 元　估值 {data['value']:,.2f} 元　"
        f"累计盈亏 {data['profit']:+,.2f} 元　"
        f"已记录费用 {data['recorded_costs']:,.2f} 元"
    )
    if m := data["time_weighted"]:
        print(
            f"{m['start']} 至 {m['end']}　时间加权收益 {percent(m['total_return'])}　"
            f"年化 {percent(m['cagr'])}　XIRR {percent(data['xirr'])}　"
            f"最大回撤 {percent(m['max_drawdown'])}　"
            f"当前回撤 {percent(m['current_drawdown'])}"
        )
        if inflation := m["inflation"]:
            print(
                f"购买力变化至 {inflation['last_month']} 约 "
                f"{percent(inflation['real_total_return'])}"
            )
    for d in data["pending_distributions"].values():
        print(f"待确认分红 {d['code']}　预计 {d['pay_date']}　{d['amount']:,.2f} 元")
    for ref, d in data.get("pending_redemptions", {}).items():
        print(f"待确认赎回款 {d['code']}　流水 {ref}　{d['net']:,.2f} 元")
    print(data["method"])


def render(result):
    cmd, data = result["command"], result["data"]
    if cmd == "analyze":
        t, plan = data["strategy"], data["plan"]
        print(
            f"SteadyMix · {data['as_of']} 收盘 · CNY · {t['strategy']} / {t['profile']}"
        )
        account = (
            f"原持仓市值 {data['actual']['total']:,.2f} 元"
            if data["account_status"] == "tracked"
            else "未录入账本"
        )
        if plan["deploy_cash"]:
            print(f"{account}　已到账现金再投资预算 {plan['deploy_cash']:,.2f} 元")
        else:
            print(f"{account}　模拟新增 {plan['contribution']:,.2f} 元")
        labels = ("股票", "债券", "黄金", "现金类")
        for k, label in zip(SLEEVES, labels, strict=True):
            weight = plan["before"]["weights"][k]
            print(
                f"{label}　调仓前 {weight:6.2%}　模型 {t['weights'][k]:6.2%}　"
                f"资金约束后目标 {plan['target_amounts'][k]:,.2f} 元"
            )
        print(f"调仓阈值 {plan['band'] * 100:g} 个百分点　{plan['reason']}")
        for o in plan["orders"]:
            if o.get("venue") == "open_end":
                if o["side"] == "buy":
                    print(
                        f"  申购 {o['code']} 共 {o['subscription_total']:,.2f} 元　"
                        f"含费用约 {o['commission']:.2f} 元　预估 {o['shares']:.2f} 份"
                    )
                else:
                    print(
                        f"  赎回 {o['code']} {o['shares']:.2f} 份　"
                        f"估计费用 {o['commission']:.2f} 元　"
                        f"预计待到账 {o['redemption_receivable']:,.2f} 元"
                    )
                continue
            side = "买入" if o["side"] == "buy" else "卖出"
            print(
                f"  {side} {o['code']} {o['shares']} 份　"
                f"估算价 {o['price_with_slippage']:.3f} 元　"
                f"成交额 {o['amount']:,.2f} 元　"
                f"佣金 {o['commission']:.2f} 元　资金变化 {o['cash_change']:+,.2f} 元"
            )
        for code, reasons in plan["blocked"].items():
            print("  暂缓", code, "，".join(reasons))
        print(
            f"估计总成本 {plan['estimated_cost']:.2f} 元　"
            f"预计可用现金 {plan['projected']['settled_cash']:,.2f} 元"
        )
        if plan["unmet_cash_floor"]:
            print(f"现金底线仍缺 {plan['unmet_cash_floor']:,.2f} 元")
        if plan["deploy_cash"]:
            print(f"再投资预算余量 {plan['deploy_cash_unused']:,.2f} 元")
        if plan["fund_redemption_to_review"]:
            print(
                f"可复核赎回货基 {plan['fund_redemption_to_review']:,.2f} 元，未入账。"
            )
        for role, label in (
            ("target", "模型"),
            ("actual", "持仓"),
            ("projected", "预计成交后"),
        ):
            stats = data["risk"][role]
            if stats and "variance_share" in stats:
                print(
                    f"{label}近 {stats['observations']} 日风险估计　"
                    f"年化波动 {percent(stats['annual_vol'])}　"
                    f"尾部 5% 日均损失 {percent(stats['historical_cvar95_daily'])}"
                )
        indicators = data["macro"]["observations"]
        levels = []
        for k, label, unit in (
            ("cpi_yoy", "CPI 同比", "%"),
            ("pmi", "制造业 PMI", ""),
            ("lpr1", "1 年 LPR", "%"),
            ("cn10", "10 年国债收益率", "%"),
        ):
            r = indicators[k]
            if r and not r["stale"]:
                levels.append(f"{label} {r['value']:g}{unit}（{r['period']}）")
        if levels:
            print("　".join(levels))
        if not data["macro"]["used_for_weights"]:
            print("本次模型未用宏观指标直接调整权重。")
        for name, alt in data.get("alternatives", {}).items():
            print(
                f"  {name:<10}", " / ".join(percent(alt["weights"][k]) for k in SLEEVES)
            )
        if data["account_status"] == "tracked":
            performance_text(data["performance"])
        for line in data["macro"]["flags"] + data["warnings"] + [data["execution"]]:
            print("·", line)
    elif cmd == "performance" and "unit_history" not in data:
        print(f"收盘估值 {data['as_of']}　账本截至 {data['ledger_through']}　CNY")
        performance_text(data)
        if data["valuation_warning"]:
            print("·", data["valuation_warning"])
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
    if data.get("report_id") and cmd in ("backtest", "study", "analyze", "performance"):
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
        # A shell opens a redirected file *before* our umask is set. Keep private
        # stdout out of the checkout even when a caller redirects it by mistake.
        if command in {
            "analyze",
            "ledger",
            "performance",
            "reconcile",
            "preferences",
            "history",
        }:
            output_file = Path("/proc/self/fd/1")
            if (
                output_file.exists()
                and stat.S_ISREG(os.fstat(1).st_mode)
                and output_file.resolve().is_relative_to(ROOT)
            ):
                raise Problem("请将私人输出重定向到仓库外的私有目录。")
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
