"""Plot three simulated portfolios from a SteadyMix backtest --detail JSON file."""

import argparse
import json
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, PercentFormatter

INK = "#142e40"
MUTED = "#506779"
LINES = [
    ("permanent", "经典等权", "#ab532b"),
    ("erc", "等风险贡献", "#5264aa"),
    ("steady", "稳健静态", "#007961"),
]


def chart(path, output, font):
    report = json.loads(path.read_bytes())
    if not report["ok"] or report["command"] != "backtest":
        raise ValueError("需要 backtest --detail 输出。")
    data = report["data"]
    cfg = data["settings"]
    if data["profile"] != "core" or cfg.get("monthly") or cfg.get("sweep"):
        raise ValueError("请提供无追加资金且闲置资金零收益的核心组合。")
    if not font.is_file():
        raise ValueError("请用 --font 提供本机中文字体路径。")
    face = FontProperties(fname=font)
    fig = plt.figure(figsize=(12, 7.5), facecolor="#ffffff", dpi=150)
    top = fig.add_axes([0.088, 0.447, 0.878, 0.335])
    bottom = fig.add_axes([0.088, 0.145, 0.878, 0.218], sharex=top)
    holdout = pd.Timestamp("2024-01-01")
    nav = pd.DataFrame({k: data["strategies"][k]["unit_nav"] for k, _, _ in LINES})
    nav.index = pd.to_datetime(nav.index)
    nav = nav.sort_index()
    if nav.isna().any().any() or (nav <= 0).any().any():
        raise ValueError("策略数据不完整。")
    start, end = nav.index[0], nav.index[-1]
    show_holdout = start < holdout < end
    for ax in (top, bottom):
        ax.spines[:].set_visible(False)
        ax.set_xlim(start, end)
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.yaxis.set_major_locator(
            MaxNLocator(nbins=5 if ax == top else 4, steps=[1, 2, 2.5, 5, 10])
        )
        ax.tick_params(length=0, pad=7, colors=MUTED, labelsize=9)
        ax.grid(axis="y", color="#dbe5e9", linewidth=0.7)
        ax.axhline(0, color="#a5b7c2", linewidth=0.7)
        if show_holdout:
            ax.axvspan(holdout, end, color="#edf4f7", zorder=-5)
            ax.axvline(holdout, color="#8ba4b3", ls=(0, (3, 3)), linewidth=1)
    handles = []
    for k, label, color in LINES:
        width = 1.83 if k == "steady" else 1.12
        top.plot(nav.index, nav[k] / nav[k].iloc[0] - 1, color=color, lw=width)
        bottom.plot(nav.index, nav[k] / nav[k].cummax() - 1, color=color, lw=width)
        handles.append(Line2D([], [], color=color, lw=2.7, label=label))
    bottom.set_ylim(top=0.004)
    bottom.xaxis.set_major_locator(mdates.YearLocator())
    bottom.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    top.tick_params(labelbottom=False)

    def label(x, y, content, size=10, color=INK):
        fig.text(
            x, y, content, fontproperties=face, fontsize=size, color=color, va="center"
        )

    label(0.045, 0.944, "人民币核心组合的累计收益与回撤", 20)
    label(
        0.046,
        0.888,
        f"{start:%Y.%m.%d} – {end:%Y.%m.%d}    /    "
        f"初始 {cfg['capital'] / 10000:g} 万元    /    "
        "闲置现金零收益    /    含分红、佣金与滑点",
        10,
        MUTED,
    )
    label(0.088, 0.818, "累计收益", 11)
    label(0.088, 0.399, "相对前高的回撤", 11)
    if show_holdout:
        x = 0.088 + 0.878 * (holdout - start) / (end - start)
        label(x + 0.003, 0.818, "2024 年起为保留检验期", 9, MUTED)
    fig.legend(
        handles=handles,
        loc="center right",
        bbox_to_anchor=(0.975, 0.943),
        frameon=False,
        ncol=3,
        prop=face,
        handlelength=1.8,
        columnspacing=1.5,
        labelcolor=INK,
    )
    label(
        0.046,
        0.042,
        "SteadyMix    /    真实 ETF 收盘价的历史模拟。"
        "数据存在修订，过往回撤不代表未来损失上限。",
        9,
        MUTED,
    )
    fig.savefig(output, dpi=150, facecolor="white", metadata={"Software": "SteadyMix"})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("report", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--font",
        type=Path,
        default=Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"),
    )
    args = p.parse_args()
    chart(args.report, args.output, args.font)
