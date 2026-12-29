"""Comparison of unadjusted closes. The primary market never gets overwritten."""

from __future__ import annotations

import json
import math
from copy import deepcopy
from datetime import date, datetime

import requests

from .backtest import Backtest
from .config import CN, Problem, digest
from .feeds import Fetch, https
from .market import Market

URL = "https://web.ifzq.gtimg.cn/appstock/app/fqkline/get?param=sh{},day,{},{},640,"
YAHOO = (
    "https://query1.finance.yahoo.com/v8/finance/chart/{}.SS?"
    "period1={}&period2={}&interval=1d&events=div%2Csplits"
)


def _yahoo(code, start, end, fetch):
    def epoch(day):
        return int(datetime.fromisoformat(day).replace(tzinfo=CN).timestamp())

    url = YAHOO.format(code, epoch(start), epoch(end) + 86400)
    raw = fetch(url)
    result = json.loads(raw)["chart"]["result"][0]
    meta = result["meta"]
    if meta.get("currency") != "CNY" or meta.get("symbol") != code + ".SS":
        raise Problem("复核源币种或标的错误。")
    rows = zip(
        result["timestamp"], result["indicators"]["quote"][0]["close"], strict=True
    )
    prices = {}
    for stamp, value in rows:
        day = datetime.fromtimestamp(stamp, CN).date().isoformat()
        if not start <= day <= end or value is None:
            continue
        close = round(float(value), 3)
        if not 0 < close < 10000 or day in prices:
            raise Problem("复核源日期或价格异常。")
        prices[day] = close
    return prices, {url: digest(raw)}


def _tencent(code, start, end, fetch):
    other, manifest = {}, {}
    for year in range(
        date.fromisoformat(start).year, date.fromisoformat(end).year + 1, 2
    ):
        lo, hi = max(start, f"{year}-01-01"), min(end, f"{year + 1}-12-31")
        url = URL.format(code, lo, hi)
        raw = fetch(url)
        manifest[url] = digest(raw)
        rows = json.loads(raw)["data"]["sh" + code]["day"]
        for row in rows:
            if lo <= row[0] <= hi:
                close = float(row[2])
                if not 0 < close < 10000 or row[0] in other:
                    raise Problem("复核源日期或价格异常。")
                other[row[0]] = close
    return other, manifest


def compare_prices(code, bars, start, end, fetch: Fetch = https, source="tencent"):
    primary = {row[0]: row[4] for row in bars if start <= row[0] <= end}
    if not primary:
        raise Problem("核对期内无行情。")
    start = min(primary)
    adapter = {"tencent": _tencent, "yahoo": _yahoo}[source]
    try:
        other, manifest = adapter(code, start, end, fetch)
    except (requests.RequestException, KeyError, ValueError, TypeError, IndexError):
        raise Problem(
            f"{source} 的 {code} 复核数据不可用。可稍后重试或切换 --source，"
            "本次核对没有完成，原始行情未修改。"
        ) from None
    common = sorted(primary.keys() & other.keys())
    if not common:
        raise Problem("没有可交叉核验的共同交易日。")
    diff = [
        day
        for day in common
        if not math.isclose(primary[day], other[day], abs_tol=0.0005)
    ]
    missing = sorted(primary.keys() - other.keys())
    extra = sorted(other.keys() - primary.keys())
    return {
        "start": start,
        "end": end,
        "matched": len(common) - len(diff),
        "different": len(diff),
        "max_abs_relative_error": max(
            (abs(other[d] / primary[d] - 1) for d in diff), default=0
        ),
        "last_difference": max(diff) if diff else None,
        "only_primary": len(missing),
        "only_secondary": len(extra),
        "discrepancies": [
            [d, primary.get(d), other.get(d)] for d in diff + missing + extra
        ],
        "complete_match": bool(common and not diff and not missing and not extra),
        "sources": manifest,
    }


def verify_market(
    market: Market,
    profile: str,
    start="2013-01-01",
    fetch: Fetch = https,
    source="tencent",
):
    codes = market.cfg.profiles[profile]
    market.require(codes)
    end = str(market.end.date())

    # Run sequentially. Stop after one failed source request.
    results = {
        c: compare_prices(c, market.data["funds"][c]["bars"], start, end, fetch, source)
        for c in codes
        if c in market.cfg.etfs
    }
    return {
        "as_of": end,
        "snapshot": market.id,
        "primary": "Sina",
        "secondary": {"tencent": "Tencent", "yahoo": "Yahoo Finance"}[source],
        "profile": profile,
        "outside_exchange_scope": sorted(set(codes) - results.keys()),
        "records": results,
        "complete_match": all(x["complete_match"] for x in results.values()),
        "scope": "只核对未复权收盘价和日期。来源可能有共同上游，个别报价可能是净值。",
    }


def impact(market: Market, report: dict):
    """Ex-post price-source sensitivity. Never replace the operational snapshot."""
    if report["snapshot"] != market.id:
        raise Problem("核验报告不属于该快照。")
    data = deepcopy(market.data)
    for code, record in report["records"].items():
        if len(record["discrepancies"]) != sum(
            record[k] for k in ("different", "only_primary", "only_secondary")
        ):
            raise Problem("差异明细不完整，拒绝计算价格源敏感性。")
        changes = {
            d: v
            for d, original, v in record["discrepancies"]
            if original is not None and v is not None
        }
        for row in data["funds"][code]["bars"]:
            if row[0] in changes:
                row[4] = changes[row[0]]
    result = Backtest(Market(data, market.cfg), report["profile"]).compare()
    return {
        "note": "仅以另一来源的不同收盘价重算。成交量、净值和分红仍取原快照。",
        "comparison": result,
    }
