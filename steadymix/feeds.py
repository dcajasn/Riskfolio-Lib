"""Adapters for public, unadjusted Chinese ETF bars, fund actions and macro data."""

from __future__ import annotations

import csv
import html as markup
import io
import json
import math
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, datetime, timedelta
from decimal import Decimal
from pathlib import Path
from typing import Protocol

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from . import __version__
from .config import CN, MONEY, Config, FundTerms, Problem, digest, now

BARS = (
    "https://money.finance.sina.com.cn/quotes_service/api/json_v2.php/"
    "CN_MarketData.getKLineData?symbol=sh{}&scale=240&ma=no&datalen=5000"
)
NAV = "https://fund.eastmoney.com/pingzhongdata/{}.js"
ACTIONS = "https://fundf10.eastmoney.com/fhsp_{}.html"
FEES = "https://fundf10.eastmoney.com/jjfl_{}.html"
OVERVIEW = "https://fund.eastmoney.com/{}.html"
EAST = (
    "https://datacenter-web.eastmoney.com/api/data/v1/get?reportName={}"
    "&columns=ALL&pageSize=500&pageNumber={}&sortColumns={}"
    "&sortTypes=-1&source=WEB&client=WEB"
)
FRED = "https://fred.stlouisfed.org/graph/fredgraph.csv?id={}"
GPR = "https://www.matteoiacoviello.com/gpr_files/data_gpr_export.dta"
REPORTS = {
    "cpi": (
        "RPT_ECONOMY_CPI",
        "REPORT_DATE",
        {"cpi_yoy": "NATIONAL_SAME", "cpi_mom": "NATIONAL_SEQUENTIAL"},
    ),
    "pmi": (
        "RPT_ECONOMY_PMI",
        "REPORT_DATE",
        {"pmi": "MAKE_INDEX", "services": "NMAKE_INDEX"},
    ),
    "m2": (
        "RPT_ECONOMY_CURRENCY_SUPPLY",
        "REPORT_DATE",
        {"m2_yoy": "BASIC_CURRENCY_SAME"},
    ),
    "lpr": ("RPTA_WEB_RATE", "TRADE_DATE", {"lpr1": "LPR1Y", "lpr5": "LPR5Y"}),
    "yields": (
        "RPTA_WEB_TREASURYYIELD",
        "SOLAR_DATE",
        {"cn2": "EMM00588704", "cn10": "EMM00166466", "cn30": "EMM00166469"},
    ),
}


class Fetch(Protocol):
    def __call__(self, url: str) -> bytes: ...


class IncompleteEvents(Problem):
    """The two public event feeds disagree. One complete re-read is allowed."""


def https(url: str) -> bytes:
    retry = Retry(
        total=2, backoff_factor=0.6, status_forcelist=(429, 500, 502, 503, 504)
    )
    headers = {
        "User-Agent": f"Mozilla/5.0 (compatible; SteadyMix/{__version__}; research)"
    }
    if url.startswith(BARS.split("?")[0]):
        headers["Referer"] = "https://finance.sina.com.cn/"
    with requests.Session() as client:
        client.mount("https://", HTTPAdapter(max_retries=retry))
        with client.get(url, headers=headers, timeout=(6, 20), stream=True) as response:
            response.raise_for_status()
            result = bytearray()
            for chunk in response.iter_content(65536):
                result.extend(chunk)
                if len(result) > 12_000_000:
                    raise Problem("源响应异常过大。")
            return bytes(result)


def variable(text: str, key: str):
    # These JS files contain assignments. Only decode the expected JSON literal.
    match = re.search(r"\bvar\s+" + re.escape(key) + r"\s*=\s*", text)
    if not match:
        raise Problem(f"净值字段 {key} 缺失。")
    return json.JSONDecoder().raw_decode(text[match.end() :])[0]


def iso(stamp: int) -> str:
    return datetime.fromtimestamp(stamp / 1000, CN).date().isoformat()


def daily_bars(raw: bytes, cutoff: str) -> list:
    output = []
    for row in json.loads(raw):
        day = date.fromisoformat(row["day"]).isoformat()
        if day > cutoff:
            continue
        o, h, low, close = (float(row[k]) for k in ("open", "high", "low", "close"))
        v = int(row["volume"])
        if (output and day <= output[-1][0]) or not (
            0 < low <= min(o, close) <= max(o, close) <= h < 10000
            and all(map(math.isfinite, [o, h, low, close]))
            and v >= 0
        ):
            raise Problem("行情日期顺序、价格或成交量异常。")
        output.append([day, o, h, low, close, v])
    if not output:
        raise Problem("行情为空。")
    return output


def corporate_actions(html: str, start: str, cutoff: str) -> tuple[dict, dict]:
    dividends, splits = {}, {}
    if not all(t in html for t in ("除息日", "每10份分红", "拆分折算日")):
        raise Problem("分红拆分表结构变化。")
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", html, re.S | re.I):
        cells = [
            re.sub("<[^>]*>", "", x).strip()
            for x in re.findall(r"<td[^>]*>(.*?)</td>", row, re.S | re.I)
        ]
        if len(cells) == 5 and "派现金" in cells[3]:
            _, _, ex, desc, pay = cells
            if not start <= ex <= cutoff:
                continue
            match = re.fullmatch(r"每10份派现金([0-9.]+)元", desc)
            if (
                not match
                or ex in dividends
                or date.fromisoformat(pay) < date.fromisoformat(ex)
            ):
                raise Problem("无法确认分红金额或日期。")
            dividends[ex] = [float(Decimal(match[1]) / 10), pay]
        if len(cells) == 4 and cells[2] in ("份额分拆", "份额折算", "份额合并"):
            _, day, _, ratio = cells
            if start < day <= cutoff:
                x, y = map(float, ratio.split(":"))
                if not x > 0 or not y > 0 or day in splits:
                    raise Problem("拆分比例或日期异常。")
                splits[day] = y / x
    return dividends, splits


def fund(
    code: str,
    bars: bytes | None,
    nav: bytes,
    actions: bytes,
    cutoff: str,
    reference: dict | None = None,
) -> dict:
    rows = daily_bars(bars, cutoff) if bars is not None else None
    js = nav.decode("utf-8-sig")
    if variable(js, "fS_code") != code:
        raise Problem("产品代码不匹配。")
    trend = variable(js, "Data_netWorthTrend")
    start = rows[0][0] if rows else iso(trend[0]["x"])
    html = actions.decode("utf-8-sig")
    title = re.search(r"<title>(.*?)</title>", html, re.S | re.I)
    if title and f"({code})" not in title[1]:
        raise IncompleteEvents("分红表产品代码不匹配。")
    dividends, splits = corporate_actions(html, start, cutoff)
    # An intermittent empty HTML table must not erase public corporate actions.
    # Only fill rows corroborated by NAV, never overwrite a conflicting amount.
    restored, rejected = [], []
    if reference:
        for day, (amount, pay) in reference["dividends"].items():
            if start <= day <= cutoff:
                if day in dividends:
                    live = dividends[day]
                    if (
                        not math.isclose(live[0], amount, abs_tol=1e-8)
                        or live[1] != pay
                    ):
                        raise IncompleteEvents("历史分红与已核验记录冲突，请复核。")
                else:
                    dividends[day] = [amount, pay]
                    restored.append(day)
        for day, ratio in reference["splits"].items():
            if start < day <= cutoff:
                if day in splits and splits[day] != ratio:
                    raise IncompleteEvents("历史拆分比例冲突。")
                if day not in splits:
                    splits[day] = ratio
                    restored.append(day)
    marks, dist, split = {}, set(), set()
    verified, previous = set(), None
    for pt in trend:
        day = iso(pt["x"])
        if not start <= day <= cutoff:
            continue
        if (previous and day <= previous) or not 0 < float(pt["y"]) < 10000:
            raise Problem("净值重复、次序错误或异常。")
        marks[day] = float(pt["y"])
        if "分红" in (pt.get("unitMoney") or ""):
            dist.add(day)
        if "拆分" in (pt.get("unitMoney") or "") and day > start:
            split.add(day)
        # Some data vintages omit the text label on an ex-date. A known cash
        # amount must reproduce the independently reported fund NAV return,
        # rounded to 0.01 percentage points. Never infer an amount from returns.
        if previous and pt.get("equityReturn") not in ("", None) and code != "513500":
            amount = dividends[day][0] if day in dividends else 0.0
            growth = (marks[day] * splits.get(day, 1.0) + amount) / marks[previous] - 1
            error = abs(growth * 100 - float(pt["equityReturn"]))
            # An occasional HTML response has the correct title but another
            # fund's rows. Ignore an extraneous old payout only if both the
            # archive and the NAV stream support no distribution on this date.
            if (
                amount
                and reference
                and day <= reference.get("through", "")
                and day not in reference["dividends"]
                and day not in dist
                and day not in splits
                and error > 0.00501
                and abs(
                    (marks[day] / marks[previous] - 1) * 100 - float(pt["equityReturn"])
                )
                <= 0.00501
            ):
                del dividends[day]
                rejected.append(day)
                previous = day
                continue
            if not math.isfinite(error) or error > (0.00501 if amount else 0.05):
                raise IncompleteEvents("分红、拆分与基金公布的净值涨幅不符。")
            if amount:
                verified.add(day)
        previous = day
    expected = {d for d in dividends if marks and d <= max(marks)}
    if not marks or dist - expected or expected - dist - verified:
        raise IncompleteEvents("分红与净值事件不一致。")
    if split != {d for d in splits if d <= max(marks)}:
        raise IncompleteEvents("拆分与净值事件不一致。")
    if reference and any(day > max(marks) for day in (*splits, *dividends)):
        raise IncompleteEvents("净值尚未更新至最新事件日，请稍后复核。")
    if rows is None and splits:
        raise Problem("场外份额折算须核对实际份额。")
    if set(dividends) - ({r[0] for r in rows} if rows else set(marks)):
        raise Problem("除息日行情缺失。")
    out = {"nav": marks, "dividends": dividends, "splits": splits}
    if rows is not None:
        out["bars"] = rows
    if expected - dist:
        out["nav_return_verified"] = sorted(expected - dist)
    if rejected:
        out["rejected_events"] = {
            "dates": rejected,
            "source_sha256": reference["sha256"],
        }
    if restored:
        if max(restored) > max(marks):
            raise Problem("备用事件晚于可验证的净值日期。")
        out["verified_actions"] = {
            "dates": restored,
            "source_sha256": reference["sha256"],
        }
    return out


def report(name: str, fetch: Fetch, cutoff: str) -> dict:
    spec, date_col, fields = REPORTS[name]
    result = {n: {} for n in fields}
    # The service caps each page at 500 observations.
    for page in range(1, {"yields": 10, "lpr": 4}.get(name, 1) + 1):
        body = json.loads(fetch(EAST.format(spec, page, date_col)))["result"]
        for item in body["data"]:
            day = date.fromisoformat(item[date_col][:10]).isoformat()
            if day > cutoff or day < "2010-01-01":
                continue
            for n, col in fields.items():
                if item[col] is not None:
                    v = float(item[col])
                    if not math.isfinite(v) or abs(v) > 200:
                        raise Problem("宏观序列异常。")
                    result[n][day] = v
            if name == "yields" and item.get("EMM01276014") is not None:
                spread = result["cn10"][day] - result["cn2"][day]
                if abs(spread - item["EMM01276014"]) > 0.002:
                    raise Problem("国债期限利差交叉检验未通过。")
        if page >= body["pages"] or body["data"][-1][date_col][:10] < "2012-01-01":
            break
    if not all(result.values()):
        raise Problem("宏观序列不完整。")
    return result


def external(name: str, fetch: Fetch, cutoff: str) -> dict:
    if name == "gpr":
        df = pd.read_stata(io.BytesIO(fetch(GPR)), columns=["month", "GPR"])
        points = (
            (d.date().isoformat(), g) for d, g in df.dropna().itertuples(index=False)
        )
    elif name == "money":
        js = fetch(NAV.format(MONEY)).decode("utf-8-sig")
        if variable(js, "fS_code") != MONEY:
            raise Problem("货币基金代码不匹配。")
        points = ((iso(d), v) for d, v in variable(js, "Data_millionCopiesIncome"))
    else:
        code = {"usdcny": "DEXCHUS", "vix": "VIXCLS"}[name]
        records = csv.DictReader(
            io.StringIO(fetch(FRED.format(code)).decode("utf-8-sig"))
        )
        points = (
            (r["observation_date"], r[code])
            for r in records
            if r[code] not in ("", ".")
        )
    data = {
        date.fromisoformat(d).isoformat(): float(v)
        for d, v in points
        if "2010-01-01" <= d <= cutoff
    }
    if not data or any(not math.isfinite(v) for v in data.values()):
        raise Problem("外部指标为空或异常。")
    return {name: data}


def subscription(code: str, fetch: Fetch) -> str:
    raw = fetch(OVERVIEW.format(code)).decode("utf-8-sig")
    plain = re.sub(r"\s+", " ", re.sub("<[^>]*>", " ", raw))
    match = re.search(
        "交易状态[：:] *(暂停申购|限制大额申购|限大额|开放申购|场内交易)", plain
    )
    return match[1] if match else "未知"


def open_end_status(code: str, terms: FundTerms, fetch: Fetch) -> dict:
    """Only quote known, current public terms. A changed page fails closed."""

    def read(url):
        raw = fetch(url.format(code)).decode("utf-8-sig")
        title = re.search(r"<title>(.*?)</title>", raw, re.S | re.I)
        if not title or f"({code})" not in title[1]:
            raise Problem("场外费率或状态页产品不匹配。")
        return re.sub(r"\s+", " ", markup.unescape(re.sub("<[^>]*>", " ", raw)))

    fees, summary = read(FEES), read(OVERVIEW)
    minimum = terms.min_subscription
    tiers = terms.redemption_bp
    redemption = []
    for i, (lo, bp) in enumerate(tiers):
        rule = f"大于等于{lo}天" if lo else ""
        if i + 1 < len(tiers):
            rule += ("，" if lo else "") + f"小于{tiers[i + 1][0]}天"
        redemption.append(f"{rule} {bp / 100:.2f}%")
    limit = (terms.max_subscription + 0.01) / 10000
    expected = [
        f"申购起点 {minimum:.2f}元",
        f"日累计申购限额 无限额 首次购买 {minimum:.2f}元 "
        f"追加购买 {minimum:.2f}元 持仓上限 无限额",
        f"最小赎回份额 {terms.min_redeem_units:.2f}份 "
        f"部分赎回最低保留份额 {terms.min_residual_units:.2f}份",
        "买入确认日 T+1 卖出确认日 T+1",
        "申购费率 适用金额 原费率 | 天天基金优惠费率 "
        f"小于{limit:g}万元 {terms.subscription_bp / 100:.2f}%",
        "赎回费率 适用期限 赎回费率 " + " ".join(redemption),
        "先进先出",
    ]
    if not all(fragment in fees for fragment in expected):
        raise Problem("基金费率、限额或确认条款有变化，暂停申赎建议。")
    if (
        "申购状态 开放申购 赎回状态 开放赎回" not in fees
        or "交易状态： 开放申购 开放赎回" not in summary
    ):
        raise Problem("未能同时确认开放申购与赎回，暂停申赎建议。")
    return {"subscription": "开放申购", "redemption": "开放赎回"}


def collect(cfg: Config, fetch: Fetch = https, clock: datetime | None = None) -> dict:
    """Refresh a snapshot, failing closed on incomplete core prices or actions."""
    at = clock or now()
    cutoff = (at.date() - timedelta(days=int(at.hour < 16))).isoformat()
    sources, warnings, macro, funds, status = {}, [], {}, {}, {}
    reference = json.loads(Path(__file__).with_name("actions.json").read_bytes())
    checks = {f"terms-{c}": c for c in cfg.open_end}
    redeem = {}
    jobs = [
        *cfg.assets,
        *REPORTS,
        "money",
        "gpr",
        "vix",
        "usdcny",
        "subscription",
        *checks,
    ]

    def task(key: str):
        manifest = {}

        def get(url):
            raw = fetch(url)
            manifest[url] = digest(raw)
            return raw

        if key in cfg.assets:
            bars = get(BARS.format(key)) if key in cfg.etfs else None

            def read_fund():
                return fund(
                    key,
                    bars,
                    get(NAV.format(key)),
                    get(ACTIONS.format(key)),
                    cutoff,
                    {**reference["products"][key], "through": reference["through"]}
                    if key in reference["products"]
                    else None,
                )

            try:
                data = read_fund()
            except IncompleteEvents:
                data = read_fund()
                data["events_rechecked"] = True
        elif key in checks:
            code = checks[key]
            data = open_end_status(code, cfg.open_end[code], get)
        elif key in REPORTS:
            data = report(key, get, cutoff)
        elif key == "subscription":
            data = subscription("513500", get)
        else:
            data = external(key, get, cutoff)
        return data, manifest

    with ThreadPoolExecutor(max_workers=5) as pool:
        futures = {pool.submit(task, k): k for k in jobs}
        for fut in as_completed(futures):
            key = futures[fut]
            try:
                data, manifest = fut.result()
            except (
                requests.RequestException,
                Problem,
                KeyError,
                IndexError,
                ValueError,
                TypeError,
                OSError,
                OverflowError,
            ) as exc:
                reason = str(exc) if isinstance(exc, Problem) else type(exc).__name__
                msg = f"{key} 数据获取或校验失败（{reason}）"
                if key in cfg.profiles["core"]:
                    raise Problem(msg + "，未更新快照。") from exc
                warnings.append(msg)
                continue
            sources.update(manifest)
            if key in cfg.assets:
                funds[key] = data
                if data.get("verified_actions"):
                    warnings.append(
                        f"{key} 来源遗漏历史事件，已用公开存档补齐并与净值核验。"
                    )
                if data.get("nav_return_verified"):
                    warnings.append(
                        f"{key} 部分分红标记缺失，已按除息日净值与公布的日收益核实。"
                    )
                if data.get("events_rechecked"):
                    warnings.append(f"{key} 首次事件核对失败，完整重读后通过。")
                if data.get("rejected_events"):
                    warnings.append(
                        f"{key} 分红表有额外记录，存档与净值涨幅均不支持，已排除。"
                    )
            elif key in checks:
                status[checks[key]] = data["subscription"]
                redeem[checks[key]] = data["redemption"]
            elif key == "subscription":
                status["513500"] = data
            else:
                macro.update(data)
    return {
        "schema": 1,
        "fetched_at": at.isoformat(timespec="seconds"),
        "cutoff": cutoff,
        "funds": funds,
        "macro": macro,
        "sources": sources,
        "warnings": sorted(warnings),
        "subscription": status,
        "redemption": redeem,
    }
