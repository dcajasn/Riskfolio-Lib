"""Point-in-time market views. A halted ETF can be marked but never traded."""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from .config import SLEEVES, Config, Problem, digest, encode

# For monthly data the day is in the *following* month. No vintage is inferred.
MONTHLY = {
    "cpi_yoy": 20,
    "cpi_mom": 20,
    "m2_yoy": 25,
    "pmi": 5,
    "services": 5,
    "gpr": 20,
}
DAILY_LAG = {
    "usdcny": 8,
    "vix": 2,
    "lpr1": 1,
    "lpr5": 1,
    "cn2": 1,
    "cn10": 1,
    "cn30": 1,
    "money": 1,
}


@dataclass(frozen=True)
class Quote:
    close: float
    nav: float | None
    nav_date: str | None
    volume: int
    median_amount: float
    upper_locked: bool = False
    lower_locked: bool = False
    subscription: str | None = None
    mark: str = "close"
    redemption: str | None = None

    @property
    def premium(self):
        if self.mark in ("fund_nav", "previous_nav"):
            return None
        return self.close / self.nav - 1 if self.nav else None


@dataclass(frozen=True)
class Action:
    code: str
    dividend: float = 0.0
    pay: str = ""
    split: float = 1.0


def series(points: dict) -> pd.Series:
    s = pd.Series(points, dtype="float64")
    s.index = pd.to_datetime(s.index)
    return s.sort_index()


def availability(s: pd.Series, key: str) -> pd.DatetimeIndex:
    if key in MONTHLY:
        return s.index + pd.offsets.MonthBegin(1) + pd.Timedelta(days=MONTHLY[key] - 1)
    return s.index + pd.Timedelta(days=DAILY_LAG[key])


class Market:
    def __init__(self, data: dict, cfg: Config):
        if data["schema"] != 1 or not set(cfg.profiles["core"]) <= data["funds"].keys():
            raise Problem("快照格式或核心行情不完整。")
        self.data, self.cfg = data, cfg
        self.id = digest(encode(data))
        self.actions: dict[str, list[Action]] = {}
        self.frames: dict[str, pd.DataFrame] = {}
        self.macro = {k: series(x) for k, x in data["macro"].items()}
        self.releases = {k: availability(s, k) for k, s in self.macro.items()}
        self.calendar = pd.to_datetime([r[0] for r in data["funds"]["510300"]["bars"]])
        if (
            not self.calendar.is_monotonic_increasing
            or not self.calendar.is_unique
            or self.calendar.empty
            or self.calendar.diff().max() > pd.Timedelta(days=15)
            or (self.calendar.day_of_week > 4).any()
        ):
            raise Problem("交易日历存在重复、非工作日或长缺口。")
        self.end = self.calendar[-1]
        for c, fund in sorted(data["funds"].items()):
            self.frames[c] = self._frame(c, fund)
        for c in cfg.profiles["core"]:
            if self.frames[c]["close"].count() < cfg.model["lookback"] + 1:
                raise Problem("核心资产的历史行情不足。")

    def _frame(self, code: str, fund: dict) -> pd.DataFrame:
        nav = series(fund["nav"])
        otc = code in self.cfg.open_end
        if otc:
            if fund["splits"] or nav.empty or not nav.notna().all():
                raise Problem(f"{code} 场外净值或折算信息异常，请复核。")
            # Half-year/year-end reports also mark non-dealing days.
            # Retain them in the source snapshot but never create a session.
            extra = nav.index.difference(self.calendar)
            if not set(extra.strftime("%m-%d")) <= {"06-30", "12-31"} or not set(
                fund["dividends"]
            ) <= set(self.calendar.strftime("%Y-%m-%d")):
                raise Problem(f"{code} 基金净值或分红日期无法映射到交易日。")
            nav = nav[nav.index.isin(self.calendar)]
            if nav.empty:
                raise Problem(f"{code} 没有可估值日期。")
            df = nav.to_frame("close")
            df["volume"] = 0
        else:
            df = pd.DataFrame(
                fund["bars"], columns=["day", "open", "high", "low", "close", "volume"]
            ).set_index("day")
            df.index = pd.to_datetime(df.index)
        if not df.index.is_unique or not df.index.is_monotonic_increasing:
            raise Problem(f"{code} 交易日重复或次序错误。")
        extra = df.index[df.index >= self.calendar[0]].difference(self.calendar)
        if len(extra):
            raise Problem(f"{code} 交易日期与日历不符，可能有行情缺失。")
        df = df.reindex(self.calendar[self.calendar >= df.index[0]])
        if df.empty:
            raise Problem(f"{code} 没有可估值日期。")
        splits = series(fund["splits"]).reindex(df.index, fill_value=1)
        factor = splits.cumprod()
        df["volume"] = df.volume.fillna(0)
        df["mark"] = "fund_nav" if otc else "close"
        df.loc[df.close.isna(), "mark"] = (
            "previous_nav" if otc else "previous_close_split_adjusted"
        )
        if not otc and not self.cfg.products[code].cross_border:
            missing = df.close.isna() & nav.reindex(df.index).notna()
            df.loc[missing, "close"] = nav.reindex(df.index)[missing]
            df.loc[missing, "mark"] = "nav_only"
        df["close"] = (df.close * factor).ffill(limit=1) / factor
        if df.close.isna().any() or (df.close <= 0).any():
            raise Problem(f"{code} 连续缺失行情，禁止长时间沿用旧价。")
        distributions = {}
        for day, (v, pay) in fund["dividends"].items():
            self.actions.setdefault(day, []).append(Action(code, v, pay))
            distributions[day] = v
        for day, ratio in fund["splits"].items():
            if pd.Timestamp(day) not in df.index:
                raise Problem(f"{code} 拆分日期无法映射，请人工核对。")
            self.actions.setdefault(day, []).append(Action(code, split=ratio))
        div = series(distributions).reindex(df.index, fill_value=0)
        df["return"] = (df.close * splits + div) / df.close.shift(1) - 1
        if df["return"].abs().max() > 0.22:
            raise Problem(f"{code} 含息涨跌幅异常，须核对拆分或数据错误。")
        # Domestic NAV normally arrives after the close, before next-day orders.
        # QDII NAV can lag several days. Never use future foreign closing prices.
        if self.cfg.products[code].cross_border:
            nav = nav[nav.index.day_of_week < 5]
            nav.index += pd.Timedelta(days=2)
            obs = nav.index - pd.Timedelta(days=2)
        else:
            obs = nav.index
        df["nav"] = nav.reindex(df.index, method="ffill")
        df["nav_date"] = pd.Series(obs, index=nav.index).reindex(
            df.index, method="ffill"
        )
        days = self.cfg.costs.liquidity_days
        df["liquidity"] = (df.volume * df.close).rolling(days).median().fillna(0.0)
        return df

    def require(self, codes):
        missing = sorted(set(codes) - self.frames.keys())
        if missing:
            raise Problem("缺少所需产品行情 " + ", ".join(missing))

    def asof(self, day: str | pd.Timestamp | None = None) -> pd.Timestamp:
        if not day:
            return self.end
        at = pd.Timestamp(day)
        idx = self.calendar.searchsorted(at, side="right") - 1
        if idx < 0:
            raise Problem("日期早于可用市场数据。")
        return self.calendar[idx]

    def quotes(self, at, codes) -> dict[str, Quote]:
        self.require(codes)
        result = {}
        for c in sorted(codes):
            frame = self.frames[c]
            if at not in frame.index:
                raise Problem(f"{c} 在估值日尚无行情。")
            row = frame.loc[at]
            nav_day = (
                row.nav_date.date().isoformat() if pd.notna(row.nav_date) else None
            )
            # Do not apply today's subscription status to historical decisions.
            sub = self.data["subscription"].get(c) if at == self.end else None
            chg = row["return"]
            result[c] = Quote(
                float(row.close),
                float(row.nav) if nav_day else None,
                nav_day,
                int(row.volume),
                float(row.liquidity),
                bool(chg > 0.098),
                bool(chg < -0.098),
                sub,
                row["mark"],
                self.data.get("redemption", {}).get(c) if at == self.end else None,
            )
        return result

    def returns(self, profile: str) -> pd.DataFrame:
        fractions = self.cfg.profiles[profile]
        self.require(fractions)
        returns = pd.concat({c: self.frames[c]["return"] for c in fractions}, axis=1)
        returns = returns.dropna()
        # Constant intra-sleeve proportions estimate risk only. Holdings drift.
        return pd.DataFrame(
            {
                sleeve: sum(
                    returns[c] * w
                    for c, w in fractions.items()
                    if self.cfg.products[c].sleeve == sleeve
                )
                for sleeve in SLEEVES[:-1]
            }
        )

    def observation(self, key, at) -> dict | None:
        if key not in self.releases:
            return None
        dates, values = self.releases[key], self.macro[key]
        i = dates.searchsorted(at, side="right") - 1
        if i < 0:
            return None
        day = values.index[i]
        max_days = 45 if key in MONTHLY or key.startswith("lpr") else 12
        return {
            "period": day.date().isoformat(),
            "usable_from": dates[i].date().isoformat(),
            "value": float(values.iloc[i]),
            "stale": (at - dates[i]).days > max_days,
        }

    def environment(self, at) -> dict:
        indicators = {k: self.observation(k, at) for k in (*MONTHLY, *DAILY_LAG)}
        old = at - pd.Timedelta(days=90)
        changes = {}
        for k in ("cn10", "lpr1", "usdcny", "vix", "gpr"):
            a, b = self.observation(k, old), indicators[k]
            if a and b and not (a["stale"] or b["stale"]):
                changes[k] = round(b["value"] - a["value"], 6)
        rules = self.cfg.model
        flags = []
        for k, limit, high, label in [
            ("pmi", rules["macro_pmi"], False, "制造业PMI低于荣枯线"),
            ("cpi_yoy", rules["macro_cpi_pct"], True, "同比通胀偏高"),
            ("vix", rules["macro_vix"], True, "海外波动偏高"),
            ("gpr", rules["macro_gpr"], True, "地缘政治风险指数偏高"),
        ]:
            r = indicators[k]
            if (
                r
                and not r["stale"]
                and (r["value"] >= limit if high else r["value"] < limit)
            ):
                flags.append(label)
        if changes.get("cn10", 0) * 100 >= rules["macro_rate_rise_bp"]:
            flags.append("十年国债收益率近90日上行较快")
        if changes.get("lpr1", 0) > 0:
            flags.append("一年期LPR近90日上行")
        missing = [k for k, x in indicators.items() if not x or x["stale"]]
        return {
            "observations": indicators,
            "change_90d": changes,
            "flags": flags,
            "missing_or_stale": missing,
            "macro_ready": "cn10" in changes
            and not set(missing).intersection({"pmi", "cpi_yoy", "lpr1", "vix", "gpr"}),
            "note": "按保守可用日截断。历史宏观数据可能修订。利率、CPI、M2为百分数，"
            "汇率为人民币/美元，PMI、GPR、VIX为指数，货基为每万份收益（元）。",
        }

    def overview(self) -> dict:
        return {
            "snapshot": self.id,
            "as_of": self.end.date().isoformat(),
            "fetched_at": self.data["fetched_at"],
            "source_count": len(self.data["sources"]),
            "funds": {
                c: {
                    "start": f.index[0].date().isoformat(),
                    "last": (
                        f.index[f["mark"] == "fund_nav"]
                        if c in self.cfg.open_end
                        else f.index[f.volume > 0]
                    )[-1]
                    .date()
                    .isoformat(),
                    "bars": int((f.volume > 0).sum()),
                    "no_trade": None
                    if c in self.cfg.open_end
                    else int((f.volume == 0).sum()),
                    "nav_observations": len(self.data["funds"][c]["nav"]),
                    "nav_date": str(f.iloc[-1].nav_date.date())
                    if pd.notna(f.iloc[-1].nav_date)
                    else None,
                    "mark": str(f.iloc[-1]["mark"]),
                }
                for c, f in self.frames.items()
            },
            "warnings": self.data["warnings"],
        }
