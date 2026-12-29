"""Deterministic targets. Riskfolio is only imported when a model needs it."""

from __future__ import annotations

import io
from contextlib import redirect_stdout
from typing import Protocol

import numpy as np
import pandas as pd

from .config import SLEEVES, STRATEGIES, Problem
from .market import Market


class Strategy(Protocol):
    def target(self, at: pd.Timestamp, name: str) -> dict: ...


def project(vector, lower, upper, total):
    """Euclidean projection onto a box intersected with sum(x) == total."""
    v = np.asarray(vector, dtype=float)
    lo, hi = np.broadcast_to(lower, v.shape), np.broadcast_to(upper, v.shape)
    if (
        not np.isfinite(v).all()
        or np.any(lo < 0)
        or np.any(lo > hi)
        or not lo.sum() - 1e-12 <= total <= hi.sum() + 1e-12
    ):
        raise Problem("风险预算约束不可行。")
    left, right = min(v - hi), max(v - lo)
    for _ in range(55):
        mid = (left + right) / 2
        if np.clip(v - mid, lo, hi).sum() > total:
            left = mid
        else:
            right = mid
    return np.clip(v - right, lo, hi)


def contributions(w, cov):
    v = float(w @ cov @ w)
    if v <= 0:
        return np.zeros_like(w)
    return w * (cov @ w) / v


def solve(window, budget):
    import riskfolio as rp

    p = rp.Portfolio(returns=window)
    p.solvers = ["CLARABEL"]
    with redirect_stdout(io.StringIO()):
        p.assets_stats(method_mu="hist", method_cov="ledoit")
        result = p.rp_optimization(model="Classic", rm="MV", b=budget[:, None])
    if result is None:
        raise Problem("风险预算求解失败，未产生投资建议。")
    weights = result.loc[window.columns, "weights"].to_numpy()
    cov = p.cov.to_numpy()
    if not (
        np.isfinite(weights).all()
        and np.all(weights >= 0)
        and np.allclose(contributions(weights, cov), budget, atol=0.002)
    ):
        raise Problem("风险预算解未通过边际风险贡献复核。")
    return weights, cov


def allocation(values):
    w = np.asarray(values)
    if len(w) != 4 or not np.isfinite(w).all() or min(w) < 0 or abs(w.sum() - 1) > 1e-8:
        raise Problem("资产权重未通过无杠杆约束。")
    return dict(zip(SLEEVES, map(float, w), strict=True))


class Model:
    def __init__(self, market: Market, profile: str):
        self.market, self.profile = market, profile
        self.policy = market.cfg.model
        self.returns = market.returns(profile)
        self.cache = {}

    def window(self, at):
        n = self.policy["lookback"]
        window = self.returns.loc[:at].tail(n)
        if (
            len(window) < n
            or window.index[-1] != at
            or not np.isfinite(window.to_numpy()).all()
        ):
            raise Problem(f"估值日缺少连续的 {n} 个收益观测。")
        return window

    def target(self, at, name):
        if name not in STRATEGIES:
            raise Problem("未知策略。")
        rules = self.policy
        out = {
            "strategy": name,
            "profile": self.profile,
            "signal_date": at.date().isoformat(),
        }
        if name in ("permanent", "wide", "steady"):
            w = rules["steady"] if name == "steady" else rules["permanent"]
            return dict(out, weights=allocation(w), method="fixed")
        window = self.window(at)
        erc = name == "erc"
        budget = np.ones(3) / 3 if erc else np.array(rules["guard_budget"])
        key = (at, erc)
        if key not in self.cache:
            self.cache[key] = solve(window, budget)
        raw, daily_cov = self.cache[key]
        cov = daily_cov * rules["annual_sessions"]
        out.update(
            method="Riskfolio-Lib/MV/CLARABEL",
            covariance="Ledoit-Wolf",
            from_date=window.index[0].date().isoformat(),
            observations=len(window),
            risk_budget=budget.tolist(),
            unconstrained_risky_weights=raw.tolist(),
            annual_covariance=cov.tolist(),
            risky_order=list(SLEEVES[:-1]),
        )
        if erc:
            amount = 1 - rules["erc_cash"]
            w = project(raw * amount, rules["erc_lower"], rules["erc_upper"], amount)
        else:
            cash = rules["guard_cash"]
            lo, hi = rules["guard_lower"], rules["guard_upper"]
            w = project(raw * (1 - cash), lo, hi, 1 - cash)
            vol = float(np.sqrt(w @ cov @ w))
            if vol > rules["vol_target"]:
                cash = 1 - (1 - cash) * rules["vol_target"] / vol
            if name == "macro":
                env = self.market.environment(at)
                out["macro_ready"] = env["macro_ready"]
                out["macro_flags"] = env["flags"]
                if env["macro_ready"] and env["flags"]:
                    cash += rules["macro_cash_step"]
            cash = min(cash, rules["cash_ceiling"])
            w = project(w * (1 - cash) / w.sum(), lo, hi, 1 - cash)
            out["vol_before_scaling"] = vol
            out["vol_target"] = rules["vol_target"]
            out["vol_target_exceeded"] = bool(
                np.sqrt(w @ cov @ w) > rules["vol_target"] + 1e-8
            )
        out["annual_vol"] = float(np.sqrt(w @ cov @ w))
        out["risk_contribution"] = contributions(w, cov).tolist()
        out["weights"] = allocation([*w, 1 - w.sum()])
        return out


def historical_shocks(history: pd.DataFrame, w: np.ndarray) -> dict:
    """Shock today's allocation by actual, synchronous multi-session asset returns."""
    growth = (1 + history).cumprod()
    detail = {}
    for span in (1, 20, 63, 242):
        if len(history) < span:
            continue
        scenarios = (growth / growth.shift(span, fill_value=1) - 1).iloc[span - 1 :]
        worst = (scenarios @ w).idxmin()
        impacts = scenarios.loc[worst] * w
        first = history.index[history.index.get_loc(worst) + 1 - span]
        detail[str(span)] = {
            "first_return": str(first.date()),
            "last_return": str(worst.date()),
            "return": float(impacts.sum()),
            "by_asset": impacts.to_dict(),
            "windows": len(scenarios),
        }
    return {
        "start": str(history.index[0].date()),
        "end": str(history.index[-1].date()),
        "worst_by_sessions": detail,
        "note": "用当前比例经历各历史区间的含息涨跌。区间内不调仓、分红再投，"
        "现金收益为零，未计摩擦。仅为压力回放，不是实际业绩或损失上限。",
    }


def risk_view(market: Market, at, fractions: dict[str, float]) -> dict:
    """Constant-weight lookback for risk diagnostics, never reported as achieved P&L."""
    import riskfolio as rp

    cfg = market.cfg
    codes = sorted(c for c, w in fractions.items() if w > 0 and c in cfg.assets)
    if not codes:
        return {"annual_vol": 0.0, "note": "无风险资产持仓，现金与货基按零波动近似。"}
    market.require(codes)
    obs = cfg.model["lookback"]
    x = pd.concat({c: market.frames[c]["return"].loc[:at] for c in codes}, axis=1)
    history = x.dropna()
    x = history.tail(obs)
    if len(x) < 30:
        return {"observations": len(x), "note": "样本过短，暂不可估算。"}
    w = np.array([fractions[c] for c in codes])
    sample = x.to_numpy() @ w
    cov = rp.covar_matrix(x, method="ledoit").to_numpy() * cfg.model["annual_sessions"]
    risk = np.sqrt(w @ cov @ w)
    trailing = (1 + pd.Series(sample, index=x.index)).rolling(20).apply(
        np.prod, raw=True
    ) - 1
    stats = {
        "from_date": x.index[0].date().isoformat(),
        "to_date": x.index[-1].date().isoformat(),
        "observations": len(x),
        "annual_vol": float(risk),
        "historical_cvar95_daily": float(rp.CVaR_Hist(sample, alpha=0.05)),
        "worst_20_sessions": {
            "return": float(trailing.min()),
            "end": str(trailing.idxmin().date()),
        },
        "constant_mix_max_drawdown": -float(rp.MDD_Rel(sample)),
        "asset_annual_vol": dict(
            zip(codes, np.sqrt(np.diag(cov)).tolist(), strict=True)
        ),
        "correlation": x.corr().fillna(0).round(6).to_dict(),
        "variance_share": dict(zip(codes, contributions(w, cov).tolist(), strict=True)),
        "historical_stress": historical_shocks(history, w),
        "cross_border_weight": sum(
            fractions[c] for c in codes if cfg.products[c].cross_border
        ),
        "note": "历史含息收益估算，现金及货基视为零波动，风险贡献可为负。",
    }
    return stats
