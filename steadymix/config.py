"""Small, versioned investment policy and shared domain definitions."""

from __future__ import annotations

import hashlib
import json
import math
import os
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import tomllib

CN = ZoneInfo("Asia/Shanghai")
SLEEVES = ("equity", "bond", "gold", "cash")
STRATEGIES = ("permanent", "wide", "steady", "erc", "guard", "macro")
MONEY = "000198"
ROOT = Path(__file__).resolve().parents[1]
POLICY = Path(__file__).with_name("policy.toml")


class Problem(Exception):
    """A safe, actionable error. Never include the DSN, payload or secrets."""


def now() -> datetime:
    return datetime.now(CN)


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def engine_id() -> str:
    """Distinguish implementations even in unpacked archives without .git."""
    modules = sorted(POLICY.parent.glob("*.py"))
    return digest(encode({p.name: digest(p.read_bytes()) for p in modules}))


def encode(data) -> bytes:
    return json.dumps(
        data, ensure_ascii=False, allow_nan=False, separators=(",", ":"), sort_keys=True
    ).encode()


def private_path(path: Path) -> Path:
    target = path.expanduser().resolve()
    if target.is_relative_to(ROOT):
        raise Problem("拒绝在源代码仓库内读写私人文件。请使用仓库外的私有目录。")
    return target


def home() -> Path:
    raw = os.environ.get("STEADYMIX_HOME", "~/.local/share/steadymix")
    if not Path(raw).expanduser().is_absolute():
        raise Problem("STEADYMIX_HOME 必须是仓库外绝对路径。")
    path = private_path(Path(raw))
    path.mkdir(parents=True, exist_ok=True, mode=0o700)
    if path.stat().st_mode & 0o077 or path.stat().st_uid != os.getuid():
        raise Problem("需要当前用户独占的 SteadyMix 数据目录（权限 0700）。")
    return path


@dataclass(frozen=True)
class Product:
    name: str
    sleeve: str
    max_premium: float
    lot: int = 100
    cross_border: bool = False


@dataclass(frozen=True)
class FundTerms:
    min_subscription: float
    max_subscription: float
    min_redeem_units: float
    min_residual_units: float
    subscription_bp: float
    redemption_bp: list[list[int]]
    min_age_days: int
    confirmation_buffer: int
    settlement_sessions: int


@dataclass(frozen=True)
class Costs:
    band: float
    wide_band: float
    commission_bp: float
    min_commission: float
    slippage_bp: float
    min_order: float
    max_cost_bp: float
    participation: float
    liquidity_days: int
    max_quote_age_days: int
    default_capital: int
    cash_floor: float
    fund_cost_multiplier: float = 1.0

    def personalized(self, changes: dict) -> Costs:
        fields = {
            "commission_bp",
            "min_commission",
            "slippage_bp",
            "cash_floor",
            "min_order",
            "max_cost_bp",
        }
        if not changes.keys() <= fields or any(
            type(v) not in (float, int) or not math.isfinite(v) or v < 0
            for v in changes.values()
        ):
            raise Problem("私人交易设置无效，请检查字段和数值。")
        for key in ("cash_floor", "min_commission", "min_order"):
            value = changes.get(key, 0)
            if value > 1e12 or round(value, 2) != value:
                raise Problem("金额须精确至分。")
        result = replace(self, **changes)
        if max(result.commission_bp, result.slippage_bp, result.max_cost_bp) > 500:
            raise Problem("费率过高，请检查基点单位。")
        return result


@dataclass(frozen=True)
class Config:
    model: dict
    costs: Costs
    profiles: dict[str, dict[str, float]]
    products: dict[str, Product]
    fingerprint: str
    open_end: dict[str, FundTerms]

    @property
    def etfs(self):
        return [c for c, p in self.products.items() if p.lot]

    @property
    def assets(self):
        return self.etfs + list(self.open_end)

    def by_code(self, profile: str, target: dict[str, float]) -> dict[str, float]:
        return {
            c: target[self.products[c].sleeve] * w
            for c, w in self.profiles[profile].items()
        }


def configure() -> Config:
    data = POLICY.read_bytes()
    raw = tomllib.loads(data.decode())
    cfg = Config(
        raw["allocation"],
        Costs(**raw["trading"]),
        raw["profiles"],
        {c: Product(**p) for c, p in raw["products"].items()},
        digest(data),
        {c: FundTerms(**spec) for c, spec in raw.get("open_end", {}).items()},
    )
    for code, terms in cfg.open_end.items():
        if (
            code not in cfg.products
            or cfg.products[code].lot
            or cfg.products[code].sleeve == "cash"
            or not 0 < terms.min_subscription <= terms.max_subscription
            or not 0 < terms.min_redeem_units
            or not 0 < terms.min_residual_units
            or min(terms.min_age_days, terms.confirmation_buffer) < 0
            or terms.settlement_sessions < 1
            or terms.subscription_bp < 0
            or not terms.redemption_bp
            or terms.redemption_bp != sorted(terms.redemption_bp)
            or terms.redemption_bp[0][0] != 0
            or any(bp < 0 for _, bp in terms.redemption_bp)
        ):
            raise Problem("场外基金申赎条款不正确。")
    for profile in cfg.profiles.values():
        if any(c not in cfg.assets or not 0 < f <= 1 for c, f in profile.items()):
            raise Problem("产品配置不正确。")
        for s in SLEEVES[:-1]:
            if not math.isclose(
                sum(w for c, w in profile.items() if cfg.products[c].sleeve == s), 1
            ):
                raise Problem("每个风险资产类别内的产品权重和必须为 1。")
    if cfg.model["default"] not in STRATEGIES:
        raise Problem("默认策略无效。")
    return cfg
