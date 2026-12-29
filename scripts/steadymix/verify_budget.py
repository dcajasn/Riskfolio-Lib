"""Check monthly Riskfolio outputs with direct formulas and a separate optimizer.

Run from the repository root with
.venv/bin/python -m scripts.steadymix.verify_budget /private/path/market.json.gz
Only the reported model under test uses Riskfolio and CLARABEL. Reference
calculations below use the frozen v1 rules, unadjusted bars and distributions.
"""

import argparse
import gzip
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

from steadymix.config import SLEEVES, configure, encode, private_path
from steadymix.market import Market
from steadymix.strategy import Model


def shrinkage(sample):
    """Ledoit–Wolf toward a scalar identity, direct sums of squared deviations."""
    x = sample - sample.mean(axis=0)
    products = x[:, :, None] * x[:, None, :]
    empirical = products.mean(axis=0)
    target = np.eye(x.shape[1]) * np.diag(empirical).mean()
    noise = np.sum((products - empirical) ** 2) / len(x) ** 2
    distance = np.sum((empirical - target) ** 2)
    alpha = min(1, noise / distance) if distance else 0
    return 242 * ((1 - alpha) * empirical + alpha * target)


def solve_positive(cov, b):
    """Cyclic exact coordinate minimization of x'Sx/2 - sum(b_i log x_i)."""
    x = np.sqrt(b / np.diag(cov))
    for _ in range(1000):
        for i, a in enumerate(np.diag(cov)):
            cross = cov[i] @ x - a * x[i]
            x[i] = (-cross + np.sqrt(cross**2 + 4 * a * b[i])) / (2 * a)
        if np.max(abs(x * (cov @ x) - b)) < 1e-13:
            return x / x.sum()
    raise ValueError("Independent solver did not converge")


def nearest(v, lo, hi, total):
    """Enumerate all 27 active sets instead of searching for a multiplier."""
    lo, hi = np.broadcast_to(lo, 3), np.broadcast_to(hi, 3)
    candidates = []
    for status in itertools.product((-1, 0, 1), repeat=3):
        s = np.array(status)
        y = np.where(s < 0, lo, np.where(s > 0, hi, v))
        if (s == 0).any():
            y[s == 0] += (total - y.sum()) / (s == 0).sum()
        if (
            abs(y.sum() - total) < 1e-11
            and (y >= lo - 1e-12).all()
            and (y <= hi + 1e-12).all()
        ):
            candidates.append(y)
    return min(candidates, key=lambda w: np.sum((v - w) ** 2))


def constrained(raw, cov, name, extra):
    if name == "erc":
        w = nearest(0.75 * raw, 0.10, 0.45, 0.75)
    else:
        low, high = [0.10, 0.20, 0.10], [0.30, 0.40, 0.30]
        w = nearest(0.65 * raw, low, high, 0.65)
        scale = min(1, 0.06 / np.sqrt(w @ cov @ w))
        total = max(0.45, 0.65 * scale - extra)
        w = nearest(w * (total / 0.65), low, high, total)
    return np.r_[w, 1 - w.sum()]


def check(path, profile):
    if not __debug__:
        raise RuntimeError("Run without -O")
    raw = json.loads(gzip.decompress(private_path(path).read_bytes()))
    market = Market(raw, configure())
    model = Model(market, profile)
    dates = [r[0] for r in raw["funds"]["510300"]["bars"]]
    codes = ("510300", "511260" if profile == "core" else "003376", "518880")
    returns = []
    for code in codes:
        fund = raw["funds"][code]
        assert not fund["splits"]
        marks = {r[0]: r[4] for r in fund.get("bars", [])} or fund["nav"]
        # No pre-listing NAV splices. All tested windows begin after listing.
        first = min(marks)
        price = np.array(
            [
                marks.get(d, fund["nav"].get(d, np.nan)) if d >= first else np.nan
                for d in dates
            ]
        )
        payout = np.array([fund["dividends"].get(d, [0])[0] for d in dates])
        returns.append((price[1:] + payout[1:]) / price[:-1] - 1)
    tape = np.array(returns).T
    errors = []
    for i, day in enumerate(dates):
        if day < "2018-09-04" or (day != "2018-09-04" and day[:7] == dates[i - 1][:7]):
            continue
        sample = tape[i - 252 : i]
        assert sample.shape == (252, 3) and np.isfinite(sample).all()
        cov = shrinkage(sample)
        for name in ("erc", "guard", "macro"):
            b = np.ones(3) / 3 if name == "erc" else np.array([0.3, 0.4, 0.3])
            x = solve_positive(cov, b)
            actual = model.target(pd.Timestamp(day), name)
            extra = (
                0.05 if actual.get("macro_ready") and actual.get("macro_flags") else 0
            )
            ref = constrained(x, cov, name, extra)
            before = np.array(actual["unconstrained_risky_weights"])
            after = np.array([actual["weights"][k] for k in SLEEVES])
            rc = before * (cov @ before) / (before @ cov @ before)
            errors.append(
                (
                    np.max(abs(cov - actual["annual_covariance"])),
                    np.max(abs(rc - b)),
                    np.max(abs(x - before)),
                    np.max(abs(ref - after)),
                )
            )
    worst = np.max(errors, axis=0)
    assert (worst < [1e-10, 0.002, 0.002, 0.002]).all(), worst
    return dict(
        ok=True,
        profile=profile,
        snapshot=market.id,
        months=len(errors) // 3,
        allocations=len(errors),
        max_abs_error=dict(
            zip(
                ("annual_covariance", "risk_budget", "raw_weight", "final_weight"),
                worst.tolist(),
                strict=True,
            )
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--profile", choices=("core", "retail"), default="core")
    args = parser.parse_args()
    print(encode(check(args.snapshot, args.profile)).decode())
