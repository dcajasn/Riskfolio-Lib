"""Controlled arithmetic fixtures only. The published study uses real downloads."""

import numpy as np
import pandas as pd
import pytest

from steadymix.config import configure
from steadymix.market import Market


@pytest.fixture(scope="session")
def cfg():
    return configure()


@pytest.fixture
def data():
    days = pd.bdate_range("2020-01-02", periods=355)
    day = [str(d.date()) for d in days]
    funds = {}
    for j, (code, base) in enumerate(
        {"510300": 4, "511260": 100, "518880": 6, "513500": 2}.items()
    ):
        ix = np.arange(len(days))
        wave = (0.06, 0.01, 0.05, 0.04)[j] * np.sin(ix / (8 + j * 3))
        p = np.round(base * (1 + wave), 3)
        bars = [[d, x, x + 0.01, x - 0.01, x, 10_000_000] for d, x in zip(day, p)]
        funds[code] = {
            "bars": bars,
            "nav": dict(zip(day, p)),
            "splits": {},
            "dividends": {},
        }
    return {
        "schema": 1,
        "fetched_at": "2021-05-15T20:00:00+08:00",
        "funds": funds,
        "sources": {},
        "warnings": [],
        "subscription": {},
        "macro": {
            "cpi_yoy": {"2020-02-01": 3.0, "2020-03-01": 4.0},
            "vix": {"2020-01-06": 12, "2020-01-10": 32},
            "cpi_mom": {
                str(x.date()): 0.1
                for x in pd.date_range("2020-01-01", "2021-05-01", freq="MS")
            },
        },
    }


@pytest.fixture
def market(data, cfg):
    return Market(data, cfg)


@pytest.fixture
def local(tmp_path, monkeypatch):
    monkeypatch.setenv("STEADYMIX_HOME", str(tmp_path / "state"))
    monkeypatch.delenv("STEADYMIX_DATABASE_URL", raising=False)
    monkeypatch.delenv("STEADYMIX_REQUIRE_SHARED", raising=False)
    return tmp_path
