import numpy as np
import pytest

from steadymix.backtest import Backtest
from steadymix.config import STRATEGIES, Problem
from steadymix.market import Market
from steadymix.research import choose
from steadymix.strategy import Model, contributions, project, solve


def test_projections_and_budget(market):
    w = project([0.03, 0.47, 0.15], [0.1, 0.2, 0.1], [0.3, 0.4, 0.3], 0.65)
    assert w == pytest.approx([0.10, 0.40, 0.15])
    with pytest.raises(Problem):
        project([1, 1, 1], 0.3, 0.4, 0.6)
    window = Model(market, "core").window(market.end)
    b = np.array([0.3, 0.4, 0.3])
    weights, cov = solve(window, b)
    assert contributions(weights, cov) == pytest.approx(b, abs=0.002)
    assert all(weights > 0)


def test_model_constraints_and_insufficient_data(market):
    model = Model(market, "core")
    with pytest.raises(Problem):
        model.target(market.calendar[45], "erc")
    for name in STRATEGIES:
        t = model.target(market.end, name)
        w = t["weights"]
        assert min(w.values()) >= 0.09999 and sum(w.values()) == pytest.approx(1)
        if name in ("macro", "guard"):
            assert 0.35 - 1e-8 <= w["cash"] <= 0.55 + 1e-8
            assert w["bond"] <= 0.4 + 1e-8
    assert not model.target(market.end, "macro")["macro_ready"]


def test_information_set_and_lag(data, cfg):
    market = Market(data, cfg)
    signal = Backtest(market).earliest
    first = Backtest(market).run("guard")
    for f in data["funds"].values():
        for row in f["bars"]:
            if row[0] > str(signal.date()):
                row[1:5] = [x * 1.15 for x in row[1:5]]
                f["nav"][row[0]] *= 1.15
    future = Market(data, cfg)
    second = Backtest(future).run("guard")
    assert first.decisions[0] == second.decisions[0]
    assert first.fills and first.fills != second.fills
    for trade in first.fills:
        assert trade["date"] > trade["signal"]
        assert trade["shares"] % 100 == 0
    assert first.nav.index[0] == signal
    assert first.nav.iloc[0] == cfg.costs.default_capital
    assert first.cash_weights.min() >= 0
    assert first.measures(market)["cost"] > 0


def test_order_qty_not_resized_up_from_execution_price(market):
    sim = Backtest(market).run("steady", delay=3)
    for fill in sim.fills:
        decision = next(d for d in sim.decisions if d["signal"] == fill["signal"])
        assert decision["execute_on"] == fill["date"]
        qty = next(o["shares"] for o in decision["orders"] if o["code"] == fill["code"])
        assert fill["shares"] <= qty
    with pytest.raises(Problem):
        Backtest(market).run("steady", delay=0)
    with pytest.raises(Problem):
        Backtest(market).run("steady", sweep=True)


def test_holdout_cannot_select():
    def row(drawdown):
        return {
            "development": {"max_drawdown": drawdown},
            "selection": {"max_drawdown": drawdown, "total_return": 0.01},
            "combined": {
                "end": "2023-12-29",
                "gross_turnover_annual": 0.2,
                "inflation": {"last_month": "2023-11", "real_total_return": 0.1},
            },
        }

    windows = {
        "permanent": row(-0.07),
        "steady": row(-0.048),
        "guard": row(-0.04),
        "macro": row(-0.001),
    }
    assert choose(windows)["selected"] == "steady"
    windows["steady"] = row(-0.055)
    assert choose(windows)["selected"] == "guard"
    windows["steady"]["combined"]["end"] = "2024-01-03"
    with pytest.raises(Problem):
        choose(windows)


def test_deposits_do_not_inflate_backtest_returns(market):
    engine = Backtest(market)
    sim = engine.run("steady", capital=10, monthly=100)
    metrics = sim.measures(market)
    assert metrics["orders"] == 0 and metrics["total_return"] == pytest.approx(0)
    assert metrics["profit"] == 0 and metrics["ending_value"] == metrics["paid_in"]
    assert metrics["contributions"] == len(sim.nav.index.to_period("M").unique()) - 1
    assert metrics["cagr"] is None and metrics["xirr"] is None
    with pytest.raises(Problem):
        engine.run("steady", monthly=-1000)


def test_regimes_lag_the_observation_by_one_session(market):
    import pandas as pd

    from steadymix.diagnostics import describe, macro_regimes

    masks = macro_regimes(market, market.calendar)
    m = masks["cpi_at_least_3pct"]
    assert not m.loc["2020-03-20"] and m.loc["2020-03-23"]
    result = describe(pd.Series(1.0, index=market.calendar), masks)
    assert result["rolling"]["12m"]["minimum"] == 0
    assert result["regimes"]["cpi_at_least_3pct"]["mean_daily_bp"] == 0


def test_stress_uses_synchronous_actual_windows():
    import pandas as pd

    from steadymix.strategy import historical_shocks

    history = pd.DataFrame(
        {"a": [-0.1, 0.1] + [0.0] * 18, "b": [0.1, -0.1] + [0.0] * 18},
        index=pd.bdate_range("2024-01-01", periods=20),
    )
    result = historical_shocks(history, np.array([0.4, 0.4]))["worst_by_sessions"]
    assert set(result) == {"1", "20"}
    assert result["1"]["return"] == pytest.approx(0)
    assert result["20"]["return"] == pytest.approx(-0.008)
    assert result["20"]["windows"] == 1
    assert result["20"]["first_return"] == "2024-01-01"
    assert sum(result["20"]["by_asset"].values()) == pytest.approx(-0.008)
