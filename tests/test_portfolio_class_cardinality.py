import cvxpy as cp
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


def _build_portfolio_with_class_constraints(constraints_rows):
    rng = np.random.default_rng(42)
    dates = pd.date_range("2022-01-01", periods=60, freq="B")
    assets = ["A1", "A2", "B1", "B2", "C1", "C2"]
    returns = pd.DataFrame(
        rng.normal(0.001, 0.02, size=(60, len(assets))),
        index=dates,
        columns=assets,
    )
    asset_classes = pd.DataFrame(
        {
            "Assets": assets,
            "Sector": ["Tech", "Tech", "Health", "Health", "Energy", "Energy"],
            "Region": ["US", "EU", "US", "EU", "US", "EU"],
        }
    )
    constraints = pd.DataFrame(
        constraints_rows,
        columns=[
            "Disabled",
            "Type",
            "Set",
            "Position",
            "Constraint",
            "Value",
            "Type Relative",
            "Relative Set",
            "Relative",
        ],
    )
    a_int, b_int, c_int, d_int, e_int, f_int = rp.integer_constraints(
        constraints, asset_classes
    )

    port = rp.Portfolio(returns=returns)
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.wc_stats(box="s", ellip="s", q=0.05, n_sim=200, window=3)
    port.solvers = ["HIGHS", "SCIPY"]
    port.aintinequality = a_int
    port.bintinequality = b_int
    port.cintinequality = c_int
    port.dintinequality = d_int
    port.eintinequality = e_int
    port.fintinequality = f_int
    return port, asset_classes


def _active_classes(
    weights: pd.DataFrame, asset_classes: pd.DataFrame, col: str
) -> int:
    merged = asset_classes.assign(weight=weights["weights"].to_numpy())
    class_weights = merged.groupby(col)["weight"].sum()
    return int((class_weights > 1e-5).sum())


@pytest.mark.parametrize("max_classes", [1, 2])
def test_owa_optimization_class_cardinality_upper_bound(max_classes):
    port, asset_classes = _build_portfolio_with_class_constraints(
        [[False, "Classes", "Sector", "", "CardUp", max_classes, "", "", ""]]
    )
    owa_w = rp.owa_cvar(len(port.returns))

    weights = port.owa_optimization(obj="MinRisk", owa_w=owa_w)

    assert weights is not None
    assert weights["weights"].sum() == pytest.approx(1.0, abs=1e-5)
    assert _active_classes(weights, asset_classes, "Sector") <= max_classes


def test_owa_optimization_class_cardinality_lower_and_upper_bounds():
    port, asset_classes = _build_portfolio_with_class_constraints(
        [
            [False, "Classes", "Sector", "", "CardLow", 2, "", "", ""],
            [False, "Classes", "Sector", "", "CardUp", 2, "", "", ""],
            [False, "Classes", "Region", "", "CardUp", 1, "", "", ""],
        ]
    )
    owa_w = rp.owa_cvar(len(port.returns))

    weights = port.owa_optimization(obj="MinRisk", owa_w=owa_w)

    assert weights is not None
    assert weights["weights"].sum() == pytest.approx(1.0, abs=1e-5)
    assert _active_classes(weights, asset_classes, "Sector") == 2
    assert _active_classes(weights, asset_classes, "Region") <= 1


@pytest.mark.parametrize(
    ("obj", "u_mu", "u_cov"),
    [
        ("MinRisk", "box", "box"),
        ("MaxRet", "box", None),
        ("Utility", "ellip", "box"),
    ],
)
def test_wc_optimization_class_cardinality_dimensions(monkeypatch, obj, u_mu, u_cov):
    port, asset_classes = _build_portfolio_with_class_constraints(
        [
            [False, "Classes", "Sector", "", "CardUp", 2, "", "", ""],
            [False, "Classes", "Region", "", "CardLow", 2, "", "", ""],
        ]
    )

    captured = {}
    orig_problem = cp.Problem

    def capture_problem(objective, constraints=None):
        prob = orig_problem(objective, constraints)
        captured["problem"] = prob
        return prob

    monkeypatch.setattr(cp, "Problem", capture_problem)

    weights = port.wc_optimization(obj=obj, Umu=u_mu, Ucov=u_cov)

    assert "problem" in captured
    prob = captured["problem"]
    assert prob.is_dcp()

    bool_vars = [v for v in prob.variables() if v.attributes.get("boolean")]
    bool_shapes = sorted(v.shape for v in bool_vars)
    # e has shape (6, 1), Sector e_set has shape (3, 1), Region e_set has shape (2, 1)
    assert bool_shapes == [(2, 1), (3, 1), (6, 1)]

    if weights is not None:
        assert weights["weights"].sum() == pytest.approx(1.0, abs=1e-5)
        assert _active_classes(weights, asset_classes, "Sector") <= 2
        assert _active_classes(weights, asset_classes, "Region") >= 2


def test_wc_optimization_class_cardinality_constraints_enforce_bound(monkeypatch):
    port, _ = _build_portfolio_with_class_constraints(
        [[False, "Classes", "Sector", "", "CardUp", 1, "", "", ""]]
    )

    captured = {}
    orig_problem = cp.Problem

    def capture_problem(objective, constraints=None):
        prob = orig_problem(objective, constraints)
        captured["problem"] = prob
        return prob

    monkeypatch.setattr(cp, "Problem", capture_problem)
    port.wc_optimization(obj="MinRisk", Umu="box", Ucov="box")

    prob = captured["problem"]
    bool_vars = {v.shape: v for v in prob.variables() if v.attributes.get("boolean")}
    e_var = bool_vars[(6, 1)]
    e_set_var = bool_vars[(3, 1)]

    # Extract only the constraints referencing e_set_var and solve a MILP to verify
    # they actually bound the number of active sectors to <= 1.
    e_set_constraints = [
        c for c in prob.constraints if any(v is e_set_var for v in c.variables())
    ]
    assert len(e_set_constraints) == 2

    # Maximize number of selected assets across all sectors: with CardUp=1 and 2 assets
    # per sector, at most 2 assets can be selected.
    milp = cp.Problem(cp.Maximize(cp.sum(e_var)), e_set_constraints)
    milp.solve(solver="HIGHS")
    assert milp.status == cp.OPTIMAL
    assert np.sum(np.round(e_var.value)) == pytest.approx(2.0)
    assert np.sum(np.round(e_set_var.value)) == pytest.approx(1.0)
