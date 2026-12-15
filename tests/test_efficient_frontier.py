"""
Copyright (c) 2020-2026, Dany Cajas
All rights reserved.
This work is licensed under BSD 3-Clause "New" or "Revised" License.
License available at https://github.com/dcajasn/Riskfolio-Lib/blob/master/LICENSE.txt
"""

import os

import pandas as pd
import pytest

import riskfolio as rp

assets = ["JCI", "TGT", "CMCSA", "CPB", "MO", "AMZN", "APA", "MMC", "JPM", "ZION"]
assets.sort()


def resource(name):
    return os.path.join(os.path.abspath(os.path.dirname(__file__)), name)


def get_portfolio(**kwargs):
    Y = pd.read_csv(resource("stock_prices.csv"), parse_dates=True, index_col=0)
    Y = Y[assets].pct_change().dropna().iloc[-200:]
    port = rp.Portfolio(returns=Y, **kwargs)
    port.assets_stats(method_mu="hist", method_cov="hist")
    port.solvers = ["CLARABEL", "SCS", "ECOS"]
    return port


@pytest.mark.parametrize(
    ("rm", "attr", "value"),
    [("MV", "upperdev", 0.02), ("CVaR", "upperCVaR", 0.05), ("MV", "upperdev", None)],
)
def test_efficient_frontier_keeps_user_risk_limit(rm, attr, value):
    port = get_portfolio(**{attr: value})

    frontier = port.efficient_frontier(
        model="Classic", rm=rm, points=5, rf=0, hist=True
    )

    assert frontier.shape[1] > 1
    assert getattr(port, attr) == value


def test_efficient_frontier_restores_risk_limit_when_optimization_fails():
    port = get_portfolio(upperdev=0.02)
    optimization = port.optimization
    swept = []

    def failing_optimization(*args, **kwargs):
        # only fail once the frontier sweep has replaced the user's limit
        if port.upperdev != 0.02:
            swept.append(port.upperdev)
            raise RuntimeError("solver failed")
        return optimization(*args, **kwargs)

    port.optimization = failing_optimization

    with pytest.raises(RuntimeError, match="solver failed"):
        port.efficient_frontier(model="Classic", rm="MV", points=5, rf=0, hist=True)

    assert swept
    assert port.upperdev == 0.02
