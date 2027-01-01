import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.mark.parametrize("ucov", ["box", "ellip", None])
def test_wc_sharpe_respects_effective_number_of_assets(ucov):
    rng = np.random.default_rng(7)
    returns = rng.normal(0.001, 0.02, size=(100, 4))
    returns[:, 0] += 0.005
    port = rp.Portfolio(returns=pd.DataFrame(returns, columns=list("ABCD")))
    port.assets_stats()
    port.wc_stats(box="d", ellip="s", n_sim=100, seed=0)
    port.solvers = ["CLARABEL"]
    port.nea = 3

    result = port.wc_optimization(obj="Sharpe", Umu="box", Ucov=ucov)

    assert result is not None
    weights = result["weights"].to_numpy()
    assert weights.sum() == pytest.approx(1.0, abs=1e-5)
    assert 1 / np.sum(weights**2) >= port.nea - 1e-3
