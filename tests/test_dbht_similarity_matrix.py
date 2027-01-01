import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.src.DBHT as db


@pytest.fixture
def mild_negative_returns():
    """8-asset synthetic returns where negative S drops TMFG edges without crashing."""
    rng = np.random.default_rng(42)
    data = rng.normal(0.0, 0.01, size=(80, 8))
    data[:, 1] = -0.9 * data[:, 0] + rng.normal(0.0, 0.003, size=80)
    data[:, 2] = 0.8 * data[:, 0] + rng.normal(0.0, 0.004, size=80)
    data[:, 3] = 0.8 * data[:, 1] + rng.normal(0.0, 0.004, size=80)
    return pd.DataFrame(data, columns=list("ABCDEFGH"))


def test_kendall_tmfg_preserves_all_edges(mild_negative_returns):
    adj = rp.connection_matrix(
        mild_negative_returns, codependence="kendall", graph="TMFG", walk_size=1
    )
    assert adj.sum() // 2 == 3 * mild_negative_returns.shape[1] - 6


@pytest.mark.parametrize("method", ["gerber1", "gerber2", "custom_cov", "abs_pearson"])
def test_dbht_similarity(mild_negative_returns, monkeypatch, method):
    returns = mild_negative_returns
    kwargs = {"custom_cov": returns.cov()} if method == "custom_cov" else {}
    codep, dist = rp.codep_dist(returns, codependence=method, **kwargs)
    expected = codep if method == "abs_pearson" else 1 - dist**2
    recorded = []

    class Captured(Exception):
        pass

    def capture(D, S, leaf_order=True):
        recorded.append(S.copy())
        raise Captured

    monkeypatch.setattr(db, "DBHTs", capture)
    fig, ax = plt.subplots()
    try:
        with pytest.raises(Captured):
            if method == "custom_cov":
                rp.connection_matrix(
                    returns, codependence=method, graph="TMFG", **kwargs
                )
            else:
                rp.plot_dendrogram(
                    returns, codependence=method, linkage="DBHT", k=2, ax=ax
                )
    finally:
        plt.close(fig)
    assert recorded
    np.testing.assert_allclose(recorded[0], expected.to_numpy())
