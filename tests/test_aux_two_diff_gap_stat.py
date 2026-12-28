import numpy as np
import pandas as pd
import pytest
import scipy.cluster.hierarchy as hr
from scipy.spatial.distance import squareform

import riskfolio as rp
import riskfolio.src.AuxFunctions as af


def _make_dist_and_linkage(returns: pd.DataFrame, method: str = "ward"):
    _, dist = af.codep_dist(returns, codependence="pearson")
    p_dist = squareform(dist, checks=False)
    clustering = hr.linkage(p_dist, method=method)
    return dist, clustering


def test_two_diff_gap_stat_two_assets():
    rng = np.random.default_rng(42)
    returns = pd.DataFrame(
        rng.normal(0.001, 0.02, size=(100, 2)),
        columns=["A", "B"],
    )
    dist, clustering = _make_dist_and_linkage(returns)

    k, clustering_inds = af.two_diff_gap_stat(dist, clustering, max_k=10)

    assert k == 2
    assert len(clustering_inds) == 2
    assert set(clustering_inds) == {0, 1}


@pytest.mark.parametrize("model", ["HERC", "HERC2", "NCO"])
def test_hcportfolio_two_assets_twodiff(model):
    rng = np.random.default_rng(7)
    returns = pd.DataFrame(
        rng.normal(0.001, 0.02, size=(120, 2)),
        columns=["A", "B"],
    )
    port = rp.HCPortfolio(returns=returns)

    weights = port.optimization(model=model, opt_k_method="twodiff")

    assert weights is not None
    assert weights.index.tolist() == ["A", "B"]
    values = weights.to_numpy().ravel()
    assert np.all(np.isfinite(values))
    assert np.all(values >= 0.0)
    assert values.sum() == pytest.approx(1.0, abs=1e-6)
    assert port.k == 2


def test_assets_clusters_two_assets_twodiff():
    rng = np.random.default_rng(11)
    returns = pd.DataFrame(
        rng.normal(0.001, 0.02, size=(100, 2)),
        columns=["A", "B"],
    )

    clusters = rp.assets_clusters(returns, opt_k_method="twodiff")

    assert clusters["Assets"].tolist() == ["A", "B"]
    assert clusters["Clusters"].nunique() == 2


@pytest.mark.parametrize("max_k", [-1, 0, 1])
def test_two_diff_gap_stat_small_max_k(max_k):
    rng = np.random.default_rng(123)
    returns = pd.DataFrame(
        rng.normal(0.001, 0.02, size=(100, 10)),
        columns=[f"A{i}" for i in range(10)],
    )
    dist, clustering = _make_dist_and_linkage(returns)

    k, clustering_inds = af.two_diff_gap_stat(dist, clustering, max_k=max_k)

    assert 1 <= k <= 10
    assert len(clustering_inds) == 10
    assert len(set(clustering_inds)) == k


def test_two_diff_gap_stat_nonmonotonic_small_max_k():
    # Construct a non-monotonic linkage matrix (inversion at second merge)
    dist = pd.DataFrame(
        [
            [0.0, 0.5, 0.9, 0.9],
            [0.5, 0.0, 0.9, 0.9],
            [0.9, 0.9, 0.0, 0.4],
            [0.9, 0.9, 0.4, 0.0],
        ],
        index=["A", "B", "C", "D"],
        columns=["A", "B", "C", "D"],
    )
    clustering = np.array(
        [
            [0.0, 1.0, 0.5, 2.0],
            [2.0, 3.0, 0.4, 2.0],
            [4.0, 5.0, 0.9, 4.0],
        ]
    )
    assert not hr.is_monotonic(clustering)

    k, clustering_inds = af.two_diff_gap_stat(dist, clustering, max_k=0)

    assert 1 <= k <= 4
    assert len(clustering_inds) == 4
    assert len(set(clustering_inds)) == k


def test_two_diff_gap_stat_multi_asset_clustered():
    rng = np.random.default_rng(99)
    n_obs = 300
    # Four strongly separated factor blocks (4 assets each -> 16 assets)
    factors = rng.normal(0.0, 0.03, size=(n_obs, 4))
    cols = {}
    for g in range(4):
        for j in range(4):
            cols[f"G{g}_A{j}"] = factors[:, g] + rng.normal(0.0, 0.002, size=n_obs)
    returns = pd.DataFrame(cols)
    dist, clustering = _make_dist_and_linkage(returns)

    k, clustering_inds = af.two_diff_gap_stat(dist, clustering, max_k=10)

    assert 2 <= k <= int(np.sqrt(returns.shape[1]))
    assert len(clustering_inds) == returns.shape[1]
    assert len(set(clustering_inds)) == k
    # Verify normal multi-asset result works end-to-end in HCPortfolio
    port = rp.HCPortfolio(returns=returns)
    weights = port.optimization(model="HERC", opt_k_method="twodiff")
    assert weights is not None
    assert port.k == k
    assert weights.to_numpy().sum() == pytest.approx(1.0, abs=1e-6)
