import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.src.ConstraintsFunctions as ct


@pytest.fixture
def cluster_network_inputs():
    rng = np.random.default_rng(42)
    assets = [f"A{i}" for i in range(6)]
    returns = pd.DataFrame(rng.normal(0.0, 0.01, size=(120, 6)), columns=assets)

    # Distinct 2-block custom covariance: {A0, A1, A2} and {A3, A4, A5}
    corr = np.array(
        [
            [1.00, 0.90, 0.80, 0.05, 0.02, 0.01],
            [0.90, 1.00, 0.85, 0.04, 0.03, 0.02],
            [0.80, 0.85, 1.00, 0.03, 0.02, 0.04],
            [0.05, 0.04, 0.03, 1.00, 0.88, 0.78],
            [0.02, 0.03, 0.02, 0.88, 1.00, 0.84],
            [0.01, 0.02, 0.04, 0.78, 0.84, 1.00],
        ]
    )
    vols = np.array([0.012, 0.015, 0.011, 0.020, 0.018, 0.014])
    custom_cov = pd.DataFrame(
        np.outer(vols, vols) * corr, index=assets, columns=assets
    )

    weights = pd.DataFrame(
        [[0.30], [0.20], [0.0], [0.25], [0.15], [-0.10]],
        index=assets,
        columns=["weights"],
    )
    return returns, custom_cov, weights


@pytest.mark.parametrize("opt_k_method", ["twodiff", "stdsil"])
@pytest.mark.parametrize("k", [None, 2])
def test_plot_clusters_network_custom_cov_and_opt_k_method(
    cluster_network_inputs, monkeypatch, opt_k_method, k
):
    returns, custom_cov, _ = cluster_network_inputs
    captured = {}
    orig_clusters_matrix = ct.clusters_matrix

    def spy_clusters_matrix(*args, **kwargs):
        captured["kwargs"] = kwargs
        result = orig_clusters_matrix(*args, **kwargs)
        captured["adjacency"] = result
        return result

    monkeypatch.setattr(ct, "clusters_matrix", spy_clusters_matrix)

    fig, ax = plt.subplots()
    try:
        out_ax = rp.plot_clusters_network(
            returns=returns,
            custom_cov=custom_cov,
            codependence="custom_cov",
            linkage="ward",
            opt_k_method=opt_k_method,
            k=k,
            max_k=4,
            ax=ax,
        )
        assert out_ax is ax
        assert captured["kwargs"]["custom_cov"] is custom_cov
        assert captured["kwargs"]["opt_k_method"] == opt_k_method
        assert captured["kwargs"]["codependence"] == "custom_cov"
        if k == 2:
            expected_adj = np.block(
                [
                    [np.ones((3, 3)) - np.eye(3), np.zeros((3, 3))],
                    [np.zeros((3, 3)), np.ones((3, 3)) - np.eye(3)],
                ]
            )
            np.testing.assert_array_equal(captured["adjacency"], expected_adj)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("opt_k_method", ["twodiff", "stdsil"])
@pytest.mark.parametrize("k", [None, 2])
def test_plot_clusters_network_allocation_custom_cov_and_opt_k_method(
    cluster_network_inputs, monkeypatch, opt_k_method, k
):
    returns, custom_cov, weights = cluster_network_inputs
    captured = {}
    orig_clusters_matrix = ct.clusters_matrix

    def spy_clusters_matrix(*args, **kwargs):
        captured["kwargs"] = kwargs
        result = orig_clusters_matrix(*args, **kwargs)
        captured["adjacency"] = result
        return result

    monkeypatch.setattr(ct, "clusters_matrix", spy_clusters_matrix)

    fig, ax = plt.subplots()
    try:
        out_ax = rp.plot_clusters_network_allocation(
            returns=returns,
            w=weights,
            custom_cov=custom_cov,
            codependence="custom_cov",
            linkage="ward",
            opt_k_method=opt_k_method,
            k=k,
            max_k=4,
            ax=ax,
        )
        assert out_ax is ax
        assert captured["kwargs"]["custom_cov"] is custom_cov
        assert captured["kwargs"]["opt_k_method"] == opt_k_method
        assert captured["kwargs"]["codependence"] == "custom_cov"
        if k == 2:
            expected_adj = np.block(
                [
                    [np.ones((3, 3)) - np.eye(3), np.zeros((3, 3))],
                    [np.zeros((3, 3)), np.ones((3, 3)) - np.eye(3)],
                ]
            )
            np.testing.assert_array_equal(captured["adjacency"], expected_adj)
    finally:
        plt.close(fig)


def test_plot_clusters_network_custom_cov_default_axes(cluster_network_inputs):
    returns, custom_cov, weights = cluster_network_inputs

    ax1 = rp.plot_clusters_network(
        returns=returns,
        custom_cov=custom_cov,
        codependence="custom_cov",
        k=2,
        ax=None,
    )
    try:
        assert isinstance(ax1, plt.Axes)
        assert "Custom_cov" in ax1.get_title()
    finally:
        plt.close(ax1.get_figure())

    ax2 = rp.plot_clusters_network_allocation(
        returns=returns,
        w=weights["weights"],
        custom_cov=custom_cov,
        codependence="custom_cov",
        k=2,
        ax=None,
    )
    try:
        assert isinstance(ax2, plt.Axes)
        assert "Custom_cov" in ax2.get_title()
    finally:
        plt.close(ax2.get_figure())
