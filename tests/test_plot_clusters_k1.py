import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture()
def sample_returns():
    rng = np.random.default_rng(42)
    return pd.DataFrame(
        rng.normal(0.0, 0.01, size=(100, 6)),
        columns=[f"A{i}" for i in range(6)],
    )


def test_plot_dendrogram_k1_show_clusters(sample_returns):
    ax = rp.plot_dendrogram(returns=sample_returns, k=1, show_clusters=True)
    try:
        assert isinstance(ax, plt.Axes)
        # All leaves belong to one cluster: one link collection and one shaded patch.
        assert len(ax.collections) == 1
        assert len(ax.patches) == 1
    finally:
        plt.close(ax.figure)


def test_plot_dendrogram_k2_show_clusters(sample_returns):
    ax = rp.plot_dendrogram(returns=sample_returns, k=2, show_clusters=True)
    try:
        assert isinstance(ax, plt.Axes)
        # Two cluster collections plus the ungrouped root collection.
        assert len(ax.collections) == 3
        assert len(ax.patches) == 2
    finally:
        plt.close(ax.figure)


def test_plot_clusters_k1_show_clusters(sample_returns):
    ax = rp.plot_clusters(
        returns=sample_returns, k=1, show_clusters=True, dendrogram=True
    )
    try:
        assert isinstance(ax, plt.Axes)
        fig = ax.figure
        # Top (fig.axes[2]) and left (fig.axes[4]) dendrogram axes render one cluster.
        dendro_axes = [fig.axes[2], fig.axes[4]]
        for d_ax in dendro_axes:
            assert len(d_ax.collections) == 1
            assert len(d_ax.patches) == 1
    finally:
        plt.close(ax.figure)


def test_plot_clusters_k2_show_clusters(sample_returns):
    ax = rp.plot_clusters(
        returns=sample_returns, k=2, show_clusters=True, dendrogram=True
    )
    try:
        assert isinstance(ax, plt.Axes)
        fig = ax.figure
        dendro_axes = [fig.axes[2], fig.axes[4]]
        for d_ax in dendro_axes:
            assert len(d_ax.collections) == 3
            assert len(d_ax.patches) == 2
    finally:
        plt.close(ax.figure)


def test_plot_clusters_and_dendrogram_k1_two_assets():
    rng = np.random.default_rng(7)
    two_assets = pd.DataFrame(
        rng.normal(0.0, 0.01, size=(60, 2)),
        columns=["X", "Y"],
    )
    ax_d = rp.plot_dendrogram(returns=two_assets, k=1, show_clusters=True)
    try:
        assert isinstance(ax_d, plt.Axes)
        assert len(ax_d.collections) == 1
        assert len(ax_d.patches) == 1
    finally:
        plt.close(ax_d.figure)

    ax_c = rp.plot_clusters(
        returns=two_assets, k=1, show_clusters=True, dendrogram=True
    )
    try:
        assert isinstance(ax_c, plt.Axes)
        for d_ax in (ax_c.figure.axes[2], ax_c.figure.axes[4]):
            assert len(d_ax.collections) == 1
            assert len(d_ax.patches) == 1
    finally:
        plt.close(ax_c.figure)
