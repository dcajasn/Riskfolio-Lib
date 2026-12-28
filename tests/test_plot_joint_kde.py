import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture(autouse=True)
def headless_agg_backend():
    matplotlib.use("Agg", force=True)
    yield
    plt.close("all")


@pytest.fixture
def two_asset_returns():
    rng = np.random.default_rng(42)
    return pd.DataFrame(rng.normal(0.0, 0.01, size=(100, 2)), columns=["A", "B"])


def _assert_joint_kde_layout(fig, host_ax):
    fig.canvas.draw()
    assert len(fig.axes) == 5
    assert fig.axes[0] is host_ax
    assert not host_ax.axison

    top_ax, joint_ax, right_ax, legend_ax = fig.axes[1:]
    assert top_ax.get_title() == "Joint KDE using Gaussian Kernel"
    assert joint_ax.get_xlabel() == "A"
    assert joint_ax.get_ylabel() == "B"

    # Verify 2x2 subplot geometry: top above joint, right beside joint, legend top-right
    top_pos = top_ax.get_position()
    joint_pos = joint_ax.get_position()
    right_pos = right_ax.get_position()
    legend_pos = legend_ax.get_position()

    assert top_pos.y0 > joint_pos.y1
    assert right_pos.x0 > joint_pos.x1
    assert legend_pos.x0 > top_pos.x1
    assert legend_pos.y0 > right_pos.y1

    # Verify legend subplot (axes[3]) has its axis turned off and renders legend entries
    assert not legend_ax.axison
    legend = legend_ax.get_legend()
    assert legend is not None
    labels = [text.get_text() for text in legend.get_texts()]
    assert len(labels) == 4
    assert labels[0] == "Prior Density"
    assert labels[1].startswith("Prior Corr: ")
    assert labels[2] == "Posterior Density"
    assert labels[3].startswith("Posterior Corr: ")


def test_plot_joint_kde_default_ax_none(two_asset_returns):
    fig = plt.figure()
    result = rp.plot_joint_kde(returns=two_asset_returns, n_grid=20, ax=None)

    assert isinstance(result, plt.Axes)
    assert result.get_figure() is fig
    _assert_joint_kde_layout(fig, result)


def test_plot_joint_kde_with_custom_ax(two_asset_returns):
    fig, ax = plt.subplots(figsize=(10, 8))
    result = rp.plot_joint_kde(returns=two_asset_returns, n_grid=20, ax=ax)

    assert result is ax
    _assert_joint_kde_layout(fig, ax)


def test_plot_joint_kde_custom_ax_matches_default_geometry(two_asset_returns):
    fig_default = plt.figure()
    rp.plot_joint_kde(returns=two_asset_returns, n_grid=20, ax=None)
    fig_default.canvas.draw()
    default_boxes = [ax.get_position().bounds for ax in fig_default.axes]

    fig_custom, custom_ax = plt.subplots(figsize=(10, 8))
    rp.plot_joint_kde(returns=two_asset_returns, n_grid=20, ax=custom_ax)
    fig_custom.canvas.draw()
    custom_boxes = [ax.get_position().bounds for ax in fig_custom.axes]

    assert len(custom_boxes) == len(default_boxes) == 5
    np.testing.assert_allclose(custom_boxes, default_boxes, atol=1e-6)


def test_plot_joint_kde_rejects_invalid_ax(two_asset_returns):
    with pytest.raises(TypeError, match="matplotlib axes"):
        rp.plot_joint_kde(returns=two_asset_returns, n_grid=20, ax="invalid")
