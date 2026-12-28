import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


def _legend_labels(ax):
    legend = ax.get_legend()
    assert legend is not None
    return [text.get_text() for text in legend.get_texts()]


def test_plot_frontier_area_standard_orientation_labels():
    w_frontier = pd.DataFrame(
        [
            [0.7, 0.4, 0.2],
            [0.2, 0.4, 0.3],
            [0.1, 0.2, 0.5],
        ],
        index=["AAPL", "MSFT", "GOOG"],
        columns=[0, 1, 2],
    )

    fig, ax = plt.subplots()
    try:
        ret_ax = rp.plot_frontier_area(w_frontier=w_frontier, ax=ax)
        assert ret_ax is ax
        assert _legend_labels(ax) == ["AAPL", "MSFT", "GOOG"]
        assert [c.get_label() for c in ax.collections] == ["AAPL", "MSFT", "GOOG"]
        assert ax.get_xlim() == (0.0, 2.0)
    finally:
        plt.close(fig)


def test_plot_frontier_area_transposed_uses_asset_names_not_frontier_indices():
    w_transposed = pd.DataFrame(
        [[0.6, 0.4], [0.3, 0.7]],
        index=[0, 1],
        columns=["AAPL", "MSFT"],
    )

    fig, ax = plt.subplots()
    try:
        rp.plot_frontier_area(w_frontier=w_transposed, ax=ax)
        assert _legend_labels(ax) == ["AAPL", "MSFT"]
        assert [c.get_label() for c in ax.collections] == ["AAPL", "MSFT"]
    finally:
        plt.close(fig)


@pytest.mark.parametrize(
    ("frontier_index", "assets", "weights", "nrow", "expected_ncols"),
    [
        (
            [0, 1, 2, 3],
            ["AAPL", "MSFT"],
            [[0.8, 0.2], [0.6, 0.4], [0.4, 0.6], [0.2, 0.8]],
            2,
            1,
        ),
        (
            [0, 1],
            ["AAPL", "MSFT", "GOOG"],
            [[0.5, 0.3, 0.2], [0.2, 0.3, 0.5]],
            2,
            2,
        ),
        (
            [0.0, 0.5, 1.0],
            ["AAPL", "MSFT"],
            [[0.9, 0.1], [0.5, 0.5], [0.1, 0.9]],
            25,
            1,
        ),
    ],
)
def test_plot_frontier_area_transposed_rectangular_and_float_index(
    frontier_index, assets, weights, nrow, expected_ncols
):
    w_transposed = pd.DataFrame(weights, index=frontier_index, columns=assets)

    fig, ax = plt.subplots()
    try:
        rp.plot_frontier_area(w_frontier=w_transposed, nrow=nrow, ax=ax)
        assert _legend_labels(ax) == assets
        assert [c.get_label() for c in ax.collections] == assets
        assert ax.get_xlim() == (0.0, float(len(frontier_index) - 1))
        assert ax.get_legend()._ncols == expected_ncols
    finally:
        plt.close(fig)


def test_plot_frontier_area_transposed_matches_standard():
    w_standard = pd.DataFrame(
        [[0.7, 0.5, 0.2], [0.3, 0.5, 0.8]],
        index=["AAPL", "MSFT"],
        columns=[0, 1, 2],
    )

    fig_std, ax_std = plt.subplots()
    fig_t, ax_t = plt.subplots()
    try:
        rp.plot_frontier_area(w_frontier=w_standard, ax=ax_std)
        rp.plot_frontier_area(w_frontier=w_standard.T, ax=ax_t)

        assert _legend_labels(ax_t) == _legend_labels(ax_std)
        assert [c.get_label() for c in ax_t.collections] == [
            c.get_label() for c in ax_std.collections
        ]
        assert ax_t.get_xlim() == ax_std.get_xlim()
        assert len(ax_t.collections) == len(ax_std.collections)
        for poly_t, poly_std in zip(ax_t.collections, ax_std.collections):
            np.testing.assert_allclose(
                poly_t.get_paths()[0].vertices,
                poly_std.get_paths()[0].vertices,
            )
    finally:
        plt.close(fig_std)
        plt.close(fig_t)


def test_plot_frontier_area_validation_errors():
    with pytest.raises(TypeError, match="w_frontier must be a DataFrame"):
        rp.plot_frontier_area(w_frontier=[[0.5, 0.5]])

    w_invalid = pd.DataFrame([[0.5, 0.5], [0.5, 0.5]], index=[0, 1], columns=[0, 1])
    with pytest.raises(
        ValueError, match="w_frontier index must be the names of assets"
    ):
        rp.plot_frontier_area(w_frontier=w_invalid)
