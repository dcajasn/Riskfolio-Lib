import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def sample_returns():
    dates = pd.date_range("2023-01-02", periods=6, freq="B")
    return pd.DataFrame(
        [
            [0.01, -0.02, 0.015],
            [0.02, 0.01, -0.005],
            [-0.015, 0.025, 0.01],
            [0.005, 0.00, 0.02],
            [0.01, 0.015, -0.01],
            [-0.005, 0.01, 0.005],
        ],
        index=dates,
        columns=["A", "B", "C"],
    )


def test_plot_series_row_oriented_multi_portfolio_matches_column_oriented(
    sample_returns,
):
    w_row = pd.DataFrame(
        [[0.5, 0.3, 0.2], [0.2, 0.5, 0.3]],
        index=["Port1", "Port2"],
        columns=["A", "B", "C"],
    )
    w_row_orig = w_row.copy()
    w_col = w_row.T

    fig_row, ax_row = plt.subplots()
    fig_col, ax_col = plt.subplots()
    try:
        out_row = rp.plot_series(returns=sample_returns, w=w_row, ax=ax_row)
        out_col = rp.plot_series(returns=sample_returns, w=w_col, ax=ax_col)

        assert out_row is ax_row
        assert [line.get_label() for line in out_row.get_lines()] == ["Port1", "Port2"]
        assert [line.get_label() for line in out_col.get_lines()] == ["Port1", "Port2"]

        for line_row, line_col, port in zip(
            out_row.get_lines(), out_col.get_lines(), ["Port1", "Port2"]
        ):
            expected = np.cumprod(
                1.0 + sample_returns.to_numpy() @ w_col[port].to_numpy()
            )
            np.testing.assert_allclose(line_row.get_ydata(), line_col.get_ydata())
            np.testing.assert_allclose(line_row.get_ydata(), expected)

        pd.testing.assert_frame_equal(w_row, w_row_orig)
    finally:
        plt.close(fig_row)
        plt.close(fig_col)


def test_plot_series_row_oriented_single_portfolio(sample_returns):
    w_row = pd.DataFrame(
        [[0.4, 0.4, 0.2]],
        index=["SinglePort"],
        columns=["A", "B", "C"],
    )
    w_col = w_row.T

    fig_row, ax_row = plt.subplots()
    fig_col, ax_col = plt.subplots()
    try:
        out_row = rp.plot_series(returns=sample_returns, w=w_row, ax=ax_row)
        out_col = rp.plot_series(returns=sample_returns, w=w_col, ax=ax_col)

        assert len(out_row.get_lines()) == 1
        assert out_row.get_lines()[0].get_label() == "SinglePort"
        np.testing.assert_allclose(
            out_row.get_lines()[0].get_ydata(),
            out_col.get_lines()[0].get_ydata(),
        )
    finally:
        plt.close(fig_row)
        plt.close(fig_col)


def test_plot_series_series_weights_still_supported(sample_returns):
    w_series = pd.Series([0.5, 0.3, 0.2], index=["A", "B", "C"], name="Equalish")
    fig, ax = plt.subplots()
    try:
        out = rp.plot_series(returns=sample_returns, w=w_series, ax=ax)
        assert len(out.get_lines()) == 1
        assert out.get_lines()[0].get_label() == "Equalish"
        expected = np.cumprod(1.0 + sample_returns.to_numpy() @ w_series.to_numpy())
        np.testing.assert_allclose(out.get_lines()[0].get_ydata(), expected)
    finally:
        plt.close(fig)


def test_plot_series_default_axis_with_row_oriented_weights(sample_returns):
    w_row = pd.DataFrame(
        [[0.5, 0.3, 0.2], [0.1, 0.6, 0.3]],
        index=["P1", "P2"],
        columns=["A", "B", "C"],
    )
    plt.figure()
    try:
        ax = rp.plot_series(returns=sample_returns, w=w_row)
        assert [line.get_label() for line in ax.get_lines()] == ["P1", "P2"]
    finally:
        plt.close("all")


@pytest.mark.parametrize(
    "w_bad",
    [
        pd.DataFrame(
            [[0.5, 0.3, 0.2]],
            index=["P1"],
            columns=["A", "B", "X"],
        ),
        pd.DataFrame(
            [[0.5], [0.3], [0.2]],
            index=["A", "C", "B"],
            columns=["P1"],
        ),
        pd.DataFrame(
            [[0.5, 0.3, 0.2]],
            index=["P1"],
            columns=["A", "C", "B"],
        ),
    ],
)
def test_plot_series_rejects_mismatched_assets(sample_returns, w_bad):
    fig, ax = plt.subplots()
    try:
        with pytest.raises(ValueError, match="returns and w must have the same assets"):
            rp.plot_series(returns=sample_returns, w=w_bad, ax=ax)
    finally:
        plt.close(fig)
