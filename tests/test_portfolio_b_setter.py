import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def three_asset_returns():
    dates = pd.date_range("2023-01-01", periods=10, freq="B")
    rng = np.random.default_rng(0)
    return pd.DataFrame(
        rng.normal(0.0, 0.01, size=(10, 3)),
        index=dates,
        columns=["A", "B", "C"],
    )


def test_b_setter_accepts_1d_ndarray(three_asset_returns):
    port = rp.Portfolio(returns=three_asset_returns)
    b_1d = np.array([0.2, 0.3, 0.5])

    port.b = b_1d

    assert isinstance(port.b, np.ndarray)
    assert port.b.shape == (3, 1)
    np.testing.assert_allclose(port.b, b_1d.reshape(3, 1))


def test_b_setter_accepts_1d_series(three_asset_returns):
    port = rp.Portfolio(returns=three_asset_returns)
    b_series = pd.Series([0.2, 0.3, 0.5], index=["A", "B", "C"])

    port.b = b_series

    assert isinstance(port.b, np.ndarray)
    assert port.b.shape == (3, 1)
    np.testing.assert_allclose(port.b, np.array([[0.2], [0.3], [0.5]]))


@pytest.mark.parametrize(
    "b_input",
    [
        np.array([0.2, 0.3, 0.5]),
        pd.Series([0.2, 0.3, 0.5], index=["A", "B", "C"]),
    ],
)
def test_portfolio_init_accepts_1d_b(three_asset_returns, b_input):
    port = rp.Portfolio(returns=three_asset_returns, b=b_input)

    assert port.b.shape == (3, 1)
    np.testing.assert_allclose(port.b, np.array([[0.2], [0.3], [0.5]]))


def test_b_setter_preserves_2d_column_and_transposes_row(three_asset_returns):
    port = rp.Portfolio(returns=three_asset_returns)

    col_arr = np.array([[0.2], [0.3], [0.5]])
    port.b = col_arr
    assert port.b is col_arr
    assert port.b.shape == (3, 1)

    row_arr = np.array([[0.2, 0.3, 0.5]])
    port.b = row_arr
    assert port.b.shape == (3, 1)
    np.testing.assert_allclose(port.b, col_arr)

    col_df = pd.DataFrame([0.2, 0.3, 0.5], index=["A", "B", "C"], columns=["b"])
    port.b = col_df
    assert port.b is col_df

    row_df = pd.DataFrame([[0.2, 0.3, 0.5]], columns=["A", "B", "C"])
    port.b = row_df
    assert port.b.shape == (3, 1)
    np.testing.assert_allclose(port.b.to_numpy(), col_arr)


def test_b_setter_accepts_none(three_asset_returns):
    port = rp.Portfolio(returns=three_asset_returns, b=np.array([0.2, 0.3, 0.5]))
    port.b = None
    assert port.b is None


def test_b_setter_single_asset_portfolio():
    dates = pd.date_range("2023-01-01", periods=5, freq="B")
    returns = pd.DataFrame(
        [[0.01], [-0.01], [0.02], [0.0], [0.01]],
        index=dates,
        columns=["A"],
    )
    port = rp.Portfolio(returns=returns)

    port.b = np.array([1.0])
    assert port.b.shape == (1, 1)
    np.testing.assert_allclose(port.b, np.array([[1.0]]))

    col = np.array([[1.0]])
    port.b = col
    assert port.b is col


@pytest.mark.parametrize(
    "bad_b",
    [
        np.array([0.5, 0.5]),
        np.array([1.0]),
        np.array([]),
        pd.Series([1.0]),
        pd.Series([0.5, 0.5]),
        np.array(1.0),
        np.ones((2, 2)),
        np.ones((2, 1)),
        np.ones((1, 2)),
        np.ones((3, 1, 1)),
    ],
)
def test_b_setter_invalid_shapes_raise_value_error(three_asset_returns, bad_b):
    port = rp.Portfolio(returns=three_asset_returns)
    with pytest.raises(ValueError, match="risk contribution constraints"):
        port.b = bad_b
