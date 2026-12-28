import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.fixture
def sample_returns():
    rng = np.random.default_rng(42)
    assets = ["A", "B", "C", "D", "E", "F"]
    data = rng.normal(0.001, 0.02, size=(120, len(assets)))
    return pd.DataFrame(data, columns=assets)


@pytest.mark.parametrize("obj", ["Utility", "Sharpe", "MinRisk", "ERC"])
def test_nco_custom_mu_column_dataframe_matches_series_and_row_dataframe(
    sample_returns, obj
):
    mu_series = pd.Series(
        [0.0010, 0.0025, 0.0015, 0.0008, 0.0020, 0.0012],
        index=sample_returns.columns,
        name="expected_return",
    )
    mu_row = mu_series.to_frame().T
    mu_col = mu_series.to_frame()

    port_series = rp.HCPortfolio(returns=sample_returns)
    w_series = port_series.optimization(
        model="NCO",
        obj=obj,
        rm="MV",
        method_mu="custom_mu",
        custom_mu=mu_series,
        k=2,
    )

    port_row = rp.HCPortfolio(returns=sample_returns)
    w_row = port_row.optimization(
        model="NCO",
        obj=obj,
        rm="MV",
        method_mu="custom_mu",
        custom_mu=mu_row,
        k=2,
    )

    port_col = rp.HCPortfolio(returns=sample_returns)
    w_col = port_col.optimization(
        model="NCO",
        obj=obj,
        rm="MV",
        method_mu="custom_mu",
        custom_mu=mu_col,
        k=2,
    )

    assert port_col.mu.shape == (1, len(sample_returns.columns))
    assert port_col.mu.columns.tolist() == sample_returns.columns.tolist()
    np.testing.assert_allclose(port_col.mu.to_numpy(), port_series.mu.to_numpy())
    np.testing.assert_allclose(port_col.mu.to_numpy(), port_row.mu.to_numpy())

    pd.testing.assert_frame_equal(w_col, w_series, atol=1e-6, rtol=1e-6)
    pd.testing.assert_frame_equal(w_col, w_row, atol=1e-6, rtol=1e-6)


def test_nco_custom_mu_column_dataframe_matches_hist_mean(sample_returns):
    hist_mu_col = sample_returns.mean().to_frame(name="mu")

    port_hist = rp.HCPortfolio(returns=sample_returns)
    w_hist = port_hist.optimization(
        model="NCO",
        obj="Sharpe",
        rm="MV",
        method_mu="hist",
        k=2,
    )

    port_custom = rp.HCPortfolio(returns=sample_returns)
    w_custom = port_custom.optimization(
        model="NCO",
        obj="Sharpe",
        rm="MV",
        method_mu="custom_mu",
        custom_mu=hist_mu_col,
        k=2,
    )

    pd.testing.assert_frame_equal(w_custom, w_hist, atol=1e-6, rtol=1e-6)


def test_nco_custom_mu_column_dataframe_is_copied(sample_returns):
    mu_col = sample_returns.mean().to_frame(name="mu")
    original_value = mu_col.iloc[0, 0]

    port = rp.HCPortfolio(returns=sample_returns)
    port.optimization(
        model="NCO",
        obj="Utility",
        rm="MV",
        method_mu="custom_mu",
        custom_mu=mu_col,
        k=2,
    )

    port.mu.iloc[0, 0] = 999.0
    assert mu_col.iloc[0, 0] == original_value


@pytest.mark.parametrize(
    "bad_mu",
    [
        pd.DataFrame([[0.01]], index=["A"], columns=["mu"]),
        pd.DataFrame(
            [[0.01, 0.02], [0.03, 0.04]], index=["A", "B"], columns=["x", "y"]
        ),
        [0.01, 0.02, 0.03, 0.04, 0.05, 0.06],
        None,
    ],
)
def test_nco_custom_mu_rejects_invalid_shapes_and_types(sample_returns, bad_mu):
    port = rp.HCPortfolio(returns=sample_returns)
    with pytest.raises(NameError):
        port.optimization(
            model="NCO",
            obj="Utility",
            rm="MV",
            method_mu="custom_mu",
            custom_mu=bad_mu,
            k=2,
        )
