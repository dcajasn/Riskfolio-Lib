import numpy as np
import pandas as pd
import pytest

import riskfolio as rp
import riskfolio.src.ParamsEstimation as pe


def _sample_returns_array(n_samples: int = 12, n_assets: int = 3) -> np.ndarray:
    rng = np.random.default_rng(42)
    return rng.normal(0.001, 0.02, size=(n_samples, n_assets))


def _pairwise_ewma_cov(df: pd.DataFrame, method: str, d: float = 0.94) -> np.ndarray:
    adjust = method == "ewma1"
    series = [
        pd.Series(df.iloc[:, i].to_numpy(dtype=float, na_value=np.nan))
        for i in range(df.shape[1])
    ]
    n_assets = len(series)
    cov = np.empty((n_assets, n_assets), dtype=float)
    for i in range(n_assets):
        for j in range(n_assets):
            cov[i, j] = (
                series[i].ewm(alpha=1 - d, adjust=adjust).cov(series[j]).iloc[-1]
            )
    return cov


def _assert_matches_pairwise_and_preserves_input(
    df: pd.DataFrame, method: str, d: float = 0.94
) -> pd.DataFrame:
    snapshot = df.copy(deep=True)
    orig_dtypes = df.dtypes.tolist()
    expected_labels = df.columns.tolist()
    expected = _pairwise_ewma_cov(df, method=method, d=d)

    result = pe.covar_matrix(df, method=method, d=d)

    assert isinstance(result, pd.DataFrame)
    assert result.shape == (df.shape[1], df.shape[1])
    assert result.index.tolist() == expected_labels
    assert result.columns.tolist() == expected_labels

    values = result.to_numpy()
    np.testing.assert_allclose(values, expected, atol=1e-12, rtol=1e-12, equal_nan=True)
    np.testing.assert_allclose(values, values.T, atol=1e-12, rtol=1e-12, equal_nan=True)

    assert df.equals(snapshot)
    assert df.index.equals(snapshot.index)
    assert df.columns.equals(snapshot.columns)
    assert df.dtypes.tolist() == orig_dtypes
    return result


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
@pytest.mark.parametrize("d", [0.94, 0.8])
def test_covar_matrix_ewma_duplicate_last_timestamp(method, d):
    data = _sample_returns_array(12, 3)
    cols = ["A", "B", "C"]
    dup_dates = pd.date_range("2024-01-01", periods=11, freq="D").tolist()
    dup_dates.append(dup_dates[-1])
    dup_df = pd.DataFrame(data, index=pd.DatetimeIndex(dup_dates), columns=cols)

    _assert_matches_pairwise_and_preserves_input(dup_df, method=method, d=d)


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
def test_covar_matrix_ewma_duplicate_earlier_label_matching_last(method):
    data = _sample_returns_array(10, 3)
    cols = ["A", "B", "C"]
    labels = [f"t{i}" for i in range(9)] + ["t0"]
    dup_df = pd.DataFrame(data, index=pd.Index(labels), columns=cols)

    _assert_matches_pairwise_and_preserves_input(dup_df, method=method)


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
def test_covar_matrix_ewma_all_identical_index_labels(method):
    data = _sample_returns_array(8, 3)
    cols = ["A", "B", "C"]
    dup_df = pd.DataFrame(data, index=pd.Index([0] * len(data)), columns=cols)

    _assert_matches_pairwise_and_preserves_input(dup_df, method=method)


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
def test_covar_matrix_ewma_single_asset_duplicate_index(method):
    data = _sample_returns_array(10, 1)
    cols = ["A"]
    dup_df = pd.DataFrame(data, index=pd.Index(list(range(9)) + [8]), columns=cols)

    _assert_matches_pairwise_and_preserves_input(dup_df, method=method)


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
def test_covar_matrix_ewma_unique_and_unsorted_indices_match_pairwise(method):
    data = _sample_returns_array(10, 3)
    cols = ["A", "B", "C"]

    indices = [
        pd.RangeIndex(10),
        pd.date_range("2024-01-01", periods=10, freq="D"),
        pd.Index([5, 2, 9, 1, 7, 3, 8, 4, 6, 0]),
        pd.Index(list(range(9, -1, -1))),
    ]
    for idx in indices:
        df = pd.DataFrame(data, index=idx, columns=cols)
        _assert_matches_pairwise_and_preserves_input(df, method=method, d=0.94)


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
def test_covar_matrix_ewma_multiindex_columns_duplicate_last_row(method):
    data = np.array([[0.0, 1.0], [1.0, -1.0], [4.0, 7.0], [9.0, -4.0]])
    cols = pd.MultiIndex.from_tuples([("A", 0), ("B", 1)])
    df = pd.DataFrame(data, index=[0, 1, 2, 2], columns=cols)

    _assert_matches_pairwise_and_preserves_input(df, method=method, d=0.94)


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
@pytest.mark.parametrize(
    ("columns", "index"),
    [
        (
            pd.MultiIndex.from_tuples([("Z", 2), ("M", 0), ("A", 1)]),
            pd.Index([0, 1, 2, 3, 4, 4]),
        ),
        (
            pd.MultiIndex.from_tuples([("B", 1), ("A", 0), ("C", 2)]),
            pd.Index([5, 4, 3, 2, 1, 0]),
        ),
        (
            pd.MultiIndex.from_tuples([("A", 1), ("A", 1), ("B", 0)]),
            pd.Index([0, 1, 2, 3, 4, 4]),
        ),
        (
            pd.MultiIndex.from_tuples([("b", 2, "x"), ("a", 1, "y"), ("b", 1, "z")]),
            pd.Index([5, 3, 1, 4, 2, 2]),
        ),
    ],
    ids=[
        "reversed_multiindex_cols_dup_last",
        "unsorted_multiindex_cols_reversed_rows",
        "duplicate_multiindex_cols_dup_last",
        "three_level_unsorted_multiindex_cols",
    ],
)
def test_covar_matrix_ewma_multiindex_columns_ordering_and_duplicates(
    method, columns, index
):
    data = _sample_returns_array(len(index), len(columns))
    df = pd.DataFrame(data, index=index, columns=columns)

    _assert_matches_pairwise_and_preserves_input(df, method=method, d=0.94)


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
@pytest.mark.parametrize(
    ("index", "columns"),
    [
        (
            pd.MultiIndex.from_tuples(
                [("g2", 1), ("g1", 0), ("g2", 0), ("g1", 1), ("g3", 2), ("g0", 9)]
            ),
            ["C", "A", "B"],
        ),
        (
            pd.MultiIndex.from_tuples(
                [("g1", 0), ("g1", 1), ("g2", 0), ("g2", 0), ("g1", 0), ("g2", 0)]
            ),
            ["C", "A", "B"],
        ),
        (
            pd.MultiIndex.from_tuples(
                [("b", 1), ("a", 0), ("b", 1), ("a", 0), ("b", 1), ("b", 1)]
            ),
            pd.MultiIndex.from_tuples([("B", 1), ("A", 0), ("B", 1)]),
        ),
    ],
    ids=[
        "unique_multiindex_rows",
        "duplicate_multiindex_rows",
        "duplicate_multiindex_rows_and_cols",
    ],
)
def test_covar_matrix_ewma_multiindex_rows(method, index, columns):
    data = _sample_returns_array(len(index), len(columns))
    df = pd.DataFrame(data, index=index, columns=columns)

    _assert_matches_pairwise_and_preserves_input(df, method=method, d=0.94)


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
def test_covar_matrix_ewma_mixed_dtypes_nans_and_single_row(method):
    mixed_df = pd.DataFrame(
        {
            ("B", 1): pd.Series([1, 2, 3, 4, 5, 6], dtype="int64"),
            ("A", 0): pd.Series([0.5, -0.25, 1.5, 2.0, -1.0, 0.25], dtype="float32"),
            ("C", 2): pd.Series([1.0, np.nan, 3.0, 4.0, 5.0, 6.0], dtype="float64"),
        },
        index=[2, 1, 0, 3, 4, 4],
    )
    _assert_matches_pairwise_and_preserves_input(mixed_df, method=method, d=0.94)

    all_nan_data = _sample_returns_array(6, 3)
    all_nan_data[:, 1] = np.nan
    all_nan_df = pd.DataFrame(
        all_nan_data,
        index=[0, 1, 2, 3, 4, 4],
        columns=pd.MultiIndex.from_tuples([("B", 1), ("A", 0), ("C", 2)]),
    )
    _assert_matches_pairwise_and_preserves_input(all_nan_df, method=method, d=0.8)

    single_row_df = pd.DataFrame(
        [[0.01, -0.02]],
        index=[7],
        columns=pd.MultiIndex.from_tuples([("B", 1), ("A", 0)]),
    )
    result = _assert_matches_pairwise_and_preserves_input(
        single_row_df, method=method, d=0.94
    )
    assert np.isnan(result.to_numpy()).all()


@pytest.mark.parametrize("method", ["ewma1", "ewma2"])
def test_portfolio_assets_stats_ewma_with_duplicate_dates(method):
    data = _sample_returns_array(20, 3)
    cols = ["A", "B", "C"]
    unique_df = pd.DataFrame(data, columns=cols)
    dup_dates = pd.date_range("2024-01-01", periods=19, freq="D").tolist()
    dup_dates.append(dup_dates[-1])
    dup_df = pd.DataFrame(data, index=pd.DatetimeIndex(dup_dates), columns=cols)

    port_ref = rp.Portfolio(returns=unique_df)
    port_ref.assets_stats(method_mu=method, method_cov=method)

    port_dup = rp.Portfolio(returns=dup_df)
    port_dup.assets_stats(method_mu=method, method_cov=method)

    expected_cov = _pairwise_ewma_cov(dup_df, method=method, d=0.94)
    np.testing.assert_allclose(
        port_dup.mu.to_numpy(), port_ref.mu.to_numpy(), atol=1e-12
    )
    np.testing.assert_allclose(
        port_dup.cov.to_numpy(), port_ref.cov.to_numpy(), atol=1e-12
    )
    np.testing.assert_allclose(port_dup.cov.to_numpy(), expected_cov, atol=1e-12)
