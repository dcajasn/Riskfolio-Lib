import numpy as np
import pandas as pd
import pytest

import riskfolio as rp


@pytest.mark.parametrize("block_size", [2, 5, 16])
def test_dcorr_matrix_dataframe_multi_block_matches_single_block(block_size):
    rng = np.random.default_rng(42)
    cols = [f"A{i}" for i in range(20)]
    df = pd.DataFrame(rng.normal(size=(15, 20)), columns=cols)

    expected = rp.dcorr_matrix(df, block_size=20)
    result = rp.dcorr_matrix(df, block_size=block_size)

    assert isinstance(result, pd.DataFrame)
    assert result.index.tolist() == cols
    assert result.columns.tolist() == cols
    np.testing.assert_allclose(result.to_numpy(), expected.to_numpy(), atol=1e-12)
    np.testing.assert_allclose(
        result.to_numpy(),
        rp.dcorr_matrix(df.to_numpy(), block_size=block_size).to_numpy(),
        atol=1e-12,
    )


def test_dcorr_matrix_dataframe_and_list_match_pairwise_across_blocks():
    data = [
        [1.0, 4.0, 1.0, 2.0, 0.5],
        [2.0, 1.0, 1.0, 4.0, -1.0],
        [3.0, 3.0, 1.0, 1.0, 2.0],
        [4.0, 2.0, 1.0, 3.0, 0.0],
    ]
    arr = np.asarray(data)
    cols = ["A", "B", "Const", "D", "E"]
    df = pd.DataFrame(arr, columns=cols)

    expected = np.eye(arr.shape[1])
    for i in range(arr.shape[1]):
        for j in range(i + 1, arr.shape[1]):
            expected[i, j] = expected[j, i] = rp.dcorr(arr[:, i], arr[:, j])

    df_result = rp.dcorr_matrix(df, block_size=2)
    list_result = rp.dcorr_matrix(data, block_size=2)

    assert df_result.index.tolist() == cols
    assert df_result.columns.tolist() == cols
    np.testing.assert_allclose(df_result.to_numpy(), expected, atol=1e-12)
    np.testing.assert_allclose(list_result.to_numpy(), expected, atol=1e-12)
