import numpy as np

from riskfolio.src.DBHT import DBHTs, distance_wei


def test_distance_wei_three_node_weighted_path():
    L = np.array(
        [
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 2.0],
            [0.0, 2.0, 0.0],
        ]
    )

    D, B = distance_wei(L)

    expected_D = np.array(
        [
            [0.0, 1.0, 3.0],
            [1.0, 0.0, 2.0],
            [3.0, 2.0, 0.0],
        ]
    )
    expected_B = np.array(
        [
            [0.0, 1.0, 2.0],
            [1.0, 0.0, 1.0],
            [2.0, 1.0, 0.0],
        ]
    )

    np.testing.assert_allclose(D, expected_D, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(B, expected_B)


def test_distance_wei_multi_hop_shorter_than_direct_edge():
    # Direct edges 0-2 (weight 5) and 0-3 (weight 10) are longer than the
    # multi-hop path 0-1-2-3 (total weight 3, 3 edges).
    L = np.array(
        [
            [0.0, 1.0, 5.0, 10.0],
            [1.0, 0.0, 1.0, 0.0],
            [5.0, 1.0, 0.0, 1.0],
            [10.0, 0.0, 1.0, 0.0],
        ]
    )

    D, B = distance_wei(L)

    expected_D = np.array(
        [
            [0.0, 1.0, 2.0, 3.0],
            [1.0, 0.0, 1.0, 2.0],
            [2.0, 1.0, 0.0, 1.0],
            [3.0, 2.0, 1.0, 0.0],
        ]
    )
    expected_B = np.array(
        [
            [0.0, 1.0, 2.0, 3.0],
            [1.0, 0.0, 1.0, 2.0],
            [2.0, 1.0, 0.0, 1.0],
            [3.0, 2.0, 1.0, 0.0],
        ]
    )

    np.testing.assert_allclose(D, expected_D, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(B, expected_B)


def test_distance_wei_disconnected_components_and_isolated_node():
    # Component {0, 1, 2}: path 0-1 (1.5) and 1-2 (2.5)
    # Component {3, 4}: edge 3-4 (4.0)
    # Component {5}: isolated node
    L = np.zeros((6, 6))
    L[0, 1] = L[1, 0] = 1.5
    L[1, 2] = L[2, 1] = 2.5
    L[3, 4] = L[4, 3] = 4.0

    D, B = distance_wei(L)

    inf = np.inf
    expected_D = np.array(
        [
            [0.0, 1.5, 4.0, inf, inf, inf],
            [1.5, 0.0, 2.5, inf, inf, inf],
            [4.0, 2.5, 0.0, inf, inf, inf],
            [inf, inf, inf, 0.0, 4.0, inf],
            [inf, inf, inf, 4.0, 0.0, inf],
            [inf, inf, inf, inf, inf, 0.0],
        ]
    )
    expected_B = np.array(
        [
            [0.0, 1.0, 2.0, 0.0, 0.0, 0.0],
            [1.0, 0.0, 1.0, 0.0, 0.0, 0.0],
            [2.0, 1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        ]
    )

    np.testing.assert_allclose(D, expected_D, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(B, expected_B)


def test_distance_wei_directed_graph():
    # 0 -> 1 (1.0), 1 -> 2 (2.0), 2 -> 0 (4.0), 0 -> 2 (10.0), 2 -> 3 (1.5)
    L = np.array(
        [
            [0.0, 1.0, 10.0, 0.0],
            [0.0, 0.0, 2.0, 0.0],
            [4.0, 0.0, 0.0, 1.5],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )

    D, B = distance_wei(L)

    inf = np.inf
    expected_D = np.array(
        [
            [0.0, 1.0, 3.0, 4.5],
            [6.0, 0.0, 2.0, 3.5],
            [4.0, 5.0, 0.0, 1.5],
            [inf, inf, inf, 0.0],
        ]
    )
    expected_B = np.array(
        [
            [0.0, 1.0, 2.0, 3.0],
            [2.0, 0.0, 1.0, 2.0],
            [1.0, 2.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )

    np.testing.assert_allclose(D, expected_D, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(B, expected_B)


def test_dbhts_caller_uses_distance_wei_cleanly():
    rng = np.random.default_rng(42)
    returns = rng.normal(size=(120, 10))
    corr = np.corrcoef(returns, rowvar=False)
    corr = 0.5 * (corr + corr.T)
    D_mat = np.sqrt(np.clip((1.0 - corr) / 2.0, a_min=0.0, a_max=1.0))
    np.fill_diagonal(D_mat, 0.0)
    S_mat = 1.0 - D_mat**2

    T8, Rpm, Adjv, Dpm, Mv, Z = DBHTs(D_mat, S_mat)

    Apm = Rpm.copy()
    Apm[Apm != 0] = D_mat[Apm != 0].copy()
    D_check, B_check = distance_wei(Apm)

    assert T8.shape[0] == 10
    assert Z.shape == (9, 4)
    np.testing.assert_allclose(Dpm, D_check, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(Dpm, Dpm.T, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(np.diag(B_check), np.zeros(10))
    off_diag = ~np.eye(10, dtype=bool)
    assert np.all(B_check[off_diag] >= 1.0)
