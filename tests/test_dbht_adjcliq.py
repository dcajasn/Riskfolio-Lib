import numpy as np
from scipy.sparse.csgraph import connected_components

from riskfolio.src.DBHT import AdjCliq, CliqHierarchyTree2s, PMFG_T2s


def _undirected_adj(n: int, edges: list[tuple[int, int]]) -> np.ndarray:
    adj = np.zeros((n, n), dtype=float)
    for u, v in edges:
        adj[u, v] = 1.0
        adj[v, u] = 1.0
    return adj


def test_equalroot_single_clique_single_root():
    # Triangle (0, 1, 2) with pendant vertex 3 -> Nc == 1, len(Root) == 1.
    A = _undirected_adj(4, [(0, 1), (1, 2), (0, 2), (0, 3)])

    H1, H2, Mb, CliqList, Sb = CliqHierarchyTree2s(A, method1="equalroot")
    _, H2_uq, Mb_uq, CliqList_uq, Sb_uq = CliqHierarchyTree2s(
        A, method1="uniqueroot"
    )

    assert CliqList.shape == (1, 3)
    assert H1.shape == (1, 1)
    np.testing.assert_array_equal(H1, np.zeros((1, 1)))
    np.testing.assert_array_equal(CliqList, CliqList_uq)
    np.testing.assert_array_equal(H2, H2_uq)
    np.testing.assert_array_equal(Mb, Mb_uq)
    np.testing.assert_array_equal(Sb, Sb_uq)


def test_equalroot_multi_clique_single_root():
    # K4 on {0, 1, 2, 3} with outside vertices {4, 5, 6, 7} forming no triangles:
    # clique (1, 2, 3) separates {0} from {4, 5, 6, 7}, so it is the unique root
    # with children (0, 1, 2), (0, 1, 3), and (0, 2, 3).
    edges = [
        (1, 2),
        (1, 3),
        (2, 3),
        (0, 1),
        (0, 2),
        (0, 3),
        (1, 4),
        (4, 5),
        (5, 6),
        (6, 7),
        (2, 5),
        (3, 6),
    ]
    A = _undirected_adj(8, edges)

    H1, H2, Mb, CliqList, Sb = CliqHierarchyTree2s(A, method1="equalroot")

    assert CliqList.shape == (4, 3)
    assert H1.shape == (4, 4)
    np.testing.assert_array_equal(H1, H1.T)
    np.testing.assert_array_equal(np.diag(H1), np.zeros(4))
    assert set(np.unique(H1)).issubset({0.0, 1.0})

    # Clique index 3 is [1, 2, 3], the unique root connected to cliques 0, 1, 2.
    expected_H1 = np.array(
        [
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, 1.0],
            [1.0, 1.0, 1.0, 0.0],
        ]
    )
    np.testing.assert_array_equal(H1, expected_H1)
    assert Mb.shape[0] == 4
    assert H2.shape[0] == Mb.shape[1]


def test_equalroot_tetrahedron_multiple_roots():
    # K4 has 4 non-separating 3-cliques (all roots), each pair sharing 2 vertices.
    A = np.ones((4, 4)) - np.eye(4)

    H1, H2, Mb, CliqList, Sb = CliqHierarchyTree2s(A, method1="equalroot")

    assert CliqList.shape == (4, 3)
    expected_H1 = np.ones((4, 4)) - np.eye(4)
    np.testing.assert_array_equal(H1, expected_H1)
    np.testing.assert_array_equal(Sb, np.zeros(4))


def test_equalroot_octahedron_dual_is_cube():
    # Octahedron: 6 vertices, 8 triangular faces (all roots).
    # Two faces are edge-adjacent iff they share 2 vertices (dual is a 3-regular cube).
    edges = [
        (0, 1),
        (0, 2),
        (0, 3),
        (0, 4),
        (5, 1),
        (5, 2),
        (5, 3),
        (5, 4),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 1),
    ]
    A = _undirected_adj(6, edges)

    H1, _, _, CliqList, _ = CliqHierarchyTree2s(A, method1="equalroot")

    assert CliqList.shape == (8, 3)
    assert H1.shape == (8, 8)
    np.testing.assert_array_equal(H1, H1.T)
    np.testing.assert_array_equal(np.diag(H1), np.zeros(8))
    assert set(np.unique(H1)) == {0.0, 1.0}
    np.testing.assert_array_equal(np.sum(H1, axis=1), np.full(8, 3.0))

    for i in range(8):
        for j in range(8):
            shared = len(set(CliqList[i]) & set(CliqList[j]))
            assert H1[i, j] == (1.0 if shared == 2 else 0.0)


def test_equalroot_on_pmfg_connects_root_cliques():
    rng = np.random.default_rng(42)
    returns = rng.normal(size=(250, 12))
    corr = np.corrcoef(returns, rowvar=False)
    S = corr + 1.0
    np.fill_diagonal(S, 0.0)
    Rpm, _, _, _, _ = PMFG_T2s(S)

    H1_eq, H2_eq, Mb_eq, CliqList_eq, Sb_eq = CliqHierarchyTree2s(
        Rpm, method1="equalroot"
    )
    H1_uq, _, _, CliqList_uq, Sb_uq = CliqHierarchyTree2s(Rpm, method1="uniqueroot")

    Nc = CliqList_eq.shape[0]
    assert H1_eq.shape == (Nc, Nc)
    np.testing.assert_array_equal(H1_eq, H1_eq.T)
    np.testing.assert_array_equal(np.diag(H1_eq), np.zeros(Nc))
    assert set(np.unique(H1_eq)) == {0.0, 1.0}

    n_components, _ = connected_components(H1_eq, directed=False)
    assert n_components == 1

    # Root cliques are the neighbors of the synthetic root (index Nc) in uniqueroot.
    roots = np.flatnonzero(H1_uq[:Nc, Nc] == 1)
    assert len(roots) > 1
    expected_root_adj = AdjCliq(Rpm, CliqList_eq, roots)
    assert np.count_nonzero(expected_root_adj) > 0
    np.testing.assert_array_equal(H1_eq, H1_uq[:Nc, :Nc] + expected_root_adj)

    np.testing.assert_array_equal(CliqList_eq, CliqList_uq)
    np.testing.assert_array_equal(Sb_eq, Sb_uq)
    assert Mb_eq.shape[0] == Nc
    assert H2_eq.shape == (Mb_eq.shape[1], Mb_eq.shape[1])


def test_adjcliq_uses_root_indices_and_binary_symmetry():
    # Non-contiguous root indices [1, 3, 5] out of 6 cliques verify column indexing
    # uses CliqRoot[n] rather than loop counter n, and non-root entries remain zero.
    A = np.zeros((8, 8))
    CliqList = np.array(
        [
            [0, 1, 7],  # 0: non-root
            [0, 1, 2],  # 1: root (shares {0, 1} with 3; shares {2} with 5)
            [2, 3, 7],  # 2: non-root
            [0, 1, 3],  # 3: root (shares {0, 1} with 1; shares {3} with 5)
            [4, 5, 7],  # 4: non-root
            [2, 3, 6],  # 5: root (shares only 1 vertex with 1 and with 3 -> isolated)
        ]
    )
    roots_col = np.array([[1], [3], [5]])
    roots_1d = np.array([1, 3, 5])

    Adj_col = AdjCliq(A, CliqList, roots_col)
    Adj_1d = AdjCliq(A, CliqList, roots_1d)

    expected = np.zeros((6, 6))
    expected[1, 3] = 1.0
    expected[3, 1] = 1.0

    np.testing.assert_array_equal(Adj_col, expected)
    np.testing.assert_array_equal(Adj_1d, expected)


def test_adjcliq_resets_indicator_between_iterations():
    # Without resetting Indicator between loop iterations, vertices {0, 1, 2} from
    # root 0 remain set during root 1 ([3, 4, 5]), causing root 2 ([2, 3, 6]) to
    # match 2 marked vertices and produce a false edge between root 1 and root 2.
    A = np.zeros((7, 7))
    CliqList = np.array(
        [
            [0, 1, 2],
            [3, 4, 5],
            [2, 3, 6],
        ]
    )
    CliqRoot = np.array([0, 1, 2])

    Adj = AdjCliq(A, CliqList, CliqRoot)

    np.testing.assert_array_equal(Adj, np.zeros((3, 3)))


def test_adjcliq_empty_and_single_root():
    A = np.zeros((5, 5))
    CliqList = np.array(
        [
            [0, 1, 2],
            [0, 1, 3],
            [1, 2, 4],
        ]
    )

    np.testing.assert_array_equal(
        AdjCliq(A, CliqList, np.array([], dtype=int)), np.zeros((3, 3))
    )
    np.testing.assert_array_equal(
        AdjCliq(A, CliqList, np.array([1])), np.zeros((3, 3))
    )
