import numpy as np
import pytest

from riskfolio.src.DBHT import CliqHierarchyTree2s, DBHTs, FindDisjoint


def _undirected_adj(n: int, edges: list[tuple[int, int]]) -> np.ndarray:
    adj = np.zeros((n, n), dtype=float)
    for u, v in edges:
        adj[u, v] = 1.0
        adj[v, u] = 1.0
    return adj


def test_find_disjoint_excludes_all_three_clique_vertices_when_cliq_is_012():
    # Triangular bipyramid: 3-clique {0, 1, 2} separates apex 3 from apex 4.
    # Previously, 3-arg np.logical_and treated the 3rd arg as `out=`, leaving
    # Cliq[2] (= 2) in IndxNot as IndxNot[0] and causing BFS to start at an
    # isolated clique vertex.
    adj = _undirected_adj(
        5,
        [
            (0, 1),
            (1, 2),
            (0, 2),
            (0, 3),
            (1, 3),
            (2, 3),
            (0, 4),
            (1, 4),
            (2, 4),
        ],
    )
    cliq = np.array([0, 1, 2])

    T, IndxNot = FindDisjoint(adj, cliq)

    np.testing.assert_array_equal(IndxNot.ravel(), np.array([3, 4]))
    assert _cliq_excluded(IndxNot, cliq)
    np.testing.assert_array_equal(T, np.array([0.0, 0.0, 0.0, 2.0, 1.0]))


def _cliq_excluded(indx_not: np.ndarray, cliq: np.ndarray) -> bool:
    remaining = set(indx_not.ravel().tolist())
    return all(int(v) not in remaining for v in cliq)


@pytest.mark.parametrize(
    "cliq",
    [
        np.array([0, 1, 2]),
        np.array([2, 1, 0]),
        np.array([1, 2, 0]),
        np.array([0.0, 1.0, 2.0]),
    ],
)
def test_find_disjoint_separates_multi_node_components_for_any_cliq_order(cliq):
    # Clique {0, 1, 2} separates component {3, 4} from component {5, 6}.
    adj = _undirected_adj(
        7,
        [
            (0, 1),
            (1, 2),
            (0, 2),
            # Component A: {3, 4}
            (0, 3),
            (1, 3),
            (2, 4),
            (3, 4),
            # Component B: {5, 6}
            (0, 5),
            (1, 5),
            (2, 6),
            (5, 6),
        ],
    )

    T, IndxNot = FindDisjoint(adj, cliq)

    np.testing.assert_array_equal(IndxNot.ravel(), np.array([3, 4, 5, 6]))
    assert _cliq_excluded(IndxNot, cliq)
    np.testing.assert_array_equal(T[[0, 1, 2]], np.zeros(3))
    assert T[3] == T[4] == 2.0
    assert T[5] == T[6] == 1.0


def test_find_disjoint_excludes_cliq2_even_when_not_first_vertex():
    # Clique {1, 3, 5} separates {0, 2} from {4, 6, 7}.
    # Even though IndxNot[0] is 0 (not Cliq[2]), Cliq[2] (= 5) must still be
    # excluded from IndxNot.
    adj = _undirected_adj(
        8,
        [
            (1, 3),
            (3, 5),
            (1, 5),
            # Component A: {0, 2}
            (0, 1),
            (0, 2),
            (2, 3),
            # Component B: {4, 6, 7}
            (3, 4),
            (4, 6),
            (6, 7),
            (5, 7),
        ],
    )
    cliq = np.array([1, 3, 5])

    T, IndxNot = FindDisjoint(adj, cliq)

    np.testing.assert_array_equal(IndxNot.ravel(), np.array([0, 2, 4, 6, 7]))
    assert _cliq_excluded(IndxNot, cliq)
    np.testing.assert_array_equal(T[[1, 3, 5]], np.zeros(3))
    assert T[0] == T[2] == 2.0
    assert T[4] == T[6] == T[7] == 1.0


def test_find_disjoint_non_separating_clique_keeps_single_component():
    # Clique {0, 1, 2} is non-separating because {3, 4} are directly connected.
    adj = _undirected_adj(
        5,
        [
            (0, 1),
            (1, 2),
            (0, 2),
            (0, 3),
            (1, 3),
            (2, 4),
            (3, 4),
        ],
    )
    cliq = np.array([0, 1, 2])

    T, IndxNot = FindDisjoint(adj, cliq)

    np.testing.assert_array_equal(IndxNot.ravel(), np.array([3, 4]))
    assert _cliq_excluded(IndxNot, cliq)
    np.testing.assert_array_equal(T, np.array([0.0, 0.0, 0.0, 2.0, 2.0]))


def test_find_disjoint_three_vertex_clique_returns_empty_indx_not():
    adj = _undirected_adj(3, [(0, 1), (1, 2), (0, 2)])
    cliq = np.array([0, 1, 2])

    T, IndxNot = FindDisjoint(adj, cliq)

    assert IndxNot.size == 0
    assert IndxNot.shape == (0, 1)
    np.testing.assert_array_equal(T, np.zeros(3))


def test_cliq_hierarchy_tree_detects_separating_clique_012():
    # Triangular bipyramid where {0, 1, 2} is the unique separating 3-clique.
    adj = _undirected_adj(
        5,
        [
            (0, 1),
            (1, 2),
            (0, 2),
            (0, 3),
            (1, 3),
            (2, 3),
            (0, 4),
            (1, 4),
            (2, 4),
        ],
    )

    _, _, _, CliqList, Sb = CliqHierarchyTree2s(adj, method1="uniqueroot")

    matches = np.where(np.all(CliqList == np.array([0, 1, 2]), axis=1))[0]
    assert len(matches) == 1
    sep_idx = matches[0]
    assert Sb[sep_idx] == 1.0
    for idx in range(len(Sb)):
        if idx != sep_idx:
            assert Sb[idx] == 0.0


def test_dbhts_runs_end_to_end():
    rng = np.random.default_rng(7)
    returns = rng.normal(size=(200, 12))
    corr = np.corrcoef(returns, rowvar=False)
    D = np.sqrt(np.clip(2.0 * (1.0 - corr), 0.0, None))
    np.fill_diagonal(D, 0.0)
    S = corr + 1.0
    np.fill_diagonal(S, 0.0)

    T8, Rpm, Adjv, Dpm, Mv, Z = DBHTs(D, S)

    assert T8.shape[0] == 12
    assert Rpm.shape == (12, 12)
    assert Dpm.shape == (12, 12)
    assert Z.shape == (11, 4)
    assert np.all(np.isfinite(Z))
