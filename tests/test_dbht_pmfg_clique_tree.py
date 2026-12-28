import numpy as np
import pytest

from riskfolio.src.DBHT import PMFG_T2s


def _similarity_matrix(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    returns = rng.normal(size=(max(60, 4 * n), n))
    corr = np.corrcoef(returns, rowvar=False)
    corr = 0.5 * (corr + corr.T)
    W = corr + 1.0
    np.fill_diagonal(W, 0.0)
    return W


def _expected_clique_tree(cliques: np.ndarray) -> np.ndarray:
    m = cliques.shape[0]
    expected = np.zeros((m, m))
    clique_sets = [set(map(int, row)) for row in cliques]
    for i in range(m):
        for j in range(m):
            if i != j and len(clique_sets[i] & clique_sets[j]) == 3:
                expected[i, j] = 1.0
    return expected


def _is_connected(adj: np.ndarray) -> bool:
    m = adj.shape[0]
    if m == 0:
        return True
    visited = {0}
    stack = [0]
    while stack:
        node = stack.pop()
        for nbr in np.flatnonzero(adj[node] > 0):
            nbr_int = int(nbr)
            if nbr_int not in visited:
                visited.add(nbr_int)
                stack.append(nbr_int)
    return len(visited) == m


@pytest.mark.parametrize("n,seed", [(5, 1), (9, 7), (10, 42), (16, 123), (25, 99)])
def test_pmfg_clique_tree_matches_exact_three_shared_vertices(n, seed):
    W = _similarity_matrix(n, seed)
    _, _, separators, cliques, cliqueTree = PMFG_T2s(W, nargout=5)

    m = n - 3
    assert cliques.shape == (m, 4)
    assert cliqueTree.shape == (m, m)

    expected = _expected_clique_tree(cliques)
    np.testing.assert_array_equal(cliqueTree, expected)
    np.testing.assert_array_equal(cliqueTree, cliqueTree.T)
    np.testing.assert_array_equal(np.diag(cliqueTree), np.zeros(m))
    assert set(np.unique(cliqueTree)).issubset({0.0, 1.0})

    # Verify the 4-clique graph is a valid tree whose edges biject with separators.
    assert int(cliqueTree.sum()) == 2 * (m - 1)
    assert _is_connected(cliqueTree)
    assert np.max(cliqueTree.sum(axis=1)) <= 4

    edge_separators = {
        frozenset(map(int, cliques[i])) & frozenset(map(int, cliques[j]))
        for i in range(m)
        for j in range(i + 1, m)
        if cliqueTree[i, j] == 1.0
    }
    expected_separators = {frozenset(map(int, row)) for row in separators}
    assert edge_separators == expected_separators


def test_pmfg_clique_tree_includes_fourth_vertex_and_excludes_two_shared_vertices():
    # Regression case where the old loop range(0, 3) and threshold ss == 2
    # produced an asymmetric matrix and false edges between 4-cliques sharing
    # only 2 vertices.
    W = _similarity_matrix(10, 42)
    _, _, _, cliques, cliqueTree = PMFG_T2s(W, nargout=5)

    m = cliques.shape[0]
    found_two_shared = False
    for i in range(m):
        for j in range(m):
            if i == j:
                assert cliqueTree[i, j] == 0.0
                continue
            shared = len(set(map(int, cliques[i])) & set(map(int, cliques[j])))
            if shared == 3:
                assert cliqueTree[i, j] == 1.0
                assert cliqueTree[j, i] == 1.0
            else:
                if shared == 2:
                    found_two_shared = True
                assert cliqueTree[i, j] == 0.0
                assert cliqueTree[j, i] == 0.0

    assert found_two_shared


def test_pmfg_clique_tree_minimal_sizes():
    # N = 4: single tetrahedron (1 clique, no edges, no self-loop).
    W4 = _similarity_matrix(4, 0)
    _, _, separators4, cliques4, cliqueTree4 = PMFG_T2s(W4, nargout=5)
    assert separators4.shape == (0, 3)
    assert cliques4.shape == (1, 4)
    np.testing.assert_array_equal(cliqueTree4, np.zeros((1, 1)))

    # N = 5: two 4-cliques sharing one 3-clique face.
    W5 = _similarity_matrix(5, 0)
    _, _, separators5, cliques5, cliqueTree5 = PMFG_T2s(W5, nargout=5)
    assert separators5.shape == (1, 3)
    assert cliques5.shape == (2, 4)
    np.testing.assert_array_equal(
        cliqueTree5,
        np.array([[0.0, 1.0], [1.0, 0.0]]),
    )


def test_pmfg_nargout_optional_outputs():
    W = _similarity_matrix(10, 11)

    A3, tri3, sep3, cliques3, tree3 = PMFG_T2s(W, nargout=3)
    assert cliques3 is None
    assert tree3 is None

    A4, tri4, sep4, cliques4, tree4 = PMFG_T2s(W, nargout=4)
    assert cliques4 is not None
    assert tree4 is None

    A5, tri5, sep5, cliques5, tree5 = PMFG_T2s(W, nargout=5)
    assert tree5 is not None
    np.testing.assert_array_equal(A3, A4)
    np.testing.assert_array_equal(A4, A5)
    np.testing.assert_array_equal(tri3, tri5)
    np.testing.assert_array_equal(sep3, sep5)
    np.testing.assert_array_equal(cliques4, cliques5)
