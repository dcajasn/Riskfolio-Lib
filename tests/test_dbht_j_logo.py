import numpy as np
import pytest

from riskfolio.src.DBHT import PMFG_T2s, j_LoGo


@pytest.fixture
def tmfg_inputs():
    rng = np.random.default_rng(42)
    returns = rng.normal(size=(120, 10))
    cov = np.cov(returns, rowvar=False)
    corr = np.corrcoef(returns, rowvar=False)
    dist = np.sqrt(np.clip((1 - corr) / 2, a_min=0.0, a_max=1.0))
    _, _, separators, cliques, _ = PMFG_T2s(1 - dist**2, nargout=4)
    return cov, separators, cliques


@pytest.mark.parametrize(
    ("sep_as_dict", "cliq_as_dict"),
    [
        (True, False),
        (False, True),
        (True, True),
    ],
)
def test_j_logo_dict_inputs_match_array_inputs(tmfg_inputs, sep_as_dict, cliq_as_dict):
    cov, separators, cliques = tmfg_inputs
    expected = j_LoGo(cov, separators, cliques)

    sep_input = (
        {i: separators[i, :] for i in range(len(separators))}
        if sep_as_dict
        else separators
    )
    cliq_input = (
        {i: cliques[i, :] for i in range(len(cliques))} if cliq_as_dict else cliques
    )

    result = j_LoGo(cov, sep_input, cliq_input)

    np.testing.assert_allclose(result, expected, rtol=1e-12, atol=1e-12)


def test_j_logo_dict_with_string_keys_and_empty_separators():
    rng = np.random.default_rng(7)
    a = rng.normal(size=(4, 4))
    cov = a @ a.T + np.eye(4)

    cliques = {"c0": [0, 1, 2, 3]}
    separators = {}

    result = j_LoGo(cov, separators, cliques)

    np.testing.assert_allclose(result, np.linalg.inv(cov), rtol=1e-12, atol=1e-12)
    assert cliques == {"c0": [0, 1, 2, 3]}
    assert separators == {}


def test_j_logo_dict_matches_explicit_clique_separator_formula():
    rng = np.random.default_rng(123)
    a = rng.normal(size=(5, 5))
    cov = a @ a.T + 2.0 * np.eye(5)

    cliques = {"c1": [0, 1, 2], "c2": [1, 2, 3], "c3": [2, 3, 4]}
    separators = {"s1": [1, 2], "s2": [2, 3]}

    result = j_LoGo(cov, separators, cliques)

    expected = np.zeros((5, 5))
    for idx in cliques.values():
        v = np.array(idx, dtype=np.int32)
        expected[np.ix_(v, v)] += np.linalg.inv(cov[np.ix_(v, v)])
    for idx in separators.values():
        v = np.array(idx, dtype=np.int32)
        expected[np.ix_(v, v)] -= np.linalg.inv(cov[np.ix_(v, v)])

    np.testing.assert_allclose(result, expected, rtol=1e-12, atol=1e-12)
