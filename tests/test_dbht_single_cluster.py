import numpy as np

from riskfolio.src.DBHT import DBHTs


def test_dbht_single_cluster_includes_every_vertex():
    radii = np.arange(1, 10)
    distances = np.add.outer(radii, radii)
    np.fill_diagonal(distances, 0)

    labels, _, membership, _, _, _ = DBHTs(distances, 20 - distances)

    assert np.unique(labels).size == 1
    np.testing.assert_array_equal(membership, np.ones((len(radii), 1)))
