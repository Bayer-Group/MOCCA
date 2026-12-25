import numpy as np

from mocca2.classes import Component
from mocca2.clustering.cluster_components import cluster_components


def test_explicit_component_weights():
    a = Component(np.ones(1), np.array([1., 0.]))
    b = Component(np.ones(1), np.array([0., 1.]))
    for weights in [[1., 3.], np.array([1., 3.])]:
        compounds = cluster_components([a, b], lambda x, y: True, weights)
        np.testing.assert_allclose(compounds[0].spectrum, [0.25, 0.75])
