import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from mocca2.baseline._penalty import _penalty, _solve


def test_weighted_penalty():
    rng = np.random.default_rng(123)
    for n in [4, 5, 100]:
        y = rng.normal(size=n)
        d = np.diff(np.eye(n), n=2, axis=0)
        for strength in [0., 2., 1e4]:
            penalty = _penalty(n, strength)
            for _ in range(3):
                weights = rng.random(n)
                expected = spsolve(
                    sparse.csc_matrix(strength * (d.T @ d) + np.diag(weights)),
                    weights * y,
                )
                np.testing.assert_allclose(_solve(penalty, weights, y), expected)
