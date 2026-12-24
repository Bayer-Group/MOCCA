"""Second-difference penalty shared across wavelengths."""

from functools import lru_cache
from typing import NamedTuple

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve


class _Penalty(NamedTuple):
    matrix: sparse.spmatrix
    template: sparse.spmatrix
    diagonal: np.ndarray


@lru_cache(maxsize=1)
def _penalty(length: int, strength: float) -> _Penalty:
    # Keep the original format for loss calculations and a template for
    # the solver. Only the main diagonal changes between weighted solves.
    D = sparse.diags([1., -2., 1.], [0, -1, -2], shape=(length, length - 2))
    H = strength * D.dot(D.transpose())
    # Older versions of SciPy return CSR here. Keep its solve order.
    template = H.copy() if H.format == "csr" else H.tocsc()
    template.sort_indices()
    # In either orientation at most two entries precede the diagonal.
    diagonal = template.indptr[:-1] + np.minimum(np.arange(length), 2)
    return _Penalty(H, template, diagonal)


def _solve(penalty: _Penalty, weights: np.ndarray, y: np.ndarray) -> np.ndarray:
    if penalty.template.nnz == 0:
        return spsolve(sparse.diags(weights, format="csc"), weights * y)

    system = penalty.template.copy()
    system.data[penalty.diagonal] += weights
    return spsolve(system, weights * y)
