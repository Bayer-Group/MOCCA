import warnings

import numpy as np
from scipy.optimize import nnls

from mocca2.deconvolution.nnls import nnls_clip_check_refine
from mocca2.deconvolution.nonnegative_lstsq import concentrations_from_spectra


def test_mixed_active_sets():
    a = np.array([[1., 1., 0.], [1., 0., 1.], [0., 1., 1.], [0., 1., 0.]])
    b = np.array([[2., 0., 2., 0.], [1., 0., 0., 2.], [0., 1., 2., 2.], [0., 1., 0., 0.]])
    x, mse = concentrations_from_spectra(b, a.T)
    expected = np.column_stack([nnls(a, col)[0] for col in b.T])
    np.testing.assert_allclose(x, expected, atol=1e-12)
    np.testing.assert_allclose(mse, np.mean((a @ expected - b)**2))


def test_selected_columns_only():
    a = np.array([[1., 1.], [1., 0.]])
    b = np.array([[1., 1., 1.], [2., 2., 2.]])
    x, info = nnls_clip_check_refine(a, b, refine_indices=[0, 2])
    np.testing.assert_allclose(x, [[1.5, 2., 1.5], [0., 0., 0.]])
    np.testing.assert_array_equal(info["kkt"]["is_optimal"], [True, False, True])


def test_empty_time_axis():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        x, mse = concentrations_from_spectra(np.empty((4, 0)), np.ones((2, 4)))
    assert x.shape == (2, 0)
    assert np.isnan(mse)
