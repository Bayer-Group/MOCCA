import numpy as np

from mocca2.baseline import estimate_baseline


def test_constant_channels():
    data = np.array([np.zeros(50), np.full(50, -2.)])
    for method in ["asls", "arpls", "flatfit"]:
        np.testing.assert_array_equal(estimate_baseline(data, method), data)
        with np.testing.assert_raises(ValueError):
            estimate_baseline(np.array([0., 1., np.nan, 2.]), method)
