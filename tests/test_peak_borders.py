import numpy as np

from mocca2.classes import Peak
from mocca2.peaks import merge_overlapping_peaks


def test_unsorted_peaks():
    first = Peak(0, 3, 1, 1., 1.)
    last = Peak(4, 7, 5, 1., 1.)
    data = np.array([0., 1., 0., 0., 0., 1., 0.])
    assert merge_overlapping_peaks(data, [last, first]) == [first, last]


def test_split_preserves_sample_before_valley():
    from mocca2.peaks import split_peaks

    data = np.array([0., 5., 2., 0., 8., 3., 0.])
    group = Peak(0, 7, 4, 8., 8., [1, 4])
    left, right = split_peaks(data, [group])
    assert left.right == right.left == 3
    np.testing.assert_array_equal(left.data(data[None, :])[0], [0., 5., 2.])
    np.testing.assert_array_equal(right.data(data[None, :])[0], [0., 8., 3.])
