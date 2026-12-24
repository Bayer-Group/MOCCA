import numpy as np

from mocca2.classes import Peak
from mocca2.peaks import merge_overlapping_peaks


def test_unsorted_peaks():
    first = Peak(0, 3, 1, 1., 1.)
    last = Peak(4, 7, 5, 1., 1.)
    data = np.array([0., 1., 0., 0., 0., 1., 0.])
    assert merge_overlapping_peaks(data, [last, first]) == [first, last]
