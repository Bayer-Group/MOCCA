import numpy as np
import pytest

from mocca2.peaks.find_peaks import _estimate_background_noise, find_peaks


def test_constant_background():
    for data in [np.zeros(50), np.full(20, -2.), np.ones(1), np.array([])]:
        assert _estimate_background_noise(data, []) == 0.
        assert find_peaks(data) == []


def test_nonfinite_background():
    with pytest.raises(ValueError, match="finite"):
        _estimate_background_noise(np.array([0., np.nan, 1.]), [])
