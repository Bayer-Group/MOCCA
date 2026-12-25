import numpy as np

from mocca2.deconvolution.peak_models import BiGaussian, BiGaussianTailing


def test_integer_center():
    t = np.array([1., 2., 3.])
    for shape, params in [(BiGaussian(), (3., 2., 1., 2.)),
                          (BiGaussianTailing(), (3., 2., 1., 2., 0.1, 4.))]:
        assert shape.val(t, *params)[1] == 3.
        assert shape.grad(t, *params)[0, 1] == 1.
        assert shape.val(2., *params) == 3.
