from importlib import import_module
from types import SimpleNamespace

import numpy as np

from mocca2.deconvolution.peak_models import BiGaussian
from mocca2.deconvolution.nonnegative_lstsq import spectra_from_concentrations


def test_fit_gradient(monkeypatch):
    fit = import_module("mocca2.deconvolution.fit_peak_model")
    shape = BiGaussian()
    t = np.arange(30, dtype=float)
    spectra = np.array([[1., 2., 1.], [2., 1., 1.]])
    params = np.array([[1., 10.2, 3., 4.], [1., 16.5, 3., 2.]])
    data = spectra.T @ np.array([shape.val(t, *p) for p in params]) + 0.1

    def check_gradient(fun, x0, **kwargs):
        for shift in [0., 0.1]:
            x = x0 + shift
            mse, grad = fun(x)
            p = x.reshape(2, -1)
            if adjust:
                p = np.column_stack((np.ones(2), p))
            c = np.array([shape.val(t, *row) for row in p])
            s = spectra_from_concentrations(data, c)[0] if adjust else spectra
            residual = s.T @ c - data
            expected = [
                np.mean(2 * np.outer(spec, derivative) * residual)
                for spec, row in zip(s, p)
                for derivative in shape.grad(t, *row)[int(adjust):]
            ]
            np.testing.assert_allclose(grad, expected, atol=1e-14)
            np.testing.assert_allclose(mse, np.mean(residual**2))
        return SimpleNamespace(x=x, fun=mse, success=True)

    monkeypatch.setattr(fit, "minimize", check_gradient)
    for adjust in [True, False]:
        fit.fit_peak_model(
            data, shape, spectra, adjust_spectra=adjust, initial_params=params.ravel()
        )
