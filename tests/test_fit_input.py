from importlib import import_module
from types import SimpleNamespace

import numpy as np

from mocca2.deconvolution.peak_models import BiGaussian


def test_moment_widths_use_opposite_sides(monkeypatch):
    fit = import_module("mocca2.deconvolution.fit_peak_model")
    profile = np.array([[4., 1., 0., 0., 0., 0., 0., 0., 1.]])
    spectra = np.ones((1, 1))

    def inspect_widths(fun, x0, **kwargs):
        assert x0[3] > x0[2]
        return SimpleNamespace(x=x0, fun=0., success=True)

    monkeypatch.setattr(fit, "minimize", inspect_widths)
    fit.fit_peak_model(profile, BiGaussian(), spectra, adjust_spectra=False,
                       initial_concs=profile)


def test_insufficient_peak_data():
    fit = import_module("mocca2.deconvolution.fit_peak_model")
    for length in [1, 4]:
        with np.testing.assert_raises_regex(ValueError, "five time points"):
            fit.fit_peak_model(np.ones((2, length)), BiGaussian(), n_compounds=1)
    with np.testing.assert_raises_regex(ValueError, "finite"):
        fit.fit_peak_model(np.full((2, 8), np.nan), BiGaussian(), n_compounds=1)
    with np.testing.assert_raises_regex(ValueError, "selected time points"):
        fit.fit_peak_model(np.ones((2, 6)), BiGaussian(), n_compounds=7)
