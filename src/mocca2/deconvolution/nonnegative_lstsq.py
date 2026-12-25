from typing import Tuple
from numpy.typing import NDArray

import numpy as np

from mocca2.deconvolution.nnls import clip_and_kkt, nnls_clip_check_refine


def concentrations_from_spectra(
    data: NDArray, spectra: NDArray, eta: float = 1e-6
) -> Tuple[NDArray, float]:
    """
    Calculates positive concentrations such that the mean squared error is minimized. Returns concentrations and MSE

    Parameters
    ----------
    data: NDArray
        Absorbance data [wavelength, time]

    spectra: NDArray
        Spectra of the individual compounds [compound, wavelength]

    eta: float
        Tolerance parameter for KKT check (default: 1e-6)

    Returns
    -------
    NDArray
        Positive concentrations that minimize the MSE [compound, time]
    float
        MSE

    """

    assert (
        data.shape[0] == spectra.shape[1]
    ), "The shapes do not match in concentrations_from_spectra()"

    # Use batched NNLS solving: A is spectra.T, b is data (all time points at once)
    A = spectra.T
    b = data

    # Refinement already starts with a clipped solve and stops if all columns pass.
    # Empty batches have no columns to summarize in the refinement history.
    if b.ndim == 2 and b.shape[1] == 0:
        concentrations, _ = clip_and_kkt(A, b, eta=eta)
    else:
        concentrations, _ = nnls_clip_check_refine(A, b, eta=eta)

    # Calculate MSE
    residual = A @ concentrations - b
    mse = np.mean(residual**2)

    return concentrations, mse


def spectra_from_concentrations(
    data: NDArray, concentrations: NDArray, eta: float = 1e-6
) -> Tuple[NDArray, float]:
    """
    Calculates positive spectra such that the mean squared error is minimized. Returns spectra and MSE

    Parameters
    ----------
    data: NDArray
        Absorbance data [wavelength, time]

    concentrations: NDArray
        Concentrations of the individual compounds [compound, time]

    eta: float
        Tolerance parameter for KKT check (default: 1e-6)

    Returns
    -------
    NDArray
        Positive spectra that minimize the MSE [compound, wavelength]
    float
        MSE
    """

    assert (
        data.shape[1] == concentrations.shape[1]
    ), "The shapes do not match in spectra_from_concentrations()"

    # Mathematically, this is identical problem, so reuse the other function
    return concentrations_from_spectra(data.T, concentrations, eta=eta)
