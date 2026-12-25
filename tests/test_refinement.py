import numpy as np

from mocca2 import Chromatogram
from mocca2.classes import Compound, Data2D, DeconvolvedPeak, Peak


def test_refined_peak_metadata():
    data = np.array([[0., 1., 4., 2., 0.], [0., 0., 0., 0.5, 0.]])
    chrom = Chromatogram(Data2D(np.arange(5), np.arange(2), data))
    peak = DeconvolvedPeak(
        Peak(0, 5, 2, 4., 4.), np.ones((2, 5)), np.eye(2), 0., 1., True
    )
    peak._max_mse = 0.01
    for i, c in enumerate(peak.components):
        c.compound_id = i
    chrom.peaks = [DeconvolvedPeak.from_dict(peak.to_dict())]
    compounds = {i: Compound(2, s) for i, s in enumerate(np.eye(2))}
    chrom.refine_peaks(compounds, "Bemg", True, 0.1)

    peak = chrom.peaks[0]
    assert len(peak.components) == 1
    assert peak.components[0].elution_time == 2
    assert peak.components[0].peak_fraction == 1.
    np.testing.assert_allclose(peak.residual_mse, 0.025)
    np.testing.assert_allclose(peak.r2, 1 - 0.025 / np.mean(data**2))
    assert not peak.resolved
