import numpy as np

from mocca2 import Chromatogram, MoccaDataset, ProcessingSettings
from mocca2.classes import Data2D


def test_track_overlapping_and_distant_retention_times():
    dataset = MoccaDataset()
    time = np.linspace(0., 8., 401)
    for center in [2., 2.04, 6.]:
        y = np.exp(-0.5 * ((time - center) / 0.08)**2)
        data = np.array([50., 100.])[:, None] * y
        data += 0.001 * np.sin(25 * time)
        dataset.add_chromatogram(Chromatogram(Data2D(time, np.array([230., 250.]), data)))

    dataset.process_all(ProcessingSettings(max_peak_comps=1), verbose=False)
    ids = [c.all_components()[0].compound_id for c in dataset.chromatograms.values()]
    assert ids[0] == ids[1]
    assert ids[0] != ids[2]
