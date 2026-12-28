from itertools import chain, takewhile

import numpy as np

from mocca2.classes import Data2D


def parse_labsolutions(path) -> Data2D:
    """Read the first PDA 3D table or a standalone LabSolutions table."""
    with open(path, "r") as f:
        # A standalone table has no section heading. Status traces share its time header.
        in_pda = True
        for line in f:
            line = line.strip().lstrip("\ufeff")
            if line.startswith("["):
                in_pda = line.startswith("[PDA 3D")
            elif in_pda:
                field, _, label = line.partition(",")
                if (
                    field.strip('"') == "R.Time (min)"
                    and label.strip(' "') != "Intensity"
                ):
                    break
        else:
            raise ValueError("No PDA 3D table found in LabSolutions file")

        rows = takewhile(lambda row: not row.lstrip().startswith("["), f)
        columns = next(rows, "")
        if "," not in columns:
            raise ValueError("Missing wavelength columns in PDA 3D table")
        raw = np.genfromtxt(chain([columns], rows), delimiter=",")

    if raw.ndim != 2:
        raise ValueError("Missing measurements in PDA 3D table")

    time = raw[1:, 0]
    wavelength = raw[0, 1:] / 100.0
    data = raw[1:, 1:].T / 1000.0
    return Data2D(time, wavelength, data)
