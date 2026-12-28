import numpy as np
import pytest

from mocca2.parsers import load_data2d
from mocca2.parsers.labsolutions import parse_labsolutions

STATUS = """[LC Status Trace(A)]
R.Time (min),Intensity
0.00,150
0.10,210
0.20,270
"""

TABLE = """R.Time (min)
 ,12000,25050
0.00,1000,-7000
0.10,1500,0
0.20,8000,3000
"""


@pytest.mark.parametrize(
    "before, after",
    [("", ""), (STATUS, ""), ("", STATUS), (STATUS, STATUS)],
    ids=["plain", "status-before", "status-after", "status-both-sides"],
)
def test_read_only_pda_table(tmp_path, before, after):
    path = tmp_path / "export.txt"
    path.write_text("[Header]\n" + before + "[PDA 3D]\n# of Points,3\n" + TABLE + after)

    result = load_data2d(str(path))

    np.testing.assert_array_equal(result.time, [0.0, 0.1, 0.2])
    np.testing.assert_array_equal(result.wavelength, [120.0, 250.5])
    np.testing.assert_array_equal(result.data, [[1.0, 1.5, 8.0], [-7.0, 0.0, 3.0]])


@pytest.mark.parametrize(
    "header", ["R.Time (min)", '"R.Time (min)"', "R.Time (min),Values"]
)
def test_read_standalone_table(tmp_path, header):
    path = tmp_path / "table.txt"
    path.write_text(TABLE.replace("R.Time (min)", header))

    result = parse_labsolutions(path)

    np.testing.assert_array_equal(result.data, [[1.0, 1.5, 8.0], [-7.0, 0.0, 3.0]])


@pytest.mark.parametrize(
    "content",
    [
        STATUS,
        STATUS.split("\n", 1)[1],
        "[PDA 3D]\nR.Time (min)\n" + STATUS,
        "[PDA 3D]\nR.Time (min)\n ,12000,25050\n" + STATUS,
    ],
    ids=["status-only", "bare-status", "missing-columns", "missing-rows"],
)
def test_reject_missing_or_incomplete_pda_table(tmp_path, content):
    path = tmp_path / "invalid.txt"
    path.write_text(content)

    with pytest.raises(ValueError, match="PDA 3D"):
        parse_labsolutions(path)
