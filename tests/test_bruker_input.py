import numpy as np
import pytest

import hsqc_lcc
import hsqc_methods
import hsqc_similarity
import spectrum_similarity
from hsqc_similarity import find_processed_2rr, read_bruker_2d
from spectrum_similarity import find_processed_1r, read_bruker_1d


@pytest.mark.parametrize("find, name", [(find_processed_1r, "1r"), (find_processed_2rr, "2rr")])
def test_explicit_procno_never_falls_back(tmp_path, find, name):
    pdata = tmp_path / "pdata"
    for number in (1, 2):
        folder = pdata / str(number)
        folder.mkdir(parents=True)
        (folder / name).touch()

    for root in (tmp_path, pdata):
        assert find(root) == pdata / "1" / name
        assert find(root, procno=2) == pdata / "2" / name
        with pytest.raises(FileNotFoundError, match="procno 9"):
            find(root, procno=9)


@pytest.mark.parametrize("find, name", [(find_processed_1r, "1r"), (find_processed_2rr, "2rr")])
def test_default_procno_is_the_lowest_number(tmp_path, find, name):
    pdata = tmp_path / "pdata"
    for folder in ("0_backup", "10", "2"):
        (pdata / folder).mkdir(parents=True)
        (pdata / folder / name).touch()

    for root in (tmp_path, pdata):
        assert find(root) == pdata / "2" / name


@pytest.fixture(params=[(read_bruker_1d, "1r"), (read_bruker_2d, "2rr")])
def processed(tmp_path, request):
    reader, name = request.param
    axis = "##$SI= 2\n##$SF= 500\n##$SW_p= 1000\n##$OFFSET= 10\n"
    (tmp_path / "proc2s").write_text(axis)

    def read(params, data):
        (tmp_path / "procs").write_text(axis + params)
        data.tofile(tmp_path / name)
        return reader(tmp_path / name).intensity

    return read


@pytest.mark.parametrize("code, dtype", [(1, "<f4"), (2, "<f8")])
def test_float_intensities(processed, code, dtype):
    data = np.array([1.25, -2.5, 0.5, 4], dtype=dtype)
    result = processed(f"##$DTYPP= {code}\n", data)
    np.testing.assert_array_equal(result.ravel(), data[:result.size])


@pytest.mark.parametrize("code", [1.5, 3])
def test_unknown_data_type(processed, code):
    with pytest.raises(ValueError, match="DTYPP"):
        processed(f"##$DTYPP= {code}\n", np.zeros(4, dtype="<i4"))


def test_big_endian_float(processed):
    data = np.array([1.25, -2.5, 0.5, 4], dtype=">f4")
    result = processed("##$DTYPP= 1\n##$BYTORDP= 1\n", data)
    np.testing.assert_array_equal(result.ravel(), data[:result.size])


@pytest.mark.parametrize("key, value", [
    ("SF", "0"), ("SW_p", "0"), ("SI", "0"), ("SI", "abc"), ("SF", "nan"), ("OFFSET", "inf"),
])
def test_unusable_axis_parameter_is_named(processed, key, value):
    # A repeated JCAMP key overrides the valid value the fixture wrote.
    with pytest.raises(ValueError, match=f"Bruker parameter {key}"):
        processed(f"##${key}= {value}\n", np.zeros(4, dtype="<i4"))


@pytest.mark.parametrize("module", [spectrum_similarity, hsqc_similarity, hsqc_methods, hsqc_lcc])
def test_cli_reports_missing_data_without_traceback(tmp_path, module):
    with pytest.raises(SystemExit, match="error: Could not find processed Bruker"):
        module.main([str(tmp_path), str(tmp_path)])


@pytest.mark.parametrize("order", [-1, 0.5, 3])
def test_unknown_byte_order(processed, order):
    with pytest.raises(ValueError, match="BYTORDP"):
        processed(f"##$BYTORDP= {order}\n", np.zeros(4, dtype="<i4"))
