import pytest

from hsqc_similarity import find_processed_2rr
from spectrum_similarity import find_processed_1r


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
