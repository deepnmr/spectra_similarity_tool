import json
from pathlib import Path

import numpy as np
import pytest

from spectrum_similarity import Spectrum, main, read_bruker_1d, save_similarity_plot, spectrum_similarity


def gaussian(ppm, center, width, height=1.0):
    return height * np.exp(-0.5 * ((ppm - center) / width) ** 2)


def test_identical_spectra_have_similarity_one():
    ppm = np.linspace(0, 10, 4096)
    intensity = gaussian(ppm, 2.0, 0.03) + gaussian(ppm, 7.0, 0.05)
    spectrum = Spectrum(ppm=ppm, intensity=intensity, source=Path("synthetic"))

    result = spectrum_similarity(spectrum, spectrum, min_bin_width=0.4)

    assert result["similarity"] == 1.0


def test_shifted_related_spectrum_scores_higher_than_unrelated():
    ppm = np.linspace(0, 10, 4096)
    reference = Spectrum(
        ppm=ppm,
        intensity=gaussian(ppm, 2.0, 0.03) + gaussian(ppm, 7.0, 0.05),
        source=Path("reference"),
    )
    shifted = Spectrum(
        ppm=ppm,
        intensity=gaussian(ppm, 2.15, 0.03) + gaussian(ppm, 7.10, 0.05),
        source=Path("shifted"),
    )
    unrelated = Spectrum(
        ppm=ppm,
        intensity=gaussian(ppm, 4.0, 0.03) + gaussian(ppm, 9.0, 0.05),
        source=Path("unrelated"),
    )

    shifted_score = spectrum_similarity(reference, shifted, min_bin_width=0.4)["similarity"]
    unrelated_score = spectrum_similarity(reference, unrelated, min_bin_width=0.4)["similarity"]

    assert shifted_score > unrelated_score
    assert 0.0 <= unrelated_score <= 1.0
    assert 0.0 <= shifted_score <= 1.0


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_nonfinite_intensity_is_rejected_only_inside_the_window(bad):
    ppm = np.linspace(0, 10, 1024)
    clean = Spectrum(ppm=ppm, intensity=gaussian(ppm, 7.0, 0.05), source=Path("clean"))
    broken = Spectrum(ppm=ppm, intensity=clean.intensity.copy(), source=Path("broken"))
    broken.intensity[5] = bad

    with pytest.raises(ValueError, match="broken contains non-finite"):
        spectrum_similarity(clean, broken)
    windowed = spectrum_similarity(clean, broken, ppm_range=(5, 9))["similarity"]
    assert windowed == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("name", ["min_bin_width", "norm_x", "norm_y"])
@pytest.mark.parametrize("value", [0.0, -1.0, np.nan, np.inf])
def test_invalid_numeric_options_are_rejected(name, value):
    ppm = np.linspace(0, 10, 1024)
    spectrum = Spectrum(ppm=ppm, intensity=gaussian(ppm, 7.0, 0.05), source=Path("synthetic"))
    with pytest.raises(ValueError, match=name):
        spectrum_similarity(spectrum, spectrum, **{name: value})


def test_infinite_window_is_rejected():
    ppm = np.linspace(0, 10, 1024)
    spectrum = Spectrum(ppm=ppm, intensity=gaussian(ppm, 7.0, 0.05), source=Path("synthetic"))
    with pytest.raises(ValueError, match="ppm_range"):
        spectrum_similarity(spectrum, spectrum, ppm_range=(0, np.inf))


def test_json_stdout_stays_parseable_with_plot(tmp_path, capsys):
    np.arange(8, dtype="<i4").tofile(tmp_path / "1r")
    (tmp_path / "procs").write_text("##$SI= 8\n##$OFFSET= 10\n##$SW_p= 5000\n##$SF= 500\n")
    data = str(tmp_path / "1r")

    assert main([data, data, "--json", "--plot", str(tmp_path / "plot.png")]) == 0

    captured = capsys.readouterr()
    assert json.loads(captured.out)["similarity"] == 1.0
    assert "plot.png" in captured.err


def test_reads_minimal_bruker_processed_1d(tmp_path):
    pdata = tmp_path / "sample" / "pdata" / "1"
    pdata.mkdir(parents=True)
    values = np.arange(8, dtype="<i4")
    values.tofile(pdata / "1r")
    (pdata / "procs").write_text(
        "\n".join(
            [
                "##$SI= 8",
                "##$OFFSET= 10",
                "##$SW_p= 5000",
                "##$SF= 500",
                "##$BYTORDP= 0",
                "##$DTYPP= 0",
                "##$NC_proc= 0",
            ]
        ),
        encoding="latin-1",
    )

    spectrum = read_bruker_1d(tmp_path / "sample")

    assert spectrum.source == pdata / "1r"
    assert spectrum.intensity.tolist() == list(range(8))
    assert spectrum.ppm[0] == 10.0
    assert spectrum.ppm[-1] == 1.25


def test_saves_similarity_plot(tmp_path):
    ppm = np.linspace(0, 10, 1024)
    reference = Spectrum(ppm=ppm, intensity=gaussian(ppm, 2.0, 0.03), source=Path("reference"))
    shifted = Spectrum(ppm=ppm, intensity=gaussian(ppm, 2.15, 0.03), source=Path("shifted"))
    result = spectrum_similarity(reference, shifted, min_bin_width=0.4)
    plot_path = tmp_path / "plot.png"

    saved_path = save_similarity_plot(result, reference, shifted, output=plot_path)

    assert saved_path == plot_path.resolve()
    assert plot_path.is_file()
    assert plot_path.stat().st_size > 0
