from pathlib import Path

import numpy as np
import pytest

from hsqc_methods import nn_peak_similarity, quadtree_similarity
from hsqc_similarity import Spectrum2D


def gaussian_2d(f2, f1, c2, c1, w2, w1, height=1.0):
    g2 = np.exp(-0.5 * ((f2 - c2) / w2) ** 2)
    g1 = np.exp(-0.5 * ((f1 - c1) / w1) ** 2)
    return height * np.outer(g1, g2)


def make_spectrum(peaks, source):
    ppm_f2 = np.linspace(0, 10, 256)
    ppm_f1 = np.linspace(0, 160, 256)
    intensity = np.zeros((ppm_f1.size, ppm_f2.size))
    for c2, c1, w2, w1, h in peaks:
        intensity += gaussian_2d(ppm_f2, ppm_f1, c2, c1, w2, w1, h)
    return Spectrum2D(ppm_f2=ppm_f2, ppm_f1=ppm_f1, intensity=intensity, source=Path(source))


REF = [(3.0, 40.0, 0.1, 1.5, 1.0), (7.0, 120.0, 0.1, 1.5, 0.8)]
SHIFTED = [(3.1, 41.0, 0.1, 1.5, 1.0), (7.1, 121.0, 0.1, 1.5, 0.8)]
UNRELATED = [(5.0, 80.0, 0.1, 1.5, 1.0), (1.0, 20.0, 0.1, 1.5, 0.8)]


def test_quadtree_identity_is_one():
    spectrum = make_spectrum(REF, "synthetic")
    assert quadtree_similarity(spectrum, spectrum)["similarity"] == 1.0


def test_quadtree_related_beats_unrelated():
    reference = make_spectrum(REF, "ref")
    shifted = make_spectrum(SHIFTED, "shifted")
    unrelated = make_spectrum(UNRELATED, "unrelated")
    assert (
        quadtree_similarity(reference, shifted)["similarity"]
        > quadtree_similarity(reference, unrelated)["similarity"]
    )


@pytest.mark.parametrize("method", [quadtree_similarity, nn_peak_similarity])
@pytest.mark.parametrize("peaks", [
    [(7.0, 110.0), (8.0, 120.0)],
    [(9.94, 129.4)],  # a peak at the edge of the shorter recording
])
def test_identical_peaks_match_whatever_range_was_recorded(method, peaks):
    def recorded(hi_f2, hi_f1):
        f2 = 6.0 + 0.01 * np.arange(round((hi_f2 - 6.0) / 0.01), -1, -1)
        f1 = 100.0 + 0.1 * np.arange(round((hi_f1 - 100.0) / 0.1), -1, -1)
        image = np.zeros((f1.size, f2.size))
        for c2, c1 in peaks:  # finite support, so neither recording truncates a tail
            near = (abs(f1[:, None] - c1) < 0.55) & (abs(f2 - c2) < 0.055)
            image += near * gaussian_2d(f2, f1, c2, c1, 0.01, 0.1)
        return Spectrum2D(ppm_f2=f2, ppm_f1=f1, intensity=image, source=Path("recorded"))

    short, long = recorded(10.0, 130.0), recorded(12.0, 133.0)
    window = dict(range_f2=(6.0, 12.0), range_f1=(100.0, 135.0))
    score = method(short, long, **window)["similarity"]
    assert score == pytest.approx(1.0, abs=1e-12)
    assert method(long, short, **window)["similarity"] == score
    assert method(short, short, **window)["similarity"] == 1.0
    assert method(long, long, **window)["similarity"] == 1.0


@pytest.mark.parametrize("method", [quadtree_similarity, nn_peak_similarity])
def test_infinite_window_is_rejected(method):
    spectrum = make_spectrum(REF, "synthetic")
    with pytest.raises(ValueError, match="range_f2 width"):
        method(spectrum, spectrum, range_f2=(0.0, np.inf))


@pytest.mark.parametrize("method, value", [
    (quadtree_similarity, 1.0), (quadtree_similarity, -1.0), (quadtree_similarity, np.nan),
    (nn_peak_similarity, 2.0), (nn_peak_similarity, -1.0), (nn_peak_similarity, np.nan),
])
def test_invalid_threshold_is_rejected(method, value):
    spectrum = make_spectrum(REF, "synthetic")
    with pytest.raises(ValueError, match="threshold_frac must be"):
        method(spectrum, spectrum, threshold_frac=value)


def test_nn_identity_is_one():
    spectrum = make_spectrum(REF, "synthetic")
    result = nn_peak_similarity(spectrum, spectrum)
    assert result["similarity"] == 1.0
    assert result["mean_distance"] == 0.0


def test_nn_related_beats_unrelated():
    reference = make_spectrum(REF, "ref")
    shifted = make_spectrum(SHIFTED, "shifted")
    unrelated = make_spectrum(UNRELATED, "unrelated")
    assert (
        nn_peak_similarity(reference, shifted)["similarity"]
        > nn_peak_similarity(reference, unrelated)["similarity"]
    )
