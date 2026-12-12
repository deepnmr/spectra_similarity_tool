import numpy as np
import pytest

from bench_families import assignment, evaluate, kernel, transport


def test_threshold_excludes_entire_query_block():
    result = evaluate(np.array([0.4, 0.1, 0.9, 0.6]), np.array([True, False]*2),
                      [{'early'}, {'early'}, {'late'}, {'late'}])
    assert result['thresholds'] == pytest.approx({'early': 0.75, 'late': 0.25})
    assert result['fp'] == result['fn'] == 1


def test_assignment_cannot_reuse_the_same_peak():
    peaks = np.array([[0., 0., 1.], [0.1, 0., 1.]])
    assert assignment(peaks, peaks[:1]) == 0.5


@pytest.mark.parametrize('score', [transport, kernel])
def test_weighted_peaks_ignore_order_but_detect_redistribution(score):
    peaks = np.array([[0., 0., 1.], [5., 0., 2.]])
    assert score(peaks, peaks[::-1]) == pytest.approx(1.)
    changed = peaks.copy()
    changed[:, 2] = [2., 1.]
    assert score(peaks, changed) < 0.9
