"""Run `uv run python bench_families.py` with Nhsqc/ and data_13c/ present.

Exploratory scores only; no changes to either production registry. Adaptations:
* Bonneel et al. doi:10.1007/s10851-014-0506-3: mean projected W1 on 32 axes.
* Kuhn doi:10.1002/nav.3800020109: one-to-one assignment objective, solved
  by SciPy's rectangular solver; unmatched peaks score zero.
* Muandet et al. doi:10.1561/2200000060: Gaussian kernel mean cosine.
* Eng et al. doi:10.1016/1044-0305(94)80016-2: spectral correlation precedent;
  here use normalized 2D gradient cross-correlation at zero lag, no alignment.

All scales fixed to the respective STCC grid and widths. Timing covers pair
scoring including preprocessing, excluding file reads and threshold fitting.
"""
import itertools
import json
from dataclasses import replace
from pathlib import Path
from time import perf_counter
from typing import TypedDict

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.stats import wasserstein_distance

import bench_13c as sparse
import bench_nhsqc as dense
from bench_retrieval import _best_threshold, ranking_metrics
from hsqc_lcc import lcc_similarity, render_image
from hsqc_methods import _window, pick_peaks
from hsqc_similarity import read_bruker_2d


def transport(a, b):
    angles = np.arange(32) * np.pi / 32
    directions = np.stack([np.cos(angles), np.sin(angles)])
    distances = [wasserstein_distance(x, y, a[:, 2], b[:, 2])
                 for x, y in zip((a[:, :2] @ directions).T, (b[:, :2] @ directions).T)]
    return 1 / (1 + np.mean(distances))


def affinity(a, b):
    delta = a[:, None, :2] - b[None, :, :2]
    return np.exp(-0.5 * np.sum(delta ** 2, axis=2))


def assignment(a, b):
    weights = affinity(a, b)
    matched = linear_sum_assignment(weights, maximize=True)
    return weights[matched].sum() / max(len(a), len(b))


def kernel(a, b):
    def inner(x, y):
        return x[:, 2] @ affinity(x, y) @ y[:, 2]

    return inner(a, b) / np.sqrt(inner(a, a) * inner(b, b))


def methods(registry, window, sigma, step):
    base, local = registry['lcc_new'], registry['local_contrast']

    def wide(x, y):
        return lcc_similarity(x, y, **window, sigma_f2=2*sigma, sigma_f1=20*sigma,
                              step_f2=step, step_f1=10*step)['similarity']

    def peaks(spec):
        win = _window(spec, **window)
        # Peaks go back to ppm below, so any scaling works; the sampled extent keeps
        # results/families.json reproducible to the last bit.
        win = replace(win, range_f2=(win.ppm_f2.min(), win.ppm_f2.max()),
                      range_f1=(win.ppm_f1.min(), win.ppm_f1.max()))
        p = pick_peaks(win)
        if not len(p):
            raise ValueError('empty peak list')
        # Undo the picker's unit scaling before comparing grids.
        for col, (lo, hi), width in [(0, win.range_f2, sigma), (1, win.range_f1, 10*sigma)]:
            p[:, col] = (p[:, col] * (hi - lo) + lo) / width
        return p

    def gradient(spec):
        image = render_image(spec, **window, sigma_f2=sigma, sigma_f1=10*sigma,
                             step_f2=step, step_f1=10*step).image
        g = np.stack([np.gradient(image, axis=i) for i in (0, 1)])
        return g / np.sqrt(np.sum(g*g))

    return {
        'STCC': base, 'Local Contrast': local,
        'two widths': lambda x, y: (base(x, y) + wide(x, y)) / 2,
        'blend': lambda x, y: (base(x, y) + local(x, y)) / 2,
        'sliced W1': lambda x, y: transport(peaks(x), peaks(y)),
        'assignment': lambda x, y: assignment(peaks(x), peaks(y)),
        'kernel': lambda x, y: kernel(peaks(x), peaks(y)),
        'gradient': lambda x, y: np.clip(np.sum(gradient(x)*gradient(y)), 0, 1),
    }


def evaluate(scores, positive, groups):
    """Hold out every pair touching a group. Cross-group negatives count twice."""
    thresholds = {}
    actual, predicted, held = [], [], []
    for group in sorted(set.union(*groups)):
        test = np.array([group in pair for pair in groups])
        if len(set(positive[~test])) != 2:
            raise ValueError('both classes needed in training')
        thresholds[group] = _best_threshold(scores[~test], positive[~test])
        actual.extend(positive[test])
        predicted.extend(scores[test] >= thresholds[group])
        held.extend(scores[test])
    truth, calls = np.array(actual), np.array(predicted)
    same, diff = np.array(held)[truth], np.array(held)[~truth]
    fp, fn = int(calls[~truth].sum()), int((~calls[truth]).sum())
    return dict(thresholds=thresholds, fp=fp, fn=fn, decisions=len(held),
                error=(fp + fn)/len(held), fpr=fp/len(diff),
                balanced_error=(fp/len(diff) + fn/len(same))/2,
                separation=float(same.mean() - diff.mean()), **ranking_metrics(same, diff))


class Row(TypedDict):
    seconds: float
    scores: list[float]
    thresholds: dict[str, float]
    fp: int
    fn: int
    decisions: int
    error: float
    fpr: float
    balanced_error: float
    separation: float
    auroc: float
    auprc: float


class Dataset(TypedDict):
    pairs: list[tuple[str, str]]
    positive: list[bool]
    groups: list[list[str]]
    rows: dict[str, Row]


def benchmark(specs, pairs, positive, groups, scorers) -> Dataset:
    rows = {}
    for name, score in scorers.items():
        start = perf_counter()
        values = np.array([score(specs[a], specs[b]) for a, b in pairs])
        elapsed = perf_counter() - start
        rows[name] = dict(seconds=elapsed, scores=values.tolist(),
                          **evaluate(values, np.array(positive), groups))
    return Dataset(pairs=pairs, positive=positive, groups=[sorted(g) for g in groups], rows=rows)


def run():
    # A single positive protein precludes protein-level LOO. Hold out contiguous
    # query blocks with one decoy apiece; only the fixed apo reference is shared.
    specs = {str(i): read_bruker_2d(dense.PRL3 / str(i)) for i in [dense.REF, *dense.SAME]}
    specs['OAA'] = read_bruker_2d(Path(dense.DEF_OAA))
    specs['EphB3'] = read_bruker_2d(Path(dense.DEF_EPHB3))
    ref = str(dense.REF)
    pairs = [(ref, key) for key in specs if key != ref]
    early = {str(i) for i in dense.SAME[:12]} | {'OAA'}
    nitrogen = benchmark(specs, pairs, [key.isdigit() for _, key in pairs],
                         [{'early' if key in early else 'late'} for _, key in pairs],
                         methods(dense._methods(), dense.WINDOW, 0.03, 0.01))

    comp = {v[0]: c for c, a, b in sparse.PAIRS for v in (a, b)}
    specs = {k: sparse.load_peaklist(Path('data_13c') / f'{k}.json') for k in comp}
    sparse._assert_distinct(specs, [(a[0], b[0]) for _, a, b in sparse.PAIRS])
    pairs = list(itertools.combinations(comp, 2))
    groups = [{comp[a], comp[b]} for a, b in pairs]
    carbon = benchmark(specs, pairs, [len(g) == 1 for g in groups], groups,
                       methods(sparse.METHODS, sparse.WIN, 0.05, 0.02))
    return {'15N': nitrogen, '13C': carbon}


if __name__ == '__main__':
    result = run()
    Path('results/families.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('set method          errors    FPR     BER     sep     AUC   seconds')
    for label, dataset in result.items():
        for name, r in dataset['rows'].items():
            print(f"{label} {name:14} {r['fp']+r['fn']:2}/{r['decisions']}  {r['fpr']:.4f}  "
                  f"{r['balanced_error']:.4f}  {r['separation']:.4f}  {r['auroc']:.4f}  {r['seconds']:.3f}")
