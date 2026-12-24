# Method comparison results

**See [`comparison_all.md`](comparison_all.md) for the master table across both regimes.**
This file covers the dense protein `1H-15N` benchmark; the sparse small-molecule `1H-13C`
benchmark is in [`comparison_13c.md`](comparison_13c.md).


Reference spectrum: **PRL3 experiment 2**, a `1H-15N` HSQC. Compared against the
same protein plus ligand (experiments 4–14, a titration series that should score
high) and against a **different protein** (OAA experiment 103, which should score
low).

- Window: F2 6.5–10 ppm, F1 105–130 ppm
- Bin widths: `min_bin_width_f2 = 0.1`, `min_bin_width_f1 = 1.0`
- STCC blur: `sigma_f2 = 0.03`, `sigma_f1 = 0.30` ppm

Raw data: [`method_comparison.csv`](method_comparison.csv),
[`method_comparison.json`](method_comparison.json). Plot:
[`lcc_comparison.png`](lcc_comparison.png).

![method comparison](lcc_comparison.png)

| comparison | bin (Bodis 2009) | bin + 45° | tree (Castillo 2013) | NN (Pierens 2012) | ECHOS (Amezcua 2013) | **STCC (this work)** |
| --- | --- | --- | --- | --- | --- | --- |
| 2 vs 2 (self) | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | **1.0000** |
| 2 vs 4 | 0.9224 | 0.9420 | 0.9657 | 0.9953 | 0.9512 | **0.9819** |
| 2 vs 6 | 0.9100 | 0.9331 | 0.9751 | 0.9934 | 0.9217 | **0.9663** |
| 2 vs 8 | 0.8850 | 0.9123 | 0.9554 | 0.9914 | 0.8949 | **0.9499** |
| 2 vs 10 | 0.8865 | 0.9159 | 0.9643 | 0.9911 | 0.8899 | **0.9467** |
| 2 vs 12 | 0.8670 | 0.8965 | 0.9549 | 0.9895 | 0.8588 | **0.9262** |
| 2 vs 14 | 0.8555 | 0.8892 | 0.9607 | 0.9878 | 0.8341 | **0.9090** |
| **2 vs OAA (different protein)** | 0.4606 | 0.5211 | 0.7919 | 0.9586 | 0.1187 | **0.1949** |
| separation (mean same − different) | 0.43 | 0.39 | 0.17 | 0.03 | 0.77 | **0.75** |
| worst-case margin (min same − different) | 0.39 | 0.37 | 0.16 | 0.03 | 0.72 | **0.71** |

## Conclusion

These six ligand points are the first six of the 23-point PRL3–olsalazine series below.
STCC gives higher separation than binning (0.75 vs 0.43), tree scoring (0.17)
and nearest neighbours (0.03). All six methods put OAA below every titration score.

ECHOS uses Pearson correlation after five-point box binning. It scores both the
titration (0.83–0.95 vs 0.91–0.98) and OAA (0.12 vs 0.19) lower than STCC.
Its separation is slightly higher (0.77 vs 0.75) and the margins are similar
(0.7154 vs 0.7141). The un-centred cosine gives 0.60 separation and 0.57 margin.
The JSON also contains the post hoc Local Contrast scores, excluded from the primary comparison.

Pick the method by regime: **STCC for dense protein fingerprints and titration
tracking**; the bin method remains a solid resolution-scanning baseline. Tree and
nearest-neighbour scoring suit sparse `1H-13C` spectra only when raw shift tolerance,
rather than global same/different discrimination, is the goal.

## Experimental Local-Contrast extension

The expanded dense benchmark (23 PRL3 titration points and two decoy proteins)
also evaluates `--method local-contrast`. It reuses the STCC render, applies a
square-root intensity transform and subtracts a fixed-$3\sigma$ Gaussian
background before the zero-lag cosine:

| method | mean same | min same | OAA | EphB3 | separation | margin |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| STCC (default) | 0.8713 | 0.8195 | 0.1949 | 0.4144 | 0.5666 | 0.4051 |
| ECHOS (Amezcua 2013; box bin, no lineshape) | 0.7814 | 0.7080 | 0.1187 | 0.2518 | 0.5961 | 0.4562 |
| **Local Contrast (experimental)** | 0.7518 | 0.6612 | 0.0215 | 0.1383 | **0.6719** | **0.5230** |

The candidate improves the descriptive separation and margin, at 1.34× the
representative STCC runtime. The ECHOS baseline also edges past STCC here
(two decoys suppressed to 0.12/0.25 vs 0.19/0.41) while its titration runs lower
and rougher (min same 0.71 vs 0.82). It remains experimental because held-out operating
metrics on the sparse benchmark do not improve over STCC.

Machine-readable expanded dense results: [`nhsqc_dense.json`](nhsqc_dense.json).
