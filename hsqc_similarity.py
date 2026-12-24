#!/usr/bin/env python3
"""Calculate Bodis/Ross/Pretsch spectrum similarity for Bruker 2D HSQC spectra.

This extends the 1D bin-method similarity to two dimensions. Each spectrum is
subdivided into an ``n`` by ``n`` grid of bins whose widths shrink as ``n``
grows, exactly as the 1D method subdivides a chemical-shift axis into ``n``
bins. The per-grid similarity index ``SI_n`` and its upper envelope ``SI*_n``
are averaged into a single similarity score in ``[0, 1]``.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np

from spectrum_similarity import (
    _axis_ppm, _cli_errors, _number, _processed_dtype, _procno_order, _require_finite, parse_jcamp,
    upper_envelope,
)


@dataclass(frozen=True)
class Spectrum2D:
    ppm_f2: np.ndarray  # direct dimension axis (typically 1H), length nx
    ppm_f1: np.ndarray  # indirect dimension axis (typically 13C/15N), length ny
    intensity: np.ndarray  # shape (ny, nx), intensity[f1_index, f2_index]
    source: Path


def find_processed_2rr(path: Path, procno: int | None = None) -> Path:
    if path.is_file() and path.name == "2rr":
        return path
    candidates: list[Path] = []
    if procno is not None:
        candidates.extend([path / "pdata" / str(procno) / "2rr", path / str(procno) / "2rr"])
    else:
        candidates.extend(sorted(path.glob("pdata/*/2rr"), key=_procno_order))
        candidates.extend(sorted(path.glob("*/2rr"), key=_procno_order))
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    requested = f" for procno {procno}" if procno is not None else ""
    raise FileNotFoundError(f"Could not find processed Bruker 2D file '2rr'{requested} under {path}")


def _deinterleave_submatrix(
    raw: np.ndarray, si_f1: int, si_f2: int, xdim_f1: int, xdim_f2: int
) -> np.ndarray:
    """Reassemble a Bruker processed 2D matrix from its submatrix (tile) layout.

    The format stores each complete XDIM(F1) x XDIM(F2) submatrix before the next one, F2 first
    both inside and across submatrices. It defines no partial submatrix."""
    xdim_f1 = xdim_f1 or si_f1  # 0 means not set
    xdim_f2 = xdim_f2 or si_f2
    if xdim_f2 == si_f2 and xdim_f1 > 0:
        return raw.reshape(si_f1, si_f2)  # full-width submatrices of any height are row-major
    if min(xdim_f1, xdim_f2) < 0 or si_f1 % xdim_f1 or si_f2 % xdim_f2:
        raise ValueError(
            f"cannot decode Bruker submatrix layout: XDIM {xdim_f1} x {xdim_f2} (F1 x F2) "
            f"does not evenly divide SI {si_f1} x {si_f2}"
        )
    tiles_f1 = si_f1 // xdim_f1
    tiles_f2 = si_f2 // xdim_f2

    matrix = np.empty((si_f1, si_f2), dtype=raw.dtype)
    tile_size = xdim_f1 * xdim_f2
    index = 0
    for tf1 in range(tiles_f1):
        row0 = tf1 * xdim_f1
        for tf2 in range(tiles_f2):
            col0 = tf2 * xdim_f2
            tile = raw[index : index + tile_size].reshape(xdim_f1, xdim_f2)
            matrix[row0 : row0 + xdim_f1, col0 : col0 + xdim_f2] = tile
            index += tile_size
    return matrix


def read_bruker_2d(path: str | Path, procno: int | None = None) -> Spectrum2D:
    data_path = find_processed_2rr(Path(path).expanduser().resolve(), procno=procno)
    proc_dir = data_path.parent
    procs_path = proc_dir / "procs"      # direct dimension F2
    proc2s_path = proc_dir / "proc2s"    # indirect dimension F1
    if not procs_path.is_file():
        raise FileNotFoundError(f"Missing Bruker procs file next to {data_path}")
    if not proc2s_path.is_file():
        raise FileNotFoundError(f"Missing Bruker proc2s file next to {data_path}")

    procs = parse_jcamp(procs_path)
    proc2s = parse_jcamp(proc2s_path)

    si_f2 = int(_number(procs, "SI"))
    si_f1 = int(_number(proc2s, "SI"))
    ppm_f2 = _axis_ppm(procs, si_f2)
    ppm_f1 = _axis_ppm(proc2s, si_f1)
    xdim_f2 = int(_number(procs, "XDIM", si_f2))
    xdim_f1 = int(_number(proc2s, "XDIM", si_f1))

    dtype = _processed_dtype(procs)

    count = si_f1 * si_f2
    raw = np.fromfile(data_path, dtype=dtype, count=count).astype(np.float64)
    if raw.size != count:
        raise ValueError(f"{data_path} contains {raw.size} points, expected {count}")

    try:
        matrix = _deinterleave_submatrix(raw, si_f1, si_f2, xdim_f1, xdim_f2)
    except ValueError as exc:
        raise ValueError(f"{data_path}: {exc}") from None

    nc_proc = int(_number(procs, "NC_proc", 0))
    if nc_proc:
        matrix = matrix * math.pow(2.0, nc_proc)

    return Spectrum2D(ppm_f2=ppm_f2, ppm_f1=ppm_f1, intensity=matrix, source=data_path)


def _axis_spacing(ppm: np.ndarray) -> np.ndarray:
    spacing = np.empty_like(ppm)
    if ppm.size > 1:
        spacing[1:-1] = (ppm[2:] - ppm[:-2]) / 2.0
        spacing[0] = ppm[1] - ppm[0]
        spacing[-1] = ppm[-1] - ppm[-2]
    else:
        spacing[:] = 1.0
    return np.abs(spacing)


@dataclass(frozen=True)
class PreparedSpectrum2D:
    """Flattened points inside a ppm window, weighted by local grid area."""

    f2: np.ndarray  # direct-dim ppm of each point
    f1: np.ndarray  # indirect-dim ppm of each point
    weight: np.ndarray  # intensity * area of each point


def _gaussian_kernel(sigma_points: float) -> np.ndarray | None:
    if sigma_points <= 0:
        return None
    radius = max(1, int(round(3.0 * sigma_points)))
    x = np.arange(-radius, radius + 1, dtype=np.float64)
    kernel = np.exp(-0.5 * (x / sigma_points) ** 2)
    kernel /= kernel.sum()
    return kernel


def _smooth_axis(matrix: np.ndarray, kernel: np.ndarray, axis: int) -> np.ndarray:
    return np.apply_along_axis(
        lambda row: np.convolve(row, kernel, mode="full")[
            kernel.size // 2 : kernel.size // 2 + row.size
        ],
        axis,
        matrix,
    )


def _baselined_window(
    spectrum: Spectrum2D,
    range_f2: tuple[float, float],
    range_f1: tuple[float, float],
    baseline: str = "clip",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Baseline-correct and cut to a ppm window -> (ppm_f2, ppm_f1, intensity[f1, f2]).
    The one preprocessing step every 2D method (and the plot) shares."""
    intensity = spectrum.intensity.astype(np.float64, copy=True)
    if baseline == "clip":
        intensity[intensity < 0] = 0.0
    elif baseline == "abs":  # sign encodes multiplicity (edited HSQC CH2), not absence
        np.abs(intensity, out=intensity)
    elif baseline == "shift":
        intensity -= intensity.min()
    elif baseline != "none":
        raise ValueError(f"Unknown baseline mode: {baseline}")

    lo2, hi2 = sorted(range_f2)
    lo1, hi1 = sorted(range_f1)
    mask_f2 = (spectrum.ppm_f2 >= lo2) & (spectrum.ppm_f2 <= hi2)
    mask_f1 = (spectrum.ppm_f1 >= lo1) & (spectrum.ppm_f1 <= hi1)
    if not np.any(mask_f2) or not np.any(mask_f1):
        raise ValueError(f"{spectrum.source} has no points in requested ppm window")

    ppm_f2 = spectrum.ppm_f2[mask_f2]
    ppm_f1 = spectrum.ppm_f1[mask_f1]
    window = np.ix_(mask_f1, mask_f2)
    sub = intensity[window]
    # Raw values too: "clip" would hide -inf.  Corrected ones: "shift" spreads a bad global minimum.
    if not (np.isfinite(spectrum.intensity[window]).all() and np.isfinite(sub).all()):
        raise ValueError(f"{spectrum.source} contains non-finite intensities")
    return ppm_f2, ppm_f1, sub


def prepare_spectrum_2d(
    spectrum: Spectrum2D,
    range_f2: tuple[float, float],
    range_f1: tuple[float, float],
    baseline: str = "clip",
    smooth_f2: float = 0.0,
    smooth_f1: float = 0.0,
) -> PreparedSpectrum2D:
    ppm_f2, ppm_f1, sub = _baselined_window(spectrum, range_f2, range_f1, baseline)

    area = np.outer(_axis_spacing(ppm_f1), _axis_spacing(ppm_f2))
    weight = sub * area

    # Optional Gaussian shift-tolerance smoothing (Castillo 2013 shift-insensitivity,
    # applied here in the binning framework). Sigma is given in ppm and converted to
    # points using the median grid spacing along each axis.
    if smooth_f2 > 0 and ppm_f2.size > 1:
        step_f2 = float(np.median(_axis_spacing(ppm_f2)))
        kernel = _gaussian_kernel(smooth_f2 / step_f2)
        if kernel is not None:
            weight = _smooth_axis(weight, kernel, axis=1)
    if smooth_f1 > 0 and ppm_f1.size > 1:
        step_f1 = float(np.median(_axis_spacing(ppm_f1)))
        kernel = _gaussian_kernel(smooth_f1 / step_f1)
        if kernel is not None:
            weight = _smooth_axis(weight, kernel, axis=0)

    grid_f2, grid_f1 = np.meshgrid(ppm_f2, ppm_f1)
    return PreparedSpectrum2D(
        f2=grid_f2.ravel(),
        f1=grid_f1.ravel(),
        weight=weight.ravel(),
    )


def bin_integrals_2d(
    prepared: PreparedSpectrum2D,
    edges_f2: np.ndarray,
    edges_f1: np.ndarray,
) -> np.ndarray:
    hist, _, _ = np.histogram2d(
        prepared.f1, prepared.f2, bins=(edges_f1, edges_f2), weights=prepared.weight
    )
    return hist


def _rotated_unit_coords(
    prep: PreparedSpectrum2D,
    range_f2: tuple[float, float],
    range_f1: tuple[float, float],
    rotate_deg: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Map ppm points to a unit square (stretch so both axes span [0, 1]) and rotate
    about its centre. Rotating so bin edges cross the 1H-13C correlation diagonal
    obliquely reduces the chance that a small shift moves a peak into another bin
    (Bodis et al., Talanta 79 (2009) 1379, who rotate HSQC spectra by 45 degrees)."""
    lo2, hi2 = sorted(range_f2)
    lo1, hi1 = sorted(range_f1)
    u = (prep.f2 - lo2) / (hi2 - lo2)
    v = (prep.f1 - lo1) / (hi1 - lo1)
    if rotate_deg == 0.0:
        return u, v
    theta = math.radians(rotate_deg)
    cos_t, sin_t = math.cos(theta), math.sin(theta)
    cu, cv = u - 0.5, v - 0.5
    return cu * cos_t - cv * sin_t + 0.5, cu * sin_t + cv * cos_t + 0.5


def _rotated_bbox(rotate_deg: float) -> tuple[float, float]:
    """Bounding-box half-extent of the unit square after rotation about its centre."""
    if rotate_deg == 0.0:
        return 0.0, 1.0
    theta = math.radians(rotate_deg)
    corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    xs, ys = [], []
    for u, v in corners:
        cu, cv = u - 0.5, v - 0.5
        xs.append(cu * math.cos(theta) - cv * math.sin(theta) + 0.5)
        ys.append(cu * math.sin(theta) + cv * math.cos(theta) + 0.5)
    return min(xs + ys), max(xs + ys)


def hsqc_similarity(
    spectrum_x: Spectrum2D,
    spectrum_y: Spectrum2D,
    min_bin_width_f2: float = 0.1,
    min_bin_width_f1: float = 1.0,
    range_f2: tuple[float, float] | None = None,
    range_f1: tuple[float, float] | None = None,
    norm_x: float = 1.0,
    norm_y: float = 1.0,
    baseline: str = "clip",
    rotate_deg: float = 0.0,
    smooth_f2: float = 0.0,
    smooth_f1: float = 0.0,
) -> dict[str, object]:
    for name, value in (
        ("min_bin_width_f2", min_bin_width_f2), ("min_bin_width_f1", min_bin_width_f1),
        ("norm_x", norm_x), ("norm_y", norm_y),
    ):
        _require_finite(name, value)
    _require_finite("smooth_f2", smooth_f2, allow_zero=True)
    _require_finite("smooth_f1", smooth_f1, allow_zero=True)
    if not math.isfinite(rotate_deg):
        raise ValueError("rotate_deg must be finite")
    range_f2 = _overlap_range(spectrum_x.ppm_f2, spectrum_y.ppm_f2, range_f2, "F2")
    range_f1 = _overlap_range(spectrum_x.ppm_f1, spectrum_y.ppm_f1, range_f1, "F1")
    _require_finite("range_f2 width", range_f2[1] - range_f2[0])
    _require_finite("range_f1 width", range_f1[1] - range_f1[0])

    prep_x = prepare_spectrum_2d(
        spectrum_x, range_f2, range_f1, baseline=baseline, smooth_f2=smooth_f2, smooth_f1=smooth_f1
    )
    prep_y = prepare_spectrum_2d(
        spectrum_y, range_f2, range_f1, baseline=baseline, smooth_f2=smooth_f2, smooth_f1=smooth_f1
    )
    total_x = float(prep_x.weight.sum())
    total_y = float(prep_y.weight.sum())
    if total_x <= 0 or total_y <= 0:
        raise ValueError("Both spectra must have positive integrated intensity after preprocessing")
    wx = prep_x.weight * (norm_x / total_x)
    wy = prep_y.weight * (norm_y / total_y)

    # Map both spectra to the same (optionally rotated) unit-square frame and bin there.
    ux, vx = _rotated_unit_coords(prep_x, range_f2, range_f1, rotate_deg)
    uy, vy = _rotated_unit_coords(prep_y, range_f2, range_f1, rotate_deg)
    # A zero-weight point adds exactly 0.0 to its bin, so dropping it leaves every
    # histogram bit-identical while the n-grid loop below stops re-binning empty points
    # (the whole grid for stick spectra, the clipped half for real data).
    keep_x, keep_y = wx != 0, wy != 0
    ux, vx, wx = ux[keep_x], vx[keep_x], wx[keep_x]
    uy, vy, wy = uy[keep_y], vy[keep_y], wy[keep_y]
    box_lo, box_hi = _rotated_bbox(rotate_deg)

    lo2, hi2 = sorted(range_f2)
    lo1, hi1 = sorted(range_f1)
    max_n = min(
        max(1, int(math.floor((hi2 - lo2) / min_bin_width_f2))),
        max(1, int(math.floor((hi1 - lo1) / min_bin_width_f1))),
    )

    si = np.empty(max_n, dtype=np.float64)
    for n in range(1, max_n + 1):
        edges = np.linspace(box_lo, box_hi, n + 1)
        bx, _, _ = np.histogram2d(vx, ux, bins=(edges, edges), weights=wx)
        by, _, _ = np.histogram2d(vy, uy, bins=(edges, edges), weights=wy)
        overlap = float(np.minimum(bx, by).sum())
        denominator = norm_x + norm_y - overlap
        value = overlap / denominator if denominator > 0 else 0.0
        si[n - 1] = min(1.0, max(0.0, value))
    si_star = np.clip(upper_envelope(si), 0.0, 1.0)

    return {
        "method": "bin",
        "similarity": float(np.mean(si_star)),
        "n_grids": int(max_n),
        "range_f2": [float(lo2), float(hi2)],
        "range_f1": [float(lo1), float(hi1)],
        "min_bin_width_f2": float(min_bin_width_f2),
        "min_bin_width_f1": float(min_bin_width_f1),
        "rotate_deg": float(rotate_deg),
        "smooth_f2": float(smooth_f2),
        "smooth_f1": float(smooth_f1),
        "si": si.tolist(),
        "si_star": si_star.tolist(),
        "source_x": str(spectrum_x.source),
        "source_y": str(spectrum_y.source),
    }


def _overlap_range(
    axis_x: np.ndarray,
    axis_y: np.ndarray,
    supplied: tuple[float, float] | None,
    label: str,
) -> tuple[float, float]:
    if supplied is not None:
        lo, hi = sorted(supplied)
    else:
        lo = max(float(np.min(axis_x)), float(np.min(axis_y)))
        hi = min(float(np.max(axis_x)), float(np.max(axis_y)))
    if hi <= lo:
        raise ValueError(f"The two spectra do not have an overlapping ppm range in {label}")
    return lo, hi


def save_similarity_plot_2d(
    result: dict[str, object],
    spectrum_x: Spectrum2D,
    spectrum_y: Spectrum2D,
    output: str | Path | None = None,
    baseline: str = "clip",
    contour_levels: int = 12,
    show: bool = False,
) -> Path | None:
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError(
            "Plotting requires matplotlib. Install it with: python3 -m pip install matplotlib"
        ) from exc

    range_f2 = (float(result["range_f2"][0]), float(result["range_f2"][1]))
    range_f1 = (float(result["range_f1"][0]), float(result["range_f1"][1]))
    si = np.asarray(result["si"], dtype=np.float64)
    si_star = np.asarray(result["si_star"], dtype=np.float64)
    grids = np.arange(1, si.size + 1)

    fig, axes = plt.subplots(1, 3, figsize=(15, 5), constrained_layout=True)
    for ax, spectrum, title in (
        (axes[0], spectrum_x, "spectrum x"),
        (axes[1], spectrum_y, "spectrum y"),
    ):
        _contour_window(ax, spectrum, range_f2, range_f1, baseline, contour_levels)
        ax.set_title(title)
        ax.set_xlabel("F2 ppm")
        ax.set_ylabel("F1 ppm")
        ax.invert_xaxis()
        ax.invert_yaxis()

    axes[2].plot(grids, si, label="SI_n", linewidth=1.0, alpha=0.7)
    axes[2].plot(grids, si_star, label="SI*_n envelope", linewidth=2.0)
    axes[2].set_xlabel("bins per dimension")
    axes[2].set_ylabel("similarity index")
    axes[2].set_ylim(-0.02, 1.02)
    axes[2].legend(loc="best")
    axes[2].grid(True, linewidth=0.4, alpha=0.4)
    axes[2].set_title(f"similarity = {float(result['similarity']):.4f}")

    saved_path = None
    if output is not None:
        saved_path = Path(output).expanduser().resolve()
        fig.savefig(saved_path, dpi=200)
    if show:
        plt.show()
    plt.close(fig)
    return saved_path


def _contour_window(ax, spectrum, range_f2, range_f1, baseline, contour_levels) -> None:
    ppm_f2, ppm_f1, sub = _baselined_window(spectrum, range_f2, range_f1, baseline)
    peak = float(sub.max())
    if peak <= 0:
        return
    levels = np.linspace(peak * 0.05, peak, contour_levels)
    ax.contour(ppm_f2, ppm_f1, sub, levels=levels, linewidths=0.6)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Calculate the Bodis/Ross/Pretsch bin-method similarity of two Bruker 2D HSQC spectra."
    )
    parser.add_argument("spectrum_x", help="Bruker experiment directory, pdata directory, or 2rr file")
    parser.add_argument("spectrum_y", help="Bruker experiment directory, pdata directory, or 2rr file")
    parser.add_argument("--procno", type=int, default=None, help="Processed spectrum number under pdata")
    parser.add_argument("--min-bin-width-f2", type=float, default=0.1, help="Smallest F2 bin width in ppm")
    parser.add_argument("--min-bin-width-f1", type=float, default=1.0, help="Smallest F1 bin width in ppm")
    parser.add_argument("--f2-min", type=float, default=None, help="Lower F2 ppm limit")
    parser.add_argument("--f2-max", type=float, default=None, help="Upper F2 ppm limit")
    parser.add_argument("--f1-min", type=float, default=None, help="Lower F1 ppm limit")
    parser.add_argument("--f1-max", type=float, default=None, help="Upper F1 ppm limit")
    parser.add_argument("--norm-x", type=float, default=1.0, help="Target integral for first spectrum")
    parser.add_argument("--norm-y", type=float, default=1.0, help="Target integral for second spectrum")
    parser.add_argument(
        "--rotate",
        type=float,
        default=0.0,
        help="Rotate the binning grid by this angle in degrees (Bodis 2009 uses 45 for 1H-13C HSQC)",
    )
    parser.add_argument(
        "--smooth-f2", type=float, default=0.0, help="Gaussian shift-tolerance sigma along F2 in ppm"
    )
    parser.add_argument(
        "--smooth-f1", type=float, default=0.0, help="Gaussian shift-tolerance sigma along F1 in ppm"
    )
    parser.add_argument(
        "--baseline",
        choices=["clip", "abs", "shift", "none"],
        default="clip",
        help="Negative intensity handling before integration",
    )
    parser.add_argument(
        "--plot",
        nargs="?",
        const="hsqc_similarity.png",
        default=None,
        help="Save a PNG graph. Optional path defaults to hsqc_similarity.png",
    )
    parser.add_argument("--show", action="store_true", help="Display the graph interactively")
    parser.add_argument("--json", action="store_true", help="Print full result as JSON")
    return parser


def _paired_range(
    lo: float | None, hi: float | None, name: str
) -> tuple[float, float] | None:
    if lo is None and hi is None:
        return None
    if lo is None or hi is None:
        raise SystemExit(f"--{name}-min and --{name}-max must be supplied together")
    return (lo, hi)


@_cli_errors
def main(argv: Iterable[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    range_f2 = _paired_range(args.f2_min, args.f2_max, "f2")
    range_f1 = _paired_range(args.f1_min, args.f1_max, "f1")

    spectrum_x = read_bruker_2d(args.spectrum_x, procno=args.procno)
    spectrum_y = read_bruker_2d(args.spectrum_y, procno=args.procno)
    result = hsqc_similarity(
        spectrum_x,
        spectrum_y,
        min_bin_width_f2=args.min_bin_width_f2,
        min_bin_width_f1=args.min_bin_width_f1,
        range_f2=range_f2,
        range_f1=range_f1,
        norm_x=args.norm_x,
        norm_y=args.norm_y,
        baseline=args.baseline,
        rotate_deg=args.rotate,
        smooth_f2=args.smooth_f2,
        smooth_f1=args.smooth_f1,
    )
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(f"similarity: {result['similarity']:.6f}")
        print(f"grids: {result['n_grids']}")
        print(
            f"F2 range: {result['range_f2'][0]:.6g}..{result['range_f2'][1]:.6g}  "
            f"F1 range: {result['range_f1'][0]:.6g}..{result['range_f1'][1]:.6g}"
        )
        print(f"x: {result['source_x']}")
        print(f"y: {result['source_y']}")
    if args.plot is not None or args.show:
        saved_path = save_similarity_plot_2d(
            result,
            spectrum_x,
            spectrum_y,
            output=args.plot,
            baseline=args.baseline,
            show=args.show,
        )
        if saved_path is not None:
            print(f"plot: {saved_path}", file=sys.stderr if args.json else sys.stdout)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
