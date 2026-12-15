#!/usr/bin/env python3
"""Publication-style plots of DEM wind forcing and particle mass flux.

Requires Python >= 3.8, NumPy >= 1.23 and Matplotlib >= 3.6.
No pandas or LaTeX is needed.

Examples
--------
python plots/plot_wind_flux.py runs/mono200_sine
python plots/plot_wind_flux.py runs/mono200_sine --time-range 15 20
python plots/plot_wind_flux.py runs/mono200_sine runs/poly200_sine
python plots/plot_wind_flux.py runs/mono200_sine --wind-height 0.01
python plots/plot_wind_flux.py runs/mono200_sine --layout overlay

The default panel uses the simulated reference speed for pressure-driven comparisons.
With --wind-height Z, it shows U(Z,t), interpolated vertically from the saved
profiles. Flux samples are plotted at their native output times without extra
smoothing, decimation, normalization, or clipping of negative flux values.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MaxNLocator
import numpy as np


FLUX_DEFINITIONS = {
    "Q_salt_fixed": "horizontal mass flux of mobile particle centers above the fixed post-settling cutoff",
    "Q_above_h0": "horizontal mass flux of mobile particle centers above the dynamic bed height",
    "Q_all": "horizontal mass flux of all mobile particles",
}
# Original blue/orange publication palette, assigned in case order.
COLORS = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")
WIND_COLOR = "#30343B"
INK_COLOR = "#000000"
SPINE_COLOR = "#000000"
STAGE_COLOR = "#EEF1F4"
LINESTYLES = ("-", "--", "-.", ":")


def read_columns(path: Path, columns: list[str]) -> tuple[dict[str, np.ndarray], str]:
    """Reject invalid/overlapping output rather than silently repairing it."""
    data = {name: [] for name in columns}
    snapshot = path.read_bytes()
    with io.StringIO(snapshot.decode("utf-8-sig"), newline="") as stream:
        reader = csv.DictReader(stream)
        missing = set(columns) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for line, row in enumerate(reader, 2):
            try:
                values = [float(row[name]) for name in columns]
                if not np.isfinite(values).all():
                    raise ValueError("nonfinite value")
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{path}:{line}: invalid/incomplete row; check the output") from exc
            for name, value in zip(columns, values):
                data[name].append(value)
    if not data[columns[0]]:
        raise ValueError(f"{path}: no data rows")
    return ({name: np.asarray(values, dtype=float) for name, values in data.items()},
            hashlib.sha256(snapshot).hexdigest())


def profile_series(path: Path, height: float) -> tuple[np.ndarray, np.ndarray, str]:
    """Interpolate within each saved vertical profile; never extrapolate."""
    times, speeds = [], []
    z, u = [], []
    current_time = None

    def finish_profile() -> None:
        if current_time is None:
            return
        heights = np.asarray(z)
        if not np.isfinite(heights).all() or not np.isfinite(u).all():
            raise ValueError(f"{path}: nonfinite profile")
        if np.any(np.diff(heights) <= 0):
            raise ValueError(f"{path}: heights must increase within each profile")
        if not heights[0] <= height <= heights[-1]:
            raise ValueError(f"Requested z={height:g} m is outside saved profile centers")
        times.append(current_time)
        speeds.append(float(np.interp(height, heights, u)))

    snapshot = path.read_bytes()
    with io.StringIO(snapshot.decode("utf-8-sig"), newline="") as stream:
        reader = csv.DictReader(stream)
        if not {"time", "z", "U"}.issubset(reader.fieldnames or []):
            raise ValueError(f"{path}: missing time, z or U")
        for row in reader:
            t = float(row["time"])
            if not np.isfinite(t):
                raise ValueError(f"{path}: nonfinite profile time")
            if current_time is not None and t != current_time:
                finish_profile()
                if t <= current_time:
                    raise ValueError(f"{path}: duplicate/rolled-back profile times")
                z, u = [], []
            current_time = t
            z.append(float(row["z"]))
            u.append(float(row["U"]))
    finish_profile()
    if not times:
        raise ValueError(f"{path}: no profiles")
    return np.asarray(times), np.asarray(speeds), hashlib.sha256(snapshot).hexdigest()


def default_label(config: dict, folder: Path) -> str:
    preset = config.get("grain_preset", "")
    diameter_um = float(config.get("dm", 0.0)) * 1e6
    if preset.startswith("mono"):
        return f"Monodisperse ({diameter_um:g} " + r"$\mu$m)"
    if preset.startswith("poly"):
        return f"Polydisperse (mean {diameter_um:g} " + r"$\mu$m)"
    return folder.name


def prescribed(time: np.ndarray, config: dict) -> np.ndarray:
    driver = config.get("periodic", {})
    base = float(config["ustar"])
    amplitude = float(driver.get("amplitude", 0.0))
    period = float(driver.get("period", 1.0))
    start = float(driver.get("start", 0.0))
    if not np.isfinite([base, amplitude, period, start]).all() or not (
        base > amplitude >= 0 and period > 0 and start >= 0
    ):
        raise ValueError("Invalid prescribed forcing in config.json")
    return base + amplitude * np.sin(2 * np.pi * np.maximum(time - start, 0) / period)


def load_case(folder: Path, flux: str, height: float | None) -> dict:
    folder = folder.expanduser().resolve()
    if (folder/'INVALID_CASE.json').exists():
        raise ValueError(f'INVALID CASE: top contact in {folder}')
    config_snapshot = (folder / "config.json").read_bytes()
    config = json.loads(config_snapshot.decode("utf-8-sig"))
    columns = ["step", "time", "window_s", flux, "ustar_applied", "ustar_command", "wind_time"]
    if "upper" in config: columns.append("air_U_ref")
    if config.get("wind_driver") == "pressure": columns.append("air_pressure_U")
    data, transport_hash = read_columns(folder / "transport.csv", columns)
    if np.any(np.diff(data["step"]) <= 0) or np.any(np.diff(data["time"]) <= 0):
        raise ValueError(f"{folder}: duplicate/rolled-back steps or times")
    if np.any(data["step"] != np.floor(data["step"])) or np.any(data["window_s"] <= 0):
        raise ValueError(f"{folder}: invalid steps or averaging windows")
    if "dt" in config and not np.allclose(data["time"], data["step"] * config["dt"], atol=1e-8, rtol=0):
        raise ValueError(f"{folder}: time does not match step * dt")
    if "output_steps" in config and np.any(np.diff(data["step"]) != config["output_steps"]):
        raise ValueError(f"{folder}: missing output windows")
    if np.any(data["wind_time"] > data["time"] + 1e-9):
        raise ValueError(f"{folder}: wind update lies in the future")
    error = max(
        float(np.max(np.abs(data["ustar_command"] - prescribed(data["time"], config)))),
        float(np.max(np.abs(data["ustar_applied"] - prescribed(data["wind_time"], config)))),
    )
    if config.get("wind_driver") == "pressure":
        g = config["periodic"]
        u = g["pressure_amplitude"] * np.sin(2*np.pi*np.maximum(data["time"]-g["start"],0)/g["period"])
        error = max(error, float(np.max(np.abs(data["air_pressure_U"]-u))))
    if error > 1e-8:
        raise ValueError(f"{folder}: prescribed/applied forcing mismatch ({error:.3g} m/s)")
    wind_t, wind_y = data["time"], data["ustar_applied"]
    profile_hash = None
    if height is not None:
        wind_t, wind_y, profile_hash = profile_series(folder / "transport_profiles.csv", height)
    return dict(folder=folder, config=config, data=data, wind_t=wind_t, wind_y=wind_y,
                label=default_label(config, folder), forcing_error=error,
                transport_hash=transport_hash, profile_hash=profile_hash,
                config_hash=hashlib.sha256(config_snapshot).hexdigest())


def publication_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 9,
        "axes.labelsize": 9,
        "axes.linewidth": 0.7,
        "text.color": INK_COLOR,
        "axes.labelcolor": INK_COLOR,
        "axes.edgecolor": SPINE_COLOR,
        "xtick.color": INK_COLOR,
        "ytick.color": INK_COLOR,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.minor.width": 0.5,
        "ytick.minor.width": 0.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "path.simplify": False,
        "savefig.facecolor": "white",
    })


def padded_limits(values: list[np.ndarray], zero: bool = False) -> tuple[float, float]:
    low = min(float(np.min(v)) for v in values)
    high = max(float(np.max(v)) for v in values)
    if zero:
        low, high = min(0.0, low), max(0.0, high)
    span = high - low
    pad = 0.08 * span if span else max(abs(high) * 0.08, 1e-3)
    return low - pad, high + pad


def make_figure(cases: list[dict], args: argparse.Namespace) -> tuple[plt.Figure, tuple]:
    publication_style()
    # Exact physical size: 180 mm wide by default; no tight-bbox resizing.
    overlay = args.layout == "overlay"
    if overlay:
        fig, ax_q = plt.subplots(figsize=(args.width_mm / 25.4, args.width_mm * 0.50 / 25.4),
                                 layout="constrained")
        ax_w = ax_q.twinx()
        axes = (ax_w, ax_q)
        ax_q.set_zorder(ax_w.get_zorder() + 1)
        ax_q.patch.set_visible(False)
    else:
        fig, axes = plt.subplots(2, 1, sharex=True,
            figsize=(args.width_mm / 25.4, args.width_mm * 0.66 / 25.4),
            gridspec_kw={"height_ratios": [1, 1.65]}, layout="constrained")
        ax_w, ax_q = axes
    xmin, xmax = args.time_range or (0.0, max(c["data"]["time"][-1] for c in cases))
    wind_values, flux_values = [], []
    shared_wind = all(
        np.array_equal(cases[0]["wind_t"], c["wind_t"]) and
        np.allclose(cases[0]["wind_y"], c["wind_y"], atol=1e-10, rtol=0)
        for c in cases[1:]
    )
    for i, case in enumerate(cases):
        data = case["data"]
        mask = (data["time"] >= xmin) & (data["time"] <= xmax)
        wm = (case["wind_t"] >= xmin) & (case["wind_t"] <= xmax)
        if not mask.any() or not wm.any():
            raise ValueError(f"{case['folder']}: no wind/flux samples in requested time range")
        color, ls = COLORS[i % len(COLORS)], LINESTYLES[i % len(LINESTYLES)]
        q = data[args.flux][mask] * 1e3
        ax_q.plot(data["time"][mask], q, color=color, ls=ls, lw=0.75, label=case["label"])
        flux_values.append(q)
        wind_values.append(case["wind_y"][wm])
        if not shared_wind or i == 0:
            label = ("Reference wind speed" if args.use_ref else "Friction velocity") if shared_wind and args.wind_height is None else case["label"]
            if overlay and args.wind_height is not None and shared_wind:
                label = f"Wind speed (z = {args.wind_height * 1e3:g} mm)"
            ax_w.plot(case["wind_t"][wm], case["wind_y"][wm],
                      color=WIND_COLOR if shared_wind else color,
                      ls=(0, (5, 3)) if overlay and shared_wind else "-" if shared_wind else ls,
                      lw=0.95 if overlay else 1.0, alpha=0.85 if overlay else 1.0, label=label)
        if args.show_prescribed and (not shared_wind or i == 0):
            ax_w.plot(data["time"][mask], data["ustar_command"][mask],
                      color=COLORS[1] if shared_wind else color, lw=0.8, ls=(0, (3, 2)),
                      label="Prescribed forcing" if shared_wind else case["label"] + " (prescribed)")

    # Mark a common onset only; do not assume forcing is shared between cases.
    starts = [c["config"].get("periodic", {}).get("start", 0) for c in cases]
    periodic = [c["config"].get("wind_driver")=="pressure" or c["config"].get("periodic", {}).get("amplitude", 0) > 0 for c in cases]
    if all(periodic) and len(set(starts)) == 1:
        start = starts[0]
        for ax in ((ax_w,) if overlay else axes):
            if xmin < start:
                ax.axvspan(xmin, min(start, xmax), color=STAGE_COLOR, zorder=-5)
            if xmin < start < xmax:
                ax.axvline(start, color="0.45", ls=(0, (4, 3)), lw=0.75, zorder=-4)
        if xmin < start < xmax and not overlay:
            for x, text in [((xmin + start) / 2, "Constant forcing"),
                            ((start + xmax) / 2, "Periodic forcing")]:
                ax_w.text(x, 1.035, text, transform=ax_w.get_xaxis_transform(),
                          ha="center", va="bottom", fontsize=8, color="0.35")

    for ax, tag in zip(axes, ["(a)", "(b)"]):
        ax.set_xlim(xmin, xmax)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=8))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.xaxis.set_minor_locator(AutoMinorLocator(2))
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        ax.tick_params(which="major", length=3.5)
        ax.tick_params(which="minor", length=2)
        if not overlay:
            ax.text(0.012, 0.94, tag, transform=ax.transAxes, va="top", fontsize=10,
                    fontweight="bold", bbox={"facecolor": "white", "edgecolor": "none", "pad": 1})
    ax_w.set_ylim(*padded_limits(wind_values))
    ax_q.set_ylim(*padded_limits(flux_values, zero=True))
    if args.use_ref:
        ax_w.set_ylabel(r"Wind speed, $U_{\rm ref}$ (m s$^{-1}$)")
    elif args.wind_height is None:
        ax_w.set_ylabel("Friction velocity, " + r"$u_*$ (m s$^{-1}$)")
    else:
        ax_w.set_ylabel("Wind speed, " + r"$U$ (m s$^{-1}$)")
        if not overlay:
            ax_w.text(0.985, 0.94, f"z = {args.wind_height * 1e3:g} mm",
                      transform=ax_w.transAxes, ha="right", va="top", fontsize=8)
    ax_q.set_ylabel("Mass flux, " + r"$Q$ ($10^{-3}$ kg m$^{-1}$ s$^{-1}$)")
    ax_q.set_xlabel("Time, " + r"$t$ (s)")
    ax_q.grid(axis="y", color="0.90", lw=0.5)
    ax_q.set_axisbelow(True)
    if overlay:
        q_color = color if len(cases) == 1 else INK_COLOR
        ax_q.tick_params(axis="y", which="both", colors=q_color, right=False)
        ax_q.yaxis.label.set_color(q_color)
        ax_q.spines["left"].set_color(q_color)
        ax_q.spines["right"].set_visible(False)
        ax_w.tick_params(axis="y", which="both", colors=WIND_COLOR, left=False, right=True)
        ax_w.yaxis.label.set_color(WIND_COLOR)
        ax_w.spines["right"].set_color(WIND_COLOR)
        ax_w.spines["left"].set_visible(False)
        q_handles, q_labels = ax_q.get_legend_handles_labels()
        w_handles, w_labels = ax_w.get_legend_handles_labels()
        ax_q.legend(q_handles + w_handles, q_labels + w_labels, loc="lower center",
                    bbox_to_anchor=(0.5, 1.025), ncol=min(3, len(q_handles + w_handles)),
                    borderaxespad=0)
    else:
        ax_q.legend(loc="lower right", bbox_to_anchor=(1.0, 1.015),
                    borderaxespad=0, ncol=min(2, len(cases)))
        if args.show_prescribed or (not shared_wind and len(cases) > 1):
            ax_w.legend(loc="upper right", ncol=min(2, len(cases) + 1))
    return fig, (xmin, xmax)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cases", type=Path, nargs="+", help="Case directories containing config.json and transport.csv")
    parser.add_argument("--labels", nargs="+", help="English legend labels, one per case")
    parser.add_argument("--flux", choices=FLUX_DEFINITIONS, default="Q_salt_fixed")
    parser.add_argument("--layout", choices=["panels", "overlay"], default="panels",
                        help="Stacked panels (default) or one plot with left flux / right wind axes")
    parser.add_argument("--wind-height", type=float, help="Plot local U at a fixed z (m) instead of friction velocity")
    parser.add_argument("--show-prescribed", action="store_true", help="Overlay prescribed friction velocity")
    parser.add_argument("--time-range", type=float, nargs=2, metavar=("START", "END"))
    parser.add_argument("--outdir", type=Path, help="Default: first case directory / figures")
    parser.add_argument("--stem", help="Output filename without extension")
    parser.add_argument("--formats", nargs="+", choices=["pdf", "svg", "png", "tiff"], default=["pdf", "svg", "png"])
    parser.add_argument("--dpi", type=int, default=600)
    parser.add_argument("--width-mm", type=float, default=180.0)
    args = parser.parse_args()
    if args.labels and len(args.labels) != len(args.cases):
        parser.error("--labels must contain one label per case")
    if args.time_range and (not np.isfinite(args.time_range).all() or args.time_range[0] < 0 or args.time_range[1] <= args.time_range[0]):
        parser.error("--time-range requires finite 0 <= START < END")
    if args.wind_height is not None and (not np.isfinite(args.wind_height) or args.wind_height < 0):
        parser.error("--wind-height must be finite and nonnegative")
    if args.wind_height is not None and args.show_prescribed:
        parser.error("--show-prescribed cannot be combined with --wind-height (different physical quantities)")
    if not np.isfinite(args.width_mm) or args.width_mm < 120 or args.dpi < 150:
        parser.error("Use width >= 120 mm and dpi >= 150")
    if args.stem and (Path(args.stem).name != args.stem or args.stem in (".", "..")):
        parser.error("--stem must be a filename, not a path")

    cases = [load_case(folder, args.flux, args.wind_height) for folder in args.cases]
    args.use_ref = args.wind_height is None and any(c["config"].get("wind_driver")=="pressure" for c in cases)
    if args.use_ref:
        if args.show_prescribed: parser.error("Use --show-prescribed only for top-stress cases. Pressure panels show actual reference speed.")
        if any("air_U_ref" not in c["data"] for c in cases): parser.error("Specify --wind-height to compare with a pre-V6.3 case.")
        if len({c["config"]["upper"]["ref_height_m"] for c in cases})>1: parser.error("Reference offsets differ. Use --wind-height.")
        for case in cases: case["wind_y"] = case["data"]["air_U_ref"]
    if args.labels:
        for case, label in zip(cases, args.labels):
            case["label"] = label
    # Distinguish directories if two cases would otherwise have identical labels.
    labels = [case["label"] for case in cases]
    for case in cases:
        if labels.count(case["label"]) > 1:
            case["label"] += f" [{case['folder'].name}]"
    fig, time_range = make_figure(cases, args)
    outdir = (args.outdir or cases[0]["folder"] / "figures").expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    stem = args.stem or ((cases[0]["folder"].name if len(cases) == 1 else "comparison") + "_wind_flux")
    if args.layout == "overlay" and args.stem is None:
        stem += "_overlay"
    base = outdir / stem
    for suffix in dict.fromkeys(args.formats):
        path = Path(str(base) + "." + suffix)
        options = {"pil_kwargs": {"compression": "tiff_lzw"}} if suffix == "tiff" else {}
        fig.savefig(path, dpi=args.dpi, **options)
        print(f"Saved: {path}")
    plt.close(fig)
    metadata = dict(flux_column=args.flux, flux_definition=FLUX_DEFINITIONS[args.flux],
        flux_units="kg m^-1 s^-1; figure values multiplied by 1000",
        wind_quantity="simulated reference speed" if args.use_ref else "applied friction velocity" if args.wind_height is None else "local horizontal mean wind speed",
        fixed_wind_height_m=args.wind_height, time_range_s=list(time_range), smoothing="none",
        palette="original blue / vermilion / charcoal", layout=args.layout,
        decimation="none", width_mm=args.width_mm, raster_dpi=args.dpi,
        cases=[dict(directory=str(c["folder"]),wind_driver=c["config"].get("wind_driver","stress"),
                    reference_z_m=c["config"].get("upper",{}).get("z_ref_m"),label=c["label"],rows=len(c["data"]["time"]),
                    first_time_s=float(c["data"]["time"][0]),last_time_s=float(c["data"]["time"][-1]),
                    native_window_s=float(np.median(c["data"]["window_s"])),
                    forcing_max_abs_error_m_s=c["forcing_error"],
                    completed_transport=bool(c["data"]["time"][-1] >= c["config"].get("transport_seconds", float("inf")) - 1e-9),
                    transport_sha256=c["transport_hash"],
                    profiles_sha256=c["profile_hash"], config_sha256=c["config_hash"]) for c in cases])
    Path(str(base) + "_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    wind_caption = "Simulated air speed at the fixed reference probe" if args.use_ref else "Applied external friction velocity" if args.wind_height is None else f"Horizontal mean wind speed at z = {args.wind_height:g} m"
    caption = (f"(a) {wind_caption} and (b) {FLUX_DEFINITIONS[args.flux]} as functions of time. "
               "Flux values are averages over the native output windows; no additional temporal smoothing or decimation is applied. "
               "Where a common forcing onset lies within the displayed range, shading denotes the initial constant-forcing stage and the dashed vertical line denotes the onset of periodic forcing. "
               "The fixed-height flux definition does not identify saltation from individual trajectories."
               if args.flux == "Q_salt_fixed" else
               f"(a) {wind_caption} and (b) {FLUX_DEFINITIONS[args.flux]} as functions of time. No additional temporal smoothing or decimation is applied.")
    if args.layout == "overlay":
        caption = (f"Time series of {FLUX_DEFINITIONS[args.flux]} (left axis, solid curve) and "
                   f"{wind_caption.lower()} (right axis). Flux values are averages over the native output windows; "
                   "no additional temporal smoothing or decimation is applied. "
                   "The two vertical axes have different physical units and scales.")
    Path(str(base) + "_caption.txt").write_text(caption + "\n", encoding="utf-8")
    print(f"Flux: {args.flux}; native samples; no additional smoothing.\nOutput directory: {outdir}")


if __name__ == "__main__":
    main()
