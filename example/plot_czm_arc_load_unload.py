"""Plot a completed local Q4/COH2D4 benchmark, including explicit failure evidence.

Example (explicit workspace-local output):
  python example/plot_czm_arc_load_unload.py --data-dir .codex-build/czm_arc_load_unload

All recorded points are retained in their recorded order. Traction is reconstructed
from the recorded normal opening and damage, not read as a solver traction output. The
independent analytical reference is evaluated here from the recorded parameters.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform
import tomllib
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


PHASES = {
    "loading": ("Loading", "#0072B2", "o", "-"),
    "unloading": ("Unloading", "#D55E00", "s", "--"),
    "reload_within_peak": ("Reload within peak", "#009E73", "^", "-."),
    "reload_beyond_peak": ("Reload beyond peak", "#000000", "D", ":"),
}


def table(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"Empty source table: {path}")
    return rows


def numbers(rows, key):
    values = np.array([float(row[key]) for row in rows])
    if not np.isfinite(values).all():
        raise ValueError(f"Nonfinite values in {key}; no filtering is performed")
    return values


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path,
                        default=Path(__file__).resolve().parents[1] / "output" / "czm_arc_load_unload")
    args = parser.parse_args()
    folder = args.data_dir.resolve(strict=True)
    names = ["configuration.toml", "run_status.toml", "endpoints.csv",
             "accepted_points.csv", "gp_history.csv"]
    sources = {name: folder / name for name in names}
    with sources["configuration.toml"].open("rb") as stream:
        config = tomllib.load(stream)
    with sources["run_status.toml"].open("rb") as stream:
        status = tomllib.load(stream)
    run_status = status["status"]
    if run_status not in {"PASS", "FAIL"}:
        raise ValueError("A completed PASS or explicit FAIL run is required")
    if config["status"] != run_status:
        raise ValueError("Configuration and run status disagree")
    failed = run_status == "FAIL"
    if failed:
        sources["failed_target.toml"] = folder / "failed_target.toml"
        with sources["failed_target.toml"].open("rb") as stream:
            failed_target = tomllib.load(stream)
    if config["viscosity"] or config["continuation_is_physical_time"]:
        raise ValueError("This plot requires the inviscid, dimensionless-continuation benchmark")
    points = table(sources["accepted_points.csv"])
    endpoints = table(sources["endpoints.csv"])
    histories = table(sources["gp_history.csv"])
    phase = np.array([row["phase"] for row in points])
    if not set(phase) <= set(PHASES):
        raise ValueError(f"Unexpected phases: {set(phase)}")
    point_ids = numbers(points, "point").astype(int)
    if not np.array_equal(point_ids, np.arange(1, len(points) + 1)):
        raise ValueError("Recorded point sequence is incomplete or unordered")
    if any(row["published"] not in {"true", "false"} for row in points):
        raise ValueError("Invalid publication flag")
    published = np.array([row["published"] == "true" for row in points])
    if not np.array_equal(published, [row["kind"] == "endpoint" for row in points]):
        raise ValueError("Publication flag and point kind disagree")
    gap = numbers(points, "opening_czm")
    opening = numbers(points, "opening_nd")
    force = numbers(points, "total_force_nd")
    damage = numbers(points, "damage_max")
    d0, dc = config["delta0_czm"], config["deltac_czm"]
    kn, scale = config["Kn_czm"], config["gap_scale_L_over_delta_czm"]
    p0 = config["damage_initiation_force_nd"]
    if not 0 < d0 < dc or not p0 > 0 or not kn > 0:
        raise ValueError("Invalid bilinear model reference parameters")
    x, y = gap / d0, force / p0
    peak_gap = np.maximum.accumulate(gap)
    reference_damage = np.zeros_like(gap)
    softening = (peak_gap > d0) & (peak_gap < dc)
    reference_damage[softening] = dc * (peak_gap[softening] - d0) / (peak_gap[softening] * (dc - d0))
    reference_damage[peak_gap >= dc] = 1.0
    reference_force = (config["bulk_condensed_stiffness_nd"] +
                       config["width_nd"] * (1 - reference_damage) * kn * scale) * opening / p0
    # Model1 normal traction, target interface: Tn=(1-Dvisc)*Kn*delta_n.
    # Normal external loading does not imply zero local tangential displacement.
    gp_by_point = {p: [] for p in point_ids}
    for row in histories:
        if int(row["element"]) == config["target_interface"]:
            gp_by_point[int(row["point"])].append(row)
    target_gps = sorted({int(row["gp"]) for row in histories
                         if int(row["element"]) == config["target_interface"]})
    if not target_gps:
        raise ValueError("Target-interface GP history is missing")
    traction = []
    for gp in target_gps:
        gp_damage = []
        for p in point_ids:
            matches = [row for row in gp_by_point[p] if int(row["gp"]) == gp]
            if len(matches) != 1:
                raise ValueError(f"Expected one history row at point={p}, gp={gp}")
            gp_damage.append(float(matches[0]["D_visc"]))
        gp_damage = np.array(gp_damage)
        if not np.isfinite(gp_damage).all():
            raise ValueError("Nonfinite target GP history")
        traction.append((1 - gp_damage) * gap / d0)
    # One curve per GP; coincident curves remain present, with no averaging.
    traction = np.array(traction)
    style = {"font.family": "DejaVu Sans", "font.size": 10,
             "axes.spines.top": False, "axes.spines.right": False,
             "axes.labelsize": 11, "axes.titlesize": 12,
             "legend.fontsize": 8, "pdf.fonttype": 42, "svg.fonttype": "none",
             "figure.facecolor": "white", "savefig.facecolor": "white"}
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 3, figsize=(13.2, 5.2))
        fig.subplots_adjust(left=.065, right=.985, bottom=.30, top=.79, wspace=.33)
        heading = (f"FAILED at target {failed_target['step']}; unloading not reached" if failed else
                   {"damage": "Damage force load–unload–reload: PASS",
                    "elastic": "Elastic force load–unload–reload: PASS"}[config["case"]])
        fig.suptitle(heading, y=.98, fontsize=16, color="#9C2F00" if failed else ".1")
        fig.text(.5, .925, "Locally clamped Q4/COH2D4 strip  |  rate independent  |  model1\n"
                 "Normal external loading  |  parallel collector restoring force", ha="center", fontsize=10,
                 va="top", linespacing=1.35)
        axes[0].plot(x, reference_force, color=".45", linewidth=2.7, linestyle=(0, (6, 3)),
                     label="Independent analytical path", zorder=1)
        envelope_x = np.unique(np.r_[np.linspace(0, max(x) * 1.03, 400), 1.0])
        envelope = np.where(envelope_x <= 1, envelope_x,
                            np.maximum(0, (dc / d0 - envelope_x) / (dc / d0 - 1)))
        axes[1].plot(envelope_x, envelope, color=".45", linestyle=(0, (6, 3)), linewidth=2.7,
                     label="Analytical bilinear envelope", zorder=1)
        axes[2].plot(point_ids, reference_damage, color=".45", linewidth=2.7,
                     linestyle=(0, (6, 3)), label="Independent analytical history", zorder=1)
        for phase_name, (label, color, marker, line) in PHASES.items():
            ids = np.flatnonzero(phase == phase_name)
            if not len(ids):
                continue
            # Include the immediate preceding accepted point to show phase transitions.
            draw_ids = np.r_[ids[0] - 1, ids] if ids[0] > 0 else ids
            options = dict(color=color, marker=marker, markersize=2.7,
                           linewidth=1.15, linestyle=line, markerfacecolor="white")
            axes[0].plot(x[draw_ids], y[draw_ids], label=label, **options)
            for gp_i, values in enumerate(traction):
                axes[1].plot(x[draw_ids], values[draw_ids],
                             label=label if gp_i == 0 else None, **options)
            axes[2].plot(point_ids[draw_ids], damage[draw_ids], label=label, **options)
        ex = numbers(endpoints, "opening_czm") / d0
        ey = numbers(endpoints, "total_force_nd") / p0
        for i, row in enumerate(endpoints):
            _, color, marker, _ = PHASES[row["phase"]]
            axes[0].scatter(ex[i], ey[i], edgecolors=color, facecolors=color,
                            marker=marker, s=32, linewidths=1.1, zorder=5)
        for phase_name, (_, color, marker, _) in PHASES.items():
            ids = np.flatnonzero((phase == phase_name) & published)
            axes[2].scatter(point_ids[ids], damage[ids], color=color, marker=marker, s=30, zorder=5)
            for values in traction:
                axes[1].scatter(x[ids], values[ids], color=color, marker=marker, s=30, zorder=5)
        axes[0].set(xlabel=r"Opening $\delta_n/\delta_0$", ylabel=r"Total force $P/P_0$",
                    title="(a) Force and opening")
        axes[1].set(xlabel=r"Opening $\delta_n/\delta_0$", ylabel=r"Traction $T_n/(K_n\delta_0)$",
                    title="(b) Local cohesive response")
        axes[2].set(xlabel="Recorded point index (not time)", ylabel="Maximum GP damage D",
                    title="(c) Irreversible damage")
        axes[0].text(.04, .96, "Filled: published force targets\nOpen: private arc continuation", transform=axes[0].transAxes,
                     va="top", fontsize=8)
        axes[1].text(.04, .96, "GP traction reconstructed from recorded state\nGrey: independent analytical envelope",
                     transform=axes[1].transAxes, va="top", fontsize=8)
        if failed:
            failure_ids = np.flatnonzero(numbers(points, "step") == failed_target["step"])
            axes[2].axvspan(point_ids[failure_ids[0]], point_ids[failure_ids[-1]], color="#D55E00", alpha=.07)
            axes[2].text(.04, .96, "Shaded: failed target, private state only\n"
                         f"Last published D = {damage[published][-1]:.4g}",
                         transform=axes[2].transAxes, va="top", fontsize=8)
        for ax in axes:
            ax.grid(alpha=.18, linewidth=.6)
            ax.set_xlim(left=0)
            ax.set_ylim(bottom=0)
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, .115),
                   ncols=5, frameon=False)
        fig.text(.065, .075, r"$P_0=k_0\delta_0/(L/\delta_{\rm czm})$; "
                 r"$k_0=k_{\rm bulk}+WK_n(L/\delta_{\rm czm})$. "
                 "All recorded points retained; open markers are private continuation.", fontsize=9)
        fig.text(.065, .042, "Analytical reference: stated local clamps, uniform normal opening, "
                 "and condensed tangential response.", fontsize=8.5, color=".3")
        fig.text(.065, .014, "This specimen is not a battery cycle or a limit-point demonstration; "
                 "normal external loading does not imply zero tangential displacement.", fontsize=8.5, color=".3")
        out = folder / "figures"
        out.mkdir(exist_ok=True)
        files = []
        for suffix in ("png", "svg", "pdf"):
            path = out / f"czm_arc_load_unload.{suffix}"
            fig.savefig(path, dpi=300)
            files.append(path)
        plt.close(fig)
    # Inspect delivered raster and vector structure without modifying source tables.
    with Image.open(files[0]) as im:
        im.verify()
    with Image.open(files[0]) as im:
        raster = {"pixels": list(im.size), "dpi": im.info["dpi"], "mode": im.mode}
    svg = ET.parse(files[1]).getroot()
    if not svg.findall(".//{http://www.w3.org/2000/svg}text"):
        raise ValueError("SVG does not contain editable text")
    manifest = {
        "description": "Three panels show all recorded force/opening points, target-GP traction reconstructed "
                       "from recorded damage and opening, and maximum GP damage versus recorded point index. "
                       "Filled markers are published endpoints; open markers are private arc continuation.",
        "run_status": run_status,
        "sources": {name: {"path": str(path), "sha256": sha256(path)} for name, path in sources.items()},
        "script_sha256": sha256(Path(__file__)), "git_head": config["git_head"],
        "normalization": {"delta0_czm": d0, "P0_nd": p0, "traction_ref_czm": kn * d0},
        "transformations": ["All recorded points retained in file order; no smoothing or interpolation of observations",
                            "Analytical path calculated independently from running maximum opening and recorded parameters",
                            "Target-interface scope only: GP traction = (1-D_visc)*K_n*opening_czm; each GP drawn separately"],
        "rows": {"accepted_points": len(points), "endpoints": len(endpoints), "gp_history": len(histories)},
        "python": platform.python_version(), "matplotlib": matplotlib.__version__, "numpy": np.__version__,
        "raster": raster, "svg_editable_text": True,
        "files": {path.name: {"sha256": sha256(path), "bytes": path.stat().st_size} for path in files},
        "limits": "Local inviscid clamped material benchmark only; no physical time, battery cycle, or limit-point claim.",
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps({"output": str(out), "recorded_points": len(points), "raster": raster}, indent=2))


if __name__ == "__main__":
    main()
