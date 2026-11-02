"""Plot the recorded one-interface/two-host force cycles without rerunning Julia."""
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
    "unloading": ("Unload", "#D55E00", "s", "--"),
    "reload_within_peak": ("Reload to old peak", "#007A59", "^", "-."),
    "reload_beyond_peak": ("New peak", "#882255", "D", ":"),
    "final_unloading": ("Final unload", "#333333", "v", "--"),
}


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"No recorded data: {path}")
    return rows


def values(rows, name):
    result = np.array([float(r[name]) for r in rows])
    if not np.isfinite(result).all():
        raise ValueError(f"Nonfinite {name}; no data filtering is performed")
    return result


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=root / "output" / "czm_single_element_cycle")
    parser.add_argument("--output-dir", type=Path, default=root / "output" / "plot_czm_single_element_cycle")
    args = parser.parse_args()
    folder = args.data_dir.resolve(strict=True)
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    provenance = {}
    style = {"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
             "axes.spines.right": False, "svg.fonttype": "none", "pdf.fonttype": 42,
             "figure.facecolor": "white", "savefig.facecolor": "white"}
    with plt.rc_context(style):
        fig, axes = plt.subplots(2, 3, figsize=(14.2, 8.8))
        fig.subplots_adjust(left=.07, right=.985, bottom=.19, top=.84, hspace=.42, wspace=.29)
        fig.suptitle("Single cohesive element: paired-force load / unload / reload", fontsize=17, y=.98)
        fig.text(.5, .935, "1 COH2D4 + 2 real elastic Q4 hosts per material  |  mix, geometry/J2/viscosity OFF\n"
                 "Outer ends clamped; interface x fixed, y free  |  no physical time", ha="center", va="top")
        handles = []
        labels = []
        for row_i, material in enumerate(("PE_PCC", "NE_NCC")):
            data = folder / material
            config = tomllib.loads((data / "configuration.toml").read_text(encoding="utf-8"))
            status = tomllib.loads((data / "run_status.toml").read_text(encoding="utf-8"))["status"]
            if status not in {"PASS", "FAIL"} or config["status"] != status:
                raise ValueError("Only completed, consistently labelled evidence may be plotted")
            if config["cohesive_elements"] != 1 or config["bulk_elements"] != 2:
                raise ValueError("Unexpected finite element fixture")
            points = read_csv(data / "accepted_points.csv")
            gps = read_csv(data / "gp_history.csv")
            endpoints = read_csv(data / "endpoints.csv")
            point_ids = values(points, "point").astype(int)
            if not np.array_equal(point_ids, np.arange(1, len(points) + 1)):
                raise ValueError("Recorded point order is incomplete")
            phase = np.array([p["phase"] for p in points])
            if not set(phase) <= set(PHASES):
                raise ValueError("Unexpected phase")
            published = np.array([p["published"] == "true" for p in points])
            if not np.array_equal(published, [p["kind"] == "endpoint" for p in points]):
                raise ValueError("Publication flags disagree with point kind")
            gap = values(points, "opening_m")
            force = values(points, "force_N_per_m")
            damage = values(points, "damage_max")
            d0, dc = config["delta0_m"], config["deltac_m"]
            strength = config["normal_strength_Pa"]
            kn = config["normal_stiffness_Pa_per_m"]
            x_max = max(gap.max() * 1.04, d0 * 1.1)
            envelope_gap = np.unique(np.r_[np.linspace(0, x_max, 450), d0])
            envelope = np.where(envelope_gap <= d0, kn * envelope_gap,
                                strength * np.maximum(0, dc - envelope_gap) / (dc - d0))
            ax_t, ax_f, ax_d = axes[row_i]
            ax_t.plot(envelope_gap * 1e9, envelope / 1e6, color=".5", linestyle=(0, (5, 3)),
                      linewidth=2.5, label="Analytical envelope")
            peak = np.maximum.accumulate(gap)
            dref = np.zeros_like(peak)
            soft = (peak > d0) & (peak < dc)
            dref[soft] = dc * (peak[soft] - d0) / (peak[soft] * (dc - d0))
            dref[peak >= dc] = 1
            ax_d.plot(point_ids, dref, color=".5", linestyle=(0, (5, 3)), linewidth=2.5)
            gp_ids = sorted({int(r["gp"]) for r in gps})
            for name, (label, color, marker, line) in PHASES.items():
                ids = np.flatnonzero(phase == name)
                if not len(ids):
                    continue
                draw = np.r_[ids[0] - 1, ids] if ids[0] > 0 else ids
                opts = dict(color=color, marker=marker, markersize=2.5, linewidth=1,
                            linestyle=line, markerfacecolor="white")
                for gp_id in gp_ids:
                    gp_rows = [r for r in gps if int(r["gp"]) == gp_id]
                    if not np.array_equal(values(gp_rows, "point").astype(int), point_ids):
                        raise ValueError("Each GP must cover every recorded point exactly once")
                    gp_gap = values(gp_rows, "opening_m")
                    gp_traction = values(gp_rows, "traction_Pa")
                    ax_t.plot(gp_gap[draw] * 1e9, gp_traction[draw] / 1e6, **opts)
                    ep = ids[published[ids]]
                    ax_t.scatter(gp_gap[ep] * 1e9, gp_traction[ep] / 1e6,
                                 color=color, marker=marker, s=22, zorder=4)
                curve, = ax_f.plot(gap[draw] * 1e9, force[draw], label=label, **opts)
                ax_d.plot(point_ids[draw], damage[draw], **opts)
                ep = ids[published[ids]]
                ax_f.scatter(gap[ep] * 1e9, force[ep], color=color, marker=marker, s=22, zorder=4)
                ax_d.scatter(point_ids[ep], damage[ep], color=color, marker=marker, s=22, zorder=4)
                if row_i == 0:
                    handles.append(curve)
                    labels.append(label)
            ax_t.set(title=f"{material} | {status}: cohesive response", xlabel="Normal opening (nm)",
                     ylabel="Cohesive traction (MPa)")
            ax_f.set(title="Applied force and interface opening", xlabel="Normal opening (nm)",
                     ylabel="Force per side P (N/m)")
            ax_d.set(title="Irreversible GP damage", xlabel="Recorded point index (not time)", ylabel="Damage D")
            for ax in axes[row_i]:
                ax.grid(alpha=.18, linewidth=.6)
                ax.set_xlim(left=0)
                ax.set_ylim(bottom=0)
            ax_d.set_ylim(0, 1.04)
            reload_growth = float(endpoints[12]["damage_max"]) - float(endpoints[4]["damage_max"])
            ax_d.text(.04, .08, f"Old-force-peak reload: delta D = {reload_growth:.6g}\n"
                      f"Completed force targets: {len(endpoints)}/18", transform=ax_d.transAxes,
                      fontsize=9, color="#9C2F00" if status == "FAIL" else ".25")
            files = [data / n for n in ("configuration.toml", "run_status.toml", "accepted_points.csv",
                                        "endpoints.csv", "gp_history.csv")]
            provenance[material] = {"status": status, "git_head": config["git_head"],
                                    "rows": {"points": len(points), "GP_history": len(gps)},
                                    "measurements": {
                                        "completed_force_targets": len(endpoints),
                                        "private_arc_points": int((~published).sum()),
                                        "first_peak_damage": float(endpoints[4]["damage_max"]),
                                        "old_peak_reload_damage": float(endpoints[12]["damage_max"]),
                                        "old_peak_reload_damage_growth": reload_growth,
                                        "second_peak_damage": float(endpoints[13]["damage_max"]),
                                        "peak_gap_relative_errors": [float(endpoints[i]["opening_m"]) / expected - 1
                                                                     for i, expected in zip((4, 13), config["peak_openings_m"])],
                                        "max_endpoint_residual": float(values(endpoints, "residual_norm").max()),
                                        "max_traction_reconstruction_reference_error_Pa": float(np.max(np.abs(
                                            values(points, "traction_Pa") - values(points, "analytic_traction_Pa")))),
                                    },
                                    "sources": {p.name: {"path": str(p), "sha256": digest(p)} for p in files}}
        fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, .105), ncol=5, frameon=False)
        fig.text(.07, .075, "Filled markers: published external targets. Open markers: private accepted arc points. "
                 "Each GP curve is retained; coincident curves overlap.", fontsize=9)
        fig.text(.07, .047, "Left: GP traction reconstructed as (1-Dvisc) K delta; grey = independent bilinear envelope. "
                 "Middle: P = W [T + kbulk delta], including real host restoring force.", fontsize=9)
        fig.text(.07, .019, "Stable supported softening only: this example does not demonstrate unsupported "
                 "pure-COH force control, snap-back, a battery cycle, or physical-time evolution.", fontsize=9, color=".25")
        outputs = []
        for suffix in ("png", "svg", "pdf"):
            path = output / f"czm_single_element_cycle.{suffix}"
            fig.savefig(path, dpi=300)
            outputs.append(path)
        plt.close(fig)
    with Image.open(outputs[0]) as raster:
        raster.verify()
    with Image.open(outputs[0]) as raster:
        metadata = {"pixels": list(raster.size), "dpi": raster.info["dpi"], "mode": raster.mode}
    svg = ET.parse(outputs[1]).getroot()
    if not svg.findall(".//{http://www.w3.org/2000/svg}text"):
        raise ValueError("SVG lacks editable text")
    manifest = {"materials": provenance, "script_sha256": digest(Path(__file__)),
                "python": platform.python_version(), "matplotlib": matplotlib.__version__, "numpy": np.__version__,
                "raster": metadata, "svg_editable_text": True,
                "transformations": ["All recorded points retained in original order; no filtering or smoothing",
                                    "Gap m to nm; traction Pa to MPa; each GP rendered separately",
                                    "Independent envelope and damage reference from dimensional parameters"],
                "description": "Two rows compare independently initialized PE-PCC and NE-NCC supported single-interface "
                               "force cycles; columns show cohesive response, total applied force and damage history.",
                "files": {p.name: {"sha256": digest(p), "bytes": p.stat().st_size} for p in outputs}}
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps({"output": str(output), "raster": metadata}, indent=2))


if __name__ == "__main__":
    main()
