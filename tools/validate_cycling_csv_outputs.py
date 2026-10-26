"""Audit actual short-run CSVs and existing logs; never run or modify a simulation."""
from pathlib import Path
import ast
import csv
import hashlib
import json
import math
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "output/test_cycling_csv_timeline"
OUT = ROOT / "output" / Path(__file__).stem

# Exact saved exporter schemas, including the pre/post-77 cohesive table.
SCHEMAS = {
    "cycle_summary.csv": "cycle_idx,capacity_charge_Ah,capacity_discharge_Ah,coulombic_efficiency,D_max,D_mean,n_fractured,T_max_K,soh",
    "phase_summary.csv": "cycle_idx,phase,t_start_s,t_end_s,duration_s,V_start_V,V_end_V,capacity_Ah,terminated_by,T_max_K,T_mean_end_K,D_max,D_mean,dD_max",
    "cohesive_damage.csv": "cycle,phase,time_s,coh_id,D,sep_n_m,sep_t_m,traction_n_Pa,traction_t_Pa",
    "cohesive_gp_history.csv": "cycle,phase,time_s,mechanical_dt_s,coh_id,gp_id,xi,D,D_visc,fractured,sep_n_m,sep_t_m,traction_n_Pa,traction_t_Pa,delta_max_n_m,delta_max_t_m,delta_max_eff_m,czm_model,plasticity_enabled",
    "bulk_plastic_history.csv": "cycle,phase,time_s,mechanical_dt_s,bulk_elem_id,gp_id,kappa",
    "element_map.csv": "elem_id,interface,x_m,y_m",
    "element_currents.csv": "cycle,phase,time_s,elem_id,I_e",
    "element_strain.csv": "cycle,phase,time_s,elem_id,eps_xx,eps_yy,gam_xy",
    "element_stress.csv": "cycle,phase,time_s,elem_id,sxx_Pa,syy_Pa,sxy_Pa,vm_Pa",
    "node_displacement.csv": "cycle,phase,time_s,node_id,ux,uy",
    "node_temperature.csv": "cycle,phase,time_s,node_id,T_K",
    "mesh_elements.csv": "elem_id,n1,n2,n3,n4",
    "mesh_nodes.csv": "node_id,x_m,y_m",
    "tab_nodes.csv": "polarity,group_idx,node_id",
    "cloud_current.csv": "elem_id,I_e",
    "cloud_damage.csv": "coh_id,D",
    "cloud_temperature.csv": "node_id,T_K",
    "case_manifest.csv": "key,value",
}
TEXT_COLUMNS = {"phase", "terminated_by", "interface", "polarity", "czm_model"}
BOOL_COLUMNS = {"fractured", "plasticity_enabled"}
ONSET_FIELDS = {"t_init_s", "init_x_m", "init_y_m"}
MANIFEST_TEXT = {"group", "phase_sel", "phase_init", "status"}
MANIFEST_NUMERIC = {"case_id", "n_pos", "W_mm", "L_mm", "t_sel_s", "D_max",
                    "init_coh_id", "T_max_K"} | ONSET_FIELDS


def csv_error(path, row, column, label, reason, value):
    raise ValueError(f"{path}: row {row}, column {column} ({label}): {reason}; value={value!r}")


def number(path, row, column, label, value, *, allow_nan=False):
    try:
        result = float(value)
    except ValueError:
        csv_error(path, row, column, label, "expected numeric value", value)
    if not math.isfinite(result) and not (allow_nan and math.isnan(result)):
        csv_error(path, row, column, label, "expected finite value", value)
    return result


def validate_manifest(path, rows):
    expected = MANIFEST_NUMERIC | MANIFEST_TEXT | {"theta_pos_over_pi"}
    data = {}
    positions = {}
    for line, (key, value) in enumerate(rows, 2):
        if key not in expected or key in data:
            csv_error(path, line, 1, key, "unknown or duplicate manifest key", key)
        if not value.strip():
            csv_error(path, line, 2, key, "empty value", value)
        data[key] = value
        positions[key] = line
    if data.keys() != expected:
        csv_error(path, len(rows) + 2, 1, "key", "missing manifest keys", sorted(expected - data.keys()))
    onset_id = number(path, positions["init_coh_id"], 2, "init_coh_id", data["init_coh_id"])
    no_onset = onset_id == 0
    if no_onset != (data["phase_init"] == "NA"):
        csv_error(path, positions["phase_init"], 2, "phase_init",
                  "NA must agree with init_coh_id=0 (no onset)", data["phase_init"])
    for key, value in data.items():
        line = positions[key]
        if key in MANIFEST_NUMERIC:
            parsed = number(path, line, 2, key, value, allow_nan=no_onset and key in ONSET_FIELDS)
            if no_onset and key in ONSET_FIELDS and not math.isnan(parsed):
                csv_error(path, line, 2, key, "no onset requires undefined NaN", value)
        elif key == "theta_pos_over_pi":
            for angle in value.split(";"):
                number(path, line, 2, key, angle)


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        header = next(reader, [])
        values = list(reader)
    for column, label in enumerate(header, 1):
        if label in header[:column - 1]:
            csv_error(path, 1, column, label, "duplicate column", label)
    wide = re.fullmatch(r"(damage|damage_visc|fractured|sep_n|sep_t|traction_n|traction_t)_history_cyc[1-9]\d*\.csv", path.name)
    if wide:
        expected = ["t_s"] + [f"e{i}" for i in range(1, len(header))]
        if len(header) < 2:
            csv_error(path, 1, 2, "e1", "missing history columns", header)
    elif path.name in SCHEMAS:
        expected = SCHEMAS[path.name].split(",")
        if path.name == "cohesive_damage.csv" and len(header) == len(expected) + 2:
            expected += ["D_visc", "fractured"]
    else:
        csv_error(path, 1, 1, "schema", "unsupported CSV file", path.name)
    if header != expected:
        column = next((i for i, (a, b) in enumerate(zip(header, expected), 1) if a != b),
                      min(len(header), len(expected)) + 1)
        label = header[column - 1] if column <= len(header) else expected[column - 1]
        csv_error(path, 1, column, label, "unexpected schema", header)
    for line, row in enumerate(values, 2):
        if len(row) != len(header):
            column = min(len(row), len(header)) + 1
            label = header[column - 1] if column <= len(header) else "extra field"
            csv_error(path, line, column, label, "row width differs from header", row)
    if path.name == "case_manifest.csv":
        validate_manifest(path, values)
    else:
        for line, row in enumerate(values, 2):
            for column, (label, value) in enumerate(zip(header, row), 1):
                if not value.strip():
                    csv_error(path, line, column, label, "empty value", value)
                is_bool = label in BOOL_COLUMNS or (wide and wide[1] == "fractured" and column > 1)
                if is_bool:
                    if value not in ("true", "false"):
                        csv_error(path, line, column, label, "expected Bool true/false", value)
                elif label not in TEXT_COLUMNS:
                    number(path, line, column, label, value)
    if path.name == "bulk_plastic_history.csv":
        gp_path = path.with_name("cohesive_gp_history.csv")
        if not gp_path.is_file():
            csv_error(path, 2, 7, "plasticity_enabled", "missing cohesive GP mode evidence", str(gp_path))
        gp_header, gp_rows = table(gp_path)
        enabled = any(row[gp_header.index("plasticity_enabled")] == "true" for row in gp_rows)
        if bool(values) != enabled:
            csv_error(path, 2, 7, "kappa", "bulk rows must agree with plasticity_enabled", len(values))
    elif not values:
        csv_error(path, 2, 1, header[0], "empty data", "")
    return header, values


def main():
    report = {"runs": [], "physical_values_unchanged": [], "official_baseline": False}
    for mode in ("czm_cycling", "czm_cycling_n20"):
        for sample in ("equal", "unequal"):
            log = (RUNS / f"{mode}_{sample}.log").read_text(encoding="utf-8-sig")
            assert (RUNS / f"{mode}_{sample}.exit").read_text(encoding="utf-8-sig").strip() == "0"
            assert "CSV_TIMELINE_VALIDATED" in log
            directory = (ROOT / "output/czm_cycling" / f"csv_timeline_candidate_{sample}"
                         if mode == "czm_cycling" else RUNS / mode / f"candidate_{sample}/case1")
            files = sorted(directory.glob("*.csv"))
            assert len(files) == (14 if mode == "czm_cycling" else 15)
            phase_header, phase_rows = table(directory / "phase_summary.csv")
            phases = [dict(zip(phase_header, row)) for row in phase_rows]
            assert [p["phase"] for p in phases] == ["discharge", "rest1", "charge", "rest2"]
            assert all(float(a["t_end_s"]) == float(b["t_start_s"]) for a, b in zip(phases, phases[1:]))
            files_report = []
            for path in files:
                header, values = table(path)
                for time_key in ("time_s", "t_s"):
                    if time_key in header:
                        stamps = [float(row[header.index(time_key)]) for row in values]
                        assert all(math.isfinite(t) for t in stamps), path
                        assert all(a <= b for a, b in zip(stamps, stamps[1:])), path
                        assert min(stamps) >= 0 and max(stamps) <= float(phases[-1]["t_end_s"]), path
                files_report.append({"file": path.name, "rows": len(values),
                                     "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
            report["runs"].append({"example": mode, "configuration": sample,
                "directory": str(directory), "files": files_report,
                "duration_s": float(phases[-1]["t_end_s"])})

        # Same equal-phase simulation before/after: compare all five raw mechanical histories.
        before = (ROOT / "output/czm_cycling/csv_timeline_before"
                  if mode == "czm_cycling" else RUNS / mode / "before/case1")
        after = (ROOT / "output/czm_cycling/csv_timeline_candidate_equal"
                 if mode == "czm_cycling" else RUNS / mode / "candidate_equal/case1")
        for name in ("damage", "sep_n", "sep_t", "traction_n", "traction_t"):
            filename = name + "_history_cyc1.csv"
            h1, rows1 = table(before / filename)
            h2, rows2 = table(after / filename)
            assert h1 == h2 and [r[1:] for r in rows1] == [r[1:] for r in rows2], (mode, filename)
            report["physical_values_unchanged"].append(f"{mode}/{filename}")

    # Reuse the established 20 metric patterns, without running the old batch script.
    tree = ast.parse((ROOT / "tools/verify_coupling_time75.py").read_text(encoding="utf-8"))
    patterns = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
                    and any(isinstance(t, ast.Name) and t.id == "PATTERNS" for t in n.targets))
    metrics = []
    for path in (ROOT / "output/remove_legacy_csv/candidate_60s.log", RUNS / "candidate_60s.log"):
        log = path.read_text(encoding="utf-8-sig")
        result = {}
        for key, pattern in patterns.items():
            values = re.findall(pattern, log)
            assert len(values) == 1, (path, key)
            result[key] = values[0]
        assert path.with_suffix(".exit").read_text(encoding="utf-8-sig").strip() == "0"
        metrics.append(result)
    assert metrics[0] == metrics[1]
    report["text_baseline"] = {"passed": 21, "total": 21, "metrics": metrics[1]}
    report["identity"] = {"head": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in
            ("src/CycleSolver.jl", "src/CouplingState.jl", "example/cycling_csv_time.jl",
             "example/czm_cycling.jl", "example/czm_cycling_n20.jl",
             "test/test_cycling_csv_timeline.jl", "test/test_cycling_csv_time_contract.jl")},
        "runtime": "Julia 1.11.2 -t1 --startup-file=no; OPENBLAS_NUM_THREADS=1; GKSwstype=100"}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("CSV audit: 4 runs, 58 files; 10 physical history tables unchanged; text baseline 21/21")


if __name__ == "__main__":
    main()
