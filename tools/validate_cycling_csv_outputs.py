"""Validate complete accepted-step CSVs from explicitly selected runs."""

import argparse
import csv
from itertools import groupby
import math
from pathlib import Path


PREFIX = "cycle,phase,step,time_s,phase_time_s,mechanical_dt_s"
MECHANICAL = {
    "mechanical_steps.csv": "method,czm_model,plasticity_enabled,converged,iterations,residual_norm,mechanics_initialized,D_max,D_max_GP,D_visc_GP_max,bulk_element_max_von_Mises_Pa",
    "displacement.csv": "node,ux_m,uy_m",
    "bulk_stress.csv": "element,sigma_xx_Pa,sigma_yy_Pa,sigma_xy_Pa,von_Mises_Pa",
    "cohesive_damage.csv": "element,D,D_visc,fractured,separation_n_m,separation_t_m,traction_n_Pa,traction_t_Pa,delta_max_n_m,delta_max_t_m,delta_max_eff_m,accumulated_damage",
    "cohesive_gp_history.csv": "element,gp,xi,D,D_visc,fractured,separation_n_m,separation_t_m,traction_n_Pa,traction_t_Pa,delta_max_n_m,delta_max_t_m,delta_max_eff_m,accumulated_damage,czm_model,plasticity_enabled",
    "bulk_plastic_history.csv": "bulk_elem_id,gp_id,kappa",
}
SCHEMAS = {
    "cycle_summary.csv": "cycle_idx,capacity_charge_Ah,capacity_discharge_Ah,coulombic_efficiency_pct,D_max,D_mean,n_fractured,T_max_K,soh_fraction",
    "phase_summary.csv": "cycle_idx,phase,t_start_s,t_end_s,duration_s,V_start_V,V_end_V,V_start_valid,V_end_valid,capacity_Ah,terminated_by,T_max_K,T_mean_end_K,D_max,D_mean,dD_max",
    "element_map.csv": "elem_id,interface,x_m,y_m",
    "element_currents.csv": "cycle,phase,time_s,elem_id,normalized_full_material_current",
    "element_strain.csv": "cycle,phase,step,time_s,elem_id,eps_xx,eps_yy,gam_xy",
    "node_temperature.csv": "cycle,phase,time_s,node_id,T_K",
    "mesh_elements.csv": "elem_id,n1,n2,n3,n4",
    "mesh_nodes.csv": "node_id,x_m,y_m",
    "tab_nodes.csv": "polarity,group_idx,node_id",
    "cloud_current.csv": "elem_id,normalized_full_material_current",
    "cloud_damage.csv": "coh_id,D",
    "cloud_temperature.csv": "node_id,T_K",
    "case_manifest.csv": "key,value",
    **{name: f"{PREFIX},{columns}" for name, columns in MECHANICAL.items()},
}
LEGACY_COLUMNS = {
    "mechanical_steps.csv": {"bulk_max_von_Mises_Pa": "bulk_element_max_von_Mises_Pa"},
    "cycle_summary.csv": {"coulombic_efficiency": "coulombic_efficiency_pct", "soh": "soh_fraction"},
    "element_currents.csv": {"q_e": "normalized_full_material_current"},
    "cloud_current.csv": {"q_e": "normalized_full_material_current"},
}
TEXT = {"phase", "terminated_by", "interface", "polarity", "czm_model", "method"}
BOOL = {"fractured", "plasticity_enabled", "mechanics_initialized", "converged", "V_start_valid", "V_end_valid"}
OPTIONAL_STRESS = {"D_max_GP", "D_visc_GP_max", "bulk_element_max_von_Mises_Pa"}
RESPONSE = {"separation_n_m", "separation_t_m", "traction_n_Pa", "traction_t_Pa"}
NO_ONSET = {"t_init_s", "init_x_m", "init_y_m"}
MANIFEST_TEXT = {"group", "phase_sel", "phase_init", "status"}
MANIFEST_NUMERIC = {"case_id", "n_pos", "W_mm", "L_mm", "t_sel_s", "D_max",
                    "init_coh_id", "T_max_K"} | NO_ONSET


def require(condition, where, detail):
    if not condition:
        raise ValueError(f"{where}: {detail}")


def number(value, where, allow_nan=False):
    try:
        parsed = float(value)
    except ValueError as err:
        raise ValueError(f"{where}: invalid number {value!r}") from err
    require(math.isfinite(parsed) or (allow_nan and math.isnan(parsed)), where, f"nonfinite value {value!r}")
    return parsed


def complete_lines(stream):
    return (line for line in stream if line.endswith("\n"))


def accepted_steps(directory):
    _, raw = table(directory / "mechanical_steps.csv")
    return [dict(zip(SCHEMAS["mechanical_steps.csv"].split(","), row)) for row in raw]


def iter_rows(path, *, steps=None):
    path = Path(path)
    name = path.name
    require(name in SCHEMAS, path, "unsupported CSV file")
    if name in MECHANICAL and name != "mechanical_steps.csv" and steps is None:
        steps = accepted_steps(path.parent)
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(complete_lines(f) if name in MECHANICAL else f)
        original_header = next(reader, [])
        aliases = LEGACY_COLUMNS.get(name, {})
        header = [aliases.get(label, label) for label in original_header]
        require(header == SCHEMAS[name].split(","), path, f"unexpected schema {original_header}")
        for line, row in enumerate(reader, 2):
            where = f"{path}:{line}"
            if steps is not None and len(row) > 2 and row[2].isdigit() and int(row[2]) >= len(steps):
                break
            require(len(row) == len(header), where, "row width differs from header")
            fields = dict(zip(header, row))
            if name == "case_manifest.csv":
                yield row
                continue
            if steps is not None:
                step = int(fields["step"])
                require(0 <= step < len(steps), where, "invalid step")
                require(row[:6] == [steps[step][k] for k in PREFIX.split(",")], where, f"incorrect identity for step {step}")
            for label, value in fields.items():
                if not value:
                    initial = fields.get("step") == "0"
                    optional = (name == "mechanical_steps.csv" and (
                        label in OPTIONAL_STRESS or initial and label in {"converged", "iterations", "residual_norm"}
                    )) or (name in {"cohesive_damage.csv", "cohesive_gp_history.csv"} and initial
                           and label in RESPONSE and steps[0]["mechanics_initialized"] == "false")
                    require(optional, where, f"empty {label}")
                elif label in BOOL:
                    require(value in {"true", "false"}, where, f"invalid Boolean {label}={value}")
                elif label not in TEXT:
                    allow_nan = name == "phase_summary.csv" and (
                        label == "V_start_V" and fields["V_start_valid"] == "false" or
                        label == "V_end_V" and fields["V_end_valid"] == "false"
                    )
                    number(value, f"{where}/{label}", allow_nan)
            yield row


def table(path, *, steps=None):
    path = Path(path)
    name = path.name
    values = list(iter_rows(path, steps=steps))
    header = SCHEMAS[name].split(",")
    if name == "case_manifest.csv":
        validate_manifest(path, values)
    elif name not in {"bulk_stress.csv", "bulk_plastic_history.csv", "cohesive_gp_history.csv"}:
        require(values, path, "empty table")
    if name == "mechanical_steps.csv":
        previous = None
        for i, row in enumerate(values):
            record = dict(zip(header, row))
            require(int(record["step"]) == i, path, "nonconsecutive step number")
            local, global_, dt = (float(record[k]) for k in ("phase_time_s", "time_s", "mechanical_dt_s"))
            if i == 0:
                require(local == dt == 0.0 and global_ >= 0, path, "invalid initial step")
            else:
                require(local > 0 and dt > 0 and previous < global_, path, f"invalid time at step {i}")
                require(math.isclose(global_ - previous, dt, rel_tol=0, abs_tol=8 * math.ulp(max(1.0, abs(global_)))),
                        path, f"step {i} did not span its reported mechanical duration")
                require(record["mechanics_initialized"] == record["converged"] == "true", path, f"step {i} did not converge")
            previous = global_
    return header, values


def validate_manifest(path, rows):
    data = dict(rows)
    expected = MANIFEST_NUMERIC | MANIFEST_TEXT | {"theta_pos_over_pi", "theta_neg_over_pi"}
    require(len(data) == len(rows) and data.keys() == expected, path, "invalid manifest keys")
    no_onset = number(data["init_coh_id"], path) == 0
    require(no_onset == (data["phase_init"] == "NA"), path, "phase must agree with onset ID")
    for key, value in data.items():
        if key in MANIFEST_NUMERIC:
            parsed = number(value, f"{path}/{key}", no_onset and key in NO_ONSET)
            if no_onset and key in NO_ONSET:
                require(math.isnan(parsed), path, f"missing onset requires NaN for {key}")
        elif key.endswith("over_pi"):
            for angle in value.split(";") if value else []:
                number(angle, f"{path}/{key}")
        else:
            require(value.strip(), path, f"empty {key}")


def validate_run(directory):
    steps = accepted_steps(directory)
    fields = {}
    for file in MECHANICAL.keys() - {"mechanical_steps.csv"}:
        path = directory / file
        header = SCHEMAS[file].split(",")
        step_idx = header.index("step")
        id_names = [name for name in ("node", "element", "gp", "bulk_elem_id", "gp_id") if name in header]
        id_columns = [header.index(name) for name in id_names]
        groups = groupby(iter_rows(path, steps=steps), key=lambda row: int(row[step_idx]))
        group = next(groups, None)
        reference_ids = None
        row_count = 0
        for i, step in enumerate(steps):
            ids = set()
            if group is not None:
                index, rows = group
                require(index >= i, path, f"out-of-order step {index}")
                if index == i:
                    for row in rows:
                        key = tuple(int(row[column]) for column in id_columns)
                        require(min(key) >= 1 and key not in ids, path, f"invalid identity {i}/{key}")
                        ids.add(key)
                    row_count += len(ids)
                    group = next(groups, None)
            if ids:
                if reference_ids is None:
                    reference_ids = ids
                else:
                    require(ids == reference_ids, path, f"inconsistent field coverage at step {i}")
            if file == "bulk_plastic_history.csv":
                required = step["plasticity_enabled"] == "true" and step["mechanics_initialized"] == "true"
                physical_rows = not ids or step["plasticity_enabled"] == "true"
                require(physical_rows and (ids or not required), path, f"J2 states disagree with step {i}")
            else:
                indicators = {"cohesive_gp_history.csv": "D_max_GP", "bulk_stress.csv": "bulk_element_max_von_Mises_Pa"}
                required = bool(step[indicators[file]]) if file in indicators else True
                require(bool(ids) == required, path, f"field coverage disagrees with step {i}")
        require(group is None, path, "extra step group")
        fields[file] = row_count
    # The shared mechanical files also appear alongside tab and half-cycle summaries.
    cycling_files = SCHEMAS.keys() - MECHANICAL.keys()
    if not (directory / "cycle_summary.csv").is_file():
        cycling_files -= {"phase_summary.csv", "tab_nodes.csv"}
    for file in cycling_files:
        path = directory / file
        if path.is_file():
            if file == "case_manifest.csv":
                _, rows = table(path)
                fields[file] = len(rows)
            else:
                fields[file] = sum(1 for row in iter_rows(path))
                require(fields[file] > 0, path, "empty table")
    print(f"{directory}: {len(steps)} complete mechanical records, {fields}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", nargs="+", type=Path)
    for directory in parser.parse_args().directories:
        validate_run(directory)


if __name__ == "__main__":
    main()
