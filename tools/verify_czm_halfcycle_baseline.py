"""Read-only exact comparison of saved Case2 discharge/rest half-cycle evidence.

No solver is called and no files are written. Each optional source root validates
that run's own manifest; changed source hashes between runs are reported, allowed.
"""
import argparse
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import json
import math
from pathlib import Path
import sys
import tomllib

from validate_cycling_csv_outputs import SCHEMAS, accepted_steps, iter_rows

PHASES = ("discharge", "rest1")
SUMMARY = "phase,t_start_s,t_end_s,duration_s,V_start_V,V_end_V,V_start_valid,V_end_valid,capacity_Ah,termination_reason,T_max_K,T_mean_end_K,D_max_element,D_mean_element,D_max_gp,Dv_max_gp,n_fractured_gp,hoop_min_Pa,hoop_max_Pa,shear_min_Pa,shear_max_Pa,recovered_element_vm_max_history_Pa,n_recorded_times".split(",")
GP = "cohesive,gp,interface,D,D_visc,fractured,delta_max_n,delta_max_t,delta_max_eff,accumulated_damage".split(",")
STATE = {"t_global_s", "mechanics_initialized", "gp_history_present", "temperature_K_extrema", "element_D_extrema", "element_Dv_extrema", "element_fractured"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(value, where):
    try:
        result = Decimal(str(value))
    except InvalidOperation as exc:
        raise ValueError(f"{where}: invalid number {value!r}") from exc
    require(result.is_finite(), f"{where}: nonfinite number {value!r}")
    return result


def read_csv(path, columns, keys, strings=()):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames == columns, f"{path}: missing, extra, duplicate or reordered columns")
        result = {}
        for index, row in enumerate(reader, 2):
            require(None not in row and all(v is not None and v != "" for v in row.values()), f"{path}:{index}: incomplete row")
            parsed = {k: v if k in strings else number(v, f"{path}:{index}:{k}") for k, v in row.items()}
            key = tuple(parsed[k] for k in keys)
            require(key not in result, f"{path}:{index}: duplicate key {key}")
            result[key] = parsed
        require(result, f"{path}: no rows")
        return result


def compare(left, right, where):
    require(type(left) is type(right), f"{where}: value types differ")
    if isinstance(left, dict):
        require(left.keys() == right.keys(), f"{where}: keys differ")
        for key in left:
            compare(left[key], right[key], f"{where}/{key}")
    elif isinstance(left, (tuple, list)):
        require(len(left) == len(right), f"{where}: lengths differ")
        for index, (a, b) in enumerate(zip(left, right)):
            compare(a, b, f"{where}/{index}")
    else:
        require(left == right, f"{where}: {left!r} != {right!r}")


def finite_tree(value, where):
    if isinstance(value, dict):
        return {k: finite_tree(v, f"{where}/{k}") for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [finite_tree(v, where) for v in value]
    if isinstance(value, (int, float, Decimal)) and not isinstance(value, bool):
        return number(value, where)
    return value


def read_state(path):
    result = {}
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        key, value = line.split("=", 1)
        require(key not in result, f"{path}: duplicate state key {key}")
        if value in ("true", "false"):
            parsed = value == "true"
        elif value.startswith("("):
            require(value.endswith(")"), f"{path}: invalid extrema")
            parts = value[1:-1].split(",")
            require(len(parts) == 2, f"{path}: invalid extrema")
            parsed = [number(v.strip(), f"{path}/{key}") for v in parts]
        else:
            parsed = number(value, f"{path}/{key}")
        result[key] = finite_tree(parsed, f"{path}/{key}")
    require(result.keys() == STATE, f"{path}: state schema differs")
    return result


def read_metrics(run, summary):
    path = run / "metrics.toml"
    with path.open("rb") as stream:
        record = tomllib.load(stream, parse_float=Decimal)
    for key in ("initial", "mesh", "phases", "interfaces", "exit_code"):
        require(key in record, f"{path}: missing metrics {key}")
    require(set(record["phases"]) == set(PHASES), f"{path}: phase schema differs")
    require(set(record["mesh"]) == {"n_theta", "cohesive_elements", "mechanical_bulk_elements", "mechanical_nodes", "thermal_elements", "thermal_nodes"}, f"{path}: mesh schema differs")
    require(record["exit_code"] == 0, f"{path}: metrics exit is not zero")
    for label in PHASES:
        phase = record["phases"][label]
        if "n_recorded_mechanical_snapshots" in phase:
            phase["n_recorded_mechanical_steps"] = phase.pop("n_recorded_mechanical_snapshots")
        require(phase["n_recorded_mechanical_steps"] == phase["n_time_intervals_excluding_initial"] ==
                phase["n_recorded_times"] - 1, f"{path}/{label}: inconsistent mechanical count")
        for key, value in summary[(label,)].items():
            if key not in {"phase", "V_start_valid", "V_end_valid"}:
                compare(value, finite_tree(phase[key], path), f"{path}/{label}/{key}")
        # All finite voltages were already validated by the phase summary.
        phase.pop("V_start_valid", None)
        phase.pop("V_end_valid", None)
    if "first_recorded_nonzero_element_damage_snapshot" in record:
        onset = record.pop("first_recorded_nonzero_element_damage_snapshot")
        onset["step"] = onset.pop("snapshot_index")
        record["first_recorded_nonzero_element_damage_step"] = onset
    if "first_recorded_nonzero_element_damage_step" in record:
        record["first_recorded_nonzero_element_damage_step"].pop("meaning")
    for key in ("run_directory", "source_head"):
        record.pop(key)
    return finite_tree(record, path)


def manifest(run, source_root):
    path = run / "source_manifest.csv"
    rows = read_csv(path, ["relative_path", "sha256"], ["relative_path"], ["relative_path", "sha256"])
    result = {}
    for (relative,), row in rows.items():
        p = Path(relative)
        require(not p.is_absolute() and ".." not in p.parts, f"{path}: unsafe relative source path")
        digest = row["sha256"].lower()
        require(len(digest) == 64 and all(c in "0123456789abcdef" for c in digest), f"{path}: invalid SHA256")
        result[relative] = digest
        if source_root is not None:
            actual = hashlib.sha256((source_root / p).read_bytes()).hexdigest()
            require(actual == digest, f"{path}: source hash differs for {relative}")
    return result


def read_run(run, source_root):
    require((run / "exit_code.txt").read_text(encoding="utf-8-sig").strip() == "0", f"{run}: exit code is not zero")
    require((run / "completion.txt").read_text(encoding="utf-8-sig").strip() == "SUCCESS: discharge and rest1 only; no charge/rest2 run.", f"{run}: missing successful completion")
    summary = read_csv(run / "phase_summary.csv", SUMMARY, ["phase"],
                       ["phase", "termination_reason", "V_start_valid", "V_end_valid"])
    require(list(summary) == [(p,) for p in PHASES], f"{run}: missing, extra or reordered phases")
    with (run / "run_metadata.toml").open("rb") as stream:
        meta = tomllib.load(stream)
    pcc = meta["interface_parameters"]["PCC"]
    scale = 2.0 * pcc["G_c_J_per_m2"] / pcc["sigma_max_Pa"]
    require(math.isfinite(scale) and scale > 0, f"{run}: invalid separation scale")
    states = {name: read_state(run / f"{name}_state.txt") for name in ("initial", *PHASES)}
    require(all(summary[(phase,)][key] == "true" for phase in PHASES
                for key in ("V_start_valid", "V_end_valid")), f"{run}: invalid phase voltage")
    gp = {}
    peaks = ("delta_max_n", "delta_max_t", "delta_max_eff")
    if (run / "mechanical_steps.csv").is_file():
        steps = accepted_steps(run)
        require(steps[0]["phase"] == PHASES[0] and float(steps[0]["time_s"]) == 0.0,
                f"{run}: invalid initial accepted step")
        map_rows = read_csv(run / "element_map.csv", ["elem_id", "interface", "x_m", "y_m"],
                            ["elem_id"], ["interface"])
        terminal_steps = {}
        for phase in PHASES:
            records = [step for step in steps[1:] if step["phase"] == phase]
            values = summary[(phase,)]
            require(len(records) == values["n_recorded_times"] - 1, f"{run}/{phase}: inconsistent accepted step count")
            end = records[-1]
            require(number(end["time_s"], phase) == values["t_end_s"] and
                    number(end["phase_time_s"], phase) == values["duration_s"], f"{run}/{phase}: incorrect terminal step")
            terminal_steps[end["step"]] = phase
            gp[phase] = {}
        filename = "cohesive_gp_history.csv"
        header = SCHEMAS[filename].split(",")
        step_column = header.index("step")
        for row in iter_rows(run / filename, steps=steps):
            if row[step_column] not in terminal_steps:
                continue
            phase = terminal_steps[row[step_column]]
            data = gp[phase]
            record = dict(zip(header, row))
            keys = number(record["element"], phase), number(record["gp"], phase)
            require(keys not in data, f"{run}/{phase}: duplicate GP {keys}")
            data[keys] = dict(cohesive=keys[0], gp=keys[1], interface=map_rows[(keys[0],)]["interface"],
                              D=number(record["D"], phase), D_visc=number(record["D_visc"], phase),
                              fractured=record["fractured"], accumulated_damage=number(record["accumulated_damage"], phase))
            data[keys].update({k: number(record[f"{k}_m"], phase) for k in peaks})
    else:
        # Historic frozen evidence uses the original per-phase, nondimensional GP format.
        for phase in PHASES:
            data = read_csv(run / f"{phase}_gp.csv", GP, ["cohesive", "gp"], ["interface", "fractured"])
            for record in data.values():
                record.update({k: number(float(record[k]) * scale, phase) for k in peaks})
            gp[phase] = data
    for phase, data in gp.items():
        count = len(data) // 2
        require(count and data.keys() == {(Decimal(e), Decimal(g)) for e in range(1, count + 1) for g in (1, 2)},
                f"{run}/{phase}: GP key coverage differs")
        require(all(v["fractured"] in ("true", "false") and v["interface"] in ("PE_PCC", "NE_NCC") for v in data.values()),
                f"{run}/{phase}: invalid GP label")
    return dict(summary=summary, gps=gp, states=states), manifest(run, source_root)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--candidate", required=True, type=Path)
    parser.add_argument("--reference-source-root", type=Path)
    parser.add_argument("--candidate-source-root", type=Path)
    args = parser.parse_args()
    left, left_sources = read_run(args.reference, args.reference_source_root)
    right, right_sources = read_run(args.candidate, args.candidate_source_root)
    compare(left, right, "halfcycle")
    if all((run / "metrics.toml").is_file() for run in (args.reference, args.candidate)):
        compare(read_metrics(args.reference, left["summary"]), read_metrics(args.candidate, right["summary"]), "metrics")
    changed = [p for p in sorted(left_sources.keys() | right_sources.keys()) if left_sources.get(p) != right_sources.get(p)]
    print(json.dumps(dict(passed=True, phases=list(PHASES), summary_fields=len(SUMMARY), gp_rows={p: len(left["gps"][p]) for p in PHASES}, gp_fields=len(GP), source_changes=changed, source_roots_verified=dict(reference=args.reference_source_root is not None, candidate=args.candidate_source_root is not None)), ensure_ascii=False))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, SyntaxError, TypeError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        sys.exit(1)
