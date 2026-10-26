"""Check exported accepted currents and fixed-state damage feedback, without rerunning Julia."""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def groups(path, keys):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for key, rows in itertools.groupby(csv.DictReader(stream), lambda r: tuple(r[k] for k in keys)):
            yield key, list(rows)


def numbers(rows, key):
    values = [float(row[key]) for row in rows]
    require(all(math.isfinite(v) for v in values), f"nonfinite {key}")
    return values


def analyze(directory):
    require((directory / "exit_code.txt").read_text().strip() == "0", "simulation/export did not exit successfully")
    with (directory / "source_identity_before.json").open(encoding="utf-8-sig") as stream:
        identity = json.load(stream)
    changed = [item["path"] for item in identity
               if hashlib.sha256(Path(item["path"]).read_bytes()).hexdigest().lower() != item["sha256"].lower()]
    require(not changed, f"source changed during run: {changed}")
    with (directory / "phase_summary.csv").open(encoding="utf-8-sig", newline="") as stream:
        phases = list(csv.DictReader(stream))
    require([r["phase"] for r in phases] == ["discharge", "rest1", "charge", "rest2"], "expected four phases")
    # Voltage termination is a legitimate completed phase, but is not a 4800 s time-complete cycle.
    report = {"directory": str(directory), "source_identity_unchanged": True,
              "phase_termination": [{k: r[k] for k in ("phase", "duration_s", "terminated_by")} for r in phases],
              "full_4800s": all(abs(float(r["duration_s"]) - t) < 1e-6 for r, t in zip(phases, (1800, 600, 1800, 600))),
              "accepted_records": 0, "max_conservation_error_A": 0.0,
              "max_branch_formula_error_A": 0.0, "max_consumed_damage": 0.0,
              "minimum_effective_area_fraction": 1.0, "counterfactual": []}
    conservation_rows = []
    previous = {}
    for (cycle, phase, record), rows in groups(directory / "branch_current_audit.csv", ("cycle", "phase", "record_idx")):
        require([int(r["elem_id"]) for r in rows] == list(range(1, len(rows) + 1)), "branch IDs incomplete")
        values = {k: numbers(rows, k) for k in rows[0] if k != "phase"}
        for key in ("I_applied_A", "I_typ_A", "time_s", "gamma", "converged", "status"):
            require(len(set(values[key])) == 1, f"inconsistent {key}")
        imposed = values["I_applied_A"][0]
        scale = values["I_typ_A"][0]
        current_sum = math.fsum(values["I_branch_A"])
        residual = abs(current_sum - imposed)
        formula = max(abs(b - scale*a*i) for b,a,i in zip(values["I_branch_A"], values["a_effective"], values["I_e"]))
        require(values["converged"][0] == 1 and values["status"][0] == 3, f"nonconverged accepted record {phase}/{record}")
        require(residual <= max(1e-10*scale, 1e-12), f"current conservation failed {phase}/{record}: {residual}")
        require(formula < 1e-12, f"branch formula failed {phase}/{record}")
        require(all(-1e-12 <= d <= 1+1e-12 for d in values["D_consumed"]), "damage out of bounds")
        require(abs(math.fsum(values["a_reference"]) - 1) < 1e-12, "reference area normalization")
        require(abs(math.fsum(values["a_effective"]) - values["gamma"][0]) < 1e-12, "effective area sum")
        t = values["time_s"][0]
        key = (cycle, phase)
        if key in previous:
            require(t >= previous[key], "time order changed")
        previous[key] = t
        report["accepted_records"] += 1
        report["max_conservation_error_A"] = max(report["max_conservation_error_A"], residual)
        report["max_branch_formula_error_A"] = max(report["max_branch_formula_error_A"], formula)
        report["max_consumed_damage"] = max(report["max_consumed_damage"], max(values["D_consumed"]))
        report["minimum_effective_area_fraction"] = min(report["minimum_effective_area_fraction"], values["gamma"][0])
        conservation_rows.append((cycle,phase,record,t,imposed,current_sum,current_sum-imposed,values["gamma"][0]))
    require(report["accepted_records"] > 0, "empty accepted current history")
    for (cycle, phase), rows in groups(directory / "damage_current_counterfactual.csv", ("cycle", "phase")):
        on, off, damage = (numbers(rows, k) for k in ("I_on_A", "I_off_A", "D_mapped"))
        imposed = float(rows[0]["I_applied_A"])
        for currents in (on, off):
            require(abs(math.fsum(currents)-imposed) < 1e-8, "counterfactual current conservation failed")
        delta = [a-b for a,b in zip(on,off)]
        report["counterfactual"].append({"phase": phase, "time_s": float(rows[0]["time_s"]),
            "D_mapped_max": max(damage), "max_abs_branch_change_A": max(map(abs,delta)),
            "half_L1_redistributed_current_A": math.fsum(map(abs,delta))/2,
            "changed_branches_above_1e_10_A": sum(abs(d)>1e-10 for d in delta),
            "sum_on_A": math.fsum(on), "sum_off_A": math.fsum(off)})
    require(len(report["counterfactual"]) == 4, "missing phase counterfactuals")
    report["damage_feedback_demonstrated"] = any(r["D_mapped_max"] > 0 and r["max_abs_branch_change_A"] > 1e-10 for r in report["counterfactual"])
    with (directory / "current_conservation.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("cycle", "phase", "record_idx", "time_s", "I_applied_A", "sum_I_branch_A", "residual_A", "gamma"))
        writer.writerows(conservation_rows)
    report["scope"] = "One ntheta=80 cycle. Counterfactuals change only area coupling at each fixed phase-end state; they are not independent damage-OFF trajectories."
    (directory / "current_audit_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=True, indent=2))
    require(report["damage_feedback_demonstrated"], "no resolved damage-driven redistribution in this run")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    analyze(parser.parse_args().directory.resolve())
