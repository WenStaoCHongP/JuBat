"""Export PyBaMM SPMe simulations in the src/data thermal CSV layout."""

import csv
import json
import os
from pathlib import Path

os.environ.setdefault("PYBAMM_DISABLE_TELEMETRY", "true")

import numpy as np
import pybamm


STATE_VARIABLES = {
    "time [s]": "Time [s]",
    "capacity [A.h]": "Discharge capacity [A.h]",
    "voltage [V]": "Terminal voltage [V]",
    "temperature [K]": "Volume-averaged cell temperature [K]",
}
HEAT_VARIABLES = {
    "total": ("X-averaged total heating", "Total heating"),
    "ohmic": ("X-averaged Ohmic heating", "Ohmic heating"),
    "irreversible": (
        "X-averaged irreversible electrochemical heating", "Irreversible electrochemical heating"
    ),
    "reversible": ("X-averaged reversible heating", "Reversible heating"),
    "mixing": ("X-averaged heat of mixing", "Heat of mixing"),
}
SOLVER_SETTINGS = {"rtol": 1e-6, "atol": 1e-8}
PARTICLE_POINTS = 160
TEMPERATURE = 298.15
HEAT_TRANSFER = 10.0
SAMPLE_INTERVAL = 10.0


def solve_case(parameter_set, rate, mixing):
    parameters = pybamm.ParameterValues(parameter_set)
    current = rate * parameters["Nominal cell capacity [A.h]"]
    parameters.update({
        "Current function [A]": current,
        "Initial temperature [K]": TEMPERATURE,
        "Ambient temperature [K]": TEMPERATURE,
        "Total heat transfer coefficient [W.m-2.K-1]": HEAT_TRANSFER,
    })
    model = pybamm.lithium_ion.SPMe({
        "thermal": "lumped",
        "cell geometry": "arbitrary",
        "heat of mixing": "true" if mixing else "false",
    })
    # ORegan2022's concentration-dependent diffusivities require resolving
    # steep gradients near the particle surfaces. Use the same mesh for all cases.
    points = model.default_var_pts.copy()
    points.update({"r_n": PARTICLE_POINTS, "r_p": PARTICLE_POINTS})
    submeshes = model.default_submesh_types.copy()
    for domain in ("negative particle", "positive particle"):
        submeshes[domain] = pybamm.MeshGenerator(pybamm.Exponential1DSubMesh, {"side": "right"})
    simulation = pybamm.Simulation(
        model, parameter_values=parameters, solver=pybamm.IDAKLUSolver(**SOLVER_SETTINGS),
        var_pts=points, submesh_types=submeshes,
    )
    duration = 3600.0 / rate
    sample_times = np.linspace(0, duration, round(duration / SAMPLE_INTERVAL) + 1)
    sol = simulation.solve(sample_times, t_interp=sample_times)
    data = {column: sol[name].entries for column, name in STATE_VARIABLES.items()}
    for prefix, position, units in (("q", 0, "W.m-3"), ("Q", 1, "W")):
        for column, names in HEAT_VARIABLES.items():
            data[f"{prefix}_{column} [{units}]"] = sol[f"{names[position]} [{units}]"].entries
    # Keep the twelve legacy columns first.
    for column in ("q_mixing [W.m-3]", "Q_mixing [W]"):
        data[column] = data.pop(column)
    data["current [A]"] = sol["Current [A]"].entries

    time = data["time [s]"]
    cutoff = parameters["Lower voltage cut-off [V]"]
    voltage = float(data["voltage [V]"][-1])
    if not np.all(np.diff(time) > 0) or not 0 < time[-1] <= duration:
        raise ValueError("Invalid PyBaMM time sequence")
    np.testing.assert_allclose(time[:-1], SAMPLE_INTERVAL * np.arange(len(time) - 1))
    if sol.termination == "event: Minimum voltage [V]":
        np.testing.assert_allclose(voltage, cutoff, rtol=0, atol=2e-5)
    elif sol.termination != "final time" or time[-1] != duration:
        raise ValueError(f"Unexpected PyBaMM termination: {sol.termination} at {time[-1]} s")
    for column, values in data.items():
        if values.shape != time.shape or not np.isfinite(values).all():
            raise ValueError(f"Invalid PyBaMM values for {column}")
    np.testing.assert_allclose(data["current [A]"], current)
    np.testing.assert_allclose(data["capacity [A.h]"], current * time / 3600)
    for prefix, units in (("q", "W.m-3"), ("Q", "W")):
        heat_sum = sum(
            data[f"{prefix}_{name} [{units}]"] for name in HEAT_VARIABLES if name != "total"
        )
        np.testing.assert_allclose(data[f"{prefix}_total [{units}]"], heat_sum, rtol=1e-10, atol=1e-8)
    mixing_heat = data["Q_mixing [W]"]
    if (mixing and not np.any(mixing_heat > 0)) or (not mixing and np.any(mixing_heat != 0)):
        raise ValueError("Native mixing heat does not match the requested switch")

    metadata = {
        "parameter_set": parameter_set,
        "C_rate": rate,
        "current_A": current,
        "mixing": mixing,
        "duration_limit_s": duration,
        "lower_voltage_cutoff_V": cutoff,
        "cell_volume_m3": parameters["Cell volume [m3]"],
        "termination": sol.termination,
        "rows": len(time),
        "end_time_s": float(time[-1]),
        "end_voltage_V": voltage,
        "end_temperature_K": float(data["temperature [K]"][-1]),
        "peak_mixing_W": float(mixing_heat.max()),
    }
    return data, metadata


def main():
    output = Path(__file__).resolve().parents[1] / "src" / "data"
    results = {}
    cases = []
    for parameter_set, mixing in (("Chen2020", False), ("ORegan2022", False), ("ORegan2022", True)):
        label = "mix_on" if mixing else "mix_off"
        for rate in (0.5, 1.0, 2.0):
            filename = f"pybamm_SPMe_lumped_{parameter_set}_{rate:g}C_{label}.csv"
            print(f"Solving {filename}", flush=True)
            data, metadata = solve_case(parameter_set, rate, mixing)
            results[filename] = data
            cases.append({"file": filename, **metadata})

    for filename, data in results.items():
        with (output / filename).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(data)
            writer.writerows(zip(*data.values()))
    manifest = {
        "data_kind": "simulation",
        "pybamm_version": pybamm.__version__,
        "model": "SPMe",
        "thermal": "lumped",
        "cell_geometry": "arbitrary",
        "initial_state": "Initial concentrations from the named PyBaMM parameter set",
        "initial_and_ambient_temperature_K": TEMPERATURE,
        "heat_transfer_coefficient_W_m2_K": HEAT_TRANSFER,
        "sample_interval_s": SAMPLE_INTERVAL,
        "q_basis": "PyBaMM X-averaged heating over the electrochemical stack",
        "particle_mesh": {
            "type": "Exponential1DSubMesh",
            "side": "right",
            "radial_points_per_electrode": PARTICLE_POINTS,
        },
        "solver": {"name": "IDAKLUSolver", **SOLVER_SETTINGS},
        "cases": cases,
    }
    manifest_path = output / "pybamm_SPMe_lumped_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(output)


if __name__ == "__main__":
    main()
