"""Summarize the production replay's fixed-state current-redistribution diagnostics."""
from pathlib import Path
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output" / "diagnose_current_correlation"
SOURCE = ROOT / "output" / "czm_cycling" / "gp_visc_area_n80_c1_baseline_bc_h30_scaled_20261026_200544"


def main():
    assert (OUT / "exit_code.txt").read_text().strip() == "0"
    assert "REPLAY_EXACT_AND_COUNTERFACTUALS_COMPLETE" in (OUT / "stdout.log").read_text(encoding="utf-8-sig")
    controls = pd.read_csv(OUT / "counterfactuals.csv", float_precision="round_trip")
    fields = pd.read_csv(OUT / "voltage_components.csv", float_precision="round_trip")
    original = pd.read_csv(SOURCE / "branch_current_audit.csv", float_precision="round_trip")
    original = original[(original.cycle == 1) & (original.phase == "discharge")]
    rows = []
    max_error = 0.0
    for t, g in fields.groupby("time_s", sort=False):
        saved = original[np.isclose(original.time_s, t, atol=1e-8, rtol=0)].sort_values("elem_id")
        g = g.sort_values("elem_id")
        assert np.array_equal(g.elem_id, saved.elem_id)
        expected = saved.I_typ_A.to_numpy() * saved.I_e.to_numpy() / 0.1027
        error = np.max(np.abs(expected - g.j_A_m2.to_numpy()))
        assert error < 1e-8
        max_error = max(max_error, float(error))
        hot, cold = g.loc[g.T_input_K.idxmax()], g.loc[g.T_input_K.idxmin()]
        components = {
            "negative_ocp_mV": -(hot.U_n_V - cold.U_n_V) * 1000,
            "positive_ocp_mV": (hot.U_p_V - cold.U_p_V) * 1000,
            "kinetic_mV": (hot.negative_kinetic_V + hot.positive_kinetic_V - cold.negative_kinetic_V - cold.positive_kinetic_V) * 1000,
            "electrolyte_mV": (hot.electrolyte_concentration_V - cold.electrolyte_concentration_V) * 1000,
            "ohmic_mV": (hot.ohmic_V - cold.ohmic_V) * 1000,
        }
        total = (hot.equal_current_voltage_V - cold.equal_current_voltage_V) * 1000
        assert abs(sum(components.values()) - total) < 1e-10
        rows.append(dict(time_s=t, input_state_time_s=hot.input_state_time_s,
            hot_elem=int(hot.elem_id), cold_elem=int(cold.elem_id),
            hot_csn=hot.csn_surface, cold_csn=cold.csn_surface,
            hot_csp=hot.csp_surface, cold_csp=cold.csp_surface,
            hot_dUn_dcsn_V=hot.dUn_dcsn_V, cold_dUn_dcsn_V=cold.dUn_dcsn_V,
            **components, equal_current_total_mV=total,
            hot_minus_cold_j_A_m2=hot.j_A_m2-cold.j_A_m2,
            dV_dT_min_mV_K=g.dV_dT_fixed_chem_V_K.min()*1000,
            dV_dT_max_mV_K=g.dV_dT_fixed_chem_V_K.max()*1000))
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT / "hot_cold_voltage_budget.csv", index=False)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    for mode, label, color in [("original", "Original state", "black"),
                               ("uniform_chemistry", "Uniform chemistry; actual T", "#D55E00"),
                               ("uniform_temperature", "Uniform T; actual chemistry", "#0072B2")]:
        d = controls[(controls["mode"] == mode) & (controls.time_s >= 1680)]
        axes[0].plot(d.time_s, d.hot_minus_cold_j_A_m2, "o-", color=color, ms=3, label=label)
    axes[0].set(ylabel="j(hot position) - j(cold position) (A/m²)", title="Fixed-state counterfactuals")
    d = summary[summary.time_s >= 1680]
    for field, label, color in [("kinetic_mV", "Kinetic voltage contribution", "#D55E00"),
                                ("negative_ocp_mV", "Negative-electrode OCP", "#0072B2"),
                                ("positive_ocp_mV", "Positive-electrode OCP", "#009E73"),
                                ("equal_current_total_mV", "Sum of all voltage terms", "black")]:
        axes[1].plot(d.time_s, d[field], "o-", color=color, ms=3, label=label)
    axes[1].set(ylabel="Hot-minus-cold voltage at equal j (mV)", title="Voltage budget (all terms exported in CSV)")
    for ax in axes:
        ax.axhline(0, color="0.5", lw=0.8)
        ax.axvspan(1714.000036, 1724.000036, color="0.7", alpha=0.2)
        ax.set_xlabel("Recorded current time (s)")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.15)
    fig.suptitle("h = 30 W/(m² K): chemical-state differences overtake the thermal advantage\n"
                 "Exact discharge replay; branch inputs use the accepted left state", fontsize=12)
    fig.savefig(OUT / "correlation_reversal.png", dpi=220)
    fig.savefig(OUT / "correlation_reversal.svg")
    plt.close(fig)
    report = {"discharge_final_state_exact_match": True,
              "max_replayed_j_difference_A_m2": max_error,
              "recorded_reversal_bracket_s": [1714.000036, 1724.000036],
              "corresponding_input_state_bracket_s": [1704.000036, 1714.000036],
              "scope": "h30 only. Fixed-state spatial homogenization is a diagnostic intervention, not a new transient trajectory. Voltage decomposition uses equal current density; nonlinear counterfactuals are not additive.",
              "direct_thermal_derivative_delta_K": 0.01,
              "negative_ocp_slope_delta_stoichiometry": 1e-6}
    (OUT / "diagnostic_report.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
