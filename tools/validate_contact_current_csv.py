"""Read-only validation of accepted-step contact/current CSVs; never runs Julia.

Usage: python tools/validate_contact_current_csv.py RUN_DIRECTORY
Reports JSON to stdout and exits nonzero on a contract failure. Raw files are
never changed. Tolerances are fixed by validation_plan.md, not fitted to data.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
import tomllib

EPS = sys.float_info.epsilon


def read_rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"{path}: absent or duplicate header")
        rows = list(reader)
    if not rows or any(None in row or None in row.values() for row in rows):
        raise ValueError(f"{path}: empty table or malformed row")
    return rows


def num(row, key):
    value = float(row[key])
    if not math.isfinite(value):
        raise ValueError(f"{key}: nonfinite required value {row[key]!r}")
    return value


def flag(row, key):
    if row[key] in ("false", "true"):
        return row[key] == "true"
    value=num(row,key)
    if value not in (0.,1.):
        raise ValueError(f"{key}: invalid Boolean {row[key]!r}")
    return value==1.


def close(label, actual, expected, tolerance):
    if not all(math.isfinite(v) for v in (actual,expected,tolerance)) or tolerance<0:
        raise ValueError(f"{label}: nonfinite comparison or invalid tolerance")
    error = abs(actual - expected)
    if error > tolerance:
        raise ValueError(f"{label}: {actual:.17g} != {expected:.17g}; error={error:.6g}, bound={tolerance:.6g}")
    return error


def rounded(label, actual, expected, *operands):
    return close(label, actual, expected, 256 * EPS * max(abs(actual), abs(expected), *(abs(x) for x in operands)))


def observed_charge_increment(label, exported, expected, qnew, qold, *local_operands):
    """Account for the actual output chain, without changing inventory gates.

    raw_new=fl(raw_old+draw), Qnew=fl(S*raw_new), Qold=fl(S*raw_old),
    exported=fl(Qnew-Qold). The same old raw sum cancels: no n-step factor.
    Use |fl(x)|/(1-u) to bound each exact operation result by its observation.
    Local draw*S vs physical dt*weighted I operations retain the 256eps gate.
    """
    u=EPS/2
    observation=(u/(1-u)**2*abs(qnew)+u/(1-u)*(abs(qnew)+abs(qold))+u/(1-u)*abs(exported))
    local=256*EPS*max(abs(exported),abs(expected),*(abs(v) for v in local_operands))
    return close(label,exported,expected,observation+local)


def mesh(case,*,with_bounds=False):
    nodes = read_rows(case / "mesh_nodes.csv")
    elements = read_rows(case / "mesh_elements.csv")
    coordinates = {int(r["node_id"]): (num(r, "x_m"), num(r, "y_m")) for r in nodes}
    if len(coordinates) != len(nodes):
        raise ValueError("duplicate node ID")
    areas = {}
    errors = {}
    for row in elements:
        eid = int(row["elem_id"])
        ids = [int(row[f"n{i}"]) for i in range(1, 5)]
        if len(set(ids)) != 4 or eid in areas:
            raise ValueError(f"invalid Q4 topology {eid}")
        xy = [coordinates[i] for i in ids]
        # Translate before the shoelace sum to avoid subtracting large nearly
        # equal coordinates in thin jellyroll cells; Q4 polygon area is exact.
        x0,y0=xy[0]
        # Each exported coordinate is the rounded product node*scale.L.
        # Round-trip CSV adds no error. Propagate half-ulp coordinate error,
        # subtraction error, product error, then summation/division error.
        translated=[(x-x0,y-y0) for x,y in xy]
        uncertainty=[(.5*math.ulp(x)+.5*math.ulp(x0)+EPS*abs(x-x0),
                      .5*math.ulp(y)+.5*math.ulp(y0)+EPS*abs(y-y0)) for x,y in xy]
        terms=[];product_error=0.
        for i in range(4):
            j=(i+1)%4
            for a,b,da,db,sign in ((translated[i][0],translated[j][1],uncertainty[i][0],uncertainty[j][1],1),
                                      (translated[j][0],translated[i][1],uncertainty[j][0],uncertainty[i][1],-1)):
                terms.append(sign*a*b)
                product_error+=abs(a)*db+abs(b)*da+da*db+EPS*abs(a*b)
        area = abs(math.fsum(terms))/2
        errors[eid]=(product_error+(7*EPS/(1-7*EPS))*math.fsum(abs(t) for t in terms))/2+EPS*area
        if area <= 0:
            raise ValueError(f"nonpositive Q4 area {eid}")
        areas[eid] = area
    for tab in read_rows(case / "tab_nodes.csv"):
        if int(tab["node_id"]) not in coordinates:
            raise ValueError("tab node absent from this run mesh")
    return (areas,errors) if with_bounds else areas


def validate_case(case, constants):
    areas,area_errors = mesh(case,with_bounds=True)
    area_total = math.fsum(areas.values())
    total_area_error=math.fsum(area_errors.values())+EPS*area_total
    if total_area_error>=area_total:
        raise ValueError("physical-coordinate area uncertainty cannot resolve this mesh")
    rows = read_rows(case / "branch_current_audit.csv")
    groups = {}
    for row in rows:
        key = (int(row["cycle"]), row["phase"], int(row["accepted_step"]))
        groups.setdefault(key, []).append(row)
    F = float(constants["F_C_mol"])
    ityp = float(constants["I_typ_A"])
    acell = float(constants["A_cell_m2"])
    phi = float(constants["scale_phi_V"])
    if any(not math.isfinite(v) or v<=0 for v in (F,ityp,acell,phi)):
        raise ValueError("nonpositive physical scale")
    rxn = {k: float(constants[f"L_{k}_m"])*float(constants[f"a_s_{k}_m_inv"]) for k in ("n", "p")}
    if any(not math.isfinite(v) or v<=0 for v in rxn.values()):
        raise ValueError("nonpositive/nonfinite reaction geometry")
    previous = {}
    previous_sources={}
    contact_reference={}
    if case.parent.name=="C1_on":
        for r in read_rows(case/"fixed_state_comparison.csv"):
            eid=int(r["elem_id"])
            resistance=(num(r,"Rp0_reference_Ohm"),num(r,"Rn0_reference_Ohm"))
            if eid in contact_reference and contact_reference[eid]!=resistance:
                raise ValueError("fixed reference contact resistance changed across phases/scenarios")
            contact_reference[eid]=resistance
    cumulative = {e: dict(Q=0., flux_n=0., flux_p=0., tol_n=0., tol_p=0., throughput=0.) for e in areas}
    initial = {}
    last_phase = None
    phase_Q = {}
    previous_export_Q={}
    phase_step = -1
    last_time = None
    metrics = {"max_current_residual_A": 0., "max_flux_residual_A": 0., "max_inventory_step_residual_C": 0.}
    source_refresh_count=0
    maximum_used_damage=None
    first_consumed_damage=None
    summary = []
    for key, block in groups.items():
        cycle, phase, step = key
        identity = (cycle, phase)
        if {int(r["elem_id"]) for r in block} != areas.keys() or len(block) != len(areas):
            raise ValueError(f"{key}: thermal element mapping/shape mismatch")
        row0 = block[0]
        left, right, dt, theta = (num(row0, k) for k in ("t_left_s", "t_right_s", "dt_s", "theta_used"))
        valid = flag(row0, "interval_valid")
        contact_enabled=flag(row0,"contact_enabled")
        refreshed=(identity==last_phase and contact_enabled and any(
            (num(r,"Dp_left_used"),num(r,"Dn_left_used"))!=previous_sources[int(r["elem_id"])]["damage"] for r in block))
        source_refresh_count+=int(refreshed)
        statuses={num(r,"status") for r in block}
        if len(statuses)!=1 or not statuses.issubset({3.,4.}):
            raise ValueError(f"{key}: inconsistent solver status")
        disconnected_mode=statuses=={4.}
        if disconnected_mode:
            if num(row0,"I_applied_A")!=0 or any(flag(r,"connected") or flag(r,"terminal_voltage_valid") for r in block):
                raise ValueError(f"{key}: invalid all-disconnected zero-current mode")
        if identity != last_phase:
            if step != 0 or valid or dt != 0 or theta != 0:
                raise ValueError(f"{key}: missing explicit zero-duration phase initial record")
            if last_time is not None:
                rounded(f"{key} phase boundary", left, last_time)
            phase_Q = {e: 0. for e in areas}
            previous_export_Q={e:0. for e in areas}
            phase_step = 0
        else:
            if not valid or step != phase_step + 1 or dt <= 0 or theta not in (0.5, 1.0):
                raise ValueError(f"{key}: invalid accepted interval/weight")
            rounded(f"{key} contiguous interval", left, last_time)
            if step == 1 and theta != 1.:
                raise ValueError(f"{key}: first actual interval must retain BE")
        rounded(f"{key} interval length", right-left, dt, left, right)
        if left > right:
            raise ValueError(f"{key}: reversed interval")
        totals = dict(I=0., Ileft=0., fn=0., fp=0., Q=0., qn=0., qp=0., invn=0., invp=0.,
                      max_step_n_C=0.,max_step_p_C=0.,max_global_n_C=0.,max_global_p_C=0.,max_branch_flux_residual_A=0.)
        for r in block:
            eid = int(r["elem_id"])
            label = f"{key} element {eid}"
            for field in ("t_left_s", "t_right_s", "dt_s", "theta_used", "I_applied_A"):
                if num(r, field) != num(row0, field):
                    raise ValueError(f"{label}: inconsistent global field {field}")
            converged=flag(r,"converged")
            if flag(r, "interval_valid") != valid or (not disconnected_mode and not converged):
                raise ValueError(f"{label}: invalid interval or unconverged source")
            for side in ("left", "right"):
                evaluation = num(r, f"source_eval_{side}_s")
                state = num(r, f"source_state_{side}_s")
                if not (state <= evaluation <= right and state >= 0):
                    raise ValueError(f"{label}: invalid {side} source time layer")
                if step==0 or step==1 or (side=="left" and refreshed):
                    expected_evaluation,expected_state=left,left
                elif side=="right":
                    expected_evaluation,expected_state=right,left
                else:
                    expected_evaluation,expected_state=previous_sources[eid]["evaluation"],previous_sources[eid]["state"]
                rounded(label+f" {side} exact evaluation layer",evaluation,expected_evaluation,left,right)
                rounded(label+f" {side} exact source state layer",state,expected_state,left,right)
            rounded(label+" record time", num(r,"time_s"), right)
            beta = num(r,"beta")
            expected_beta=areas[eid]/area_total
            beta_geometry_bound=(area_errors[eid]+expected_beta*total_area_error)/(area_total-total_area_error)
            close(label+" fixed geometry weight",beta,expected_beta,
                  beta_geometry_bound+256*EPS*max(abs(beta),abs(expected_beta)))
            anom = num(r,"A_nom_m2")
            rounded(label+" nominal electrode area", anom, beta*acell)
            rounded(label+" typical current", num(r,"I_typ_A"), ityp)
            I = num(r,"I_branch_A")
            rounded(label+" beta-q current", I, ityp*beta*num(r,"q_e"))
            currents = {"left": num(r,"I_left_A"), "right": I}
            source_left=(currents["left"],num(r,"j_n_left_A_m2"),num(r,"j_p_left_A_m2"))
            source_right=(I,num(r,"j_n_right_A_m2"),num(r,"j_p_right_A_m2"))
            if step<=1 and source_left!=source_right:
                raise ValueError(label+" initial/first-BE sources must be identical")
            if step>1 and not refreshed and source_left!=previous_sources[eid]["source"]:
                raise ValueError(label+" unrefreshed left I/j does not inherit actual cached right source")
            flux = {}
            for k, sign in (("n", 1), ("p", -1)):
                flux[k] = {}
                for side in ("left", "right"):
                    j = num(r,f"j_{k}_{side}_A_m2")
                    value = sign*anom*rxn[k]*j
                    flux[k][side] = value
                    err = rounded(label+f" {k}/{side} actual-F flux", value, currents[side], anom*rxn[k]*abs(j))
                    if err > metrics["max_flux_residual_A"]:
                        metrics["worst_flux_location"] = label+f" {k}/{side}"
                    metrics["max_flux_residual_A"] = max(metrics["max_flux_residual_A"], err)
                    totals["max_branch_flux_residual_A"]=max(totals["max_branch_flux_residual_A"],err)
            dq = dt*((1-theta)*currents["left"]+theta*I)
            observed_charge_increment(label+" theta branch budget",num(r,"delta_Q_C"),dq,
                                      num(r,"Q_phase_C"),previous_export_Q[eid],dt*currents["left"],dt*I)
            previous_export_Q[eid]=num(r,"Q_phase_C")
            acc = cumulative[eid]
            acc["Q"] += dq
            phase_Q[eid] += dq
            rounded(label+" production phase budget", num(r,"Q_phase_C"),phase_Q[eid],acc["throughput"]+abs(dq))
            rounded(label+" production global budget",num(r,"Q_global_C"),acc["Q"],acc["throughput"]+abs(dq))
            acc["throughput"] += dt*((1-theta)*abs(currents["left"])+theta*abs(I))
            rounded(label+" actual throughput",num(r,"throughput_global_C"),acc["throughput"])
            for k, sign in (("n", -1), ("p", 1)):
                old,new = num(r,f"N_{k}_left_mol"),num(r,f"N_{k}_mol")
                if min(old,new) < 0:
                    raise ValueError(label+" negative lithium inventory")
                if eid in previous:
                    rounded(label+f" {k} accepted inventory continuity",old,previous[eid][k])
                initial.setdefault(eid,{"n":num(r,"N_n_left_mol"),"p":num(r,"N_p_left_mol")})
                tol = 4096*EPS*F*max(abs(old),abs(new)) if valid else 0.
                residual = sign*F*(new-old)-dq
                close(label+f" {k} accepted inventory step",residual,0.,tol)
                rounded(label+f" {k} exported step bound",num(r,f"N_tol_step_{k}_C"),tol)
                # Display residuals use the runner's observed budget difference;
                # the scientific gate above uses independent physical dt*I.
                display_step=sign*F*(new-old)-num(r,"delta_Q_C")
                rounded(label+f" {k} exported step residual",num(r,f"N_residual_step_{k}_C"),display_step,F*old,F*new,abs(dq))
                acc[f"tol_{k}"] += tol
                inv = sign*F*(new-initial[eid][k])
                close(label+f" {k} cumulative inventory",inv,acc["Q"],acc[f"tol_{k}"])
                rounded(label+f" {k} exported cumulative bound",num(r,f"N_tol_global_{k}_C"),acc[f"tol_{k}"])
                rounded(label+f" {k} exported cumulative residual",num(r,f"N_residual_global_{k}_C"),inv-num(r,"Q_global_C"),F*new,F*initial[eid][k],acc["Q"])
                df = dt*((1-theta)*flux[k]["left"]+theta*flux[k]["right"])
                acc[f"flux_{k}"] += df
                rounded(label+f" {k} flux step budget",num(r,f"delta_Q_flux_{k}_C"),df)
                rounded(label+f" {k} flux global budget",num(r,f"Q_flux_{k}_global_C"),acc[f"flux_{k}"],acc["throughput"])
                if abs(residual)>metrics["max_inventory_step_residual_C"]:
                    metrics["worst_inventory_location"] = label+f" {k}"
                metrics["max_inventory_step_residual_C"] = max(metrics["max_inventory_step_residual_C"],abs(residual))
                totals[f"max_step_{k}_C"] = max(totals[f"max_step_{k}_C"],abs(residual))
                totals[f"max_global_{k}_C"] = max(totals[f"max_global_{k}_C"],abs(inv-acc["Q"]))
                totals[f"inv{k}"] += inv
            previous[eid] = {k:num(r,f"N_{k}_mol") for k in ("n","p")}
            enabled, connected = flag(r,"contact_enabled"),flag(r,"connected")
            if enabled!=contact_enabled:
                raise ValueError(label+" inconsistent contact mode")
            if enabled:
                dl=(num(r,"Dp_left_used"),num(r,"Dn_left_used"))
                dr=(num(r,"Dp_right_used"),num(r,"Dn_right_used"))
                maximum_used_damage=max(dr) if maximum_used_damage is None else max(maximum_used_damage,*dr)
                if dl!=dr or any(d<0 or d>1 for d in dl):
                    raise ValueError(label+" actual left/right consumed damage mismatch or invalid damage")
                if eid in previous_sources and any(new<old for new,old in zip(dl,previous_sources[eid]["damage"])):
                    raise ValueError(label+" irreversible consumed damage decreased")
                for side,damage in (("left",dl),("right",dr)):
                    if any(d==1. for d in damage):
                        for field in (("I_left_A" if side=="left" else "I_branch_A"),f"j_n_{side}_A_m2",f"j_p_{side}_A_m2"):
                            close(label+f" disconnected {side} exact zero {field}",num(r,field),0.,0.)
                if connected!=(dr[0]!=1. and dr[1]!=1.):
                    raise ValueError(label+" connectivity disagrees with consumed damage")
                rp,rn=contact_reference[eid]
                if min(rp,rn)<=0:
                    raise ValueError(label+" nonpositive reference contact resistance")
                expected_g=1./(rp/(1-dr[0])+rn/(1-dr[1])) if connected else 0.
                rounded(label+" physical contact conductance",num(r,"G_contact_S"),expected_g)
                if flag(r,"contact_drop_valid")!=connected:
                    raise ValueError(label+" contact drop mask disagrees with connectivity")
                if connected:
                    rounded(label+" contact Ohm equation",I,num(r,"G_contact_S")*num(r,"drop_contact_V"))
            else:
                dl=()
                for field in ("Dp_left_used","Dn_left_used","Dp_right_used","Dn_right_used","G_contact_S","drop_contact_V"):
                    if r[field]!="":
                        raise ValueError(label+" OFF contact field must be explicitly not applicable")
                close(label+" contact OFF equipotential equation",num(r,"V0_V"),num(r,"V_common_V"),phi*1e-8)
            previous_sources[eid]=dict(evaluation=num(r,"source_eval_right_s"),state=num(r,"source_state_right_s"),damage=dl,source=source_right)
            if not connected:
                close(label+" disconnected right source",I,0.,0.)
            num(r,"V0_V")
            num(r,"drop_cc_V")
            if flag(r,"branch_voltage_valid") != connected:
                raise ValueError(label+" branch voltage validity disagrees with connectivity")
            for field, mask in (("drop_contact_V","contact_drop_valid"),("V_common_V","terminal_voltage_valid")):
                if enabled or field != "drop_contact_V":
                    if flag(r,mask):
                        num(r,field)
                    elif not math.isnan(float(r[field])):
                        raise ValueError(label+f" {field}: undefined value must be NaN with mask")
            if enabled and connected:
                close(label+" conducting voltage equation",num(r,"V0_V")-num(r,"drop_cc_V")-num(r,"drop_contact_V"),num(r,"V_common_V"),phi*1e-8)
            totals["I"] += I
            totals["Ileft"] += currents["left"]
            totals["fn"] += flux["n"]["right"]
            totals["fp"] += flux["p"]["right"]
            totals["Q"] += acc["Q"]
            totals["qn"] += acc["flux_n"]
            totals["qp"] += acc["flux_p"]
        residual = close(f"{key} total current",totals["I"],num(row0,"I_applied_A"),ityp*1e-10)
        close(f"{key} total left current",totals["Ileft"],num(row0,"I_applied_A"),ityp*1e-10)
        if residual>metrics["max_current_residual_A"]:
            metrics["worst_current_location"] = str(key)
        metrics["max_current_residual_A"] = max(metrics["max_current_residual_A"],residual)
        weights=[num(r,"beta") for r in block]
        density=[num(r,"I_branch_A")/num(r,"A_nom_m2") for r in block]
        mean_density=math.fsum(w*j for w,j in zip(weights,density))
        jstd=math.sqrt(math.fsum(w*(j-mean_density)**2 for w,j in zip(weights,density)))
        dp=[num(r,"Dp_right_used") for r in block] if contact_enabled else []
        dn=[num(r,"Dn_right_used") for r in block] if contact_enabled else []
        if contact_enabled and first_consumed_damage is None and max(*dp,*dn)>0.:
            first_consumed_damage=dict(cycle=cycle,phase=phase,accepted_step=step,time_s=right,
                                       source_state_right_s=num(row0,"source_state_right_s"))
        summary.append(dict(cycle=cycle,phase=phase,accepted_step=step,time_s=right,
                            source_eval_right_s=num(row0,"source_eval_right_s"),
                            source_state_right_s=num(row0,"source_state_right_s"),
                            current_residual_A=totals["I"]-num(row0,"I_applied_A"),
                            contact_enabled=int(contact_enabled),source_refreshed=int(refreshed),
                            max_Dp_used=max(dp) if contact_enabled else math.nan,
                            max_Dn_used=max(dn) if contact_enabled else math.nan,
                            mean_Dp_used=math.fsum(w*d for w,d in zip(weights,dp)) if contact_enabled else math.nan,
                            mean_Dn_used=math.fsum(w*d for w,d in zip(weights,dn)) if contact_enabled else math.nan,
                            j_macro_weighted_mean_A_m2=mean_density,j_macro_weighted_std_A_m2=jstd,
                            I_app_A=num(row0,"I_applied_A"),**totals))
        last_phase,phase_step,last_time = identity,step,right
    samples=read_rows(case/"cloud_samples.csv")
    events={}
    for sample in samples:
        sample_key=(int(sample["cycle"]),sample["phase"],int(sample["accepted_step"]))
        if sample_key not in groups:
            raise ValueError("cloud sample does not identify a real source record")
        actual=groups[sample_key][0]
        if int(sample["record_idx"])!=int(actual["record_idx"]):
            raise ValueError("cloud sample record index mismatch")
        rounded("cloud sample actual record time",num(sample,"actual_time_s"),num(actual,"time_s"))
        events.setdefault(sample["event"],set()).add(sample_key)
    if maximum_used_damage is not None and maximum_used_damage>0:
        onset=next(i for i,r in enumerate(summary) if max(r["max_Dp_used"],r["max_Dn_used"])>0)
        peak=max(range(len(summary)),key=lambda i:max(summary[i]["max_Dp_used"],summary[i]["max_Dn_used"]))
        required={"first_damage_used":onset,"maximum_damage_used":peak}
        if onset>0:
            required["before_damage_used"]=onset-1
        if onset+1<len(summary):
            required["after_first_damage_used"]=onset+1
        for event,index in required.items():
            value=summary[index]
            actual_key=(value["cycle"],value["phase"],value["accepted_step"])
            if event not in events or actual_key not in events[event]:
                raise ValueError(f"{event}: missing actual global-order damage event sample {actual_key}")
    exported = read_rows(case/"conservation_history.csv")
    if len(exported) != len(summary):
        raise ValueError("global conservation history shape mismatch")
    mapping = {"sum_I_branch_A":"I","sum_I_flux_n_A":"fn","sum_I_flux_p_A":"fp",
               "Q_branch_C":"Q","Q_flux_n_C":"qn","Q_flux_p_C":"qp",
               "Q_inventory_n_C":"invn","Q_inventory_p_C":"invp",
               "max_branch_step_residual_n_C":"max_step_n_C","max_branch_step_residual_p_C":"max_step_p_C",
               "max_branch_inventory_residual_n_C":"max_global_n_C","max_branch_inventory_residual_p_C":"max_global_p_C"}
    for raw,independent in zip(exported,summary):
        if (int(raw["cycle"]),raw["phase"],int(raw["accepted_step"])) != (independent["cycle"],independent["phase"],independent["accepted_step"]):
            raise ValueError("global conservation identity mismatch")
        for column,key in mapping.items():
            rounded("global export "+column,num(raw,column),independent[key],abs(independent["Q"]),F*math.fsum(initial[e]["n"] for e in areas))
    throughput=math.fsum(a["throughput"] for a in cumulative.values())
    inventory_global={}
    for k in ("n","p"):
        residual=totals[f"inv{k}"]-totals["Q"]
        inventory_global[k]=dict(residual_C=residual,absolute_bound_C=math.fsum(a[f"tol_{k}"] for a in cumulative.values()),
                                throughput_normalized_abs_error=abs(residual)/throughput if throughput>0 else None)
    return dict(case=str(case),elements=len(areas),records=len(groups),end_time_s=last_time,
                throughput_C=throughput,inventory_global=inventory_global,
                maximum_consumed_damage=maximum_used_damage,first_consumed_damage=first_consumed_damage,
                damage_left_refresh_intervals=source_refresh_count,**metrics),summary


def validate_fixed(case,constants):
    rows=read_rows(case/"fixed_state_comparison.csv")
    areas=mesh(case)
    groups={}
    for r in rows:
        groups.setdefault((int(r["cycle"]),r["phase"],num(r,"time_s"),r["scenario"]),[]).append(r)
    metrics=[]
    for key,block in groups.items():
        if {int(r["elem_id"]) for r in block} != areas.keys() or len(block)!=len(areas):
            raise ValueError(f"{key}: fixed-state element mapping mismatch")
        ref_total,var_total=0.,0.
        for variant in ("reference","variant"):
            valid_values={flag(r,f"{variant}_valid") for r in block}
            if len(valid_values)!=1:
                raise ValueError("fixed-state terminal validity varies across branches")
            if True in valid_values and len({num(r,f"V_{variant}_V") for r in block})!=1:
                raise ValueError("fixed-state common voltage varies across branches")
        differences=[]
        density_differences=[]
        weights=[]
        for r in block:
            beta=num(r,"beta"); area=beta*float(constants["A_cell_m2"])
            ir,iv=num(r,"I_reference_A"),num(r,"I_variant_A")
            rounded("fixed delta I",num(r,"delta_I_branch_A"),iv-ir,ir,iv)
            rounded("fixed j reference",num(r,"j_reference_A_m2"),ir/area)
            rounded("fixed j variant",num(r,"j_variant_A_m2"),iv/area)
            rounded("fixed delta j",num(r,"delta_j_macro_A_m2"),(iv-ir)/area,ir/area,iv/area)
            if key[3] not in ("S1_D0","S2_alpha2"):
                raise ValueError("unknown fixed-state scenario")
            for k in ("p","n"):
                if key[3]=="S1_D0":
                    close("S1 no damage",num(r,f"D{k}_variant"),0.,0.)
                    rounded("S1 fixed contact parameter",num(r,f"R{k}0_variant_Ohm"),num(r,f"R{k}0_reference_Ohm"))
                else:
                    close("S2 alpha",num(r,"alpha"),2.,0.)
                    rounded("S2 fixed damage",num(r,f"D{k}_variant"),num(r,f"D{k}_reference"))
                    rounded("S2 doubled contact parameter",num(r,f"R{k}0_variant_Ohm"),2*num(r,f"R{k}0_reference_Ohm"))
                num(r,f"Rcc_{k}_Ohm")
            for variant,current in (("reference",ir),("variant",iv)):
                if flag(r,f"{variant}_valid"):
                    num(r,f"V_{variant}_V")
                elif (not math.isnan(float(r[f"V_{variant}_V"])) or current!=0. or
                      num(r,"I_applied_A")!=0. or
                      not (num(r,f"Dp_{variant}")==1. or num(r,f"Dn_{variant}")==1.)):
                    raise ValueError("invalid undefined fixed-state zero-current terminal voltage")
            ref_total+=ir;var_total+=iv;differences.append(iv-ir);weights.append(beta)
            density_differences.append((ir-iv)/area)
        for value in (ref_total,var_total):
            close("fixed-state total current",value,num(block[0],"I_applied_A"),float(constants["I_typ_A"])*1e-10)
        mean=math.fsum(w*d for w,d in zip(weights,differences))
        item=dict(cycle=key[0],phase=key[1],time_s=key[2],scenario=key[3],I_applied_A=num(block[0],"I_applied_A"),
                            max_reference_damage=max(num(r,f"D{k}_reference") for r in block for k in ("p","n")),
                            max_abs_delta_I_A=max(abs(d) for d in differences),
                            weighted_mean_delta_I_A=mean,
                            weighted_std_delta_I_A=math.sqrt(math.fsum(w*(d-mean)**2 for w,d in zip(weights,differences))))
        if key[3]=="S1_D0":
            item["damage_effect_definition"]="actual damage minus D0; opposite of raw CSV delta"
            item["damage_effect_weighted_rms_j_A_m2"]=math.sqrt(math.fsum(w*d*d for w,d in zip(weights,density_differences)))
            applied=num(block[0],"I_applied_A")
            if applied!=0.:
                direction=1. if applied>0 else -1.
                partitions={"damaged":[],"undamaged":[]}
                for r in block:
                    name="damaged" if max(num(r,"Dp_reference"),num(r,"Dn_reference"))>0 else "undamaged"
                    partitions[name].append(num(r,"I_reference_A")-num(r,"I_variant_A"))
                item["load_direction_group_transfer"]={name:dict(elements=len(values),
                    signed_change_along_applied_A=direction*math.fsum(values),
                    max_abs_delta_I_A=max(abs(v) for v in values) if values else None) for name,values in partitions.items()}
                close("S1 group transfer compensation",math.fsum(direction*v for values in partitions.values() for v in values),0.,float(constants["I_typ_A"])*1e-10)
                item["load_direction_definition"]="sign(I_applied)*(I_actual-I_D0); positive means more load-aligned current; group signs are observations"
            else:
                item["load_direction_group_transfer"]=None
        metrics.append(item)
    return metrics


def validate_interface_profile(manifest):
    """The authorized synthetic factor is PCC strengths only; source baseline
    values are the n20 Case2 builder overrides in czm_cycling_n20.jl:230-252,
    not the unmodified Jellyroll library defaults or the run's own claim.
    """
    baseline=manifest["baseline_interface_parameters"]
    actual=manifest["interface_parameters"]
    fixed={"PCC":dict(sigma_max_Pa=6.97e6,tau_max_Pa=6.97e6,K_n_Pa_m=2.4e16,K_t_Pa_m=2.4e16,G_c_J_m2=50.6,G_c_t_J_m2=50.6),
           "NCC":dict(sigma_max_Pa=7.82e6,tau_max_Pa=7.82e6,K_n_Pa_m=1.2e16,K_t_Pa_m=1.2e16,G_c_J_m2=12.4,G_c_t_J_m2=12.4)}
    for label,table in (("baseline",baseline),("actual",actual)):
        for name,expected in fixed.items():
            p=table[name]
            for key,value in expected.items():
                required=6.6215e6 if label=="actual" and name=="PCC" and key in ("sigma_max_Pa","tau_max_Pa") else value
                close(f"{label} {name} fixed factor {key}",num(p,key),required,0.)
            rounded(f"{label} {name} delta0",num(p,"delta_0_m"),num(p,"sigma_max_Pa")/num(p,"K_n_Pa_m"))
            rounded(f"{label} {name} delta0t",num(p,"delta_0_t_m"),num(p,"tau_max_Pa")/num(p,"K_t_Pa_m"))
            rounded(f"{label} {name} deltac",num(p,"delta_c_m"),2*num(p,"G_c_J_m2")/num(p,"sigma_max_Pa"))
            rounded(f"{label} {name} deltact",num(p,"delta_c_t_m"),2*num(p,"G_c_t_J_m2")/num(p,"tau_max_Pa"))
        scales=table["scales"];p=table["PCC"]
        rounded(label+" CZM stress scale",num(scales,"sigma_czm_Pa"),num(p,"sigma_max_Pa"))
        rounded(label+" CZM separation scale",num(scales,"delta_czm_m"),2*num(p,"G_c_J_m2")/num(p,"sigma_max_Pa"))
        rounded(label+" CZM energy scale",num(scales,"G_czm_J_m2"),num(scales,"sigma_czm_Pa")*num(scales,"delta_czm_m"))
        rounded(label+" CZM stiffness scale",num(scales,"K_czm_Pa_m"),num(scales,"sigma_czm_Pa")/num(scales,"delta_czm_m"))
    return baseline,actual


def validate_run(directory):
    directory = Path(directory).resolve()
    with (directory/"manifest.toml").open("rb") as stream:
        manifest = tomllib.load(stream)
    if manifest["status"] != "simulation_and_export_complete_pending_csv_validation" or (directory/"exit_code.txt").read_text().strip() != "0":
        raise ValueError("run not completely exported; partial records are not full-run acceptance")
    if manifest["julia_version"]!="1.11.2" or manifest["threads"]!=1:
        raise ValueError("unexpected Julia version or thread count")
    if manifest["source_identity_before"]!=manifest["source_identity_after"]:
        raise ValueError("run source identity changed")
    constants = manifest["physics"]
    cases = sorted(directory.glob("C*_*/case2"))
    if {p.parent.name for p in cases}!={"C0_off","C1_on"}:
        raise ValueError("both C0/C1 case2 exports required")
    results = []
    series = {}
    common_initial=None
    common_geometry=None
    common_temperature=None
    common_interfaces=None
    modern_cooling="cool_method" in manifest or "_surface_" in directory.name
    cooling_report={}
    if modern_cooling:
        mode=manifest["cool_method"]
        if mode not in ("tab","surface") or ("_surface_" in directory.name and mode!="surface"):
            raise ValueError("cooling mode does not match the explicit run identity")
        tabheat=manifest["tabheat_active"]
        if not isinstance(tabheat,bool) or tabheat!=(mode=="tab"):
            raise ValueError("cooling mode/tab resistance heating contract mismatch")
        surface_h=num(manifest,"h_surface_W_m2_K")
        close("unchanged physical surface coefficient",surface_h,10.,0.)
        cooling_report=dict(cool_method=mode,h_surface_W_m2_K=surface_h,tabheat_active=tabheat)
    synthetic=directory.name.startswith("contact_current_n20_synthetic_damage_")
    if synthetic and manifest["profile"]!="synthetic_damage":
        raise ValueError("synthetic run missing its required profile identity")
    for case in cases:
        with (case/"case_manifest.toml").open("rb") as stream:
            case_manifest=tomllib.load(stream)
        config=case_manifest["configuration"]
        if modern_cooling:
            if config["cool_method"]!=mode or config["tabheat_active"] is not tabheat or config["h_tab_used"] is not (mode=="tab"):
                raise ValueError("case/root cooling or inactive-tab coefficient contract mismatch")
            close("C0/C1 physical surface coefficient",num(config,"h_surface_W_m2_K"),surface_h,0.)
        if synthetic:
            if config["profile"]!="synthetic_damage" or config["synthetic_damage"] is not True:
                raise ValueError("case synthetic profile identity mismatch")
            interface_tables=validate_interface_profile(case_manifest)
            if common_interfaces is None:
                common_interfaces=interface_tables
            elif common_interfaces!=interface_tables:
                raise ValueError("C0/C1 baseline/actual interface parameter tables differ")
        if case_manifest["physics"]!=constants or config["mix_heat"] or config["case_id"]!=2 or config["n_theta"]!=20:
            raise ValueError("unexpected physical constants, mixing heat or Case2/n20 configuration")
        if config["czm_model"]!="mix" or config["czm_method"]!="gp_basic" or config["viscous_tau_s"]!=5.:
            raise ValueError("unexpected CZM baseline configuration")
        if config["contact_enabled"] != (case.parent.name=="C1_on"):
            raise ValueError("contact configuration mismatch")
        if (case/"exit_code.txt").read_text().strip()!="0":
            raise ValueError("case simulation/export failed")
        geometry={name:read_rows(case/name) for name in ("mesh_nodes.csv","mesh_elements.csv","tab_nodes.csv")}
        initial={int(r["elem_id"]):(num(r,"N_n_mol"),num(r,"N_p_mol"))
                 for r in read_rows(case/"branch_current_audit.csv") if r["phase"]=="discharge" and int(r["accepted_step"])==0}
        temperatures={int(r["node_id"]):num(r,"T_K") for r in read_rows(case/"node_temperature.csv")
                      if r["phase"]=="discharge" and int(r["accepted_step"])==0}
        if not initial or not temperatures:
            raise ValueError("missing real initial accepted inventory/temperature")
        if len(geometry["mesh_nodes.csv"])!=config["thermal_nodes"] or temperatures.keys()!={int(r["node_id"]) for r in geometry["mesh_nodes.csv"]}:
            raise ValueError("initial temperature/node shape mismatch")
        if common_initial is None:
            common_initial,common_geometry,common_temperature=initial,geometry,temperatures
        elif initial!=common_initial or geometry!=common_geometry or temperatures!=common_temperature:
            raise ValueError("C0/C1 fresh initial inventories, temperature or mesh/tab geometry differ")
        result,values = validate_case(case,constants)
        if len(mesh(case))!=config["thermal_elements"]:
            raise ValueError("manifest thermal element count mismatch")
        result["phases"] = list(dict.fromkeys(r["phase"] for r in values))
        expected=["discharge"] if manifest["stage"]=="smoke" else ["discharge","rest1","charge","rest2"]
        result["planned_phase_coverage_complete"] = result["phases"]==expected
        result["planned_end_time_s"] = 60. if manifest["stage"]=="smoke" else 4800.
        result["planned_duration_reached"] = result["end_time_s"]==result["planned_end_time_s"]
        if case.parent.name=="C1_on":
            result["fixed_state"] = validate_fixed(case,constants)
        results.append(result)
        series[case.parent.name] = values
    return dict(run=str(directory),scope="accepted CSV interval and equation contracts; not experimental calibration",
                **cooling_report,
                charge_increment_observation_bound="256eps local source/step arithmetic plus current raw-addition, two physical-scale multiplications and output-subtraction forward rounding bounds; inventory remains 4096eps vs independent dtI",
                cases=results),series


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    args = parser.parse_args()
    try:
        report,_ = validate_run(args.run)
        print(json.dumps(dict(passed=True,**report),indent=2))
    except (ValueError,KeyError,OSError,OverflowError) as error:
        print(json.dumps(dict(passed=False,error=str(error)),indent=2),file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
