# Read saved evidence only; never calls a solver.
using Serialization, TOML, Statistics
outdir=abspath(ARGS[1])
include(joinpath(@__DIR__,"..","example","czm_cycling_n20.jl"))
# Register the exact parameter closure definitions used by the original probe/setup.
# This constructs fresh configuration only; it never calls Solve or solve_phase.
probe=JuBat.ChooseCell("Jellyroll");tc=TAB_CASES[2]
h_tab=probe.cell.h*probe.cell.cooling_surface/(2*4e-3*L_BASE)
registered=build_tab_case(tc,theta_pos_for(tc.theta_kind,spiral_theta_range(probe)),h_tab,outdir,nothing;
    n_theta=20,n_cycles=1,
    iter_method="gp_basic",tau_seconds="5")
config=open(deserialize,joinpath(outdir,"configuration.bin"))
initial=open(deserialize,joinpath(outdir,"initial_accepted.bin"))
snaps=open(deserialize,joinpath(outdir,"czm_snapshots.bin"))
phase_results=Dict(label=>open(deserialize,joinpath(outdir,label*"_phase_result.bin")) for label in ("discharge","rest1"))
lines=readlines(joinpath(outdir,"phase_summary.csv"));cols=split(lines[1],',')
phases=Dict{String,Any}()
for line in lines[2:end]
    values=split(line,',');label=values[1];entry=Dict{String,Any}()
    for (col,value) in zip(cols[2:end],values[2:end])
        entry[col]=col=="termination_reason" ? value : col in ("n_fractured_gp","n_recorded_times") ? parse(Int,value) : parse(Float64,value)
    end
    entry["n_time_intervals_excluding_initial"]=length(phase_results[label].solve_result["time [s]"])-1
    entry["n_recorded_mechanical_snapshots"]=count(s->s.phase==label,snaps)
    phases[label]=entry
end
cm=config.mesh["czm"];tm=config.mesh["thermal2D"]
metrics=Dict{String,Any}("source_head"=>readchomp(`git rev-parse HEAD`),"run_directory"=>outdir,"exit_code"=>parse(Int,strip(read(joinpath(outdir,"exit_code.txt"),String))),
    "scope"=>"Task75 Case2 discharge/rest candidate; not a full cycle or complete physical acceptance",
    "damage_count_threshold"=>"D > 0.0 (strictly positive)","stress_definition"=>"element-center recovered stress; vonMises history is not J2 GP maximum",
    "mesh"=>Dict("n_theta"=>20,"thermal_elements"=>size(tm.element,1),"thermal_nodes"=>size(tm.node,1),"cohesive_elements"=>length(cm.cohesive_elements),"mechanical_bulk_elements"=>size(cm.bulk_element,1),"mechanical_nodes"=>size(cm.node,1)),
    "initial"=>Dict("t_global_s"=>initial.t_global,"gp_history_present"=>(initial.mech.gp_damage_states!==nothing),"mechanics_initialized"=>initial.mech.mechanics_initialized,"element_D_max"=>maximum(s.D for s in initial.mech.damage_states),"element_Dv_max"=>maximum(s.D_visc for s in initial.mech.damage_states),"T_min_K"=>minimum(initial.y[end-size(tm.node,1)+1:end])*config.param.scale.T_ref,"T_max_K"=>maximum(initial.y[end-size(tm.node,1)+1:end])*config.param.scale.T_ref),
    "phases"=>phases)
interfaces=Dict{String,Any}()
open(joinpath(outdir,"interface_damage_summary.csv"),"w") do io
    println(io,"phase,interface,n_elements,n_elements_D_gt0,element_D_max,element_D_mean,element_Dv_max,n_elements_fractured,n_gp,n_gp_D_gt0,gp_D_max,gp_D_mean,gp_Dv_max,n_gp_fractured")
    for label in ("discharge","rest1"),iface in (:PE_PCC,:NE_NCC)
        ms=phase_results[label].final_state.mech
        ids=findall(e->e.interface_type==iface,cm.cohesive_elements)
        el=ms.damage_states[ids];gp=vec(ms.gp_damage_states[ids,:])
        row=(label,string(iface),length(el),count(s->s.D>0,el),maximum(s.D for s in el),mean(s.D for s in el),maximum(s.D_visc for s in el),count(s->s.fractured,el),length(gp),count(s->s.D>0,gp),maximum(s.D for s in gp),mean(s.D for s in gp),maximum(s.D_visc for s in gp),count(s->s.fractured,gp))
        println(io,join(row,','))
        interfaces[label*"_"*string(iface)]=Dict("n_elements"=>length(el),"n_elements_D_gt0"=>count(s->s.D>0,el),"element_D_max"=>maximum(s.D for s in el),"element_D_mean"=>mean(s.D for s in el),"element_Dv_max"=>maximum(s.D_visc for s in el),"n_elements_fractured"=>count(s->s.fractured,el),"n_gp"=>length(gp),"n_gp_D_gt0"=>count(s->s.D>0,gp),"gp_D_max"=>maximum(s.D for s in gp),"gp_D_mean"=>mean(s.D for s in gp),"gp_Dv_max"=>maximum(s.D_visc for s in gp),"n_gp_fractured"=>count(s->s.fractured,gp))
    end
end
metrics["interfaces"]=interfaces
first_damage=findfirst(s->any(>(0.0),s.damage),snaps)
first_damage===nothing && error("No recorded nonzero damage snapshot in this damage baseline")
s=snaps[first_damage];global_time=phase_results[s.phase].t_start+s.time_s
metrics["first_recorded_nonzero_element_damage_snapshot"]=Dict("snapshot_index"=>first_damage,"phase"=>s.phase,"phase_local_s"=>s.time_s,"global_s"=>global_time,"max_element_D"=>maximum(s.damage),"meaning"=>"first recorded nonzero-damage snapshot, not exact continuous initiation time")
open(io->TOML.print(io,metrics;sorted=true),joinpath(outdir,"metrics.toml"),"w")
println("READ_SAVED_ONLY: phases=",phases)
println("INTERFACES: ",interfaces)
println("FIRST_RECORDED_NONZERO: ",metrics["first_recorded_nonzero_element_damage_snapshot"])
println("MESH: ",metrics["mesh"])

# Check the actual saved time/stress columns without advancing any physics.
stress_keys=("diffusion stress xx [Pa]","diffusion stress yy [Pa]",
    "diffusion stress xy [Pa]","diffusion stress vonMises [Pa]")
contracts=Dict{String,Any}()
for label in ("discharge","rest1")
    phase=phase_results[label];sr=phase.solve_result;t=vec(sr["time [s]"])
    phase_snaps=filter(s->s.phase==label,snaps)
    snap_times=[s.time_s for s in phase_snaps]
    @assert length(phase_snaps)==length(t)-1
    @assert snap_times==t[2:end]
    @assert all(isapprox(s.mechanical_dt_s, dt; rtol=0, atol=8eps(max(abs(t[end]), 1.0)))
        for (s, dt) in zip(phase_snaps, diff(t)))
    @assert t[1]==0.0 && t[end]==phase.duration
    @assert phase.final_state.t_global==phase.t_end==phase.t_start+phase.duration
    @assert isapprox(t[2],36e-6;rtol=0,atol=1e-15)
    contracts[label]=Dict("n_initial_columns"=>1,"n_accepted_intervals"=>length(t)-1,
        "n_mechanical_snapshots"=>length(phase_snaps),"first_accepted_interval_s"=>t[2]-t[1],
        "local_end_s"=>t[end],"global_end_s"=>phase.final_state.t_global,
        "snapshot_times_match_accepted_endpoints"=>true,
        "last_eigenstrain_present"=>(phase.final_state.mech.last_eigenstrain!==nothing))
end
discharge=phase_results["discharge"];rest=phase_results["rest1"]
@assert all(key->all(isnan,discharge.solve_result[key][:,1]),stress_keys)
@assert all(key->all(isfinite,discharge.solve_result[key][:,2:end]),stress_keys)
@assert all(key->all(isfinite,rest.solve_result[key]),stress_keys)
@assert all(key->rest.solve_result[key][:,1]==discharge.solve_result[key][:,end],stress_keys)
contracts["stress_seam"]=Dict("fresh_initial_all_nan"=>true,"all_successful_columns_finite"=>true,
    "rest_initial_equals_discharge_final"=>true)
open(io->TOML.print(io,contracts;sorted=true),joinpath(outdir,"saved_time_stress_contracts.toml"),"w")
println("SAVED_TIME_STRESS_CONTRACTS: ",contracts)

