#=
选定基准边界（fixed_xy_S0_E1_omit_a）的多循环真实耦合工况入口。
保留生产 CycleResult/SOH/停止合同、相位结果、末态 GP 历史和区域损伤输出。
逐次分流消费、力学事件及末次结果牵引/分离诊断已退役。
用法：julia -t8 --startup-file=no --project=. example/check_selected_boundary_multicycle.jl [--case=BRIDGE_1 ...]
=#
include(joinpath(@__DIR__, "check_mechanical_boundary_branches.jl"))

const SBM_OUTPUT = normpath(joinpath(@__DIR__, "..", "output", "check_selected_boundary_multicycle"))
const SBM_SELECTED_THERMAL_ELEM = 1

const SBM_CASES = [
    (; id="BRIDGE_1",    cycles=1,  area_loss=true),
    (; id="BRIDGE_OFF_1",cycles=1,  area_loss=false),
    (; id="MAIN_ON_5",   cycles=5,  area_loss=true),
    (; id="CTRL_OFF_5",  cycles=5,  area_loss=false),
    (; id="MAIN_ON_12",  cycles=12, area_loss=true),
    (; id="CTRL_OFF_12", cycles=12, area_loss=false),
]

mutable struct SohCarrier
    soh::Vector{Float64}
    initial_capacity::Float64
end

function region_of(r, rmin, rmax)
    f = (r - rmin) / (rmax - rmin)
    f < 1 / 3 ? "inner" : f < 2 / 3 ? "middle" : "outer"
end

function export_selected_element_identity(case, outdir)
    tm = case.mesh["thermal2D"]
    e = SBM_SELECTED_THERMAL_ELEM
    nodes = tm.element[e, :]
    L = case.param.scale.L
    xs = [tm.node[n, 1] for n in nodes] .* L
    ys = [tm.node[n, 2] for n in nodes] .* L
    cm = case.mesh["czm"]
    coh_ids = findall(==(e), [cm.czm_submesh.thermal_elem_map[c.host_outer_elem] for c in cm.cohesive_elements])
    open(joinpath(outdir, "selected_element_identity.csv"), "w") do f
        println(f, "thermal_elem,node1,node2,node3,node4,x_min_m,x_max_m,y_min_m,y_max_m,centroid_r_m")
        println(f, "$e,$(nodes[1]),$(nodes[2]),$(nodes[3]),$(nodes[4]),$(minimum(xs)),$(maximum(xs)),$(minimum(ys)),$(maximum(ys)),$(hypot(mean(xs), mean(ys)))")
        println(f, "cohesive_map,elem,iface,material_layer,winding_turn,x_m,y_m,r_m,length_m")
        for c in coh_ids
            ce = cm.cohesive_elements[c]
            ns = vcat(ce.nodes_bottom, ce.nodes_top)
            x = sum(cm.node[ns, 1]) / length(ns) * L
            y = sum(cm.node[ns, 2]) / length(ns) * L
            println(f, "cohesive_map,$c,$(ce.interface_type),$(cm.czm_submesh.material_type[ce.host_outer_elem]),$(cm.czm_submesh.winding_turn[ce.host_outer_elem]),$x,$y,$(hypot(x, y)),$(ce.length)")
        end
    end
    return length(coh_ids)
end

function export_gp_phaseend(case, accepted, outdir, cycle, label)
    ms = accepted.mech
    G = ms.gp_damage_states
    cm = case.mesh["czm"]
    L, δ_czm = case.param.scale.L, case.param.scale.δ_czm
    rmin, rmax = extrema(hypot.(cm.node[:,1], cm.node[:,2])) .* L
    open(joinpath(outdir, "gp_snapshots_phaseend.csv"), "a") do f
        for k in eachindex(cm.cohesive_elements)
            ce = cm.cohesive_elements[k]
            ns = vcat(ce.nodes_bottom, ce.nodes_top)
            x = sum(cm.node[ns, 1]) / length(ns) * L
            y = sum(cm.node[ns, 2]) / length(ns) * L
            θ = atan(y, x) < 0 ? atan(y, x) + 2π : atan(y, x)
            turn = cm.czm_submesh.winding_turn[ce.host_outer_elem]
            for g in 1:size(G,2)
                s = G[k,g]
                println(f, "$cycle,$label,$k,$g,$(ce.interface_type),$turn,$x,$y,$(hypot(x,y)),$θ,$(region_of(hypot(x,y), rmin, rmax))," *
                        "$(s.D),$(s.D_visc),$(s.fractured),$(s.δ_max_n*δ_czm),$(s.δ_max_t*δ_czm),$(s.δ_max_eff*δ_czm)," *
                        "$(ce.length)")
            end
        end
    end
    return nothing
end

function run_case(spec, outdir)
    mkpath(outdir)
    t_all = time()
    case = build_collection_case(outdir)
    runtime = Dict{String,Any}()
    czm = case.opt.czm
    czm.fix_inner, czm.fix_start, czm.fix_end = false, false, true
    czm.endpoint_variant = :omit_a
    czm.area_loss_enabled = spec.area_loss
    boundary = JuBat.resolve_mechanical_bc(case.mesh["czm"], case.param, czm; opt=case.opt)
    length(boundary.nodes) == 92 || error("boundary node count $(length(boundary.nodes)) != 92 (nθ=80 baseline)")
    haskey(boundary.nodes, boundary.a) && error("baseline requires a free")
    write_csv(joinpath(outdir, "constraint_nodes.csv"), ("node","mode","sources"),
        ((n,m,join(get(boundary.provenance,n,Symbol[]),"|")) for (n,m) in sort(collect(boundary.nodes))))
    sources = source_identity()
    write_csv(joinpath(outdir, "source_identity.csv"), ("source_relative_path","sha256"),
        (r for r in vcat(sources, [(path="example/check_selected_boundary_multicycle.jl",
            sha256=bytes2hex(sha256(read(@__FILE__))))])))
    n_coh_map = export_selected_element_identity(case, outdir)
    I_typ = case.param.scale.I_typ
    t0 = case.param.scale.t0

    soh_carrier = SohCarrier(Float64[], 0.0)
    manifest_extra = Dict{String,Any}()
    # --- 逐相位运行（含热重置记录、SOH/终止契约） ---
    steps_io = open(joinpath(outdir, "steps.csv"), "w")
    println(steps_io, "cycle,phase,step,time_s,voltage_V,D_max")
    phase_io = open(joinpath(outdir, "phase_summary.csv"), "w")
    println(phase_io, "cycle,phase,t_start_s,t_end_s,duration_s,terminated_by,V_start,V_end,T_max_K,D_max,D_mean,wall_s,reset_T_before_phase,T_mean_pre_reset_K,T_mean_post_reset_K")
    open(joinpath(outdir, "phase_end_currents.csv"), "w") do f
        println(f, "cycle,phase,elem,I_e,I_eq_A") end
    open(joinpath(outdir, "gp_snapshots_phaseend.csv"), "w") do f
        println(f, "cycle,phase,elem,gp,iface,winding_turn,x_m,y_m,r_m,theta_rad,region,D,D_visc,fractured," *
            "delta_max_n_m,delta_max_t_m,delta_max_eff_m,length_weight_m") end
    open(joinpath(outdir, "regional_damage_phaseend.csv"), "w") do f
        println(f, "cycle,phase,iface,region,elements,D_max,D_mean,damaged_elements") end
    open(joinpath(outdir, "cycle_summary.csv"), "w") do f
        println(f, "case,cycle,capacity_charge_Ah,capacity_discharge_Ah,coulombic_efficiency,D_max_end,n_fractured,T_max,SOH,Q_abs_Ah,EFC,stop_reason") end

    cycle_opt = diagnostic_cycle_options()
    phase_specs = (("discharge",JuBat.PHASE_DISCHARGE,cycle_opt.t_discharge),
        ("rest1",JuBat.PHASE_REST,cycle_opt.t_rest1),
        ("charge",JuBat.PHASE_CHARGE,cycle_opt.t_charge),
        ("rest2",JuBat.PHASE_REST,cycle_opt.t_rest2))
    state = nothing
    completed_cycles, stop_reason, error_text, last_phase_done = 0, "all_cycles_complete", "", ""
    Q_abs_Ah = 0.0
    try
        for cycle in 1:spec.cycles
            cycle_phases = Dict{String,Any}()
            for (label,phase,dur) in phase_specs
                t0p = time()
                pr = JuBat.solve_phase(case, phase, dur, state;
                    variables=runtime, dt_range=cycle_opt.dt_cycle, czm_cycle=cycle)
                wall = time() - t0p
                state = pr.final_state
                cycle_phases[label] = pr
                last_phase_done = label
                Q_abs_Ah += pr.capacity
                sr = pr.solve_result
                tvec, V, D = sr["time [s]"], sr["cell voltage [V]"], sr["czm D_max"]
                for k in eachindex(tvec)
                    println(steps_io, "$cycle,$label,$k,$(pr.t_start + tvec[k] - tvec[1]),$(V[k]),$(D[k])")
                end
                Ie = sr["thermal2D element current"][:, end]
                open(joinpath(outdir, "phase_end_currents.csv"), "a") do f
                    for e in eachindex(Ie)
                        println(f, "$cycle,$label,$e,$(Ie[e]),$(Ie[e]*I_typ)")
                    end
                end
                Dm = maximum(s.D for s in runtime["accepted"].mech.damage_states)
                Dmean = mean(s.D for s in runtime["accepted"].mech.damage_states)
                T_entry=mean(sr["thermal2D temperature at nodes [K]"][:,1])
                println(phase_io, "$cycle,$label,$(pr.t_start),$(pr.t_end),$(pr.duration),$(pr.terminated_by)," *
                        "$(pr.V_start),$(pr.V_end),$(pr.T_max),$Dm,$Dmean,$(round(wall;digits=1)),false,$T_entry,$T_entry")
                export_gp_phaseend(case, runtime["accepted"], outdir, cycle, label)
                # 区域损伤（半径三分）
                cm = case.mesh["czm"]
                rs = [hypot(cm.node[c.nodes_bottom[1],1], cm.node[c.nodes_bottom[1],2]) * case.param.scale.L
                      for c in cm.cohesive_elements]
                rmin, rmax = extrema(hypot.(cm.node[:,1], cm.node[:,2])) .* case.param.scale.L
                buckets = Dict{Tuple{Symbol,String},Vector{Float64}}()
                for (k,c) in enumerate(cm.cohesive_elements)
                    push!(get!(buckets, (c.interface_type, region_of(rs[k], rmin, rmax)), Float64[]),
                        runtime["accepted"].mech.damage_states[k].D)
                end
                open(joinpath(outdir, "regional_damage_phaseend.csv"), "a") do f
                    for key in sort(collect(keys(buckets)); by = k -> (string(k[1]), k[2]))
                        v = buckets[key]
                        println(f, "$cycle,$label,$(key[1]),$(key[2]),$(length(v)),$(maximum(v)),$(sum(v)/length(v)),$(count(>(1e-8), v))")
                    end
                end
                println("[$(spec.id)] CYCLE=$cycle PHASE=$label t_end=$(pr.t_end) term=$(pr.terminated_by) D_max=$Dm wall=$(round(wall;digits=1))s")
            end
            # B1/R2：生产循环契约——SOH/容量更新与终止检查（复用 CyclePostProcess 生产函数）
            cycle_result = JuBat.CycleResult(cycle, cycle_phases["charge"], cycle_phases["rest1"],
                cycle_phases["discharge"], cycle_phases["rest2"],
                cycle_phases["charge"].capacity, cycle_phases["discharge"].capacity,
                cycle_phases["discharge"].capacity / max(cycle_phases["charge"].capacity, eps()) * 100.0,
                maximum(s.D for s in runtime["accepted"].mech.damage_states),
                mean(s.D for s in runtime["accepted"].mech.damage_states),
                count(s.fractured for s in runtime["accepted"].mech.damage_states),
                maximum(cycle_phases[p].T_max for p in ("discharge","rest1","charge","rest2")))
            initial_capacity, current_soh = JuBat.update_soh_and_capacity!(soh_carrier, cycle, cycle_result, soh_carrier.initial_capacity)
            efc = Q_abs_Ah / (2.0 * 5.0)
            should_stop, soh_hit = JuBat.check_cycle_termination(cycle, cycle_result, runtime["accepted"].mech,
                current_soh, case.opt.czm.soh_threshold)
            stop_label = should_stop ? (soh_hit ? "soh_threshold" : "fractured_majority") : "continue"
            open(joinpath(outdir, "cycle_summary.csv"), "a") do f
                println(f, "$(spec.id),$cycle,$(cycle_result.capacity_charge),$(cycle_result.capacity_discharge)," *
                        "$(cycle_result.coulombic_efficiency),$(cycle_result.D_max_end),$(cycle_result.n_fractured)," *
                        "$(cycle_result.T_max),$current_soh,$Q_abs_Ah,$efc,$stop_label")
            end
            completed_cycles = cycle
            if should_stop
                stop_reason = stop_label
                break
            end
        end
    catch err
        stop_reason = "failed"
        error_text = sprint(showerror, err)
        println("[$(spec.id)] FAILED after cycle $completed_cycles (last phase done: $last_phase_done): $error_text")
    finally
        close(steps_io); close(phase_io)
        manifest_extra = Dict("completed_cycles"=>completed_cycles, "stop_reason"=>stop_reason,
            "error"=>error_text, "last_phase_done"=>last_phase_done,
            "total_wall_s"=>round(time() - t_all; digits=1),
            "Q_abs_Ah"=>Q_abs_Ah, "EFC"=>Q_abs_Ah / 10.0)
    end
    # 选定单元身份核对（5.5）：损伤映射位置须仍在此热单元
    D_elem_check = JuBat.map_czm_damage_to_thermal(case.mesh["czm"], runtime["accepted"].mech.damage_states,
        size(case.mesh["thermal2D"].element,1))
    open(joinpath(outdir, "run_manifest.toml"), "w") do io
        TOML.print(io, merge(Dict("schema"=>"JuBat selected-boundary multicycle v1 (review1 rework)",
            "case"=>spec.id, "created_at"=>string(now()), "cycles_requested"=>spec.cycles,
            "area_loss_enabled"=>spec.area_loss, "temperature_policy"=>"inherit",

            "boundary"=>Dict("outer_bc"=>"fixed_xy","fix_inner"=>false,"fix_start"=>false,
                "fix_end"=>true,"endpoint_variant"=>"omit_a"),
            "constrained_nodes"=>length(boundary.nodes), "outer_count"=>boundary.outer_count,
            "a_node"=>boundary.a, "a_fixed"=>haskey(boundary.nodes,boundary.a),
            "b_node"=>boundary.b, "b_fixed"=>haskey(boundary.nodes,boundary.b),
            "ntheta"=>80, "thermal_elements"=>size(case.mesh["thermal2D"].element,1),
            "cohesive_elements"=>length(case.mesh["czm"].cohesive_elements),
            "bulk_elements"=>size(case.mesh["czm"].bulk_element,1),
            "source_hash"=>bytes2hex(sha256(string(sources))),
            "runner_sha256"=>bytes2hex(sha256(read(@__FILE__))),
            "config_hash"=>serialized_hash(options_identity(czm)),
            "review1_rework"=>true,
            "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
            "selected_thermal_elem"=>SBM_SELECTED_THERMAL_ELEM,
            "selected_elem_cohesive_count"=>n_coh_map,
            "selected_elem_D_final"=>D_elem_check[SBM_SELECTED_THERMAL_ELEM],
            "I_typ_A"=>I_typ, "current_units"=>"I_e dimensionless (sum(w*I_e)=I_total); I_eq_A=I_e*I_typ; I_contrib_A=w*I_eq_A"),
            manifest_extra))
    end
    open(joinpath(outdir, "report.md"), "w") do f
        println(f, "# $spec.id — review1 rework run\n")
        println(f, "- Boundary: fixed_xy / S0 / E1 / omit_a; constrained nodes $(length(boundary.nodes)) (a free, b via end).")
        println(f, "- Cycles: $completed_cycles/$(spec.cycles); stop=$stop_reason; wall $(round(time()-t_all;digits=1)) s; "
                  * "生产相位与最终状态输出。")
        println(f, "- area_loss=$(spec.area_loss), 温度逐相位继承; nθ=80; gp_basic+τ=5 s.")
        println(f, "- Selected thermal elem $SBM_SELECTED_THERMAL_ELEM: $n_coh_map cohesive elements mapped; final D_elem=$(D_elem_check[SBM_SELECTED_THERMAL_ELEM]).")
        if error_text != ""
            println(f, "- Error: ```$(error_text)```")
        end
        println(f, "\n证据：run_manifest / constraint_nodes / source_identity(+runner) / selected_element_identity / "
                  * "steps / phase_summary / phase_end_currents(I_e,I_eq_A) / gp_snapshots_phaseend / "
                  * "regional_damage / cycle_summary(容量/SOH/Q_abs/EFC)。")
    end
    println("[$(spec.id)] DONE cycles=$completed_cycles/$(spec.cycles) stop=$stop_reason wall=$(round(time()-t_all;digits=1))s")
    return stop_reason == "all_cycles_complete"
end

function main(args=ARGS)
    wanted = String[]
    out_tag = "review1_rework"
    for arg in args
        startswith(arg,"--case=") ? push!(wanted,split(arg,"=";limit=2)[2]) :
        startswith(arg,"--out=") ? (out_tag = split(arg,"=";limit=2)[2]) :
        throw(ArgumentError("unknown argument: $arg"))
    end
    isempty(wanted) && (wanted = ["BRIDGE_1"])
    known = [c.id for c in SBM_CASES]
    unknown = setdiff(wanted, known)
    isempty(unknown) || throw(ArgumentError("unknown case(s) $(join(unknown, ",")); valid: $(join(known, ", ")))"))
    all_ok = true
    for spec in SBM_CASES
        spec.id in wanted || continue
        all_ok &= run_case(spec, joinpath(SBM_OUTPUT, spec.id, out_tag))
    end
    return all_ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    main() || exit(1)
end
