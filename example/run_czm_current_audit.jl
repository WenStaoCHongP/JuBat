# Run the existing cycling example and export physical branch-current evidence.
include(joinpath(@__DIR__, "czm_cycling.jl"))
using Serialization

function export_current_audit(run)
    (; result, case, outdir) = run
    areas = case.mesh["thermal2D element area"]
    a0 = areas ./ sum(areas)
    scale = case.param.scale.I_typ
    open(joinpath(outdir, "branch_current_audit.csv"), "w") do io
        println(io, "cycle,phase,record_idx,time_s,elem_id,I_applied_A,I_typ_A,I_e,a_reference,a_effective,D_consumed,I_branch_A,gamma,converged,status")
        for cr in result.cycle_results, (name, ph) in
            (("discharge", cr.discharge), ("rest1", cr.rest1), ("charge", cr.charge), ("rest2", cr.rest2))
            sr = ph.solve_result
            currents = sr["thermal2D element current"]
            branch = sr["thermal2D element branch current [A]"]
            factors = sr["thermal2D branch area factor"]
            times = cycling_csv_times(ph, size(currents, 2))
            applied = vec(sr["cell current [A]"])
            gamma = sr["thermal2D total effective area factor"]
            converged = sr["thermal2D Vsolve converged"]
            status = sr["thermal2D Vsolve status"]
            size(currents) == size(branch) == size(factors) || error("current history shapes differ")
            length(times) == length(applied) == length(gamma) == length(converged) == length(status) || error("current history times differ")
            for k in eachindex(times), e in eachindex(a0)
                # This is the damage actually consumed by the branch solve, not a later mechanical snapshot.
                consumed = 1 - factors[e,k] / a0[e]
                println(io, join((cr.cycle_idx,name,k,times[k],e,applied[k],scale,currents[e,k],
                    a0[e],factors[e,k],consumed,branch[e,k],gamma[k],converged[k],status[k]), ','))
            end
        end
    end

    # Fixed-state counterfactual: same phase-end chemistry, temperature and imposed
    # current; only the damage-to-area coupling is switched off. No trajectory rerun.
    open(joinpath(outdir, "damage_current_counterfactual.csv"), "w") do io
        println(io, "cycle,phase,time_s,elem_id,D_mapped,I_applied_A,I_on_A,I_off_A,a_on,a_off,V_on_V,V_off_V")
        for cr in result.cycle_results, (name, ph) in
            (("discharge", cr.discharge), ("rest1", cr.rest1), ("charge", cr.charge), ("rest2", cr.rest2))
            state = ph.final_state
            nchem = case.index["SPMe chemical block length"]
            chemistry = [view(state.y, (e-1)*nchem+1:e*nchem) for e in eachindex(a0)]
            temperatures = JuBat.element_nodal_mean(case.mesh["thermal2D"], JuBat.get_thermal_dofs(state.y, case))
            damage = JuBat.map_czm_damage_to_thermal(case.mesh["czm"], state.mech.damage_states, length(a0))
            applied = last(ph.solve_result["cell current [A]"])
            on = Dict{String,Union{Array{Float64},Float64}}()
            off = Dict{String,Union{Array{Float64},Float64}}()
            original = case.opt.czm.area_loss_enabled
            try
                case.opt.czm.area_loss_enabled = true
                JuBat.solve_branch_currents(case,on,ph.duration/case.param.scale.t0,applied/scale,areas,temperatures; yt_chem=chemistry,D_elem=damage)
                case.opt.czm.area_loss_enabled = false
                JuBat.solve_branch_currents(case,off,ph.duration/case.param.scale.t0,applied/scale,areas,temperatures; yt_chem=chemistry,D_elem=damage)
            finally
                case.opt.czm.area_loss_enabled = original
            end
            for e in eachindex(a0)
                println(io,join((cr.cycle_idx,name,ph.t_end,e,damage[e],applied,
                    on["thermal2D element branch current [A]"][e],off["thermal2D element branch current [A]"][e],
                    on["thermal2D branch area factor"][e],off["thermal2D branch area factor"][e],
                    on["thermal2D common voltage V"],off["thermal2D common voltage V"]),','))
            end
        end
    end
end

function run_current_audit()
    ENV["JUBAT_CYCLES"] = "1"
    ENV["JUBAT_CZM_METHOD"] = "gp_basic"
    ENV["JUBAT_CZM_TAU_SECONDS"] = "5"
    ENV["JUBAT_AREA_LOSS"] = "1"
    ENV["JUBAT_SNAPSHOT_CYCLES"] = "1"
    ENV["JUBAT_EXPORT_FIELD_DATA"] = "1"
    outdir = joinpath(@__DIR__, "..", "output", "czm_cycling", ENV["JUBAT_RUN_TAG"])
    mkpath(outdir)
    original_observer = JuBat.branch_consumption_observer[]
    # Evaluation diagnostics include trial calls; accepted history is exported separately.
    open(joinpath(outdir,"branch_evaluations.csv"),"w") do io
        println(io,"evaluation,phase_local_time_normalized,I_total_normalized,gamma,D_consumed_max,residual_normalized")
        count = 0
        JuBat.branch_consumption_observer[] = event -> begin
            count += 1
            println(io,join((count,event.t,event.I_total,event.gamma,maximum(event.D_elem),sum(event.a .* event.I_e)-event.I_total),','))
            flush(io)
        end
        try
            run = main()
            serialize(joinpath(outdir,"phase_end_states.bin"), [(cr.cycle_idx,ph.phase_type,ph.final_state) for cr in run.result.cycle_results for ph in (cr.discharge,cr.rest1,cr.charge,cr.rest2)])
            @assert !run.case.opt.czm.geo_nonlinear && !run.case.opt.czm.j2_plasticity
            @assert run.case.opt.czm.area_loss_enabled && run.case.opt.czm.viscous_enabled
            export_current_audit(run)
            println("CURRENT_AUDIT_EXPORT_COMPLETE: ",outdir)
        finally
            JuBat.branch_consumption_observer[] = original_observer
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_current_audit()
end
