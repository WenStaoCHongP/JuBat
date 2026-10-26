# Replay only discharge; capture accepted left-state branch inputs and isolate spatial effects.
# No production equations or state updates are changed. Outputs are diagnostic counterfactuals.
include(joinpath(@__DIR__, "czm_cycling.jl"))
using Serialization, Statistics, LinearAlgebra, SHA

const SOURCE_RUN = joinpath(@__DIR__, "..", "output", "czm_cycling", "gp_visc_area_n80_c1_baseline_bc_h30_scaled_20261026_200544")
const DIAG_DIR = joinpath(@__DIR__, "..", "output", "diagnose_current_correlation")

# Reuse the exact example setup, stopping before solve_cycling; no second parameter set.
source = read(joinpath(@__DIR__, "czm_cycling.jl"), String)
@assert sha256(source) == sha256(read(joinpath(SOURCE_RUN, "czm_cycling_source.jl"), String))
setup_start = findfirst("function main(;", source)
setup_end = findfirst("    mechanical_seed=", source)
setup = replace(source[first(setup_start):prevind(source, first(setup_end))], "function main(;" => "function diagnostic_case(;")
Base.include_string(Main, setup * "\n return case\nend\n", joinpath(@__DIR__, "diagnostic_case_from_verified_source.jl"))

function coefficients(case, chemistry, temperature)
    mn, mp, ms = (case.mesh[k] for k in ("negative electrode", "positive electrode", "separator"))
    cs, ps = NamedTuple[], NamedTuple[]
    for (y, T) in zip(chemistry, temperature)
        v = Dict{String,Union{Array{Float64},Float64}}()
        for side in ("negative", "positive")
            key = "$side particle surface lithium concentration"
            v[key] = y[case.index[key]]
        end
        for (region, mesh) in (("negative electrode",mn),("positive electrode",mp),("separator",ms))
            ce = y[case.index["electrolyte lithium concentration in $region"]]
            v["electrolyte lithium concentration at $region Gauss point"] = sum(mesh.gs.Ni .* ce[mesh.element[mesh.gs.ele,:]], dims=2)
        end
        p = JuBat.compute_prefactors(v, case.param, mn, mp, ms)
        push!(ps,p)
        push!(cs,JuBat.compute_element_coefficients(T,case.param,p,case.param.cell.T0))
    end
    return cs, ps
end

function solve_coefficients(cs, a)
    gamma=sum(a); w=a/gamma; target=1/gamma
    I=fill(target,length(a))
    V=mean(JuBat.branch_voltage(c, i) for (c,i) in zip(cs,I))
    V, ok, iters=JuBat.newton_iteration(I,V,length(a),w,target,cs)
    @assert ok && abs(dot(a,I)-1)<1e-10
    return I,V
end

function analyze_capture(case, snap, summary, details)
    n=case.index["SPMe chemical block length"]
    ne=length(snap.a)
    chemistry=[snap.y[(e-1)*n+1:e*n] for e in 1:ne]
    T=snap.T
    weights=snap.areas/sum(snap.areas)
    Tbar=fill(dot(weights,T),ne)
    chembar=sum(weights[e]*chemistry[e] for e in 1:ne)
    cs,ps=coefficients(case,chemistry,T)
    original,V=solve_coefficients(cs,snap.a)
    @assert maximum(abs.(original-snap.I))<1e-10
    hot,cold=argmax(T),argmin(T)
    phi=case.param.scale.phi
    density_scale=case.param.scale.I_typ/case.param_dim.cell.area
    un=[p.u_n_ref_val for p in ps]; up=[p.u_p_ref_val for p in ps]
    modes=[("original",cs,snap.a),
        ("uniform_temperature",coefficients(case,chemistry,Tbar)[1],snap.a),
        ("uniform_chemistry",coefficients(case,fill(chembar,ne),T)[1],snap.a),
        ("area_feedback_off",cs,weights),
        ("uniform_negative_ocp",[merge(c,(C1=c.C1+un[e]-dot(weights,un),)) for (e,c) in enumerate(cs)],snap.a),
        ("uniform_positive_ocp",[merge(c,(C1=c.C1-up[e]+dot(weights,up),)) for (e,c) in enumerate(cs)],snap.a)]
    for (mode,c,a) in modes
        current,voltage=solve_coefficients(c,a)
        println(summary,join((snap.time_s,snap.input_time_s,mode,cor(T,current),
            (current[hot]-current[cold])*density_scale,minimum(current)*density_scale,
            maximum(current)*density_scale,voltage*phi,maximum(snap.D)),','))
    end
    # Equal current density makes the voltage advantage/disadvantage directly comparable.
    iref=1/sum(snap.a)
    for e in 1:ne
        c,p=cs[e],ps[e]
        csn=JuBat.scalarize(p.cn_surf); csp=JuBat.scalarize(p.cp_surf)
        un_slope=(case.param.NE.U(csn+1e-6)-case.param.NE.U(csn-1e-6))/(2e-6)*phi
        up_slope=(case.param.PE.U(csp+1e-6)-case.param.PE.U(csp-1e-6))/(2e-6)*phi
        eta_p=c.C2*asinh(c.alpha_p*iref)*phi
        eta_n=-c.C2*asinh(c.alpha_n*iref)*phi
        electrolyte=(c.C1-(p.u_p_ref_val-p.u_n_ref_val))*phi
        ohmic=-c.C5*iref*phi
        # Actual local thermal derivative at fixed chemistry and equal current density.
        delta=0.01/case.param.scale.T_ref
        plus=JuBat.compute_element_coefficients(T[e]+delta,case.param,p,case.param.cell.T0)
        minus=JuBat.compute_element_coefficients(T[e]-delta,case.param,p,case.param.cell.T0)
        dvdT=(JuBat.branch_voltage(plus,iref)-JuBat.branch_voltage(minus,iref))*phi/0.02
        println(details,join((snap.time_s,snap.input_time_s,e,T[e]*case.param.scale.T_ref,original[e]*density_scale,
            csn,csp,un[e]*phi,up[e]*phi,un_slope,up_slope,eta_n,eta_p,electrolyte,ohmic,
            JuBat.branch_voltage(c,iref)*phi,dvdT,JuBat.branch_dVdI(c,iref)*phi,snap.D[e]),','))
    end
end

function run_diagnosis()
    mkpath(DIAG_DIR)
    ENV["JUBAT_RUN_TAG"]="correlation_diagnostic_setup"
    ENV["JUBAT_CYCLES"]="1"
    ENV["JUBAT_CZM_METHOD"]="gp_basic"
    ENV["JUBAT_CZM_TAU_SECONDS"]="5"
    ENV["JUBAT_AREA_LOSS"]="1"
    ENV["JUBAT_SNAPSHOT_CYCLES"]=""
    ENV["JUBAT_EXPORT_FIELD_DATA"]="0"
    case=diagnostic_case()
    JuBat.apply_initial_soc!(case,case.param_dim,0.65)
    seed=(y=copy(JuBat.ModelInitialisation_MultiSPMe(case)),mech=JuBat.MechState(case.mesh["czm"]),t_global=0.0)
    runtime=Dict{String,Any}("accepted"=>deepcopy(seed))
    latest=Ref{Any}(nothing)
    captures=NamedTuple[]
    old_observer=JuBat.branch_consumption_observer[]
    JuBat.branch_consumption_observer[]=e -> (latest[]=e)
    observer=function(e)
        if e.kind==:accepted_commit
            t=e.t_end*case.param.scale.t0
            if t>=1680 || 990<t<1010 || 1490<t<1510
                b=latest[]
                @assert isapprox(b.t,e.t_eval;atol=1e-14)
                push!(captures,(time_s=t,input_time_s=e.t_start*case.param.scale.t0,y=copy(e.y_before),
                    T=copy(b.Te_prev),I=copy(b.I_e),D=copy(b.D_elem),a=copy(b.a),areas=copy(b.areas)))
                println("CAPTURE ",t); flush(stdout)
            end
        end
    end
    phase=try
        JuBat.solve_phase(case,JuBat.PHASE_DISCHARGE,1800.0,seed;dt_range=[1.0,10.0],
            chemical_step_observer=observer,variables=runtime,czm_phase="discharge")
    finally
        JuBat.branch_consumption_observer[]=old_observer
    end
    saved=deserialize(joinpath(SOURCE_RUN,"phase_end_states.bin"))[1][3]
    @assert phase.final_state.y == saved.y "replay final state differs from saved run"
    serialize(joinpath(DIAG_DIR,"captures.bin"),captures)
    open(joinpath(DIAG_DIR,"counterfactuals.csv"),"w") do summary
        println(summary,"time_s,input_state_time_s,mode,r_vs_original_temperature,hot_minus_cold_j_A_m2,j_min_A_m2,j_max_A_m2,V_V,D_consumed_max")
        open(joinpath(DIAG_DIR,"voltage_components.csv"),"w") do details
            println(details,"time_s,input_state_time_s,elem_id,T_input_K,j_A_m2,csn_surface,csp_surface,U_n_V,U_p_V,dUn_dcsn_V,dUp_dcsp_V,negative_kinetic_V,positive_kinetic_V,electrolyte_concentration_V,ohmic_V,equal_current_voltage_V,dV_dT_fixed_chem_V_K,dV_dI_normalized_V,D_consumed")
            for snap in captures
                analyze_capture(case,snap,summary,details)
            end
        end
    end
    println("REPLAY_EXACT_AND_COUNTERFACTUALS_COMPLETE")
end

run_diagnosis()
