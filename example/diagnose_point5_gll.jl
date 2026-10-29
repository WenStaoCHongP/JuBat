# One fixed M=2 residual-forcing diagnostic; public solver methods stay unchanged.
using LinearAlgebra, Serialization, SHA, TOML
const GLL_ROOT=normpath(joinpath(@__DIR__,".."))
include(joinpath(GLL_ROOT,"src","JuBat.jl"))
using .JuBat
gll_sha(p)=bytes2hex(sha256(read(p)))
gll_bytes(x)=(io=IOBuffer();serialize(io,x);take!(io))
function main()
    length(ARGS)==1 || error("Supply unique RUN_ID")
    manifest=joinpath(GLL_ROOT,"docs","validation","arc_cycle_20261025","proposal_candidate","source_manifest.csv")
    expected=Dict(p[1]=>p[2] for p in [split(s,',';limit=2) for s in readlines(manifest)[2:end]])
    identity()=Dict(p=>gll_sha(joinpath(GLL_ROOT,p)) for p in keys(expected))
    identity()==expected && length(expected)==83 || error("reviewed candidate source changed")
    VERSION==v"1.11.2" && Threads.nthreads()==1 && BLAS.get_num_threads()==1 || error("unexpected runtime")
    JuBat.ChooseCell("Jellyroll");JuBat.ChooseCell("Jellyroll")
    original=joinpath(GLL_ROOT,"output","check_czm_n20_arc_cycle","20261025_arc_current_235321_1ce220b6")
    input=joinpath(original,"failed_mechanical_step.bin")
    prior=TOML.parsefile(joinpath(GLL_ROOT,"output","probe_arc_target_from_private","20261026_point5_target_003302_e06a7590","probe_receipt.toml"))
    gll_sha(input)==prior["snapshot_sha256"] || error("frozen input changed")
    snapshot=deserialize(input);external_before=gll_bytes(snapshot.mech)
    pointpath=joinpath(GLL_ROOT,"output","diagnose_arc_frozen_2011","20261026_frozen2011_001138_a8d57e74","states","point_005.bin")
    point=deserialize(pointpath);point_before=gll_bytes(point)
    mesh,param,load,opt=snapshot.czm_mesh,snapshot.param,snapshot.load,snapshot.czm_opt
    @assert point.point==5 && opt.max_iter==100 && opt.tol==1e-3 && opt.load_steps==10
    @assert !opt.viscous_enabled && !opt.geo_nonlinear && !opt.j2_plasticity
    source=replace(read(joinpath(GLL_ROOT,"src","CzmSolveArcLength.jl"),String),"\r\n"=>"\n")
    start=findfirst("    function solve_czm_arc_target_step(",source)
    stop=findnext("    # 方案1",source,last(start)+1)
    original_function=source[first(start):prevind(source,first(stop))]
    candidate=replace(original_function,"function solve_czm_arc_target_step("=>"function diagnose_point5_gll_target_step(")
    replacements=[
        "        corrections = 0\n"=>"        corrections = 0\n        merit_window = Float64[] # M=2 accepted merits, including the initial state.\n",
        "            last_residual = trial.residual_norm\n"=>"            last_residual = trial.residual_norm\n            isempty(merit_window) && push!(merit_window,0.5*(last_residual/tol)^2)\n",
        "            for evaluation in 1:11\n"=>"            diagnostic_event_key = nothing\n            for evaluation in 1:11\n",
        "                candidate_ok = isfinite(candidate_phi) && candidate_phi < phi &&\n                    candidate_phi <= (1.0 - 2e-4*α)*phi"=>"                reference_phi = maximum(merit_window)\n                candidate_ok = isfinite(candidate_phi) && candidate_phi < reference_phi &&\n                    candidate_phi <= reference_phi - 2e-4*α*phi",
        "mode=:target,fraction=α))"=>"mode=:target,fraction=α,reference_phi=reference_phi,current_phi=phi,window=copy(merit_window),event_key=repr(diagnostic_event_key),current_growth=[k for k in CartesianIndices(gp_damage_start) if trial.gp_damage_states[k].D>gp_damage_start[k].D],candidate_growth=[k for k in CartesianIndices(gp_damage_start) if candidate_trial.gp_damage_states[k].D>gp_damage_start[k].D]))",
        "                    prepend!(fractions, events.fractions)"=>"                    diagnostic_event_key = events.key\n                    prepend!(fractions, events.fractions)",
        "                if candidate_ok\n                    u = candidate"=>"                if candidate_ok\n                    push!(merit_window,candidate_phi)\n                    length(merit_window)>2 && popfirst!(merit_window)\n                    u = candidate"]
    for (old,new) in replacements
        count(old,candidate)==1 || error("diagnostic patch anchor differs: "*repr(old))
        candidate=replace(candidate,old=>new;count=1)
    end
    out=joinpath(GLL_ROOT,"output","diagnose_point5_gll",only(ARGS));ispath(out) && error("output exists");mkpath(out)
    write(joinpath(out,"function_original.jl"),original_function)
    write(joinpath(out,"function_M2.jl"),candidate)
    write(joinpath(out,"function_diff.patch"),read(ignorestatus(`git diff --no-index -- $(joinpath(out,"function_original.jl")) $(joinpath(out,"function_M2.jl"))`),String))
    cp(manifest,joinpath(out,"source_manifest_before.csv"))
    Base.include_string(JuBat,candidate,joinpath(out,"function_M2.jl"))
    state=JuBat.MechState(mesh);state.u_prev=copy(point.u);state.gp_damage_states=deepcopy(point.gp)
    state.damage_states=JuBat.aggregate_gp_damage_states(state.gp_damage_states,JuBat.NCweight(mesh.czm_submesh.mesh_bonded.gs.order)[1])
    state_before=gll_bytes(state);rows=Any[];stops=Any[]
    history_bytes=gll_bytes(state.gp_damage_states);fixed_history=Ref(true)
    observer=JuBat.mechanical_step_observer[]
    JuBat.mechanical_step_observer[]=e->begin
        if e.phase==:arc_candidate
            fixed_history[] &= gll_bytes(e.gp_history_start)==history_bytes
            push!(rows,(accepted=e.accepted,residual=e.residual_norm,fraction=e.fraction,
                phi=0.5*(e.residual_norm/opt.tol)^2,current_phi=e.current_phi,
                reference_phi=e.reference_phi,window=join(string.(e.window),';'),event_key=e.event_key,
                current_growth=join(repr.(e.current_growth),';'),candidate_growth=join(repr.(e.candidate_growth),';')))
        elseif e.phase==:arc_stop
            push!(stops,Dict("reason"=>string(e.reason),"corrections"=>e.corrections,
                "costs"=>Dict(string(k)=>v for (k,v) in e.costs)))
        end
    end
    result=try
        czm,initial=JuBat.prepare_czm_arc_target_variables(mesh,param,state,deepcopy(load),opt;
            czm_workspace=JuBat.CZMWorkspace(mesh,param),visc_beta=1.0,boundary=nothing)
        Base.invokelatest(JuBat.diagnose_point5_gll_target_step,mesh,param,state,initial;czm)
    finally
        JuBat.mechanical_step_observer[]=observer
        open(joinpath(out,"events.csv"),"w") do io
            if !isempty(rows)
                println(io,join(string.(keys(first(rows))),','))
                for r in rows
                    println(io,join(["\""*replace(string(v),"\""=>"\"\"")*"\"" for v in values(r)],','))
                end
            end
        end
    end
    _,fint,_,_=JuBat.assemble_coupled_system(mesh,state.u_prev,param;
        czm=(;workspace=JuBat.CZMWorkspace(mesh,param),gp_damage_states=state.gp_damage_states,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
            options=(;model=opt.model,geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
    target=load.F_ext+JuBat.assemble_thermal_chemical_load(mesh,param,load.dT,load.Δsoc_n,load.Δsoc_p)
    bc,vals=JuBat.extract_bc_dofs(mesh,param;fix_inner=opt.fix_inner)
    R=target-fint;JuBat.set_czm_residual!(R,state.u_prev,bc,vals)
    accepted=[r for r in rows if r.accepted]
    unchanged=identity()==expected
    record=Dict("diagnostic_only"=>true,"M"=>2,"max_iter"=>opt.max_iter,"tol"=>opt.tol,
        "load_steps"=>opt.load_steps,"converged"=>result.converged,"iterations"=>result.iterations,
        "reported_residual"=>result.residual_norm,"independent_committed_target_residual"=>norm(R),
        "max_accepted_residual_increase"=>maximum([0.0;[r.residual-opt.tol*sqrt(2r.current_phi) for r in accepted]]),
        "max_accepted_phi_increase"=>maximum([0.0;[r.phi-r.current_phi for r in accepted]]),
        "accepted_inner_points"=>length(accepted),"candidates"=>length(rows),
        "GP_D_irreversible"=>all(a.D>=b.D for (a,b) in zip(state.gp_damage_states,point.gp)),
        "GP_D_equals_Dvisc"=>all(a.D==a.D_visc for a in state.gp_damage_states),
        "target_Dmax"=>maximum(s.D for s in state.gp_damage_states),
        "external_state_unchanged"=>gll_bytes(snapshot.mech)==external_before,
        "point_input_unchanged"=>gll_bytes(point)==point_before,
        "failed_probe_state_unchanged"=>result.converged || gll_bytes(state)==state_before,
        "source_unchanged_83"=>unchanged,"stops"=>stops,"script_sha256"=>gll_sha(@__FILE__),
        "fixed_history_every_candidate"=>fixed_history[],"source_extraction_normalized_CRLF_to_LF"=>true,
        "generated_function_sha256"=>gll_sha(joinpath(out,"function_M2.jl")),
        "frozen_input_sha256"=>gll_sha(input),"history_source_sha256"=>gll_sha(pointpath))
    open(io->TOML.print(io,record),joinpath(out,"receipt.toml"),"w")
    cp(manifest,joinpath(out,"source_manifest_after.csv"))
    result.converged && serialize(joinpath(out,"balanced_target.bin"),state)
    @assert unchanged && record["GP_D_irreversible"] && record["GP_D_equals_Dvisc"]
    @assert fixed_history[]
    @assert record["external_state_unchanged"] && record["point_input_unchanged"] && record["failed_probe_state_unchanged"]
    @assert !result.converged || norm(R)<opt.tol
    TOML.print(stdout,record)
end
main()
