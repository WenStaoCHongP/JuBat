# One fixed-target existence probe from the real accepted point5 GP history.
using LinearAlgebra, Serialization, SHA, TOML, Printf
const PROBE_ROOT=normpath(joinpath(@__DIR__,".."))
include(joinpath(PROBE_ROOT,"src","JuBat.jl"))
using .JuBat
probe_sha(p)=bytes2hex(sha256(read(p)))
probe_bytes(x)=(io=IOBuffer();serialize(io,x);take!(io))
function run_private_probe()
    length(ARGS) in (1,2) || error("Supply unique PROBE_RUN_ID and optional reviewed candidate manifest")
    original=joinpath(PROBE_ROOT,"output","check_czm_n20_arc_cycle","20261025_arc_current_235321_1ce220b6")
    lines=readlines(joinpath(original,"source_manifest_before.csv"))
    pairs=[split(s,',';limit=2) for s in lines[2:end]]
    frozen=Dict(p[1]=>p[2] for p in pairs)
    candidate_mode=length(ARGS)==2
    expected=candidate_mode ? Dict(p[1]=>p[2] for p in
        [split(s,',';limit=2) for s in readlines(ARGS[2])[2:end]]) : frozen
    candidate_mode && (Set(keys(expected))==Set(keys(frozen)) &&
        sort([p for p in keys(frozen) if expected[p]!=frozen[p]])==["src/CzmSolveArcLength.jl"] ||
        error("candidate must differ only in reviewed ArcLength source"))
    current_source()=Dict(p=>probe_sha(joinpath(PROBE_ROOT,p)) for p in keys(expected))
    length(expected)==83 && current_source()==expected || error("current source differs from frozen failure")
    VERSION==v"1.11.2" && Threads.nthreads()==1 && BLAS.get_num_threads()==1 || error("unexpected runtime")
    JuBat.ChooseCell("Jellyroll");JuBat.ChooseCell("Jellyroll")
    input=joinpath(original,"failed_mechanical_step.bin")
    snapshot=deserialize(input)
    snapshot.format_version==2 || error("snapshot format mismatch")
    if candidate_mode
        prior=TOML.parsefile(joinpath(PROBE_ROOT,"output","probe_arc_target_from_private",
            "20261026_point5_target_003302_e06a7590","probe_receipt.toml"))
        probe_sha(input)==prior["snapshot_sha256"] || error("frozen input changed")
    else
        snapshot.source==JuBat.czm_snapshot_source_state() || error("snapshot source mismatch")
    end
    pointpath=joinpath(PROBE_ROOT,"output","diagnose_arc_frozen_2011","20261026_frozen2011_001138_a8d57e74","states","point_005.bin")
    point=deserialize(pointpath);pointbytes=probe_bytes(point)
    snapshotbytes=probe_bytes(snapshot.mech)
    mesh,param,load,opt=snapshot.czm_mesh,snapshot.param,snapshot.load,snapshot.czm_opt
    @assert point.point==5 && point.lambda==0.3751107473803217
    @assert opt.max_iter==100 && opt.load_steps==10 && opt.tol==1e-3
    @assert !opt.viscous_enabled && !opt.geo_nonlinear && !opt.j2_plasticity
    # Exactly the private state carrier used by production attempt_target_step;
    # copy the real accepted GP history, never reconstruct it from element data.
    state=JuBat.MechState(mesh)
    state.u_prev=copy(point.u)
    state.gp_damage_states=deepcopy(point.gp)
    weights=JuBat.NCweight(mesh.czm_submesh.mesh_bonded.gs.order)[1]
    state.damage_states=JuBat.aggregate_gp_damage_states(state.gp_damage_states,weights)
    before=probe_bytes(state)
    out=joinpath(PROBE_ROOT,"output","probe_arc_target_from_private",ARGS[1])
    ispath(out) && error("output exists")
    mkpath(out)
    open(joinpath(out,"source_manifest_before.csv"),"w") do io
        println(io,"path,sha256")
        for p in sort(collect(keys(expected)));println(io,p,',',expected[p]);end
    end
    write(joinpath(out,"source_diff_before.patch"),read(`git -C $PROBE_ROOT diff --binary HEAD -- src`,String))
    write(joinpath(out,"git_status_before.txt"),read(`git -C $PROBE_ROOT status --short`,String))
    observations=Any[];stops=Dict{String,Any}[]
    previous_observer=JuBat.mechanical_step_observer[]
    JuBat.mechanical_step_observer[]=e->begin
        if e.phase==:arc_candidate
            push!(observations,(accepted=e.accepted,residual=e.residual_norm,fraction=e.fraction,mode=string(e.mode)))
        elseif e.phase==:arc_stop
            push!(stops,Dict("reason"=>string(e.reason),"corrections"=>e.corrections,
                "costs"=>Dict(string(k)=>v for (k,v) in e.costs)))
        end
    end
    result=try
        czm,initial=JuBat.prepare_czm_arc_target_variables(mesh,param,state,deepcopy(load),opt;
            czm_workspace=JuBat.CZMWorkspace(mesh,param),visc_beta=1.0,boundary=nothing)
        JuBat.solve_czm_arc_target_step(mesh,param,state,initial;czm)
    finally
        JuBat.mechanical_step_observer[]=previous_observer
        open(joinpath(out,"target_events.csv"),"w") do io
            println(io,"accepted,residual,fraction,mode")
            for row in observations;println(io,join(string.(values(row)),','));end
        end
    end
    workspace=JuBat.CZMWorkspace(mesh,param)
    _,fint,_,_=JuBat.assemble_coupled_system(mesh,state.u_prev,param;
        czm=(;workspace=workspace,gp_damage_states=state.gp_damage_states,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
            options=(;model=opt.model,geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
    target=load.F_ext+JuBat.assemble_thermal_chemical_load(mesh,param,load.dT,load.Δsoc_n,load.Δsoc_p)
    bc,vals=JuBat.extract_bc_dofs(mesh,param;fix_inner=opt.fix_inner)
    residual=target-fint;JuBat.set_czm_residual!(residual,state.u_prev,bc,vals)
    irreversible=all(a.D>=b.D for (a,b) in zip(state.gp_damage_states,point.gp))
    canonical=all(s.D_visc==s.D for s in state.gp_damage_states)
    unchanged=current_source()==expected
    cp(joinpath(out,"source_manifest_before.csv"),joinpath(out,"source_manifest_after.csv"))
    record=Dict("diagnostic_only"=>true,"converged"=>result.converged,
        "point"=>point.point,"point_lambda"=>point.lambda,"point_Dmax"=>maximum(s.D for s in point.gp),
        "max_iter"=>opt.max_iter,"tol"=>opt.tol,"iterations"=>result.iterations,
        "reported_residual"=>result.residual_norm,"independent_target_residual"=>norm(residual),
        "target_Dmax"=>maximum(s.D for s in state.gp_damage_states),
        "GP_D_irreversible"=>irreversible,"GP_D_equals_Dvisc"=>canonical,
        "private_input_point_bytes_unchanged"=>probe_bytes(point)==pointbytes,
        "original_external_mech_bytes_unchanged"=>probe_bytes(snapshot.mech)==snapshotbytes,
        "failed_probe_state_unchanged"=>result.converged || probe_bytes(state)==before,
        "source_unchanged_83"=>unchanged,"candidate_mode"=>candidate_mode,
        "source_head"=>readchomp(`git -C $PROBE_ROOT rev-parse HEAD`),
        "script_sha256"=>probe_sha(@__FILE__),"snapshot_sha256"=>probe_sha(input),
        "accepted_point_sha256"=>probe_sha(pointpath),"stops"=>stops,
        "scope"=>"Existence of target equilibrium for the true point5 history, not validation of its physical path or a full cycle")
    open(io->TOML.print(io,record),joinpath(out,"probe_receipt.toml"),"w")
    result.converged && serialize(joinpath(out,"target_state.bin"),state)
    @assert unchanged && irreversible && canonical && probe_bytes(point)==pointbytes && probe_bytes(snapshot.mech)==snapshotbytes
    println("POINT5_TARGET converged=",result.converged," corrections=",result.iterations,
        " independent_residual=",norm(residual)," Dmax=",record["target_Dmax"])
end
run_private_probe()
