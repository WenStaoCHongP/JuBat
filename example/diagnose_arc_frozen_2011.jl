# One unchanged production-solver replay of the saved 2011s mechanical failure.
using LinearAlgebra, Serialization, SHA, TOML, Logging, Printf
const DIAG_ROOT = normpath(joinpath(@__DIR__,".."))
include(joinpath(DIAG_ROOT,"src","JuBat.jl"))
using .JuBat

mutable struct ArcScalarLogger <: AbstractLogger
    records::Vector{Dict{String,Any}}
end
Logging.min_enabled_level(::ArcScalarLogger)=Logging.Debug
Logging.shouldlog(::ArcScalarLogger,level,mod,group,id)=mod===JuBat
Logging.catch_exceptions(::ArcScalarLogger)=false
function Logging.handle_message(logger::ArcScalarLogger,level,message,mod,group,id,file,line;kwargs...)
    record=Dict{String,Any}("level"=>string(level),"message"=>string(message),"line"=>line)
    for (key,value) in kwargs
        record[string(key)]=value isa Union{Number,Bool,AbstractString} ? value :
            value isa AbstractArray ? "array omitted, size=$(size(value))" : repr(value)
    end
    push!(logger.records,record)
end

diag_bytes(x)=(io=IOBuffer();serialize(io,x);take!(io))
diag_sha(path)=bytes2hex(sha256(read(path)))
function reviewed_identity(path)
    rows=readlines(path)
    first(rows)=="path,sha256" || error("unexpected manifest header")
    pairs=[split(row,',';limit=2) for row in rows[2:end]]
    Dict(p[1]=>p[2] for p in pairs)
end
function current_identity(expected)
    Dict(p=>diag_sha(joinpath(DIAG_ROOT,p)) for p in keys(expected))
end
function write_diag_csv(path,rows)
    open(path,"w") do io
        isempty(rows) && return
        println(io,join(string.(keys(first(rows))),','))
        for row in rows
            println(io,join(string.(values(row)),','))
        end
    end
end

function run_diagnosis()
    length(ARGS) in (1,2) || error("Supply a unique RUN_ID and optional reviewed candidate manifest")
    VERSION==v"1.11.2" && Threads.nthreads()==1 && BLAS.get_num_threads()==1 || error("unexpected runtime")
    out=joinpath(DIAG_ROOT,"output","diagnose_arc_frozen_2011",ARGS[1])
    ispath(out) && error("output exists: $out")
    original=joinpath(DIAG_ROOT,"output","check_czm_n20_arc_cycle","20261025_arc_current_235321_1ce220b6")
    manifest=joinpath(original,"source_manifest_before.csv")
    frozen=reviewed_identity(manifest)
    candidate_mode=length(ARGS)==2
    candidate_mode && (manifest=ARGS[2])
    expected=reviewed_identity(manifest)
    if candidate_mode
        Set(keys(expected))==Set(keys(frozen)) &&
            sort([p for p in keys(frozen) if expected[p]!=frozen[p]])==["src/CzmSolveArcLength.jl"] ||
            error("candidate must differ only in reviewed ArcLength source")
    end
    length(expected)==83 && current_identity(expected)==expected || error("source differs from original failed run")
    script_before=diag_sha(@__FILE__)
    JuBat.ChooseCell("Jellyroll");JuBat.ChooseCell("Jellyroll")
    input_path=joinpath(original,"failed_mechanical_step.bin")
    snapshot=deserialize(input_path)
    snapshot.format_version==2 || error("requires snapshot v2")
    if candidate_mode
        prior=TOML.parsefile(joinpath(DIAG_ROOT,"output","diagnose_arc_frozen_2011",
            "20261026_frozen2011_001138_a8d57e74","replay_receipt.toml"))
        diag_sha(input_path)==prior["snapshot_sha256"] || error("frozen input changed")
    else
        snapshot.source==JuBat.czm_snapshot_source_state() || error("snapshot source-state gate differs")
    end
    mkpath(out)
    cp(manifest,joinpath(out,"source_manifest_before.csv"))
    write(joinpath(out,"source_diff_before.patch"),read(`git -C $DIAG_ROOT diff --binary HEAD -- src`,String))
    ms=deepcopy(snapshot.mech);before=diag_bytes(ms)
    options=deepcopy(snapshot.czm_opt)
    options.snapshot_path="" # Diagnostic output control only; never overwrite the original snapshot.
    load=deepcopy(snapshot.load)
    workspace=JuBat.CZMWorkspace(snapshot.czm_mesh,snapshot.param)
    gap_workspace=JuBat.CZMWorkspace(snapshot.czm_mesh,snapshot.param)
    mesh,param=snapshot.czm_mesh,snapshot.param
    initial_gp=JuBat.gp_history_for_step(ms,mesh)
    initial=(point=0,attempt=0,lambda=0.0,u=copy(ms.u_prev),gp=deepcopy(initial_gp),gp_start=deepcopy(initial_gp))
    previous=Ref{Any}(initial)
    saved=Dict{String,Any}("initial"=>initial)
    highest=Ref{Any}(initial)
    rows=Any[];point=Ref(0);event_number=Ref(0)
    last_attempt=Ref(0);nominal=Ref(1.0/options.load_steps)
    attempt_nominal=Dict{Int,Float64}();accepted_attempts=Set{Int}()
    previous_nominal=Ref(0.0);previous_radius=Ref(0.0)
    previous_du=Ref{Union{Nothing,Vector{Float64}}}(nothing)
    stop_records=Dict{String,Any}[]
    function enter_attempt(attempt)
        attempt==0 && return
        if attempt>last_attempt[]
            for old in max(1,last_attempt[]):attempt-1
                nominal[]*=old in accepted_attempts ? 1.25 : 0.5
            end
            last_attempt[]=attempt
            attempt_nominal[attempt]=nominal[]
        end
    end
    oldobserver=JuBat.mechanical_step_observer[]
    JuBat.mechanical_step_observer[]=function(event)
        event.phase in (:arc_candidate,:arc_substep,:arc_stop) || return
        event_number[]+=1
        if event.phase==:arc_stop
            push!(stop_records,Dict("event"=>event_number[],"reason"=>string(event.reason),
                "corrections"=>event.corrections,"costs"=>Dict(string(k)=>v for (k,v) in event.costs)))
            return
        end
        enter_attempt(event.attempt)
        n=event.attempt==0 ? "" : attempt_nominal[event.attempt]
        radius_inferred=event.attempt==0 || previous_radius[]==0.0 ? "" :
            previous_radius[]*(n/previous_nominal[])
        if event.phase==:arc_candidate
            push!(rows,(event=event_number[],kind="candidate",point="",attempt=event.attempt,
                mode=string(event.mode),accepted=event.accepted,lambda=event.lambda,delta_lambda="",
                residual_norm=event.residual_norm,constraint_relative=event.constraint_relative,
                direction_ok="",nominal_control_inferred=n,radius_control_inferred=radius_inferred,
                accepted_radius="",cos_previous_du="",D_start_max=maximum(s.D for s in event.gp_history_start),
                D_max="",D_growth_count="",D_growth_max="",exact_boundary_count="",
                near_boundary_not_exact_count="",near_boundary_max_ulps="",incoming_loading_next=""))
            return
        end
        point[]+=1
        state=(point=point[],attempt=event.attempt,lambda=event.lambda,u=copy(event.u),
            gp=deepcopy(event.gp_damage_states),gp_start=deepcopy(event.gp_history_start))
        du=state.u-previous[].u;radius=sqrt(dot(du,du))
        dl=state.lambda-previous[].lambda
        cosine=previous_du[]===nothing ? "" : dot(du,previous_du[])/(norm(du)*norm(previous_du[]))
        gaps=JuBat.cohesive_gp_separations(mesh,state.u,param;czm_workspace=gap_workspace)
        branch=JuBat.arc_gp_history_boundary(gaps,mesh,param,state.gp,options.model)
        direction_gaps=JuBat.cohesive_gp_separations(mesh,du,param;czm_workspace=gap_workspace)
        incoming=any(branch.boundary .& (branch.q_n.*direction_gaps.separation_n + branch.q_t.*direction_gaps.separation_t .> 0))
        near_count=0;near_ulps=0.0
        for e in axes(state.gp,1),g in axes(state.gp,2)
            ip=JuBat.collector_params(param,mesh.cohesive_elements[e].interface_type)
            env=JuBat.bilinear_opening_envelope(gaps.separation_n[e,g],gaps.separation_t[e,g],ip,options.model)
            D=state.gp[e,g].D
            if 0.0<D<1.0 && env.a<env.e<env.c && !branch.boundary[e,g]
                envelope_D=JuBat.bilinear_envelope_damage(env)
                ulps=abs(envelope_D-D)/max(eps(envelope_D),eps(D))
                if ulps<=8
                    near_count+=1;near_ulps=max(near_ulps,ulps)
                end
            end
        end
        growth=[a.D-b.D for (a,b) in zip(state.gp,state.gp_start)]
        count_growth=count(>(0.0),growth)
        if dl<0 && !haskey(saved,"first_reversal_after")
            saved["first_reversal_before"]=previous[];saved["first_reversal_after"]=state
        end
        if state.lambda<0 && !haskey(saved,"first_negative_after")
            saved["first_negative_before"]=previous[];saved["first_negative_after"]=state
        end
        if count_growth>0 && !haskey(saved,"first_growth_after")
            saved["first_growth_before"]=previous[];saved["first_growth_after"]=state
        end
        state.lambda>highest[].lambda && (highest[]=state)
        push!(rows,(event=event_number[],kind="accepted_private",point=state.point,attempt=event.attempt,
            mode="",accepted=true,lambda=state.lambda,delta_lambda=dl,
            residual_norm=event.residual_norm,constraint_relative=event.constraint_relative,
            direction_ok=event.direction_ok,nominal_control_inferred=n,radius_control_inferred=radius_inferred,
            accepted_radius=radius,cos_previous_du=cosine,D_start_max=maximum(s.D for s in state.gp_start),
            D_max=maximum(s.D for s in state.gp),D_growth_count=count_growth,D_growth_max=maximum(growth),
            exact_boundary_count=count(branch.boundary),near_boundary_not_exact_count=near_count,
            near_boundary_max_ulps=near_ulps,incoming_loading_next=incoming))
        push!(accepted_attempts,event.attempt)
        previous[]=state;previous_du[]=du;previous_nominal[]=n;previous_radius[]=radius
        @printf("PRIVATE point=%d attempt=%d lambda=%.12g dl=%.5g radius=%.5g Dmax=%.6g boundary=%d near=%d\n",
            state.point,event.attempt,state.lambda,dl,radius,maximum(s.D for s in state.gp),count(branch.boundary),near_count)
        flush(stdout)
    end
    logger=ArcScalarLogger(Dict{String,Any}[])
    result=nothing
    try
        result=with_logger(logger) do
            JuBat.solve_czm_step(mesh,param,ms;
                czm=(;workspace,options,load,prestress=nothing,boundary=nothing))
        end
    finally
        JuBat.mechanical_step_observer[]=oldobserver
        write_diag_csv(joinpath(out,"arc_events.csv"),rows)
        open(io->TOML.print(io,Dict("records"=>logger.records)),joinpath(out,"debug_scalar_events.toml"),"w")
        open(io->TOML.print(io,Dict("stops"=>stop_records)),joinpath(out,"arc_stops.toml"),"w")
    end
    saved["highest_lambda"]=highest[];saved["last_accepted_private"]=previous[]
    mkpath(joinpath(out,"states"))
    labels=Dict{String,Int}()
    for (label,state) in saved
        labels[label]=state.point
        path=joinpath(out,"states",@sprintf("point_%03d.bin",state.point))
        isfile(path) || serialize(path,state)
    end
    open(io->TOML.print(io,labels),joinpath(out,"key_points.toml"),"w")
    audit_ws=JuBat.CZMWorkspace(mesh,param)
    _,f_ref,_,_=JuBat.assemble_coupled_system(mesh,snapshot.mech.u_prev,param;
        czm=(;workspace=audit_ws,gp_damage_states=initial_gp,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
            options=(;model=options.model,geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
    f_ref=copy(f_ref)
    target=load.F_ext+JuBat.assemble_thermal_chemical_load(mesh,param,load.dT,load.Δsoc_n,load.Δsoc_p)
    f_delta=target-f_ref
    bc,vals=JuBat.extract_bc_dofs(mesh,param;fix_inner=options.fix_inner)
    delta_free=copy(f_delta);delta_free[bc].=0.0
    audits=Any[]
    for state in sort!(collect(values(Dict(s.point=>s for s in values(saved))));by=s->s.point)
        _,f_int,_,_=JuBat.assemble_coupled_system(mesh,state.u,param;
            czm=(;workspace=audit_ws,gp_damage_states=state.gp,
                gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
                options=(;model=options.model,geo_nonlinear=false,j2_plasticity=false),
                eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
        Rlambda=f_ref+state.lambda*f_delta-f_int
        Rtarget=target-f_int
        JuBat.set_czm_residual!(Rlambda,state.u,bc,vals)
        JuBat.set_czm_residual!(Rtarget,state.u,bc,vals)
        force_identity=Rtarget-Rlambda-(1-state.lambda)*delta_free
        push!(audits,(point=state.point,lambda=state.lambda,internal_equilibrium_residual=norm(Rlambda),
            requested_target_residual=norm(Rtarget),load_increment_norm=norm(delta_free),
            load_gap_norm=abs(1-state.lambda)*norm(delta_free),force_identity_error=norm(force_identity),
            D_max=maximum(s.D for s in state.gp)))
    end
    write_diag_csv(joinpath(out,"key_point_residual_audit.csv"),audits)
    after=current_identity(expected)
    write_diag_csv(joinpath(out,"source_manifest_after.csv"),[(path=p,sha256=after[p]) for p in sort!(collect(keys(after)))])
    unchanged=after==expected && diag_sha(@__FILE__)==script_before
    open(io->TOML.print(io,Dict("source_identity_unchanged"=>unchanged,"manifest_paths"=>length(expected),
        "diagnostic_script_sha256"=>script_before,"snapshot_sha256"=>diag_sha(input_path),
        "snapshot_source"=>input_path,"snapshot_path_disabled_for_output_only"=>true,
        "candidate_mode"=>candidate_mode,"converged"=>result.converged,
        "iterations"=>result.iterations,"target_residual"=>result.residual_norm,
        "external_state_bytes_unchanged"=>diag_bytes(ms)==before,"accepted_private_points"=>point[],
        "last_private_lambda"=>previous[].lambda,"final_displacement_matches_last_private"=>result.displacement==previous[].u,
        "same_original_iterations"=>result.iterations==200,
        "same_original_residual"=>result.residual_norm==9809.44675154823,
        "large_phase_history_read"=>false)),joinpath(out,"replay_receipt.toml"),"w")
    @assert unchanged && (result.converged || diag_bytes(ms)==before)
    result.converged && serialize(joinpath(out,"balanced_target_state.bin"),ms)
    println("REPLAY COMPLETE iterations=",result.iterations," residual=",result.residual_norm," private_points=",point[])
end

run_diagnosis()
