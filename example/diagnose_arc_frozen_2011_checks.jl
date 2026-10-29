# Two bounded same-state diagnostics after the unchanged 2011s production replay.
using LinearAlgebra, SparseArrays, Serialization, SHA, TOML, Printf
const CHECK_ROOT=normpath(joinpath(@__DIR__,".."))
include(joinpath(CHECK_ROOT,"src","JuBat.jl"))
using .JuBat
check_bytes(x)=(io=IOBuffer();serialize(io,x);take!(io))
check_sha(p)=bytes2hex(sha256(read(p)))
function write_check_csv(path,rows)
    open(path,"w") do io
        println(io,join(string.(keys(first(rows))),','))
        for row in rows;println(io,join(string.(values(row)),','));end
    end
end

function run_checks()
    length(ARGS)==2 || error("Supply REPLAY_RUN_ID and unique CHECK_RUN_ID")
    expected=Dict(p[1]=>p[2] for p in [split(s,',';limit=2) for s in
        readlines(joinpath(CHECK_ROOT,"docs","validation","arc_cycle_20261025","current_source_manifest.csv"))[2:end]])
    identity()=Dict(p=>check_sha(joinpath(CHECK_ROOT,p)) for p in keys(expected))
    identity()==expected || error("source changed since the original failure")
    # Match the original parameter-function registrations; no simulation here.
    JuBat.ChooseCell("Jellyroll");JuBat.ChooseCell("Jellyroll")
    original=joinpath(CHECK_ROOT,"output","check_czm_n20_arc_cycle","20261025_arc_current_235321_1ce220b6")
    snapshot=deserialize(joinpath(original,"failed_mechanical_step.bin"))
    snapshot.format_version==2 || error("requires snapshot v2")
    replay=joinpath(CHECK_ROOT,"output","diagnose_arc_frozen_2011",ARGS[1])
    out=joinpath(CHECK_ROOT,"output","diagnose_arc_frozen_2011_checks",ARGS[2])
    ispath(out) && error("output already exists")
    mkpath(joinpath(out,"target_probe"));mkpath(joinpath(out,"tangent_point4"))
    mesh,param,load,opt=snapshot.czm_mesh,snapshot.param,snapshot.load,snapshot.czm_opt
    auditws=JuBat.CZMWorkspace(mesh,param)
    initialgp=JuBat.gp_history_for_step(snapshot.mech,mesh)
    _,fref,_,_=JuBat.assemble_coupled_system(mesh,snapshot.mech.u_prev,param;
        czm=(;workspace=auditws,gp_damage_states=initialgp,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
            options=(;model=opt.model,geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
    fref=copy(fref)
    ftarget=load.F_ext+JuBat.assemble_thermal_chemical_load(mesh,param,load.dT,load.Δsoc_n,load.Δsoc_p)
    fdelta=ftarget-fref
    bc,vals=JuBat.extract_bc_dofs(mesh,param;fix_inner=opt.fix_inner)
    free=setdiff(collect(1:length(fdelta)),collect(bc))
    fload=copy(fdelta);fload[bc].=0.0

    # Diagnostic 1: one existing fixed-target solver call, with original history/tolerance/budget.
    targetstate=deepcopy(snapshot.mech);before=check_bytes(targetstate)
    targetevents=Any[];stops=Dict{String,Any}[]
    oldobserver=JuBat.mechanical_step_observer[]
    JuBat.mechanical_step_observer[]=e->begin
        if e.phase==:arc_candidate
            push!(targetevents,(accepted=e.accepted,residual_norm=e.residual_norm,fraction=e.fraction,mode=string(e.mode)))
        elseif e.phase==:arc_stop
            push!(stops,Dict("reason"=>string(e.reason),"corrections"=>e.corrections,
                "costs"=>Dict(string(k)=>v for (k,v) in e.costs)))
        end
    end
    result=try
        czm,initial=JuBat.prepare_czm_arc_target_variables(mesh,param,targetstate,deepcopy(load),opt;
            czm_workspace=JuBat.CZMWorkspace(mesh,param),visc_beta=1.0,boundary=nothing)
        JuBat.solve_czm_arc_target_step(mesh,param,targetstate,initial;czm)
    finally
        JuBat.mechanical_step_observer[]=oldobserver
    end
    write_check_csv(joinpath(out,"target_probe","events.csv"),targetevents)
    if result.converged
        _,fint,_,_=JuBat.assemble_coupled_system(mesh,targetstate.u_prev,param;
            czm=(;workspace=auditws,gp_damage_states=targetstate.gp_damage_states,
                gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
                options=(;model=opt.model,geo_nonlinear=false,j2_plasticity=false),
                eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
        R=ftarget-fint;JuBat.set_czm_residual!(R,targetstate.u_prev,bc,vals)
        independent_residual=norm(R)
        serialize(joinpath(out,"target_probe","accepted_mechanical_state.bin"),targetstate)
    else
        independent_residual=result.residual_norm
    end
    open(joinpath(out,"target_probe","result.toml"),"w") do io
        TOML.print(io,Dict("diagnostic_only"=>true,"converged"=>result.converged,
            "max_iter"=>opt.max_iter,"tol"=>opt.tol,"iterations"=>result.iterations,
            "reported_residual"=>result.residual_norm,"independent_target_residual"=>independent_residual,
            "max_GP_damage"=>maximum(s.D for s in targetstate.gp_damage_states),
            "state_unchanged_on_failure"=>result.converged || check_bytes(targetstate)==before,
            "stops"=>stops,"scope"=>"Target equilibrium existence probe; not a connected-history path or full-cycle acceptance"))
    end
    println("TARGET_PROBE converged=",result.converged," iterations=",result.iterations,
        " residual=",independent_residual," Dmax=",maximum(s.D for s in targetstate.gp_damage_states));flush(stdout)

    # Diagnostic 2: the actual loading mask/seed immediately before the first reversal.
    p3=deserialize(joinpath(replay,"states","point_003.bin"))
    p4=deserialize(joinpath(replay,"states","point_004.bin"))
    seed=p4.u-p3.u
    gaps=JuBat.cohesive_gp_separations(mesh,p4.u,param;czm_workspace=auditws)
    branch=JuBat.arc_gp_history_boundary(gaps,mesh,param,p4.gp,opt.model)
    seedgaps=JuBat.cohesive_gp_separations(mesh,seed,param;czm_workspace=auditws)
    loading=branch.boundary .& (branch.q_n.*seedgaps.separation_n + branch.q_t.*seedgaps.separation_t .> 0)
    applied=fref+p4.lambda*fdelta
    trial=JuBat.arc_equilibrium_trial(mesh,p4.u,param;
        czm=(;workspace=auditws,options=(;model=opt.model),gp_damage_states=p4.gp,
            rhs=applied,bc_dofs=bc,bc_vals=vals,visc_beta=1.0,gp_history_loading=loading))
    K,Rbc=JuBat.apply_bc_czm(trial.K_total,trial.R;bc_dofs=bc,bc_vals=vals)
    prod=JuBat.cylindrical_arc_bordered_solve(K,fload,seed,0.0,0.0,zeros(length(fload)),2.0;bc_dofs=bc)
    prod===nothing && error("production bordered tangent unavailable at the saved point")
    reference=vcat(prod.delta_u,prod.delta_lambda)
    A=JuBat.build_arc_length_augmented_matrix(K,fload,seed,0.0,0.0)
    rhs=vcat(zeros(length(fload)),2.0)
    direct=A\rhs
    equilibrated=JuBat.solve_equilibrated(A,rhs)
    refined=copy(reference)
    for _ in 1:2
        refined+=JuBat.solve_equilibrated(A,rhs-A*refined)
    end
    function orientation(du)
        dg=JuBat.cohesive_gp_separations(mesh,du,param;czm_workspace=auditws)
        gamma=branch.q_n.*dg.separation_n+branch.q_t.*dg.separation_t
        for sign in (1.0,-1.0)
            consistent=all(!branch.boundary[k] || (loading[k] ? sign*gamma[k]>=0.0 : sign*gamma[k]<=0.0)
                for k in eachindex(loading))
            forward=any(loading[k] && sign*gamma[k]>0.0 for k in eachindex(loading))
            consistent && (sign>0.0 || forward) && return sign
        end
        error("no branch-consistent orientation")
    end
    signprod=orientation(prod.delta_u)
    selected=signprod*prod.delta_u
    n=length(fload);Kfree=K[free,free]
    solutions=Any[]
    for (name,x) in (("production_bordered",reference),("unscaled_sparse_LU",direct),
            ("independent_equilibration",equilibrated),("two_refinements",refined))
        du=x[1:n];dl=x[end];s=orientation(du)
        mechanical=Kfree*du[free]-fload[free]*dl
        eta=norm(mechanical,Inf)/(opnorm(Kfree,Inf)*norm(du[free],Inf)+norm(fload[free]*dl,Inf))
        eta_aug=norm(A*x-rhs,Inf)/(opnorm(A,Inf)*norm(x,Inf)+norm(rhs,Inf))
        direction=s*du/norm(du)
        push!(solutions,(method=name,raw_delta_lambda=dl,history_orientation=s,
            selected_delta_lambda_per_unit_u=s*dl/norm(du),mechanical_residual_inf=norm(mechanical,Inf),
            mechanical_backward_error=eta,augmented_backward_error=eta_aug,
            seed_constraint_error=abs(dot(seed,du)-1.0),
            cosine_with_production=dot(direction,selected/norm(selected)),
            relative_solution_difference=norm(x-reference)/norm(reference)))
    end
    write_check_csv(joinpath(out,"tangent_point4","linear_solve_comparison.csv"),solutions)
    direction=selected/norm(selected)
    kd=trial.K_total*direction
    projected_F=dot(direction,fload)
    rayleigh=dot(direction,kd)
    fdrows=Any[]
    for fraction in (1e-3,1e-4,1e-5)
        h=norm(seed)*fraction
        plus=JuBat.arc_equilibrium_trial(mesh,p4.u+h*direction,param;
            czm=(;workspace=auditws,options=(;model=opt.model),gp_damage_states=p4.gp,
                rhs=applied,bc_dofs=bc,bc_vals=vals,visc_beta=1.0,gp_history_loading=nothing))
        fd=-(plus.R-trial.R)/h
        growth=map((a,b)->a.D>b.D,plus.gp_damage_states,p4.gp)
        push!(fdrows,(fraction_of_previous_du=fraction,h=h,
            relative_tangent_error=norm(fd[free]-kd[free])/norm(kd[free]),
            FD_norm=norm(fd[free]),K_direction_norm=norm(kd[free]),
            loading_GP_count=count(loading),growth_GP_count=count(growth),
            growth_outside_loading_mask=count(growth .& .!loading)))
    end
    write_check_csv(joinpath(out,"tangent_point4","one_sided_finite_difference.csv"),fdrows)
    open(joinpath(out,"tangent_point4","state_and_slope.toml"),"w") do io
        TOML.print(io,Dict("point"=>4,"lambda"=>p4.lambda,"boundary_GP_count"=>count(branch.boundary),
            "loading_GP_count"=>count(loading),"history_orientation"=>signprod,
            "cosine_selected_vs_previous_du"=>dot(direction,seed)/norm(seed),
            "direction_K_direction"=>rayleigh,"direction_F_delta"=>projected_F,
            "projected_delta_lambda_per_unit_u"=>rayleigh/projected_F,
            "bordered_delta_lambda_per_unit_u"=>signprod*prod.delta_lambda/norm(prod.delta_u),
            "original_bordered_backward_error"=>prod.backward_error,
            "free_DOFs"=>length(free),"full_bigfloat_or_dense_condition_number_used"=>false))
    end
    println("TANGENT point4 orientation=",signprod," dLambda_per_normdu=",signprod*prod.delta_lambda/norm(prod.delta_u),
        " cosine_prev=",dot(direction,seed)/norm(seed));flush(stdout)
    identity()==expected || error("source changed during bounded checks")
    open(joinpath(out,"identity_and_scope.toml"),"w") do io
        TOML.print(io,Dict("source_identity_unchanged"=>true,"manifest_paths"=>83,
            "script_sha256"=>check_sha(@__FILE__),"production_source_modified"=>false,
            "replay_run_id"=>ARGS[1],"frozen_input_sha256"=>check_sha(joinpath(original,"failed_mechanical_step.bin")),
            "target_probe_calls"=>1,"full_cycle_runs"=>0,"linear_refinements"=>2,"one_sided_FD_steps"=>3))
    end
end

run_checks()
