# Case2 gp_basic OFF fixed-range 5s control; only dt_cycle differs from the gp_basic OFF run.
using Dates, SHA, Serialization, Statistics, TOML, LinearAlgebra
include(joinpath(@__DIR__,"czm_cycling_n20.jl"))

include(joinpath(@__DIR__,"arc_validation_identity_20261025.jl"))

function run_gp_off_fixed5_cycle()
    length(ARGS)==2 || error("Supply unique RUN_ID and explicitly reviewed candidate_source_manifest.csv")
    root=normpath(joinpath(@__DIR__,".."))
    out=joinpath(root,"output","check_czm_n20_gp_off_fixed5_cycle",ARGS[1])
    ispath(out) && error("Run directory exists: $out")
    mkpath(out)
    external=Dict(k=>v for (k,v) in ENV if startswith(k,"JUBAT"))
    foreach(k->delete!(ENV,k),keys(external))
    try
    write(joinpath(out,"git_status_before.txt"),read(`git -C $root status --short`,String))
    identity,head=arc_check_candidate_identity(root,out,abspath(ARGS[2]))
    @assert BLAS.get_num_threads()==1
    entry_sha=bytes2hex(sha256(read(@__FILE__)))
    arc_bytes(x)=(io=IOBuffer();serialize(io,x);take!(io))
    probe=JuBat.ChooseCell("Jellyroll");tc=TAB_CASES[2]
    h_tab=probe.cell.h*probe.cell.cooling_surface/(2*4e-3*L_BASE)
    setup=build_tab_case(tc,theta_pos_for(tc.theta_kind,spiral_theta_range(probe)),h_tab,out,nothing;
        n_theta=20,n_cycles=1,
        iter_method="gp_basic",tau_seconds="",dt_cycle=[5.0,5.0])
    case=setup.case;co=setup.cycle_opt
    @assert case.opt.czm.iter_method=="gp_basic" && !case.opt.czm.viscous_enabled
    @assert case.opt.czm.max_iter==100 && case.opt.czm.tol==1e-3 && case.opt.czm.load_steps==10
    @assert !case.opt.czm.geo_nonlinear && !case.opt.czm.j2_plasticity && !case.opt.czm.area_loss_enabled && !case.opt.czm.continuous_feedback
    @assert co.dt_cycle==[5.0,5.0] && co.SOC_init==0.65 && case.opt.Current(0.0)==5.0
    @assert (co.t_discharge,co.t_rest1,co.t_charge,co.t_rest2)==(1800.0,600.0,1800.0,600.0)
    # Production snapshots only support arc; this observer saves true GP step inputs on failure.
    case.opt.czm.snapshot_path=""
    @assert case.opt.czm.viscous_tau==0.0
    JuBat.apply_initial_soc!(case,case.param_dim,co.SOC_init)
    fresh=(y=copy(JuBat.ModelInitialisation_MultiSPMe(case)),mech=deepcopy(setup.mechanical_seed),t_global=0.0)
    @assert !fresh.mech.mechanics_initialized && fresh.mech.gp_damage_states===nothing
    @assert all(s->s.D==0.0 && s.D_visc==0.0,fresh.mech.damage_states)
    arc_savebin(joinpath(out,"initial.bin"),fresh)
    initial_sha=bytes2hex(sha256(read(joinpath(out,"initial.bin"))))
    original_initial=joinpath(root,"output","check_czm_n20_arc_cycle","20261025_arc_current_235321_1ce220b6","initial.bin")
    @assert initial_sha==bytes2hex(sha256(read(original_initial)))
    gp_control_initial=joinpath(root,"output","check_czm_n20_gp_off_cycle","20261026_gp_basic_off_012939_5f3848c3","initial.bin")
    @assert initial_sha==bytes2hex(sha256(read(gp_control_initial)))
    arc_savebin(joinpath(out,"configuration.bin"),(param_dim=case.param_dim,param=case.param,opt=case.opt,cycle_opt=co,mesh=case.mesh))
    metadata=Dict("head"=>head,"branch"=>readchomp(`git -C $root branch --show-current`),
        "julia_version"=>string(VERSION),"threads"=>Threads.nthreads(),"started_at"=>string(now()),
        "OPENBLAS_NUM_THREADS"=>ENV["OPENBLAS_NUM_THREADS"],"GKSwstype"=>ENV["GKSwstype"],
        "external_JUBAT_removed"=>external,"case_id"=>2,"n_theta"=>20,"SOC_init"=>co.SOC_init,
        "discharge_A"=>5.0,"common_initial_state_sha256"=>initial_sha,
        "interface_parameters"=>Dict(name=>Dict("sigma_max_Pa"=>ip.σ_max,"tau_max_Pa"=>ip.τ_max,
            "K_n_Pa_per_m"=>ip.K_n,"K_t_Pa_per_m"=>ip.K_t,
            "G_c_J_per_m2"=>ip.G_c,"G_c_t_J_per_m2"=>ip.G_c_t)
            for (name,ip) in (("PCC",case.param_dim.PCC),("NCC",case.param_dim.NCC))),
        "iter_method"=>case.opt.czm.iter_method,"viscous_enabled"=>case.opt.czm.viscous_enabled,
        "viscous_tau_s_unconsumed"=>case.opt.czm.viscous_tau,"max_iter"=>case.opt.czm.max_iter,
        "tol"=>case.opt.czm.tol,"load_steps"=>case.opt.czm.load_steps,"dt_cycle_s"=>co.dt_cycle,
        "geo_nonlinear"=>false,"j2_plasticity"=>false,"area_loss_enabled"=>false,"continuous_feedback"=>false,
        "phase_order"=>["discharge","rest1","charge","rest2"],"requested_seconds"=>[1800.0,600.0,1800.0,600.0],
        "comparison_run"=>"output/check_czm_n20_gp_off_cycle/20261026_gp_basic_off_012939_5f3848c3",
        "comparison_scope"=>"Same-source gp_basic OFF cycle attempt; only dt_cycle changes from [1,10] to [5,5] seconds",
        "actual_step_contract"=>"Each phase starts with a real BE startup interval of 3.6e-5 seconds; subsequent nominal intervals are 5 seconds, with phase-end clipping",
        "entry_sha256"=>entry_sha,"BLAS_threads"=>BLAS.get_num_threads(),
        "boundary"=>Dict("outer_bc"=>string(case.opt.czm.outer_bc),"fix_inner"=>case.opt.czm.fix_inner,"endpoint_variant"=>string(case.opt.czm.endpoint_variant)),
        "solver_costs"=>"not exposed by gp_basic; columns omitted","initial_state"=>"fresh undamaged solve_cycling construction")
    open(io->TOML.print(io,metadata),joinpath(out,"run_metadata.toml"),"w")
    runtime=Dict{String,Any}("accepted"=>deepcopy(fresh))
    labels=("discharge","rest1","charge","rest2");currents=(5.0,0.0,-5.0,0.0)
    phaseidx=Ref(0);phaseorigin=Ref(0.0);last_current=Ref(NaN)
    pending=Ref{Any}(nothing);last_mechanical=Ref{Any}(nothing);first_damage=Ref{Any}(nothing)
    confirmed_count=Ref(0)
    previous_gp=Ref(JuBat.gp_history_for_step(fresh.mech,case.mesh["czm"]))
    phase_entry_gp=Any[]
    last_before=Ref{Any}(nothing)
    steps=open(joinpath(out,"accepted_mechanical_steps.csv"),"w")
    boundaries=open(joinpath(out,"phase_boundaries.csv"),"w")
    println(steps,"phase,t_load_s,t_end_s,mechanical_dt_s,iterations,residual_norm,committed_target_residual,D_max_gp,Dv_max_gp,D_max_element,D_equals_Dv,GP_D_irreversible")
    println(boundaries,"phase,t_start_s,t_end_s,D_max_gp,Dv_max_gp,D_max_element")
    function confirm_pending!()
        p=pending[];p===nothing && return
        a=runtime["accepted"]
        @assert isapprox(a.t_global,p.t_end;rtol=0.0,atol=16eps(max(1.0,a.t_global)))
        @assert a.mech.u_prev==p.u
        @assert all(i->a.mech.gp_damage_states[i].D==p.gp[i].D && a.mech.gp_damage_states[i].D_visc==p.gp[i].D_visc,eachindex(p.gp))
        equal=all(s->s.D==s.D_visc,p.gp)
        @assert equal
        irreversible=all(i->p.gp[i].D>=previous_gp[][i].D,eachindex(p.gp))
        @assert irreversible
        previous_gp[]=JuBat.clone_damage_states(p.gp)
        println(steps,join((p.phase,p.t_load,a.t_global,p.dt,p.iterations,p.residual,p.target_residual,maximum(s.D for s in p.gp),maximum(s.D_visc for s in p.gp),p.D_element,equal,irreversible),","));flush(steps)
        confirmed_count[]+=1
        if confirmed_count[]%25==0
            println("GP_OFF_FIXED5_ACCEPTED phase=",p.phase," t_end_s=",a.t_global," steps=",confirmed_count[]," Dmax=",maximum(s.D for s in p.gp));flush(stdout)
        end
        if first_damage[]===nothing && any(s->s.D>0.0,p.gp)
            idx=findfirst(s->s.D>0.0,p.gp)
            first_damage[]=(phase=p.phase,t_load_s=p.t_load,time_s=a.t_global,coh_id=Tuple(idx)[1],gp_id=Tuple(idx)[2],D=p.gp[idx].D,D_visc=p.gp[idx].D_visc)
        end
        pending[]=nothing
    end
    function save_phase_boundary!(name,start,a)
        gp=a.mech.gp_damage_states
        println(boundaries,join((name,start,a.t_global,maximum(s.D for s in gp),maximum(s.D_visc for s in gp),maximum(s.D for s in a.mech.damage_states)),","));flush(boundaries)
        arc_savebin(joinpath(out,name*"_accepted.bin"),a)
    end
    old_observer=JuBat.mechanical_step_observer[]
    JuBat.mechanical_step_observer[]=function(e)
        if e.phase==:before
            confirm_pending!()
            last_before[]=(ms=deepcopy(e.ms),bytes=arc_bytes(e.ms),load=deepcopy(e.load),t_global=runtime["accepted"].t_global)
            a=runtime["accepted"];I=case.opt.Current(0.0)
            if I!=last_current[]
                phaseidx[]>0 && save_phase_boundary!(labels[phaseidx[]],phaseorigin[],a)
                phaseidx[]+=1
                @assert phaseidx[]<=4 && I==currents[phaseidx[]]
                push!(phase_entry_gp,deepcopy(a.mech.gp_damage_states))
                phaseorigin[]=a.t_global;last_current[]=I
                println("GP_OFF_FIXED5_PHASE_START phase=",labels[phaseidx[]]," t_global_s=",a.t_global);flush(stdout)
            end
            last_mechanical[]=(phase=labels[phaseidx[]],t_load_s=e.load.sample_time_seconds,mechanical_dt_s=e.load.dt_seconds,load=deepcopy(e.load))
        elseif e.phase==:after
            last_mechanical[]=merge(last_mechanical[],(converged=e.result.converged,iterations=e.result.iterations,residual_norm=e.result.residual_norm))
            if e.result.converged
                committed_residual=arc_committed_target_residual(e.czm_mesh,e.param,e.ms,e.load.F_ext,
                    e.czm_opt,e.load.dT,e.load.Δsoc_n,e.load.Δsoc_p)
                @assert committed_residual<e.czm_opt.tol
                a=runtime["accepted"]
                pending[]=(phase=labels[phaseidx[]],t_load=e.load.sample_time_seconds,t_end=a.t_global+e.load.dt_seconds,
                    load=deepcopy(e.load),
                    dt=e.load.dt_seconds,iterations=e.result.iterations,residual=e.result.residual_norm,
                    target_residual=committed_residual,
                    u=copy(e.result.displacement),gp=deepcopy(e.ms.gp_damage_states),D_element=maximum(e.result.damage))
            else
                before=last_before[]
                arc_savebin(joinpath(out,"failed_gp_step_input.bin"),(diagnostic_format="gp_observer_step_v1",mech=before.ms,load=before.load,param=e.param,czm_mesh=e.czm_mesh,czm_opt=e.czm_opt))
                arc_savebin(joinpath(out,"failed_gp_step_after.bin"),e.ms)
                rollback_target_R=arc_committed_target_residual(e.czm_mesh,e.param,e.ms,e.load.F_ext,
                    e.czm_opt,e.load.dT,e.load.Δsoc_n,e.load.Δsoc_p)
                check=Dict("solver_state_bytes_unchanged"=>arc_bytes(e.ms)==before.bytes,
                    "external_accepted_mech_bytes_unchanged"=>arc_bytes(runtime["accepted"].mech)==before.bytes,
                    "accepted_time_unchanged"=>runtime["accepted"].t_global==before.t_global,
                    "before_sha256"=>bytes2hex(sha256(before.bytes)),"after_sha256"=>bytes2hex(sha256(arc_bytes(e.ms))),
                    "failed_target_time_s"=>before.t_global+e.load.dt_seconds,"converged"=>false,
                    "iterations"=>e.result.iterations,"reported_last_trial_residual"=>e.result.residual_norm,
                    "independent_rollback_target_residual"=>rollback_target_R,
                    "last_accepted_GP_Dmax"=>maximum(s.D for s in e.ms.gp_damage_states),
                    "last_accepted_element_Dmax"=>maximum(s.D for s in e.ms.damage_states))
                open(io->TOML.print(io,check),joinpath(out,"failure_state_check.toml"),"w")
                @assert check["solver_state_bytes_unchanged"] && check["external_accepted_mech_bytes_unchanged"] && check["accepted_time_unchanged"]
            end
        end
    end
    try
        println("GP_OFF_FIXED5_CONFIG method=",case.opt.czm.iter_method," viscous_enabled=",case.opt.czm.viscous_enabled," tau_unconsumed=",case.opt.czm.viscous_tau," dt_cycle_s=",co.dt_cycle);flush(stdout)
        result=JuBat.solve_cycling(case,co,setup.mechanical_seed;variables=runtime,save_detailed=true)
        confirm_pending!()
        @assert result.n_cycles==1 && length(result.cycle_results)==1 && phaseidx[]==4
        cr=only(result.cycle_results)
        phases=(cr.discharge,cr.rest1,cr.charge,cr.rest2)
        @assert all(ph->ph!==nothing,phases)
        @assert [ph.duration for ph in phases]==[1800.0,600.0,1800.0,600.0]
        @assert [ph.t_end for ph in phases]==[1800.0,2400.0,4200.0,4800.0]
        @assert all(ph->ph.solve_result["termination_reason"]=="time_limit",phases)
        @assert runtime["accepted"].t_global==4800.0
        open(joinpath(out,"phase_seams.csv"),"w") do io
            println(io,"previous_phase,next_phase,temperature_nodes_equal,all_GP_history_fields_equal")
            for i in 2:4
                previous=phases[i-1].final_state
                firstT=phases[i].solve_result["thermal2D temperature at nodes [K]"][:,1]
                thermal_equal=firstT==previous.y[case.index["thermal2D temperature"]]*case.param.scale.T_ref
                gp=previous.mech.gp_damage_states;entry=phase_entry_gp[i]
                gp_equal=all(j->all(f->getfield(entry[j],f)==getfield(gp[j],f),fieldnames(JuBat.DamageState)),eachindex(gp))
                @assert thermal_equal && gp_equal
                println(io,join((labels[i-1],labels[i],thermal_equal,gp_equal),","))
            end
        end
        save_phase_boundary!(labels[4],phaseorigin[],runtime["accepted"])
        # Full time-history result is intentionally not serialized.
        open(joinpath(out,"phase_summary.csv"),"w") do io
            println(io,"phase,t_start_s,t_end_s,duration_s,V_start_V,V_end_V,capacity_Ah,T_max_K,T_mean_end_K,D_max_element,D_max_gp,Dv_max_gp,D_equals_Dv,termination_reason")
            for (name,ph) in zip(labels,phases)
                gp=ph.final_state.mech.gp_damage_states
                eq=all(s->s.D==s.D_visc,gp);@assert eq
                println(io,join((name,ph.t_start,ph.t_end,ph.duration,ph.V_start,ph.V_end,ph.capacity,ph.T_max,ph.T_mean_end,ph.D_max,maximum(s.D for s in gp),maximum(s.D_visc for s in gp),eq,ph.solve_result["termination_reason"]),","))
            end
        end
        write_czm_snapshot_csv(result,case,out)
        arc_savebin(joinpath(out,"first_damage.bin"),first_damage[])
        write(joinpath(out,"first_damage.txt"),repr(first_damage[])*"\n")
        write(joinpath(out,"completion.txt"),"SUCCESS: one full four-phase cycle; final accepted time 4800.0 s; viscosity off\n")
        println("GP_OFF_FIXED5_CYCLE_SUCCESS t_global_s=4800.0 accepted_mechanical_steps=",confirmed_count[]," first_damage=",first_damage[]);flush(stdout)
    catch err
        if pending[]!==nothing && runtime["accepted"].t_global>pending[].t_load
            confirm_pending!()
        end
        arc_savebin(joinpath(out,"last_accepted.bin"),runtime["accepted"])
        # Keep the small accepted state; do not serialize the large phase history.
        open(joinpath(out,"failure.txt"),"w") do io
            println(io,"last_accepted_t_global_s=",runtime["accepted"].t_global)
            m=last_mechanical[]
            println(io,"last_mechanical_phase=",m.phase)
            println(io,"last_load_time_s=",m.t_load_s)
            println(io,"mechanical_dt_s=",m.mechanical_dt_s)
            println(io,"iterations=",m.iterations)
            println(io,"residual_norm=",m.residual_norm)
            println(io,"confirmed_mechanical_steps=",confirmed_count[])
            println(io,"first_damage=",repr(first_damage[]))
            showerror(io,err,catch_backtrace());println(io)
        end
        rethrow()
    finally
        JuBat.mechanical_step_observer[]=old_observer
        close(steps);close(boundaries)
        after=arc_source_manifest(root,joinpath(out,"source_manifest_after.csv"))
        write(joinpath(out,"git_status_after.txt"),read(`git -C $root status --short`,String))
        @assert after==identity && bytes2hex(sha256(read(@__FILE__)))==entry_sha
        open(io->TOML.print(io,Dict("entry_sha256"=>entry_sha,"unchanged"=>true)),joinpath(out,"entry_identity.toml"),"w")
        write(joinpath(out,"source_unchanged.txt"),"All source/config/script manifest hashes unchanged during this run.\n")
    end
    finally
        merge!(ENV,external)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    run_gp_off_fixed5_cycle()
end
