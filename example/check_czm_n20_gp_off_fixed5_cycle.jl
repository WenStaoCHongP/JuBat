# Observer diagnostics are retired; retain production phase results, accepted states and configured snapshots.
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
    probe=JuBat.ChooseCell("Jellyroll");tc=TAB_CASES[2]
    h_tab=probe.cell.h*probe.cell.cooling_surface/(2*4e-3*L_BASE)
    setup=build_tab_case(tc,theta_pos_for(tc.theta_kind,spiral_theta_range(probe)),h_tab,out,nothing;
        n_theta=20,n_cycles=1,
        iter_method="gp_basic",tau_seconds="",dt_cycle=[5.0,5.0])
    case=setup.case;co=setup.cycle_opt
    @assert case.opt.czm.iter_method=="gp_basic" && !case.opt.czm.viscous_enabled
    @assert case.opt.czm.max_iter==100 && case.opt.czm.tol==1e-3 && case.opt.czm.load_steps==10
    @assert !case.opt.czm.geo_nonlinear && !case.opt.czm.j2_plasticity && !case.opt.czm.area_loss_enabled
    cs0_NE,cs0_PE=JuBat.compute_cs0_from_soc(case.param_dim,0.65)
    @assert co.dt_cycle==[5.0,5.0] && (case.param.NE.cs0,case.param.PE.cs0)==(cs0_NE/case.param_dim.NE.cs_max,cs0_PE/case.param_dim.PE.cs_max) && case.opt.Current(0.0)==5.0
    @assert (co.t_discharge,co.t_rest1,co.t_charge,co.t_rest2)==(1800.0,600.0,1800.0,600.0)
    # GP step-input diagnostics were retired; preserve normal phase/state outputs.
    case.opt.czm.snapshot_path=""
    @assert case.opt.czm.viscous_tau==0.0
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
        "external_JUBAT_removed"=>external,"case_id"=>2,"n_theta"=>20,"SOC_init"=>setup.initial_soc,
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
        "boundary"=>Dict("outer_bc"=>string(case.opt.czm.outer_bc),"fix_inner"=>case.opt.czm.fix_inner,"start_bc"=>string(case.opt.czm.start_bc),"end_bc"=>string(case.opt.czm.end_bc)),
        "solver_costs"=>"not exposed by gp_basic; columns omitted","initial_state"=>"fresh undamaged solve_cycling construction")
    open(io->TOML.print(io,metadata),joinpath(out,"run_metadata.toml"),"w")
    runtime=Dict{String,Any}("accepted"=>deepcopy(fresh))
    labels=("discharge","rest1","charge","rest2")
    try
        println("GP_OFF_FIXED5_CONFIG method=",case.opt.czm.iter_method," viscous_enabled=",case.opt.czm.viscous_enabled," tau_unconsumed=",case.opt.czm.viscous_tau," dt_cycle_s=",co.dt_cycle);flush(stdout)
        result=JuBat.solve_cycling(case,co,setup.mechanical_seed;variables=runtime,save_detailed=true)
        @assert result.n_cycles==1 && length(result.cycle_results)==1
        cr=only(result.cycle_results)
        phases=(cr.discharge,cr.rest1,cr.charge,cr.rest2)
        @assert all(ph->ph!==nothing,phases)
        @assert [ph.duration for ph in phases]==[1800.0,600.0,1800.0,600.0]
        @assert [ph.t_end for ph in phases]==[1800.0,2400.0,4200.0,4800.0]
        @assert all(ph->ph.solve_result["termination_reason"]=="time_limit",phases)
        @assert runtime["accepted"].t_global==4800.0
        open(joinpath(out,"phase_seams.csv"),"w") do io
            println(io,"previous_phase,next_phase,temperature_nodes_equal")
            for i in 2:4
                previous=phases[i-1].final_state
                firstT=phases[i].solve_result["thermal2D temperature at nodes [K]"][:,1]
                thermal_equal=firstT==previous.y[case.index["thermal2D temperature"]]*case.param.scale.T_ref
                @assert thermal_equal
                println(io,join((labels[i-1],labels[i],thermal_equal),","))
            end
        end
        # Full time-history result is intentionally not serialized.
        open(joinpath(out,"phase_summary.csv"),"w") do io
            println(io,"phase,t_start_s,t_end_s,duration_s,V_start_V,V_end_V,capacity_Ah,T_max_K,T_mean_end_K,D_max_element,D_max_gp,Dv_max_gp,D_equals_Dv,termination_reason")
            for (name,ph) in zip(labels,phases)
                arc_savebin(joinpath(out,name*"_accepted.bin"),ph.final_state)
                gp=ph.final_state.mech.gp_damage_states
                eq=all(s->s.D==s.D_visc,gp);@assert eq
                println(io,join((name,ph.t_start,ph.t_end,ph.duration,ph.V_start,ph.V_end,ph.capacity,ph.T_max,ph.T_mean_end,ph.D_max,maximum(s.D for s in gp),maximum(s.D_visc for s in gp),eq,ph.solve_result["termination_reason"]),","))
            end
        end
        write_czm_snapshot_csv(result,case,out)
        write(joinpath(out,"completion.txt"),"SUCCESS: one full four-phase cycle; final accepted time 4800.0 s; viscosity off\n")
        println("GP_OFF_FIXED5_CYCLE_SUCCESS t_global_s=4800.0");flush(stdout)
    catch err
        arc_savebin(joinpath(out,"last_accepted.bin"),runtime["accepted"])
        # Keep the small accepted state; do not serialize the large phase history.
        open(joinpath(out,"failure.txt"),"w") do io
            println(io,"last_accepted_t_global_s=",runtime["accepted"].t_global)
            showerror(io,err,catch_backtrace());println(io)
        end
        rethrow()
    finally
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
