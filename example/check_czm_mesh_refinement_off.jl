# Shared thermal/CZM ntheta refinement: gp_basic, viscosity OFF, nominal dt=5s.
using Dates, SHA, Serialization, Statistics, TOML, LinearAlgebra
include(joinpath(@__DIR__,"czm_cycling_n20.jl"))
include(joinpath(@__DIR__,"arc_validation_identity_20261025.jl"))

mesh_audit_bytes(x)=(io=IOBuffer();serialize(io,x);take!(io))
mesh_audit_stats(x)=(minimum(x),maximum(x),mean(x))

function run_mesh_refinement_off()
    length(ARGS)==3 || error("Supply ntheta (40 or 80), unique RUN_ID, reviewed source manifest")
    ntheta=parse(Int,ARGS[1]);ntheta in (40,80) || error("Only authorized ntheta40/80")
    root=normpath(joinpath(@__DIR__,".."))
    out=joinpath(root,"output","check_czm_mesh_refinement_off",ARGS[2])
    ispath(out) && error("Run directory exists: $out")
    mkpath(out)
    external=Dict(k=>v for (k,v) in ENV if startswith(k,"JUBAT"))
    foreach(k->delete!(ENV,k),keys(external))
    try
    write(joinpath(out,"git_status_before.txt"),read(`git -C $root status --short`,String))
    identity,head=arc_check_candidate_identity(root,out,abspath(ARGS[3]))
    @assert BLAS.get_num_threads()==1
    entry_sha=bytes2hex(sha256(read(@__FILE__)))
    probe=JuBat.ChooseCell("Jellyroll");tc=TAB_CASES[2]
    h_tab=probe.cell.h*probe.cell.cooling_surface/(2*4e-3*L_BASE)
    setup=build_tab_case(tc,theta_pos_for(tc.theta_kind,spiral_theta_range(probe)),h_tab,out,nothing;
        n_theta=ntheta,n_cycles=1,iter_method="gp_basic",tau_seconds="",dt_cycle=[5.0,5.0])
    case=setup.case;co=setup.cycle_opt
    @assert case.opt.czm.iter_method=="gp_basic" && !case.opt.czm.viscous_enabled && case.opt.czm.viscous_tau==0.0
    @assert case.opt.czm.max_iter==100 && case.opt.czm.tol==1e-3 && case.opt.czm.load_steps==10
    @assert !case.opt.czm.geo_nonlinear && !case.opt.czm.j2_plasticity && !case.opt.czm.area_loss_enabled && !case.opt.czm.continuous_feedback
    @assert co.dt_cycle==[5.0,5.0] && case.opt.dtType=="auto" && co.SOC_init==0.65 && case.opt.Current(0.0)==5.0
    @assert (co.t_discharge,co.t_rest1)==(1800.0,600.0)
    @assert case.opt.czm.outer_bc==:fixed_xy && !case.opt.czm.fix_inner && case.opt.czm.endpoint_variant==:keep
    case.opt.czm.snapshot_path=""
    JuBat.apply_initial_soc!(case,case.param_dim,co.SOC_init)
    fresh=(y=copy(JuBat.ModelInitialisation_MultiSPMe(case)),mech=deepcopy(setup.mechanical_seed),t_global=0.0)
    cm=case.mesh["czm"];sub=cm.czm_submesh;tm=case.mesh["thermal2D"]
    raw=setup.mesh_data.thermal2D
    ne=size(tm.element,1);nb=size(cm.bulk_element,1);nc=length(cm.cohesive_elements)
    @assert ne==setup.mesh_data.ne && nb==8ne && nc==4ne
    @assert !fresh.mech.mechanics_initialized && fresh.mech.gp_damage_states===nothing
    @assert all(s->s.D==0.0 && s.D_visc==0.0,fresh.mech.damage_states) && all(iszero,fresh.mech.u_prev)
    @assert isempty(case.opt.y0)
    nrn=case.mesh["negative particle"].nlen;nrp=case.mesh["positive particle"].nlen
    nel=case.mesh["electrolyte"].nlen
    for parent in 1:ne
        y=JuBat.extract_element_state(fresh.y,parent,case)
        @assert all(==(case.param.NE.cs0),y[1:nrn])
        @assert all(==(case.param.PE.cs0),y[nrn+1:nrn+nrp])
        @assert all(==(case.param.EL.ce0),y[nrn+nrp+1:nrn+nrp+nel])
    end
    @assert all(==(case.param.cell.T0),fresh.y[case.index["thermal2D temperature"]])
    # Audit inherited angular endpoints against actual parent thermal coordinates.
    max_angle_error=0.0
    for bulk in 1:nb
        parent=sub.thermal_elem_map[bulk]
        for corner in 1:4
            q=sub.mesh.node[sub.mesh.element[bulk,corner],:]
            p=raw.node[raw.element[parent,corner],:]
            err=norm(q/norm(q)-p/norm(p))
            max_angle_error=max(max_angle_error,err)
        end
    end
    @assert max_angle_error<1e-10
    ne_parent=Vector{Int}(undef,ne);pe_parent=Vector{Int}(undef,ne)
    seen_ne=falses(ne);seen_pe=falses(ne)
    for b in 1:nb
        parent=sub.thermal_elem_map[b]
        if sub.material_type[b]==:NE && !seen_ne[parent]
            ne_parent[parent]=b;seen_ne[parent]=true
        elseif sub.material_type[b]==:PE && !seen_pe[parent]
            pe_parent[parent]=b;seen_pe[parent]=true
        end
    end
    @assert all(seen_ne) && all(seen_pe)
    gp_xi=JuBat.NCweight(sub.mesh_bonded.gs.order)[2]
    @assert length(gp_xi)==2
    L=case.param.scale.L;Tref=case.param.scale.T_ref
    parent_xy=[vec(mean(tm.node[tm.element[p,:],:];dims=1))*L for p in 1:ne]
    function gp_location(cohid,gpid)
        coh=cm.cohesive_elements[cohid];xi=gp_xi[gpid]
        p1=cm.node[coh.nodes_bottom[1],:];p2=cm.node[coh.nodes_bottom[2],:]
        xy=((1-xi)*p1+(1+xi)*p2)/2*L
        parent=sub.thermal_elem_map[coh.host_outer_elem]
        (coh_id=cohid,gp_id=gpid,xi=xi,interface_type=string(coh.interface_type),
            x_m=xy[1],y_m=xy[2],radius_m=norm(xy),theta_mod_rad=atan(xy[2],xy[1]),
            chord_m=coh.length*L,winding_turn=sub.winding_turn[coh.host_outer_elem],
            inner_bulk=coh.host_inner_elem,outer_bulk=coh.host_outer_elem,parent_thermal=parent,
            parent_x_m=parent_xy[parent][1],parent_y_m=parent_xy[parent][2])
    end
    open(joinpath(out,"interface_geometry.csv"),"w") do io
        println(io,"coh_id,gp_id,xi,interface_type,x_m,y_m,radius_m,theta_mod_rad,chord_m,winding_turn,inner_bulk,outer_bulk,parent_thermal,parent_x_m,parent_y_m")
        for c in 1:nc,g in eachindex(gp_xi)
            println(io,join(values(gp_location(c,g)),","))
        end
    end
    arc_savebin(joinpath(out,"initial.bin"),fresh)
    initial_sha=bytes2hex(sha256(read(joinpath(out,"initial.bin"))))
    arc_savebin(joinpath(out,"configuration.bin"),(param_dim=case.param_dim,param=case.param,opt=case.opt,cycle_opt=co,mesh=case.mesh))
    metadata=Dict("head"=>head,"branch"=>readchomp(`git -C $root branch --show-current`),
        "julia_version"=>string(VERSION),"threads"=>Threads.nthreads(),"started_at"=>string(now()),
        "OPENBLAS_NUM_THREADS"=>ENV["OPENBLAS_NUM_THREADS"],"GKSwstype"=>ENV["GKSwstype"],
        "external_JUBAT_removed"=>external,"case_id"=>2,"n_theta"=>ntheta,"SOC_init"=>co.SOC_init,"discharge_A"=>5.0,
        "initial_state_sha256"=>initial_sha,"initial_state_contract"=>"All thermal nodes T0; all particle nodes cs0 and electrolyte ce0 in every parent thermal element; zero displacement and zero damage; no previous mechanics history",
        "initial_T_K"=>case.param.cell.T0*Tref,"initial_csn_normalized"=>case.param.NE.cs0,"initial_csp_normalized"=>case.param.PE.cs0,"initial_ce_normalized"=>case.param.EL.ce0,
        "interface_parameters"=>Dict(name=>Dict("sigma_max_Pa"=>ip.σ_max,"tau_max_Pa"=>ip.τ_max,"K_n_Pa_per_m"=>ip.K_n,"K_t_Pa_per_m"=>ip.K_t,"G_c_J_per_m2"=>ip.G_c,"G_c_t_J_per_m2"=>ip.G_c_t) for (name,ip) in (("PCC",case.param_dim.PCC),("NCC",case.param_dim.NCC))),
        "iter_method"=>case.opt.czm.iter_method,"viscous_enabled"=>false,"viscous_tau_s_unconsumed"=>0.0,"max_iter"=>100,"tol"=>1e-3,"load_steps"=>10,"dt_cycle_s"=>co.dt_cycle,"dtType"=>case.opt.dtType,
        "geo_nonlinear"=>false,"j2_plasticity"=>false,"area_loss_enabled"=>false,"continuous_feedback"=>false,
        "phase_order"=>["discharge","rest1"],"requested_seconds"=>[1800.0,600.0],"requested_total_s"=>2400.0,
        "comparison_run"=>"20261026_gp_basic_off_fixed5_134143_fdf4689f","comparison_scope"=>"Shared thermal/CZM angular refinement changes both mechanics and the thermal/SPMe load discretization; not an isolated CZM-only convergence test",
        "actual_step_contract"=>"BE startup 3.6e-5s per phase; nominal5s, phase-end clipping retained",
        "entry_sha256"=>entry_sha,"BLAS_threads"=>BLAS.get_num_threads(),"thermal_nodes"=>tm.nlen,"thermal_elements"=>ne,"bulk_elements"=>nb,"cohesive_elements"=>nc,"cohesive_GP_count"=>nc*length(gp_xi),"mechanical_nodes"=>size(cm.node,1),"state_vector_length"=>length(fresh.y),
        "angle_endpoint_max_unitvector_error"=>max_angle_error,"interface_chord_m"=>Dict("min"=>minimum(c.length*L for c in cm.cohesive_elements),"max"=>maximum(c.length*L for c in cm.cohesive_elements),"mean"=>mean(c.length*L for c in cm.cohesive_elements)),
        "boundary"=>Dict("outer_bc"=>string(case.opt.czm.outer_bc),"fix_inner"=>case.opt.czm.fix_inner,"endpoint_variant"=>string(case.opt.czm.endpoint_variant)),
        "force_norm_units"=>"dimensionless nodal-force Euclidean norm; multiply by sigma_czm*L for N/m; mesh dependent, not a continuum invariant")
    open(io->TOML.print(io,metadata),joinpath(out,"run_metadata.toml"),"w")
    runtime=Dict{String,Any}("accepted"=>deepcopy(fresh))
    labels=("discharge","rest1");phaseidx=Ref(0);phaseorigin=Ref(0.0)
    pending=Ref{Any}(nothing);last_before=Ref{Any}(nothing);last_mechanical=Ref{Any}(nothing);first_damage=Ref{Any}(nothing)
    confirmed_count=Ref(0);previous_gp=Ref(JuBat.gp_history_for_step(fresh.mech,cm))
    phase_entry=Ref{Any}(nothing);first_phase_step=Ref(false)
    steps=open(joinpath(out,"accepted_mechanical_steps.csv"),"w")
    loads=open(joinpath(out,"mechanical_load_summary.csv"),"w")
    phases=open(joinpath(out,"phase_summary.csv"),"w")
    locations=open(joinpath(out,"event_GP_locations.csv"),"w")
    state_fields=open(joinpath(out,"accepted_state_field_summary.csv"),"w")
    parent_fields=open(joinpath(out,"accepted_event_parent_fields.csv"),"w")
    println(steps,"phase,t_load_s,t_end_s,mechanical_dt_s,iterations,residual_norm,committed_target_residual,D_max_gp,Dv_max_gp,D_max_element,D_equals_Dv,GP_D_irreversible")
    println(loads,"phase,event,t_load_s,t_target_s,dt_s,T_node_min_K,T_node_max_K,T_node_mean_K,T_parent_min_K,T_parent_max_K,T_parent_mean_K,SOCn_min,SOCn_max,SOCn_mean,SOCp_min,SOCp_max,SOCp_mean,F_tc_norm,F_total_norm,F_tc_inf")
    println(phases,"phase,t_start_s,t_end_s,duration_s,V_start_V,V_end_V,T_max_K,T_mean_end_K,D_max_gp,D_max_element,termination_reason")
    println(locations,"event,phase,t_load_s,t_target_s,coh_id,gp_id,xi,interface_type,x_m,y_m,radius_m,theta_mod_rad,chord_m,winding_turn,inner_bulk,outer_bulk,parent_thermal,parent_x_m,parent_y_m,D,D_visc,parent_T_K,parent_SOCn,parent_SOCp")
    println(state_fields,"event,phase,t_state_s,T_node_min_K,T_node_max_K,T_node_mean_K,T_parent_min_K,T_parent_max_K,T_parent_mean_K,SOCn_min,SOCn_max,SOCn_mean,SOCp_min,SOCp_max,SOCp_mean,F_tc_norm,F_tc_inf")
    println(parent_fields,"event,phase,t_state_s,parent_thermal,parent_x_m,parent_y_m,T_parent_K,SOCn,SOCp")
    function write_accepted_state_fields!(kind,phase,a)
        T=a.y[case.index["thermal2D temperature"]]
        sn=[JuBat.particle_volume_average(JuBat.extract_element_state(a.y,p,case)[1:nrn],case.mesh["negative particle"]) for p in 1:ne]
        sp=[JuBat.particle_volume_average(JuBat.extract_element_state(a.y,p,case)[nrn+1:nrn+nrp],case.mesh["positive particle"]) for p in 1:ne]
        Tp=[sum(T[tm.element[p,:]])/4 for p in 1:ne]
        fields=Dict("thermal2D element soc_n"=>sn,"thermal2D element soc_p"=>sp)
        strain=JuBat.compute_czm_strain_inputs(case,fields,T)
        ftc=JuBat.assemble_thermal_chemical_load(cm,case.param,strain.dT_czm,strain.Δsoc_n_czm,strain.Δsoc_p_czm)
        println(state_fields,join((kind,phase,a.t_global,mesh_audit_stats(T*Tref)...,mesh_audit_stats(Tp*Tref)...,
            mesh_audit_stats(sn)...,mesh_audit_stats(sp)...,norm(ftc),norm(ftc,Inf)),","));flush(state_fields)
        for parent in 1:ne
            println(parent_fields,join((kind,phase,a.t_global,parent,parent_xy[parent][1],parent_xy[parent][2],Tp[parent]*Tref,sn[parent],sp[parent]),","))
        end
        flush(parent_fields)
    end
    function write_load!(kind,e)
        a=runtime["accepted"];load=e.load
        T=a.y[case.index["thermal2D temperature"]]*Tref
        Tp=(load.dT[ne_parent].+case.param.cell.T0)*Tref
        sn=load.Δsoc_n[ne_parent].+case.param.NE.cs0;sp=load.Δsoc_p[pe_parent].+case.param.PE.cs0
        # A representative is used only after checking all duplicate layer copies of each parent.
        @assert all(b->load.dT[b]==load.dT[ne_parent[sub.thermal_elem_map[b]]],1:nb)
        @assert all(b->sub.material_type[b]!=:NE || load.Δsoc_n[b]==load.Δsoc_n[ne_parent[sub.thermal_elem_map[b]]],1:nb)
        @assert all(b->sub.material_type[b]!=:PE || load.Δsoc_p[b]==load.Δsoc_p[pe_parent[sub.thermal_elem_map[b]]],1:nb)
        ftc=JuBat.assemble_thermal_chemical_load(cm,case.param,load.dT,load.Δsoc_n,load.Δsoc_p)
        println(loads,join((labels[phaseidx[]],kind,load.sample_time_seconds,a.t_global+load.dt_seconds,load.dt_seconds,
            mesh_audit_stats(T)...,mesh_audit_stats(Tp)...,mesh_audit_stats(sn)...,mesh_audit_stats(sp)...,norm(ftc),norm(ftc+load.F_ext),norm(ftc,Inf)),","));flush(loads)
    end
    function write_event_locations!(kind,load,gp,indices;target_time=runtime["accepted"].t_global)
        for idx in indices
            c,g=Tuple(idx);loc=gp_location(c,g);parent=loc.parent_thermal
            println(locations,join((kind,labels[phaseidx[]],load.sample_time_seconds,target_time,
                values(loc)...,gp[idx].D,gp[idx].D_visc,
                (load.dT[ne_parent[parent]]+case.param.cell.T0)*Tref,
                load.Δsoc_n[ne_parent[parent]]+case.param.NE.cs0,load.Δsoc_p[pe_parent[parent]]+case.param.PE.cs0),","))
        end
        flush(locations)
    end
    function confirm_pending!()
        p=pending[];p===nothing && return
        a=runtime["accepted"]
        @assert isapprox(a.t_global,p.t_end;rtol=0.0,atol=16eps(max(1.0,a.t_global))) && a.mech.u_prev==p.u
        @assert all(i->a.mech.gp_damage_states[i].D==p.gp[i].D && a.mech.gp_damage_states[i].D_visc==p.gp[i].D_visc,eachindex(p.gp))
        equal=all(s->s.D==s.D_visc,p.gp);irreversible=all(i->p.gp[i].D>=previous_gp[][i].D,eachindex(p.gp))
        @assert equal && irreversible
        previous_gp[]=JuBat.clone_damage_states(p.gp)
        println(steps,join((labels[phaseidx[]],p.load.sample_time_seconds,a.t_global,p.load.dt_seconds,p.iterations,p.residual,p.target_residual,maximum(s.D for s in p.gp),maximum(s.D_visc for s in p.gp),p.D_element,equal,irreversible),","));flush(steps)
        confirmed_count[]+=1
        if first_damage[]===nothing && any(s->s.D>0.0,p.gp)
            damaged=findall(s->s.D>0.0,p.gp)
            first_damage[]=(phase=labels[phaseidx[]],time_s=a.t_global,t_load_s=p.load.sample_time_seconds,damaged_GP_count=length(damaged))
            write_event_locations!("first_accepted_damage",p.load,p.gp,damaged)
            write_accepted_state_fields!("first_accepted_damage",labels[phaseidx[]],a)
            arc_savebin(joinpath(out,"first_damage_accepted.bin"),a)
            println("MESH_OFF_FIRST_DAMAGE ntheta=",ntheta," ",first_damage[]);flush(stdout)
        end
        confirmed_count[]%25==0 && (println("MESH_OFF_ACCEPTED ntheta=",ntheta," phase=",labels[phaseidx[]]," t_end_s=",a.t_global," steps=",confirmed_count[]," Dmax=",maximum(s.D for s in p.gp));flush(stdout))
        pending[]=nothing
    end
    function save_failure!(e;solver_error="")
        before=last_before[]
        arc_savebin(joinpath(out,"failed_gp_step_input.bin"),(diagnostic_format="gp_observer_step_v1",mech=before.ms,load=before.load,param=e.param,czm_mesh=e.czm_mesh,czm_opt=e.czm_opt))
        rollback_R=arc_committed_target_residual(cm,case.param,e.ms,e.load.F_ext,e.czm_opt,e.load.dT,e.load.Δsoc_n,e.load.Δsoc_p)
        check=Dict("solver_state_bytes_unchanged"=>mesh_audit_bytes(e.ms)==before.bytes,
            "external_accepted_mech_bytes_unchanged"=>mesh_audit_bytes(runtime["accepted"].mech)==before.bytes,
            "accepted_time_unchanged"=>runtime["accepted"].t_global==before.t_global,
            "before_sha256"=>bytes2hex(sha256(before.bytes)),"after_sha256"=>bytes2hex(sha256(mesh_audit_bytes(e.ms))),
            "last_accepted_time_s"=>before.t_global,"failed_target_time_s"=>before.t_global+e.load.dt_seconds,
            "independent_rollback_target_residual"=>rollback_R,"solver_exception"=>solver_error,
            "last_accepted_GP_Dmax"=>maximum(s.D for s in previous_gp[]),"last_accepted_element_Dmax"=>maximum(s.D for s in e.ms.damage_states))
        if e.result!==nothing
            merge!(check,Dict("converged"=>e.result.converged,"iterations"=>e.result.iterations,"reported_last_trial_residual"=>e.result.residual_norm))
        end
        open(io->TOML.print(io,check),joinpath(out,"failure_state_check.toml"),"w")
        write_load!("failed",e)
        # Returned state is rolled back. Its peak opening is not a failed-trial onset measurement.
        gp=previous_gp[];openingmax=maximum(s.δ_max_eff for s in gp)
        write_event_locations!("failure_returned_max_history_opening",e.load,gp,
            findall(s->s.δ_max_eff==openingmax,gp);target_time=before.t_global+e.load.dt_seconds)
        @assert check["solver_state_bytes_unchanged"] && check["external_accepted_mech_bytes_unchanged"] && check["accepted_time_unchanged"]
    end
    old_observer=JuBat.mechanical_step_observer[]
    JuBat.mechanical_step_observer[]=function(e)
        if e.phase==:before
            confirm_pending!()
            if first_phase_step[]
                @assert mesh_audit_bytes(e.ms)==mesh_audit_bytes(phase_entry[].mech)
                first_phase_step[]=false
            end
            last_before[]=(ms=deepcopy(e.ms),bytes=mesh_audit_bytes(e.ms),load=deepcopy(e.load),t_global=runtime["accepted"].t_global)
            last_mechanical[]=(phase=labels[phaseidx[]],t_load_s=e.load.sample_time_seconds,mechanical_dt_s=e.load.dt_seconds)
            write_load!("attempt",e)
        elseif e.phase==:after
            last_mechanical[]=merge(last_mechanical[],(converged=e.result.converged,iterations=e.result.iterations,residual_norm=e.result.residual_norm))
            if e.result.converged
                residual=arc_committed_target_residual(cm,case.param,e.ms,e.load.F_ext,e.czm_opt,e.load.dT,e.load.Δsoc_n,e.load.Δsoc_p)
                @assert residual<e.czm_opt.tol
                pending[]=(load=deepcopy(e.load),t_end=runtime["accepted"].t_global+e.load.dt_seconds,iterations=e.result.iterations,
                    residual=e.result.residual_norm,target_residual=residual,u=copy(e.result.displacement),gp=deepcopy(e.ms.gp_damage_states),D_element=maximum(e.result.damage))
            else
                save_failure!(e)
            end
        elseif e.phase==:error
            save_failure!(e;solver_error=sprint(showerror,e.error))
        end
    end
    configured_time=case.opt.time;configured_dt=case.opt.dt;configured_current=case.opt.Current
    try
        println("MESH_OFF_CONFIG ntheta=",ntheta," thermal_elements=",ne," bulk=",nb," cohesive=",nc," phase_seconds=1800+600 nominal_dt=5");flush(stdout)
        write_accepted_state_fields!("initial","discharge",fresh)
        for (i,kind,duration) in ((1,JuBat.PHASE_DISCHARGE,1800.0),(2,JuBat.PHASE_REST,600.0))
            phaseidx[]=i;phaseorigin[]=runtime["accepted"].t_global
            phase_entry[]=deepcopy(runtime["accepted"]);first_phase_step[]=true
            println("MESH_OFF_PHASE_START ntheta=",ntheta," phase=",labels[i]," t_global_s=",phaseorigin[]);flush(stdout)
            ph=JuBat.solve_phase(case,kind,duration,runtime["accepted"];dt_range=co.dt_cycle,variables=runtime)
            confirm_pending!()
            @assert ph.duration==duration && ph.t_end==(i==1 ? 1800.0 : 2400.0) && ph.solve_result["termination_reason"]=="time_limit"
            @assert case.opt.time===configured_time && case.opt.dt===configured_dt && case.opt.Current===configured_current
            firstT=ph.solve_result["thermal2D temperature at nodes [K]"][:,1]
            @assert firstT==phase_entry[].y[case.index["thermal2D temperature"]]*Tref
            gp=ph.final_state.mech.gp_damage_states
            println(phases,join((labels[i],ph.t_start,ph.t_end,ph.duration,ph.V_start,ph.V_end,ph.T_max,ph.T_mean_end,maximum(s.D for s in gp),ph.D_max,ph.solve_result["termination_reason"]),","));flush(phases)
            arc_savebin(joinpath(out,labels[i]*"_accepted.bin"),runtime["accepted"])
            write_accepted_state_fields!("phase_end",labels[i],runtime["accepted"])
            ph=nothing;phase_entry[]=nothing;GC.gc()
        end
        @assert runtime["accepted"].t_global==2400.0
        write(joinpath(out,"completion.txt"),"SUCCESS: discharge 1800s + rest1 600s (total 2400s); no charging/rest2 requested; not a full cycle\n")
        println("MESH_OFF_TWO_PHASE_SUCCESS ntheta=",ntheta," t_global_s=2400 steps=",confirmed_count[]);flush(stdout)
    catch err
        pending[]===nothing || (runtime["accepted"].t_global>pending[].load.sample_time_seconds && confirm_pending!())
        arc_savebin(joinpath(out,"last_accepted.bin"),runtime["accepted"])
        write_accepted_state_fields!("failure_last_accepted",labels[phaseidx[]],runtime["accepted"])
        open(joinpath(out,"failure.txt"),"w") do io
            println(io,"last_accepted_t_global_s=",runtime["accepted"].t_global)
            println(io,"last_mechanical=",repr(last_mechanical[]));println(io,"confirmed_mechanical_steps=",confirmed_count[])
            println(io,"first_damage=",repr(first_damage[]));showerror(io,err,catch_backtrace());println(io)
        end
        rethrow()
    finally
        JuBat.mechanical_step_observer[]=old_observer
        @assert case.opt.time===configured_time && case.opt.dt===configured_dt && case.opt.Current===configured_current
        write(joinpath(out,"first_damage.txt"),repr(first_damage[])*"\n")
        foreach(close,(steps,loads,phases,locations,state_fields,parent_fields))
        after=arc_source_manifest(root,joinpath(out,"source_manifest_after.csv"))
        write(joinpath(out,"git_status_after.txt"),read(`git -C $root status --short`,String))
        @assert after==identity && bytes2hex(sha256(read(@__FILE__)))==entry_sha
        open(io->TOML.print(io,Dict("entry_sha256"=>entry_sha,"unchanged"=>true)),joinpath(out,"entry_identity.toml"),"w")
        write(joinpath(out,"source_unchanged.txt"),"83 candidate hashes and entry SHA unchanged during run.\n")
    end
    finally
        merge!(ENV,external)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    run_mesh_refinement_off()
end
