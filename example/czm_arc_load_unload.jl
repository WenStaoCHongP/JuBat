#=
Force load -> unload -> reload using JuBat's production nongeometric arc solver.
This is a locally clamped Q4/COH2D4 material benchmark, not a battery cycle.
Continuation lambda is dimensionless; no physical time or viscosity is used.
Run: julia --project=. -t1 --startup-file=no example/czm_arc_load_unload.jl
=#
using LinearAlgebra, Serialization, SHA, Printf, TOML, Test

const ROOT_LU = normpath(joinpath(@__DIR__, ".."))
iseven(length(ARGS)) || error("usage: czm_arc_load_unload.jl [--case damage|elastic] [--output-dir PATH]")
all(ARGS[i] in ("--case","--output-dir") for i in 1:2:length(ARGS)) || error("unknown option")
const CLI_LU = Dict(ARGS[i]=>ARGS[i+1] for i in 1:2:length(ARGS))
const CASE_LU = get(CLI_LU,"--case","damage")
CASE_LU in ("damage","elastic") || error("case must be damage or elastic")
const OUT_LU = abspath(get(CLI_LU,"--output-dir",joinpath(ROOT_LU,"output","czm_arc_load_unload",CASE_LU)))
mkpath(OUT_LU)
write(joinpath(OUT_LU,"run_status.toml"),"status = \"RUNNING\"\n")

function source_identity_lu()
    sources=[joinpath(dir,name) for (dir,_,names) in walkdir(joinpath(ROOT_LU,"src"))
        for name in names if endswith(name,".jl")]
    paths = sort(vcat(sources,
        [joinpath(ROOT_LU,"Project.toml"),joinpath(ROOT_LU,"Manifest.toml"),@__FILE__]))
    return Dict(relpath(p,ROOT_LU)=>bytes2hex(sha256(read(p))) for p in paths)
end
const IDENTITY_BEFORE_LU = source_identity_lu()
include(joinpath(ROOT_LU,"src","JuBat.jl"))
using .JuBat

bytes_lu(ms) = (io=IOBuffer();serialize(io,ms);take!(io))

function main_lu()
    VERSION == v"1.11.2" || error("benchmark requires Julia 1.11.2")
    Threads.nthreads() == 1 || error("benchmark requires -t1")
    BLAS.get_num_threads() == 1 || error("benchmark requires OPENBLAS_NUM_THREADS=1")
    param = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"),JuBat.Option()).param
    mesh,meta = JuBat.create_unit_czm_strip(param;gsorder=2)
    target = 1
    element = mesh.cohesive_elements[target]
    free_nodes = collect(element.nodes_top)
    pins = Dict{Int64,Symbol}(n=>:fixed_xy for n in axes(mesh.node,1) if !(n in free_nodes))
    bc = JuBat.MechanicalBoundary(pins,mesh.node,Dict{Int64,Vector{Symbol}}(),
        Set{Int64}(),Set{Int64}(),Set{Int64}(),Set{Int64}(),0,0,0,0)
    bc_dofs,_ = JuBat.mechanical_boundary_dofs(bc)
    free_dofs = setdiff(collect(1:2size(mesh.node,1)),collect(bc_dofs))
    W,normal,tangent,_ = JuBat.cohesive_local_frame(mesh,element)
    @assert normal ≈ [0.0,1.0]
    outer = element.host_outer_elem
    @assert mesh.czm_submesh.material_type[outer] == :PCC
    outer_nodes = mesh.bulk_element[outer,:]
    h = maximum(mesh.node[outer_nodes,2])-minimum(mesh.node[outer_nodes,2])
    E,nu = JuBat.moduli_of(param,:PCC)
    ip = JuBat.collector_params(param,element.interface_type)
    scale_gap = param.scale.L/param.scale.δ_czm
    C0 = E/(1-nu^2); G = E/(2*(1+nu))
    # Q4 bulk uses Gauss integration; COH NC(2) uses the two endpoints,
    # hence discrete tangential foundation energy has W rather than W/3.
    A = 4C0*h/(3W)+G*W/(3h)+ip.K_t*scale_gap*W
    B = -nu*C0
    kb = C0*W/h-B^2/A
    k0 = kb+W*ip.K_n*scale_gap
    v0 = ip.δ_0/scale_gap
    P0 = k0*v0
    ksoft = kb-W*ip.K_n*ip.δ_0*scale_gap/(ip.δ_c-ip.δ_0)
    @assert ksoft > 0 "parallel bulk must stabilize the softening branch"
    analytic_D(vmax) = if vmax <= v0
        0.0
    elseif scale_gap*vmax >= ip.δ_c
        1.0
    else
        ip.δ_c*(scale_gap*vmax-ip.δ_0)/(scale_gap*vmax*(ip.δ_c-ip.δ_0))
    end
    analytic_force(v,D) = (kb+W*(1-D)*ip.K_n*scale_gap)*v
    force_shape = zeros(2size(mesh.node,1))
    for node in free_nodes
        force_shape[2node-1:2node] .= normal/2
    end
    workspace = JuBat.CZMWorkspace(mesh,param)
    state = JuBat.MechState(mesh)
    ne = size(mesh.bulk_element,1)
    zeros_e = zeros(ne)
    options = JuBat.CzmOptions(iter_method="arc_length",geo_nonlinear=false,
        model="model1",viscous_enabled=false,j2_plasticity=false,
        max_iter=50,load_steps=8,tol=1e-9)
    phases = vcat(fill("loading",5),fill("unloading",4),fill("reload_within_peak",4),["reload_beyond_peak"])
    ratios = if CASE_LU=="damage"
        [0.0,0.25,0.5,0.75,1.002,0.75,0.5,0.25,0.0,0.25,0.5,0.75,1.002,1.004]
    else
        [0.0,0.2,0.4,0.6,0.8,0.6,0.4,0.2,0.0,0.2,0.4,0.6,0.8,0.9]
    end
    open(joinpath(OUT_LU,"configuration.toml"),"w") do io
        TOML.print(io,Dict("status"=>"RUNNING","case"=>CASE_LU,"solver"=>options.iter_method,
            "model"=>options.model,"tol"=>options.tol,"max_iter"=>options.max_iter,
            "load_steps"=>options.load_steps,"force_ratios"=>ratios,"phases"=>phases,
            "target_interface"=>target,"outer_material"=>"PCC","viscosity"=>false,
            "j2_plasticity"=>false,"continuation_is_physical_time"=>false,
            "bulk_condensed_stiffness_nd"=>kb,"initial_stiffness_nd"=>k0,
            "postpeak_material_envelope_total_stiffness_nd"=>ksoft,
            "damage_initiation_force_nd"=>P0,"width_nd"=>W,"outer_layer_height_nd"=>h,
            "delta0_czm"=>ip.δ_0,"deltac_czm"=>ip.δ_c,"Kn_czm"=>ip.K_n,
            "Kt_czm"=>ip.K_t,"gap_scale_L_over_delta_czm"=>scale_gap,
            "sigma_czm_Pa"=>param.scale.σ_czm,"length_scale_m"=>param.scale.L,
            "young_modulus_czm"=>E,"nu"=>nu,
            "git_head"=>readchomp(`git -C $ROOT_LU rev-parse HEAD`),"julia_version"=>string(VERSION)))
    end
    endpoints = Any[]; points = Any[]; histories = Any[]; stops = Any[]
    oldobserver = JuBat.mechanical_step_observer[]
    peak_history = Ref(0.0)
    active_step = Ref(0); substeps = Ref(0); previous_force = Ref(0.0)
    phase_start_force = Ref(0.0); phase_target_force = Ref(0.0)
    globalpoint = Ref(0)
    function record_point(kind,lambda,u,gp,residual,constraint)
        step = active_step[]
        normal_values = [dot(normal,u[2n-1:2n]) for n in free_nodes]
        v = sum(normal_values)/2
        peak_history[] = max(peak_history[],v)
        Dref = analytic_D(peak_history[])
        P = phase_start_force[]+lambda*(phase_target_force[]-phase_start_force[])
        globalpoint[] += 1
        push!(points,(point=globalpoint[],step=step,phase=phases[step],kind=kind,published=kind=="endpoint",lambda=lambda,
            total_force_nd=P,total_force_N_per_m=P*param.scale.σ_czm*param.scale.L,
            opening_nd=v,opening_m=v*param.scale.L,opening_czm=v*scale_gap,
            damage_max=maximum(s.D for s in gp),residual_norm=residual,
            constraint_relative=constraint,analytic_force_nd=analytic_force(v,Dref),analytic_damage=Dref,
            analytic_unload_stiffness_nd=kb+W*(1-Dref)*ip.K_n*scale_gap))
        @test isapprox(normal_values[1],normal_values[2];atol=1e-13,rtol=1e-8)
        @test isapprox(P,analytic_force(v,Dref);atol=2e-9,rtol=2e-7)
        @test all(isapprox(s.D,Dref;atol=2e-7,rtol=2e-7) for s in gp[target,:])
        for e in axes(gp,1),g in axes(gp,2)
            s=gp[e,g]
            push!(histories,(point=globalpoint[],step=step,phase=phases[step],element=e,gp=g,
                D=s.D,D_visc=s.D_visc,delta_max_n=s.δ_max_n,delta_max_t=s.δ_max_t,
                delta_max_eff=s.δ_max_eff,accumulated_damage=s.accumulated_damage,fractured=s.fractured))
        end
        return last(points)
    end
    @testset "JuBat force load-unload-reload" begin
        try
            for (step,ratio) in enumerate(ratios)
                active_step[]=step;substeps[]=0
                phase_start_force[]=previous_force[];phase_target_force[]=ratio*P0
                before=bytes_lu(state)
                gp_before=JuBat.gp_history_for_step(state,mesh)
                JuBat.mechanical_step_observer[] = event -> begin
                    if event.phase == :arc_substep
                        @test bytes_lu(state)==before
                        @test event.direction_ok
                        @test event.residual_norm < options.tol
                        substeps[]+=1
                        record_point("arc_substep",event.lambda,event.u,event.gp_damage_states,
                            event.residual_norm,event.constraint_relative)
                    elseif event.phase == :arc_stop
                        push!(stops,(step=step,phase=phases[step],reason=string(event.reason),
                            corrections=event.corrections))
                    end
                end
                force=phase_target_force[]*force_shape
                # Rate-independent quasi-static sequence: no physical-time evolution.
                load=JuBat.MechanicalLoad(mesh;dT=zeros_e,Δsoc_n=zeros_e,Δsoc_p=zeros_e,
                    F_ext=force,dt_seconds=0.0,sample_time_seconds=0.0)
                result=JuBat.solve_czm_step(mesh,param,state;
                    czm=(;workspace,options,load,prestress=nothing,boundary=bc))
                @test result.converged
                if !result.converged
                    rollback = bytes_lu(state)==before
                    @test rollback
                    open(joinpath(OUT_LU,"failed_target.toml"),"w") do io
                        TOML.print(io,Dict("step"=>step,"phase"=>phases[step],"force_ratio"=>ratio,
                            "converged"=>false,"completed_targets"=>length(endpoints),"total_targets"=>length(ratios),
                            "reason"=>last(stops).reason,
                            "result_residual"=>result.residual_norm,"iterations"=>result.iterations,
                            "accepted_private_substeps"=>substeps[],"old_state_preserved"=>rollback,
                            "remaining_stages_executed"=>false,
                            "last_private_damage"=>last(points).damage_max,
                            "last_private_lambda"=>last(points).lambda,
                            "last_private_force_error"=>last(points).total_force_nd-last(points).analytic_force_nd))
                    end
                    serialize(joinpath(OUT_LU,"failed_input.bin"),
                        (;mesh,param,state=deepcopy(state),force,options,boundary=bc))
                    error("arc solver failed at external target $step; state rollback=$rollback; later stages not run")
                end
                @test result.residual_norm < options.tol
                @test all(s.D_visc==s.D for s in state.gp_damage_states)
                @test all(s.D>=p.D && s.δ_max_n>=p.δ_max_n && s.δ_max_eff>=p.δ_max_eff
                    for (s,p) in zip(state.gp_damage_states,gp_before))
                _,fint,_,_=JuBat.assemble_coupled_system(mesh,state.u_prev,param;
                    czm=(;workspace=workspace,gp_damage_states=state.gp_damage_states,
                        gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
                        options=(;model="model1",geo_nonlinear=false,j2_plasticity=false),
                        eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
                residual=norm((force-fint)[free_dofs])
                @test residual < options.tol
                row=record_point("endpoint",1.0,state.u_prev,state.gp_damage_states,residual,0.0)
                push!(endpoints,merge((step=step,phase=phases[step],force_ratio=ratio),
                    Base.structdiff(row,NamedTuple{(:point,:step,:phase,:kind,:published,:lambda)}),
                    (arc_substeps=substeps[],iterations=result.iterations)))
                @printf("%2d %-21s P/P0=%.6f gap/d0=%.6f D=%.9f residual=%.3e arc=%d\n",
                    step,phases[step],ratio,row.opening_czm/ip.δ_0,row.damage_max,residual,substeps[])
                previous_force[]=phase_target_force[]
            end
            peak=endpoints[5]
            if CASE_LU=="damage"
                @test 0 < peak.damage_max < 1
                @test endpoints[end].damage_max > peak.damage_max
            else
                @test all(r.damage_max==0.0 for r in endpoints)
            end
            @test all(r.damage_max==peak.damage_max for r in endpoints[6:13])
            for r in endpoints[6:13]
                @test isapprox(r.total_force_nd,peak.analytic_unload_stiffness_nd*r.opening_nd;atol=2e-9,rtol=2e-7)
            end
            @test sum(r.arc_substeps for r in endpoints)>0
            @test any(r.arc_substeps>0 for r in endpoints if r.phase=="unloading")
            @test any(r.arc_substeps>0 for r in endpoints if r.phase=="reload_within_peak")

            # Deliberately interrupt after a real accepted private arc substep.
            # This checks atomic publication, not numerical-failure recovery.
            saved=bytes_lu(state);interrupted=Ref(false)
            diagnostic_stop=ErrorException("load-unload rollback diagnostic")
            JuBat.mechanical_step_observer[]=event->begin
                if event.phase==:arc_substep
                    interrupted[]=true
                    throw(diagnostic_stop)
                end
            end
            caught=try
                load=JuBat.MechanicalLoad(mesh;dT=zeros_e,Δsoc_n=zeros_e,Δsoc_p=zeros_e,
                    F_ext=0.5P0*force_shape,dt_seconds=0.0,sample_time_seconds=0.0)
                JuBat.solve_czm_step(mesh,param,state;
                    czm=(;workspace,options,load,prestress=nothing,boundary=bc))
                nothing
            catch err
                err
            end
            @test caught === diagnostic_stop
            @test interrupted[]
            @test bytes_lu(state)==saved
        finally
            JuBat.mechanical_step_observer[]=oldobserver
            for (name,rows) in (("endpoints.csv",endpoints),("accepted_points.csv",points),
                    ("gp_history.csv",histories),("solver_stops.csv",stops))
                open(joinpath(OUT_LU,name),"w") do io
                    isempty(rows) && return
                    println(io,join(string.(keys(first(rows))),','))
                    for row in rows
                        println(io,join(string.(values(row)),','))
                    end
                end
            end
            after=source_identity_lu()
            write(joinpath(OUT_LU,"git_status.txt"),read(`git -C $ROOT_LU status --short`,String))
            open(joinpath(OUT_LU,"source_identity.toml"),"w") do io
                TOML.print(io,Dict("before"=>IDENTITY_BEFORE_LU,"after"=>after))
            end
            @test after==IDENTITY_BEFORE_LU
        end
    end
    configuration=Dict("case"=>CASE_LU,"git_head"=>readchomp(`git -C $ROOT_LU rev-parse HEAD`),
        "git_branch"=>readchomp(`git -C $ROOT_LU branch --show-current`),
        "julia_version"=>string(VERSION),"julia_threads"=>Threads.nthreads(),
        "blas_threads"=>BLAS.get_num_threads(),"continuation_is_physical_time"=>false,
        "physical_seconds_used"=>false,"viscosity"=>false,"model"=>options.model,
        "solver"=>options.iter_method,"load_steps"=>options.load_steps,
        "max_iter"=>options.max_iter,"tol"=>options.tol,"target_interface"=>target,
        "bulk_elements"=>size(mesh.bulk_element,1),"cohesive_elements"=>length(mesh.cohesive_elements),
        "nodes"=>size(mesh.node,1),"width_nd"=>W,"outer_layer_height_nd"=>h,
        "bulk_condensed_stiffness_nd"=>kb,"initial_stiffness_nd"=>k0,
        "postpeak_material_envelope_total_stiffness_nd"=>ksoft,
        "damage_initiation_force_nd"=>P0,"force_ratios"=>ratios,
        "delta0_czm"=>ip.δ_0,"deltac_czm"=>ip.δ_c,"Kn_czm"=>ip.K_n,
        "Kt_czm"=>ip.K_t,"gap_scale_L_over_delta_czm"=>scale_gap,
        "sigma_czm_Pa"=>param.scale.σ_czm,"length_scale_m"=>param.scale.L,
        "delta_czm_m"=>param.scale.δ_czm,"young_modulus_czm"=>E,"nu"=>nu,
        "arc_substeps"=>sum(r.arc_substeps for r in endpoints),
        "max_endpoint_residual"=>maximum(r.residual_norm for r in endpoints),
        "max_analytic_force_error"=>maximum(abs(r.total_force_nd-r.analytic_force_nd) for r in points),
        "max_analytic_damage_error"=>maximum(abs(r.damage_max-r.analytic_damage) for r in points),
        "status"=>"PASS")
    open(joinpath(OUT_LU,"configuration.toml"),"w") do io
        TOML.print(io,configuration)
    end
    write(joinpath(OUT_LU,"git_status.txt"),read(`git -C $ROOT_LU status --short`,String))
    println("PASS: ",length(endpoints)," force targets, ",configuration["arc_substeps"]," accepted arc substeps")
end

try
    main_lu()
    write(joinpath(OUT_LU,"run_status.toml"),"status = \"PASS\"\n")
catch err
    configpath=joinpath(OUT_LU,"configuration.toml")
    if isfile(configpath)
        config=TOML.parsefile(configpath)
        config["status"]="FAIL"
        open(configpath,"w") do io
            TOML.print(io,config)
        end
    end
    open(joinpath(OUT_LU,"run_status.toml"),"w") do io
        TOML.print(io,Dict("status"=>"FAIL","error"=>sprint(showerror,err)))
    end
    rethrow()
end
