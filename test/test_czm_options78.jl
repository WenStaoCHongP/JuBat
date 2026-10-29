using Test, Serialization

include(joinpath(@__DIR__,"..","src","JuBat.jl"))
using .JuBat

function options78_opt(; enabled=true, area_loss=false)
    o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,
        thermalmodel="distributed2D",thermal_enabled=true,per_element_spme=true)
    o.mechanicalmodel="none";o.Current=_ -> 0.5;o.time=[0.0,0.025]
    o.dt=[0.01,0.01];o.dtType="constant"
    o.czm.enabled=enabled;o.czm.iter_method="gp_basic";o.czm.update_interval=2
    o.czm.area_loss_enabled=area_loss
    return o
end

function options78_case(; enabled=true, area_loss=false)
    c=JuBat.SetCase(JuBat.ChooseCell("Jellyroll"),options78_opt(;enabled,area_loss))
    md=JuBat.jellyroll_collector_seed_mesh(c.param;nθ=8,gsorder=2,czm_enabled=enabled)
    c=JuBat.setup_thermal2D_mesh(c,md)
    if enabled
        c.mesh["czm"]=JuBat.create_czm_mesh(md.czm_submesh,c.mesh["thermal2D"])
        c.mesh["mechanical boundary nodes"] = (
            bonded=JuBat.mechanical_boundary_nodes(md.czm_submesh.mesh_bonded,
                md.czm_submesh.mesh_bonded.element,md.czm_submesh,c.param),
            czm=JuBat.mechanical_boundary_nodes(c.mesh["czm"],
                c.mesh["czm"].bulk_element,md.czm_submesh,c.param))
    end
    return c
end

function options78_bytes(value)
    io=IOBuffer();serialize(io,value);take!(io)
end

options78_error(fn)=try
    fn()
catch err
    err
end

@testset "78 unsupported continuous feedback fails before physical publication" begin
@testset "SetCase rejects explicit true independently of CZM/area mode" begin
    for enabled in (false,true), area_loss in (false,true)
        p=JuBat.ChooseCell("Jellyroll");o=options78_opt(;enabled,area_loss)
        o.czm.continuous_feedback=true
        before=options78_bytes(p)
        err=options78_error(() -> JuBat.SetCase(p,o))
        @test err isa ArgumentError
        @test err isa Exception && occursin("continuous_feedback",sprint(showerror,err)) &&
            occursin("not implemented",lowercase(sprint(showerror,err)))
        @test options78_bytes(p) == before
        @test o.czm.continuous_feedback && o.czm.area_loss_enabled == area_loss
    end
end

@testset "Post-construction true is rejected by direct and phase Solve without writes" begin
    for entry in (:direct,:phase), area_loss in (false,true)
        c=options78_case(;area_loss)
        seed=(y=copy(JuBat.ModelInitialisation_MultiSPMe(c)),
            mech=JuBat.MechState(c.mesh["czm"]),t_global=7.0)
        history=Dict("sentinel"=>[9.0]);cache=JuBat.CZMWorkspace(c.mesh["czm"],c.param)
        rt=Dict{String,Any}("accepted"=>seed,"history"=>history,"czm_workspace"=>cache)
        snapshots=JuBat.CZMSnapshot[]
        seed_before=options78_bytes(seed);history_before=options78_bytes(history)
        param_before=options78_bytes((c.param,c.param_dim))
        time=c.opt.time;dt=c.opt.dt;current=c.opt.Current
        c.opt.czm.continuous_feedback=true
        err=options78_error(() -> entry==:direct ?
            JuBat.Solve(c;initial_state=seed,variables=rt,czm_snapshots=snapshots) :
            JuBat.solve_phase(c,JuBat.PHASE_CHARGE,0.025,seed;
                variables=rt,dt_range=[0.01,0.01],czm_snapshots=snapshots))
        @test err isa ArgumentError
        @test err isa Exception && occursin("continuous_feedback",sprint(showerror,err))
        @test rt["accepted"] === seed && options78_bytes(seed) == seed_before
        @test rt["history"] === history && options78_bytes(history) == history_before
        @test rt["czm_workspace"] === cache
        @test isempty(snapshots)
        @test options78_bytes((c.param,c.param_dim)) == param_before
        @test c.opt.time === time && c.opt.dt === dt && c.opt.Current === current
        @test c.opt.czm.continuous_feedback && c.opt.czm.area_loss_enabled == area_loss
    end
end

@testset "Cycling rejects true before SOC changes and accepted publication" begin
    c=options78_case(;area_loss=true)
    old=(y=[123.0],mech=nothing,t_global=7.0);history=Dict("sentinel"=>[9.0])
    rt=Dict{String,Any}("accepted"=>old,"history"=>history)
    before=options78_bytes((c.param,c.param_dim,history))
    y0=c.opt.y0;y0_before=copy(y0)
    c.opt.czm.continuous_feedback=true
    # Zero cycles isolates the real public initialization before any phase.
    err=options78_error(() -> JuBat.solve_cycling(c,
        JuBat.CycleOption(n_cycles=0,SOC_init=0.65);verbose=false,variables=rt))
    @test err isa ArgumentError
    @test err isa Exception && occursin("continuous_feedback",sprint(showerror,err))
    @test rt["accepted"] === old && rt["history"] === history
    @test options78_bytes((c.param,c.param_dim,history)) == before
    @test c.opt.y0 === y0 && c.opt.y0 == y0_before
end

@testset "Pure thermal Solve also rejects true before callbacks or field writes" begin
    c=options78_case(;enabled=false)
    c.opt.model="thermal";c.opt.czm.continuous_feedback=true
    mesh=c.mesh["thermal2D"]
    vars=Dict{String,Any}("thermal2D temperature at nodes"=>fill(c.param.cell.T0,mesh.nlen),
        "heat_source_fields"=>zeros(size(mesh.element,1)))
    before=options78_bytes(vars);calls=Ref(0)
    err=options78_error(() -> JuBat.Solve(c;thermal_variables=vars,
        thermal_update_fn=(t,v) -> (calls[]+=1),thermal_record=true))
    @test err isa ArgumentError
    @test err isa Exception && occursin("continuous_feedback",sprint(showerror,err))
    @test options78_bytes(vars) == before && calls[] == 0
end

@testset "False retains independent legal area-loss combinations" begin
    for enabled in (false,true)
        final_states=Vector{Float64}[]
        for area_loss in (false,true)
            c=options78_case(;enabled,area_loss)
            result=JuBat.Solve(c;return_final_state=true)
            @test result["final_state"].t_global == 0.025
            @test all(isfinite,result["final_state"].y)
            @test !c.opt.czm.continuous_feedback && c.opt.czm.area_loss_enabled == area_loss
            push!(final_states,result["final_state"].y)
        end
        # This undamaged common initial state has no area loss in either mode.
        @test final_states[1] == final_states[2]
    end
end

@testset "False preserves area feedback from real accepted damage" begin
    c=options78_case();mesh=c.mesh["czm"];ms=JuBat.MechState(mesh)
    boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,mesh.node,c.opt.czm)
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    selected=findfirst(e -> all(n -> !(2n-1 in bc_dofs) && !(2n in bc_dofs),e.nodes_top),mesh.cohesive_elements)
    @test selected !== nothing
    element=mesh.cohesive_elements[selected]
    ip=JuBat.collector_params(c.param,element.interface_type)
    _,normal,_,_=JuBat.cohesive_local_frame(mesh,element)
    for node in element.nodes_top
        ms.u_prev[2node-1:2node] .= 0.8ip.δ_c*c.param.scale.δ_czm/c.param.scale.L .* normal
    end
    gp=JuBat.gp_history_for_step(ms,mesh)
    _,force,_,_=JuBat.assemble_coupled_system(mesh,ms.u_prev,c.param;
        czm=(;workspace=JuBat.CZMWorkspace(mesh,c.param),gp_damage_states=gp,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,
            visc_beta=1.0,
            options=(;model=c.opt.czm.model,geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,
            trial_plastic_states=nothing,prestress=nothing))
    force=copy(force);force[bc_dofs].=0.0;z=zeros(size(mesh.bulk_element,1))
    solved=JuBat.solve_czm_step(mesh, c.param, ms;
        czm=(;load=JuBat.MechanicalLoad(mesh;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=force,dt_seconds=1.0,sample_time_seconds=0.0),options=c.opt.czm,workspace=JuBat.CZMWorkspace(mesh,c.param),
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
    @test solved.converged && ms.mechanics_initialized
    @test maximum(s.D for s in ms.gp_damage_states) > 0.0
    y=JuBat.ModelInitialisation_MultiSPMe(c);before=options78_bytes(ms)
    records=Any[]
    for enabled in (false,true)
        c.opt.czm.area_loss_enabled=enabled
        vars=JuBat.CallModel(c,copy(y),0.0;jacobi="update",mech=ms)[4]
        push!(records,(A_eff=vars["thermal2D effective area"],I_e=vars["thermal2D element current"]))
        @test !c.opt.czm.continuous_feedback
    end
    off,on=records
    areas=c.mesh["thermal2D element area"]
    @test off.A_eff == areas
    expected=JuBat.map_czm_damage_to_thermal(mesh,ms.damage_states,size(c.mesh["thermal2D"].element,1))
    @test maximum(expected) > 0.0
    @test on.A_eff == areas.*(1.0.-expected)
    @test any(on.A_eff .< off.A_eff)
    @test on.I_e != off.I_e
    @test options78_bytes(ms) == before
    println("AREA78 real_gp_Dmax=",maximum(s.D for s in ms.gp_damage_states),
        " mapped_Dmax=",maximum(expected)," reduced_branches=",count(on.A_eff.<off.A_eff),
        " current_max_difference=",maximum(abs.(on.I_e.-off.I_e)))
end
end
