using Test, Serialization

include(joinpath(@__DIR__,"..","src","JuBat.jl"))
using .JuBat

function options78_opt(; enabled=true)
    o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,
        thermalmodel="distributed2D",thermal_enabled=true,per_element_spme=true)
    o.mechanicalmodel="none";o.Current=_ -> 0.5;o.time=[0.0,0.025]
    o.dt=[0.01,0.01];o.dtType="constant"
    o.czm.enabled=enabled;o.czm.iter_method="gp_basic"
    return o
end

function options78_case(; enabled=true, param=JuBat.ChooseCell("Jellyroll"))
    c=JuBat.SetCase(param,options78_opt(;enabled))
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

@testset "78 CZM options and accepted damage" begin
@testset "Continuous feedback is not a supported option field" begin
    @test !hasfield(JuBat.CzmOptions,:continuous_feedback)
    @test_throws ErrorException setproperty!(JuBat.CzmOptions(),:continuous_feedback,true)
end

@testset "Mechanics advances on every accepted step by contract" begin
    @test !hasfield(JuBat.CzmOptions,:update_interval)
end

@testset "Enabled and disabled mechanics" begin
    for enabled in (false,true)
        c=options78_case(;enabled)
        if enabled
            @test_throws "case.opt.output_dir" JuBat.Solve(c)
            c.opt.output_dir=mktempdir()
        end
        result=JuBat.Solve(c;return_final_state=true)
        @test result["final_state"].t_global == 0.025
        @test all(isfinite,result["final_state"].y)
    end
end

@testset "Real accepted damage survives model assembly" begin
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
    vars=JuBat.CallModel(c,copy(y),0.0;jacobi="update",mech=ms)[4]
    areas=c.mesh["thermal2D element area"]
    @test vars["thermal2D branch material fraction"] == areas./sum(areas)
    expected=JuBat.map_czm_damage_to_thermal(mesh,ms.damage_states,size(c.mesh["thermal2D"].element,1),c.param)
    @test max(maximum(expected.Dp), maximum(expected.Dn)) > 0.0
    @test options78_bytes(ms) == before
end
end
