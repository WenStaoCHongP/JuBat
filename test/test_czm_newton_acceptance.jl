using Test
using LinearAlgebra
using Serialization

include(joinpath(@__DIR__, "../src/JuBat.jl"))
using .JuBat

# Real Q4/COH strip and production solve_czm_step; no replacement assembler.
# Pin all nodes except one SP surface node to isolate a small elastic problem.
function newton_acceptance_fixture()
    case = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), JuBat.Option())
    cm, meta = JuBat.create_unit_czm_strip(case.param; gsorder=2)
    free_node = last(meta.top_nodes_after_czm)
    pins = Dict{Int64,Symbol}(n => :fixed_xy for n in axes(cm.node, 1) if n != free_node)
    bc = JuBat.MechanicalBoundary(pins, cm.node, Dict{Int64,Vector{Symbol}}(),
        Set{Int64}(), Set{Int64}(), Set{Int64}(), Set{Int64}(), 0, 0, 0, 0)
    return case.param, cm, bc, 2free_node
end

function state_bytes(ms)
    io = IOBuffer()
    serialize(io, ms)
    return take!(io)
end

function independent_residual(cm, param, bc, ms, force; geo=false, eigenstrain=nothing,
        plasticity=false)
    workspace = JuBat.CZMWorkspace(cm, param)
    frozen = deepcopy(ms)
    _, internal, _, _ = JuBat.assemble_coupled_system(cm, ms.u_prev, param;
        czm=(;workspace,gp_damage_states=frozen.gp_damage_states,visc_beta=0.0,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,
            options=(;model="model1",geo_nonlinear=geo,j2_plasticity=plasticity),
            eigenstrain,committed_plastic_states=frozen.plastic_states,
            trial_plastic_states=plasticity ? JuBat.clone_plastic_states(frozen.plastic_states) : nothing,
            prestress=nothing))
    residual = force - internal
    dofs, vals = JuBat.mechanical_boundary_dofs(bc)
    JuBat.set_czm_residual!(residual, ms.u_prev, dofs, vals)
    return norm(residual)
end

function run_load_case(param, cm, bc, free_dof; force_scale, tol, max_iter,
        ms=JuBat.MechState(cm), geo=false, plasticity=false)
    force = zeros(length(ms.u_prev))
    force[free_dof] = force_scale
    options = JuBat.CzmOptions(iter_method="load_substep", load_steps=1,
        max_iter=max_iter, tol=tol, geo_nonlinear=geo, j2_plasticity=plasticity)
    before = state_bytes(ms)
    zero_eigenstrain = zeros(size(cm.bulk_element, 1))
    # dt=0 at sample time 0 is an explicit static fixture, not a physical-time step.
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(bc)
    result = JuBat.solve_czm_step(cm, param, ms;
        czm=(;load=JuBat.MechanicalLoad(cm;dT=zero_eigenstrain,Δsoc_n=zero_eigenstrain,Δsoc_p=zero_eigenstrain,
            F_ext=force,dt_seconds=0.0,sample_time_seconds=0.0),options=options,workspace=JuBat.CZMWorkspace(cm, param),
            prestress=nothing,boundary=bc,bc_dofs,bc_vals))
    return (; result, ms, before, force)
end

function run_geo_case(param, cm, bc; amplitude, tol, max_iter,
        ms=JuBat.MechState(cm))
    ne = size(cm.bulk_element, 1)
    eigenstrain = (dT=fill(amplitude, ne), Δsn=zeros(ne), Δsp=zeros(ne))
    force = zeros(length(ms.u_prev))
    options = JuBat.CzmOptions(iter_method="arc_length", geo_nonlinear=true,
        load_steps=1, max_iter=max_iter, tol=tol)
    before = state_bytes(ms)
    try
        bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(bc)
        result = JuBat.solve_czm_step(cm, param, ms;
            czm=(;load=JuBat.MechanicalLoad(cm;dT=eigenstrain.dT,Δsoc_n=eigenstrain.Δsn,Δsoc_p=eigenstrain.Δsp,
            F_ext=force,dt_seconds=0.0,sample_time_seconds=0.0),options=options,workspace=JuBat.CZMWorkspace(cm, param),
                prestress=nothing,boundary=bc,bc_dofs,bc_vals))
        return (;result, ms, before, force, eigenstrain, error=nothing)
    catch error
        return (;result=nothing, ms, before, force, eigenstrain, error)
    end
end

if "--geo-probe" in ARGS
    param, cm, bc, free_dof = newton_acceptance_fixture()
    for (amplitude, tol) in ((0.005, 1e-8), (0.0005, 1e-10))
        for max_iter in (1, 2)
            trial = run_geo_case(param, cm, bc; amplitude, tol, max_iter)
            if trial.error === nothing
                println((;amplitude,tol,max_iter,converged=trial.result.converged,
                    residual=trial.result.residual_norm,
                    independent=independent_residual(cm,param,bc,trial.ms,trial.force;
                        geo=true,eigenstrain=trial.eigenstrain),
                    iterations=trial.result.iterations))
            else
                println((;amplitude,tol,max_iter,error=sprint(showerror,trial.error),
                    rollback=state_bytes(trial.ms)==trial.before))
            end
        end
    end
else
@testset "CZM Newton acceptance" begin
    param, cm, bc, free_dof = newton_acceptance_fixture()

    @testset "Caller tolerance, not 10tol or 100tol" begin
        tol = 1e-8
        trial = run_load_case(param, cm, bc, free_dof;
            force_scale=5tol, tol=tol, max_iter=1)
        @test trial.result.converged
        @test trial.result.residual_norm < tol
        @test independent_residual(cm, param, bc, trial.ms, trial.force) < tol
        @test norm(trial.ms.u_prev) > 0
        println((gate=:caller_tol, tol, budget=1, residual=trial.result.residual_norm,
            independent=independent_residual(cm,param,bc,trial.ms,trial.force)))
    end

    @testset "Last permitted correction is judged, not discarded" begin
        tol = 1e-10
        trial = run_load_case(param, cm, bc, free_dof;
            force_scale=1e-5, tol=tol, max_iter=1)
        @test trial.result.converged
        @test trial.result.residual_norm < tol
        @test independent_residual(cm, param, bc, trial.ms, trial.force) < tol
        @test trial.result.iterations == 1
        @test all(s -> s.D == 0.0, trial.ms.damage_states)
        println((gate=:last_load_correction, tol, budget=1,
            residual=trial.result.residual_norm,
            independent=independent_residual(cm,param,bc,trial.ms,trial.force)))
    end

    @testset "Exhausted correction budget never publishes" begin
        trial = run_load_case(param, cm, bc, free_dof;
            force_scale=1e-5, tol=1e-10, max_iter=0)
        @test !trial.result.converged
        @test state_bytes(trial.ms) == trial.before
        @test trial.result.iterations == 0
    end

    @testset "Zero corrections can accept an equilibrated state" begin
        trial = run_load_case(param, cm, bc, free_dof;
            force_scale=0.0, tol=1e-10, max_iter=0)
        @test trial.result.converged
        @test trial.result.iterations == 0
        @test trial.result.residual_norm == 0.0
    end

    @testset "Accepted full state survives failure and can retry" begin
        for geo in (false, true)
            seed = run_load_case(param, cm, bc, free_dof;
                force_scale=1e-5, tol=1e-10, max_iter=2, geo, plasticity=geo)
            @test seed.result.converged
            @test seed.ms.mechanics_initialized
            @test seed.ms.gp_damage_states !== nothing
            geo && @test seed.ms.plastic_states !== nothing
            seed.ms.node_ref = copy(cm.node)
            seed.ms.winding_prestress = fill((0.0, 0.0, 0.0), size(cm.bulk_element,1))
            trial = run_load_case(param, cm, bc, free_dof;
                force_scale=2e-5, tol=1e-10, max_iter=0, ms=seed.ms, geo, plasticity=geo)
            @test !trial.result.converged
            @test state_bytes(trial.ms) == trial.before
            if geo
                # Even the smallest permitted load substep remains above tol
                # after its one correction; this is a genuine budget failure.
                insufficient = run_load_case(param, cm, bc, free_dof;
                    force_scale=0.01, tol=1e-10, max_iter=1, ms=seed.ms,
                    geo=true, plasticity=true)
                @test !insufficient.result.converged
                @test state_bytes(insufficient.ms) == insufficient.before
                @test insufficient.result.iterations == 8
            end
            retry = run_load_case(param, cm, bc, free_dof;
                force_scale=2e-5, tol=1e-10, max_iter=1, ms=seed.ms, geo, plasticity=geo)
            @test retry.result.converged
            eig = (dT=zeros(size(cm.bulk_element,1)), Δsn=zeros(size(cm.bulk_element,1)),
                   Δsp=zeros(size(cm.bulk_element,1)))
            @test independent_residual(cm,param,bc,retry.ms,retry.force;
                geo,eigenstrain=eig,plasticity=geo) < 1e-10
            println((gate=:accepted_retry, geo, budget=1,
                residual=retry.result.residual_norm,
                independent=independent_residual(cm,param,bc,retry.ms,retry.force;
                    geo,eigenstrain=eig,plasticity=geo)))
        end
    end

    @testset "Geometric endpoint judges its last correction" begin
        # The lambda=1 predictor has residual 2.82tol: a legal intermediate
        # arc point (10tol), followed by exactly one fixed-lambda correction.
        tol = 1e-8
        trial = run_geo_case(param, cm, bc; amplitude=0.005, tol, max_iter=1)
        @test trial.error === nothing
        if trial.error === nothing
            @test trial.result.converged
            @test trial.result.iterations == 2
            @test trial.result.residual_norm < tol
            @test independent_residual(cm,param,bc,trial.ms,trial.force;
                geo=true,eigenstrain=trial.eigenstrain) < tol
            println((gate=:last_geo_endpoint_correction, tol, budget=1,
                residual=trial.result.residual_norm,
                independent=independent_residual(cm,param,bc,trial.ms,trial.force;
                    geo=true,eigenstrain=trial.eigenstrain)))
        else
            @test state_bytes(trial.ms) == trial.before
        end
    end
end
end
