using LinearAlgebra, Serialization, Test

include(joinpath(@__DIR__, "../src/JuBat.jl"))

function arc_force_test_strip()
    param = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), JuBat.Option()).param
    mesh, _ = JuBat.create_unit_czm_strip(param; gsorder=2)
    free_nodes = mesh.cohesive_elements[1].nodes_top
    pins = Dict(n => :fixed_xy for n in axes(mesh.node, 1) if n ∉ free_nodes)
    boundary = JuBat.MechanicalBoundary(pins, mesh.node, Dict{Int,Vector{Symbol}}(),
        Set{Int}(), Set{Int}(), Set{Int}(), Set{Int}(), 0, 0, 0, 0)
    bc_dofs, bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    return (;param, mesh, boundary, bc_dofs, bc_vals)
end

function arc_force_test_load(strip, amplitude, time)
    ne = size(strip.mesh.bulk_element, 1)
    return JuBat.MechanicalLoad(strip.mesh; dT=fill(amplitude * 1e-4, ne),
        Δsoc_n=fill(amplitude * -2e-5, ne), Δsoc_p=fill(amplitude * 2e-5, ne),
        F_ext=zeros(2size(strip.mesh.node, 1)), dt_seconds=1.0, sample_time_seconds=time)
end

function arc_force_test_step(strip, state, workspace, options, load)
    return JuBat.solve_czm_step(strip.mesh, strip.param, state;
        czm=(;workspace, options, load, prestress=nothing,
            strip.boundary, strip.bc_dofs, strip.bc_vals))
end

function arc_force_test_total_balance(strip, state, load, options)
    mesh, param = strip.mesh, strip.param
    workspace = JuBat.CZMWorkspace(mesh, param)
    elastic = (;model=options.model, geo_nonlinear=false, j2_plasticity=false)
    _, internal, _, _ = JuBat.assemble_coupled_system(mesh, state.u_prev, param;
        czm=(;workspace, options=elastic, gp_damage_states=state.gp_damage_states,
            gp_trial_states=nothing, gp_capture=nothing, gp_history_loading=nothing,
            visc_beta=0.0, eigenstrain=nothing, committed_plastic_states=nothing,
            trial_plastic_states=nothing, prestress=nothing))
    external = load.F_ext + JuBat.assemble_thermal_chemical_load(mesh, param,
        load.dT, load.Δsoc_n, load.Δsoc_p)
    return norm(strip.bc_dofs.projector * (external - internal))
end

function arc_force_test_state_bytes(state)
    io = IOBuffer()
    serialize(io, state)
    return take!(io)
end

@testset "Cylindrical arc force forms" begin
    strip = arc_force_test_strip()
    mesh, param = strip.mesh, strip.param
    default = JuBat.CzmOptions(;enabled=true, iter_method="arc_length", model="mix",
        load_steps=2, max_iter=20, tol=1e-9)
    @test default.arc_force_form === :total

    @testset "Published states at changing physical targets" begin
        states = ntuple(_ -> JuBat.MechState(mesh), 3)
        workspaces = ntuple(_ -> JuBat.CZMWorkspace(mesh, param), 3)
        explicit_total = deepcopy(default)
        explicit_total.arc_force_form = :total
        incremental = deepcopy(default)
        incremental.arc_force_form = :incremental

        for (time, amplitude) in enumerate((1.0, 2.0, 1.5))
            load = arc_force_test_load(strip, amplitude, time)
            for (options, state, workspace) in
                zip((default, explicit_total, incremental), states, workspaces)
                previous_u = copy(state.u_prev)
                if time == 2
                    # Fail after the first physical step has published a nonzero reference.
                    before = arc_force_test_state_bytes(state)
                    exhausted = deepcopy(options)
                    exhausted.max_iter = 0
                    rejected = arc_force_test_step(strip, state, workspace, exhausted, load)
                    @test !rejected.converged
                    @test arc_force_test_state_bytes(state) == before
                end
                accepted = arc_force_test_step(strip, state, workspace, options, load)
                @test accepted.converged && state.mechanics_initialized
                @test accepted.residual_norm < options.tol
                @test state.u_prev != previous_u
                @test state.last_eigenstrain == (dT=load.dT, Δsn=load.Δsoc_n, Δsp=load.Δsoc_p)
                @test arc_force_test_total_balance(strip, state, load, options) < options.tol
            end
            @test arc_force_test_state_bytes(states[1]) == arc_force_test_state_bytes(states[2])
            @test states[3].u_prev ≈ states[1].u_prev rtol=1e-8
            @test all(s -> s.D == s.D_visc == 0.0, states[3].gp_damage_states)
        end
    end

    @testset "The trial retains a small load increment at a nonzero reference" begin
        workspace = JuBat.CZMWorkspace(mesh, param)
        state = JuBat.MechState(mesh)
        initial_load = arc_force_test_load(strip, 1.0, 1.0)
        @test arc_force_test_step(strip, state, workspace, default, initial_load).converged

        target = arc_force_test_load(strip, 2.0, 2.0)
        # With Cartesian DOFs the test isolates force rounding from displacement projection.
        total, initial = JuBat.prepare_czm_arc_length_variables(mesh, param, state, target,
            deepcopy(default); czm_workspace=workspace, visc_beta=1.0,
            strip.boundary, bc_dofs=collect(strip.bc_dofs), strip.bc_vals)
        u0 = initial.u
        @test norm(u0) > 0.0
        total.visc_beta = 0.0
        _, force0, _, _ = JuBat.assemble_czm_solver_system!(mesh, u0, param; czm=total)
        _, cohesive0, _, _ = JuBat.assemble_czm_system(mesh, u0, param; czm=total)
        delta_force = total.rhs - force0
        lambda = 1e-20
        expected = strip.bc_dofs.projector * (lambda * delta_force)
        @test norm(expected) > 0.0
        increment = JuBat.ArcIncrementalForce(copy(u0), workspace.K_bulk, copy(cohesive0), delta_force)
        total.rhs = force0 + lambda * delta_force
        @test all(iszero, JuBat.arc_equilibrium_trial(mesh, u0, param; czm=total).R)
        total.options.arc_force_form = :incremental
        trial = JuBat.arc_equilibrium_trial(mesh, u0, param; czm=total, increment, lambda)
        @test trial.R ≈ expected rtol=1e-12

        total.rhs = force0 + delta_force
        total.options.arc_force_form = :unsupported
        before = arc_force_test_state_bytes(state)
        @test_throws "arc_force_form" JuBat.solve_czm_arc_length_step(mesh, param, state, initial; czm=total)
        @test arc_force_test_state_bytes(state) == before
    end

    @testset "Invalid selection fails at the solver entry" begin
        load = arc_force_test_load(strip, 1.0, 1.0)
        workspace = JuBat.CZMWorkspace(mesh, param)
        state = JuBat.MechState(mesh)
        before = arc_force_test_state_bytes(state)
        for changes in ((;arc_force_form=:unsupported),
                        (;arc_force_form=:incremental, iter_method="gp_basic"),
                        (;arc_force_form=:incremental, geo_nonlinear=true),
                        (;arc_force_form=:incremental, j2_plasticity=true))
            options = deepcopy(default)
            for (field, value) in pairs(changes)
                setproperty!(options, field, value)
            end
            @test_throws ArgumentError arc_force_test_step(strip, state, workspace, options, load)
        end
        @test arc_force_test_state_bytes(state) == before

        case = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), JuBat.Option())
        case.opt.czm.iter_method = "arc_length"
        case.opt.czm.arc_force_form = :incremental
        @test_throws "arc_force_form" JuBat.Solve(case)
    end
end
