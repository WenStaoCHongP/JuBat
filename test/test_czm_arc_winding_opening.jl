using LinearAlgebra, Serialization, Test
include(joinpath(@__DIR__, "../example/czm_cycling_n20.jl"))

function winding_state_bytes(state)
    stream = IOBuffer()
    serialize(stream, state)
    return take!(stream)
end

@testset "Case 2 winding crosses its first shared opening limit point" begin
    mktempdir() do output
        probe = JuBat.ChooseCell("Jellyroll")
        tab_case = TAB_CASES[2]
        h_tab = probe.cell.h*probe.cell.cooling_surface/(2*4e-3*L_BASE)
        setup = build_tab_case(tab_case, theta_pos_for(tab_case.theta_kind, spiral_theta_range(probe)),
            h_tab, output, nothing; n_theta=20, n_cycles=1, iter_method="arc_length", tau_seconds="")
        case = setup.case
        mesh, param, options = case.mesh["czm"], case.param, case.opt.czm
        boundary = JuBat.resolve_mechanical_bc(case.mesh["mechanical boundary nodes"].czm,
            mesh.node, options)
        bc_dofs, bc_vals = JuBat.mechanical_boundary_dofs(boundary)
        workspace = JuBat.CZMWorkspace(mesh, param)
        state = JuBat.MechState(mesh)
        rejected_state = deepcopy(state)
        virgin_history = JuBat.gp_history_for_step(state, mesh)
        @test options.model == "mix" && !options.viscous_enabled && !options.geo_nonlinear && !options.j2_plasticity
        @test options.max_iter == 100 && options.load_steps == 10 && options.tol == 1e-3

        # At fixed temperature, move both electrode stoichiometries from the
        # SOC 0.65 initial condition toward their own SOC 0 endpoint.
        # This fraction is 1.001 times the independently computed elastic onset.
        fraction = 0.7534771864722897
        material = mesh.czm_submesh.material_type
        Δsn = [m === :NE ? fraction*(param.NE.theta_0-param.NE.cs0) : 0.0 for m in material]
        Δsp = [m === :PE ? fraction*(param.PE.theta_0-param.PE.cs0) : 0.0 for m in material]
        dT = zeros(length(material))
        F_ext = zeros(length(state.u_prev))
        load = JuBat.MechanicalLoad(mesh; dT, Δsoc_n=Δsn, Δsoc_p=Δsp, F_ext,
            dt_seconds=0.0, sample_time_seconds=0.0)
        F = JuBat.assemble_thermal_chemical_load(mesh,param,dT,Δsn,Δsp)

        function assembled_state(u, history, beta)
            new_history = beta == 1.0 ? similar(history) : nothing
            K, force, _, _ = JuBat.assemble_coupled_system(mesh,u,param;
                czm=(; workspace, gp_damage_states=history, gp_trial_states=new_history,
                    gp_capture=nothing, gp_history_loading=nothing, visc_beta=beta,
                    options=(; model="mix", geo_nonlinear=false, j2_plasticity=false),
                    eigenstrain=nothing, committed_plastic_states=nothing,
                    trial_plastic_states=nothing, prestress=nothing))
            return K, force, new_history
        end

        K, _, _ = assembled_state(state.u_prev, virgin_history, 0.0)
        K_bc, F_bc = JuBat.apply_bc_czm(K,F;bc_dofs,bc_vals)
        elastic_u = K_bc \ F_bc
        gaps = JuBat.cohesive_gp_separations(mesh,elastic_u,param;czm_workspace=workspace)
        δ0 = reshape([JuBat.collector_params(param,e.interface_type).δ_0
            for e in mesh.cohesive_elements], :, 1)
        elastic_driver = hypot.(max.(gaps.separation_n, 0.0), gaps.separation_t) ./ δ0
        _, first_gp = findmax(elastic_driver)
        first_pair = (CartesianIndex(840,1), CartesianIndex(839,2))
        @test first_gp in first_pair
        @test all(k -> isapprox(elastic_driver[k],1.001;rtol=1e-8), first_pair)

        result = JuBat.solve_czm_step(mesh,param,state;
            czm=(; workspace,options,load,prestress=nothing,boundary,bc_dofs,bc_vals))
        @test result.converged
        @test result.iterations <= 200
        if result.converged
            @test state.mechanics_initialized
            @test result.residual_norm < options.tol
            gp = state.gp_damage_states
            # The independent opening-controlled reference identifies ten
            # shared endpoints that saturate before the target; the next
            # onset happens beyond the target load.
            expected = Set(vcat([CartesianIndex(i,1) for i in 831:840],
                [CartesianIndex(i,2) for i in 830:839]))
            @test Set(findall(s -> s.D > 0.0, gp)) == expected
            @test all(k -> gp[k].D == 1.0 && gp[k].fractured, expected)
            @test all(0.0 <= s.D == s.D_visc <= 1.0 for s in gp)

            # With this independently predicted damage field, all damaged
            # interfaces are open and the target is a linear equilibrium.
            expected_history = JuBat.clone_damage_states(virgin_history)
            for k in expected
                expected_history[k].D = 1.0
                expected_history[k].D_visc = 1.0
                expected_history[k].fractured = true
            end
            Kref, _, _ = assembled_state(zero(elastic_u),expected_history,0.0)
            Kref_bc, Fref_bc = JuBat.apply_bc_czm(Kref,F;bc_dofs,bc_vals)
            expected_u = Kref_bc \ Fref_bc
            expected_gaps = JuBat.cohesive_gp_separations(mesh,expected_u,param;czm_workspace=workspace)
            @test all(k -> expected_gaps.separation_n[k] > 0.0, expected)
            @test norm(state.u_prev-expected_u)/norm(expected_u) < 1e-9

            _, frozen_force, _ = assembled_state(state.u_prev,gp,0.0)
            _, true_force, reproduced = assembled_state(state.u_prev,gp,1.0)
            for force in (frozen_force,true_force)
                residual = F - force
                JuBat.set_czm_residual!(residual,state.u_prev,bc_dofs,bc_vals)
                @test norm(residual) < options.tol
            end
            @test all(a.D == b.D && a.D_visc == b.D_visc for (a,b) in zip(gp,reproduced))
        end

        # The same physical target with an 80-correction budget must report
        # nonconvergence and keep even the pre-initialization state intact.
        bounded_options = deepcopy(options)
        bounded_options.max_iter = 20
        before = winding_state_bytes(rejected_state)
        rejected = JuBat.solve_czm_step(mesh,param,rejected_state;
            czm=(;workspace,options=bounded_options,load,prestress=nothing,boundary,bc_dofs,bc_vals))
        @test !rejected.converged
        @test rejected.iterations <= 80
        @test winding_state_bytes(rejected_state) == before
    end
end
