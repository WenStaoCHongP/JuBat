using LinearAlgebra, Test
include(joinpath(@__DIR__, "../src/JuBat.jl"))

@testset "A first load below the peak keeps the elastic root in the mix model" begin
    # Two real plane-stress hosts provide a parallel restoring force. The
    # overall post-onset slope is negative, so force balance alone permits a
    # second, damaged root at the test target.
    dimensional = JuBat.ChooseCell("Jellyroll")
    a, b = dimensional.PE.thickness, dimensional.PCC.thickness
    C_pe = dimensional.PE.E_coat / (1 - dimensional.PE.nu_coat^2)
    C_pcc = dimensional.PCC.E / (1 - dimensional.PCC.nu^2)
    bulk_stiffness = inv(a / C_pe + b / C_pcc)
    bulk_fraction = 0.00098
    ip_dim = dimensional.PCC
    ip_dim.K_n = ip_dim.K_t = bulk_stiffness / bulk_fraction
    ip_dim.δ_0 = ip_dim.δ_0_t = 1e-9
    ip_dim.δ_c = ip_dim.δ_c_t = 1000ip_dim.δ_0
    ip_dim.σ_max = ip_dim.τ_max = ip_dim.K_n * ip_dim.δ_0
    ip_dim.G_c = ip_dim.G_c_t = ip_dim.σ_max * ip_dim.δ_c / 2

    param = JuBat.SetCase(dimensional, JuBat.Option()).param
    a, b = param.PE.thickness, param.PCC.thickness
    width = a + b
    node = [width -a; 2width -a; 2width 0.0; width 0.0;
            width 0.0; 2width 0.0; 2width b; width b]
    bulk = Int64[1 2 3 4; 5 6 7 8]
    host = JuBat.Mesh("Q4", 2, node, 8, bulk, JuBat.GetGS(bulk, node, 2, "Q4"))
    submesh = JuBat.CzmSubmesh(host, [:PE, :PCC], [1, 1], [1, 1],
        Tuple{Int64,Int64}[], host, collect(1:8))
    cohesive = JuBat.CohesiveElement(1, [4,3,6,5], [4,3], [5,6], width, :PE_PCC, 2, 1)
    mesh = JuBat.CohesiveMesh(node, bulk, [cohesive], submesh)
    modes = Dict(i => (i in (1, 2, 7, 8) ? :fixed_xy : :radial) for i in 1:8)
    boundary = JuBat.MechanicalBoundary(modes, node, Dict{Int64,Vector{Symbol}}(),
        Set{Int64}(), Set{Int64}(), Set{Int64}(), Set{Int64}(), 0, 0, 0, 0)
    bc_dofs, bc_vals = JuBat.mechanical_boundary_dofs(boundary)

    target_ratio = 0.99
    peak_force = width * ip_dim.σ_max / param.scale.σ_czm * (1 + bulk_fraction)
    F_ext = zeros(16)
    F_ext[[6, 8]] .= -target_ratio * peak_force / 2
    F_ext[[10, 12]] .= target_ratio * peak_force / 2
    options = JuBat.CzmOptions(iter_method="arc_length", model="mix",
        geo_nonlinear=false, j2_plasticity=false, viscous_enabled=false,
        load_steps=10, max_iter=100, tol=1e-9)
    state = JuBat.MechState(mesh)
    workspace = JuBat.CZMWorkspace(mesh, param)
    initial_history = JuBat.gp_history_for_step(state, mesh)
    load = JuBat.MechanicalLoad(mesh; dT=zeros(2), Δsoc_n=zeros(2), Δsoc_p=zeros(2),
        F_ext, dt_seconds=0.0, sample_time_seconds=0.0)
    result = JuBat.solve_czm_step(mesh, param, state;
        czm=(; workspace, options, load, prestress=nothing, boundary, bc_dofs, bc_vals))

    @test result.converged
    @test result.residual_norm < options.tol
    d0 = ip_dim.δ_0 / param.scale.L
    opening_ratios = (state.u_prev[[10, 12]] - state.u_prev[[8, 6]]) ./ d0
    @test all(ratio -> isapprox(ratio, target_ratio; atol=1e-7), opening_ratios)
    @test all(s -> s.D == s.D_visc == 0.0, state.gp_damage_states)

    function assembled_residual(history, beta)
        trial = beta == 1.0 ? similar(history) : nothing
        _, force, _, _ = JuBat.assemble_coupled_system(mesh, state.u_prev, param;
            czm=(; workspace, gp_damage_states=history, gp_trial_states=trial,
                gp_capture=nothing, gp_history_loading=nothing, visc_beta=beta,
                options=(; model="mix", geo_nonlinear=false, j2_plasticity=false),
                eigenstrain=nothing, committed_plastic_states=nothing,
                trial_plastic_states=nothing, prestress=nothing))
        return norm(bc_dofs.projector * (F_ext - force))
    end
    @test assembled_residual(initial_history, 1.0) < options.tol
    @test assembled_residual(state.gp_damage_states, 0.0) < options.tol
end
