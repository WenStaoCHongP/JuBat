using Test, LinearAlgebra

include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

function fully_fixed_boundary(coordinates)
    fixed = Dict{Int64,Symbol}(n => :fixed_xy for n in axes(coordinates, 1))
    return JuBat.MechanicalBoundary(fixed, coordinates, Dict{Int64,Vector{Symbol}}(),
        Set{Int64}(), Set{Int64}(), Set{Int64}(), Set{Int64}(), 0, 0, 0, 0)
end

@testset "Jellyroll mechanical plane assumption" begin
    opt = JuBat.Option()
    @test opt.czm.plane_assumption === :plane_stress
    param = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), opt).param
    mesh, meta = JuBat.create_unit_czm_strip(param)
    @test_throws ArgumentError JuBat.CZMWorkspace(mesh, param; plane_assumption=:invalid)
    submesh = mesh.czm_submesh
    bonded = submesh.mesh_bonded
    materials = submesh.material_type
    @test JuBat.validate_bulk_plane_assumption(:plane_stress, nothing, nothing) === nothing
    bad_param = deepcopy(param)
    for (mat, value) in ((:SP, 0.0), (:PCC, Inf), (:NCC, -1.0))
        layer = getproperty(bad_param, mat)
        E = layer.E
        layer.E = value
        @test_throws ArgumentError JuBat.CZMWorkspace(mesh, bad_param; plane_assumption=:plane_stress)
        @test_throws ArgumentError JuBat.CZMWorkspace(mesh, bad_param; plane_assumption=:plane_strain)
        layer.E = E
    end

    ms_invalid = JuBat.MechState(mesh)
    zero_components = (0.0, 0.0, 0.0)
    ms_invalid.plastic_states = [JuBat.PlasticState(zero_components, 0.0, zero_components, 0.0)
                                 for _ in eachindex(materials), _ in 1:4]
    ms_invalid.plastic_states[1, 1].kappa = -1e-3
    @test_throws ArgumentError JuBat.prepare_plastic_state_buffers(ms_invalid, mesh, true)
    @test_throws ErrorException JuBat.project_bulk_stress(mesh, ms_invalid.plastic_states)

    moduli = [JuBat.moduli_of(param, mat) for mat in materials]
    areas = meta.width .* meta.heights
    dT = fill(0.01, length(areas))
    Δsn = fill(2e-4, length(areas))
    Δsp = fill(3e-4, length(areas))
    eps0 = [getproperty(param, mat).alphaT * dT[e] for (e, mat) in enumerate(materials)]
    eps0[materials .== :NE] .+= param.NE.Omega * first(Δsn) / 3
    eps0[materials .== :PE] .+= param.PE.Omega * first(Δsp) / 3

    # Prescribe zero in-plane displacement at every node for the constrained expansion patch.
    boundary = fully_fixed_boundary(mesh.node)
    bc_dofs, bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    bonded_dofs, bonded_vals = JuBat.mechanical_boundary_dofs(fully_fixed_boundary(bonded.node))
    u0 = zeros(2 * size(mesh.node, 1))
    load = JuBat.MechanicalLoad(mesh; dT, Δsoc_n=Δsn, Δsoc_p=Δsp, F_ext=u0,
        dt_seconds=0.0, sample_time_seconds=0.0)
    g_czm = vec(permutedims(mesh.node))
    g_bonded = vec(permutedims(bonded.node))

    for mode in (:plane_stress, :plane_strain)
        @testset "$mode" begin
            opt.czm.plane_assumption = mode
            workspace = JuBat.CZMWorkspace(mesh, param; plane_assumption=mode)
            Kb, Fb = JuBat.assemble_bonded_elastic(submesh, param, eps0; plane_assumption=mode)
            Kc = JuBat.assemble_bulk_stiffness(mesh, param; plane_assumption=mode)
            Fc = JuBat.assemble_thermal_chemical_load(mesh, param, dT, Δsn, Δsp;
                plane_assumption=mode)

            # Virtual work of the affine field u=(x,y) measures unit biaxial extension.
            biaxial = [mode === :plane_stress ? E / (1 - ν) : E / ((1 + ν) * (1 - 2ν))
                       for (E, ν) in moduli]
            pressure = [E * eps0[e] / (mode === :plane_stress ? 1 - ν : 1 - 2ν)
                        for (e, (E, ν)) in enumerate(moduli)]
            @test dot(g_bonded, Kb * g_bonded) ≈ 2 * dot(areas, biaxial) rtol=1e-11
            @test dot(g_czm, Kc * g_czm) ≈ 2 * dot(areas, biaxial) rtol=1e-11
            @test dot(g_bonded, Fb) ≈ 2 * dot(areas, pressure) rtol=1e-11
            @test dot(g_czm, Fc) ≈ 2 * dot(areas, pressure) rtol=1e-11

            f_geo, _ = JuBat.assemble_bulk_residual_tangent(mesh, u0, param;
                geo_nl=true, eigenstrain=(; dT, Δsn, Δsp), czm_workspace=workspace)
            @test f_geo ≈ -Fc rtol=1e-11

            sigma_vm_expected = mode === :plane_stress ? abs.(pressure) : zeros(length(pressure))
            σb = JuBat.solve_bonded_stress(submesh, param, eps0,
                (bc_dofs=bonded_dofs, bc_vals=bonded_vals);
                plane_assumption=mode)
            geo_stress = JuBat.recover_bulk_stress_geo(mesh, u0, param, eps0;
                czm_workspace=workspace)
            ms = JuBat.MechState(mesh)
            context = (; load, options=opt.czm, workspace, prestress=nothing, boundary,
                       bc_dofs, bc_vals)
            result = JuBat.solve_czm_step(mesh, param, ms; czm=context)
            @test result.converged
            σc = JuBat.compute_macro_stress(mesh, param, ms; plasticity=false)
            stresses = (σb, geo_stress, σc)

            if mode === :plane_strain
                opt.czm.plane_assumption = :plane_stress
                switched = merge(context, (workspace=JuBat.CZMWorkspace(mesh, param),))
                @test_throws ArgumentError JuBat.solve_czm_step(mesh, param, ms; czm=switched)

                nonlinear = JuBat.CzmOptions(plane_assumption=mode,
                    geo_nonlinear=true, j2_plasticity=true)
                j2_state = JuBat.MechState(mesh)
                j2_result = JuBat.solve_czm_step(mesh, param, j2_state;
                    czm=merge(context, (options=nonlinear,)))
                @test j2_result.converged
                σj2 = JuBat.compute_macro_stress(mesh, param, j2_state; plasticity=true)
                @test σj2.kappa_max_gp == 0.0
                stresses = (stresses..., σj2)
            end

            for stress in stresses
                @test stress.sigma_xx ≈ -pressure rtol=1e-11
                @test stress.sigma_yy ≈ -pressure rtol=1e-11
                @test norm(stress.sigma_xy, Inf) <= 1e-11
                @test stress.sigma_vm ≈ sigma_vm_expected rtol=1e-11 atol=1e-11
            end
        end
    end
end

@testset "Plane stress J2 input parameters" begin
    C = JuBat.plane_stress_C(70_000.0, 0.32)
    e = (0.001, 0.0, 0.0)
    eps_p = (0.0, 0.0, 0.0)
    for (sigma_y, H) in ((Inf, 2_100.0), (0.0, 2_100.0), (180.0, Inf), (180.0, -1.0))
        @test_throws ArgumentError JuBat.return_mapping_plane_stress(e, C, sigma_y, H, eps_p, 0.01)
    end
end

@testset "Plane strain J2 material point" begin
    E, ν = 70_000.0, 0.32
    sigma_y, H = 180.0, 2_100.0
    eps0 = 0.003
    D = JuBat.bulk_elastic_matrix(E, ν, :plane_strain)
    μ = E / (2 * (1 + ν))
    λ = E * ν / ((1 + ν) * (1 - 2ν))

    function point(e, committed)
        F = cholesky(Symmetric([1 + 2 * e[1] e[3]; e[3] 1 + 2 * e[2]])).U
        response = JuBat.material_point_response(e,
            (F[1, 1], F[1, 2], F[2, 1], F[2, 2]), D, eps0, committed;
            plastic_params=(sigma_y, H), plane_assumption=:plane_strain)
        return (response..., det(F))
    end

    S0, _, hydrostatic, _ = point((0.0, 0.0, 0.0), JuBat.PlasticState())
    hydrostatic_stress = -E * eps0 / (1 - 2ν)
    @test [S0[1], S0[2], hydrostatic.sigma_zz] ≈ fill(hydrostatic_stress, 3) rtol=1e-12
    @test hydrostatic.kappa == 0.0

    _, _, committed, _ = point((0.013, -0.004, 0.008), JuBat.PlasticState())
    before = (committed.eps_p, committed.kappa, committed.sigma, committed.sigma_zz)
    e = (0.019, -0.008, 0.017)
    S, reference_tangent, trial, J = point(e, committed)
    @test trial.kappa > committed.kappa > 0.0
    @test abs(trial.eps_p[1] + trial.eps_p[2]) > 1e-5
    Szz = 2μ * (-eps0 + trial.eps_p[1] + trial.eps_p[2]) + λ * (e[1] + e[2] - 3eps0)
    @test trial.sigma_zz ≈ Szz / J rtol=1e-12
    sigma_vm_pk2_gp = sqrt(((S[1] - S[2])^2 + (S[2] - Szz)^2 + (Szz - S[1])^2) / 2 + 3S[3]^2)
    @test sigma_vm_pk2_gp ≈ sigma_y + H * trial.kappa rtol=1e-12

    h = 1e-7
    numerical = similar(reference_tangent)
    for j in 1:3
        plus = ntuple(i -> e[i] + (i == j ? h : 0.0), 3)
        minus = ntuple(i -> e[i] - (i == j ? h : 0.0), 3)
        Sp, _, _, _ = point(plus, committed)
        Sm, _, _, _ = point(minus, committed)
        numerical[:, j] .= (Sp .- Sm) ./ (2h)
    end
    @test reference_tangent ≈ numerical rtol=1e-7
    @test (committed.eps_p, committed.kappa, committed.sigma, committed.sigma_zz) == before
end
