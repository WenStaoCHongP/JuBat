using Test, LinearAlgebra, Serialization

include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

function plastic_fixture_bytes(value)
    io = IOBuffer()
    serialize(io, value)
    return take!(io)
end

@testset "Small-strain foil J2 in constrained thermal expansion" begin
    physical_param = JuBat.ChooseCell("Jellyroll")
    param = JuBat.SetCase(physical_param, JuBat.Option()).param
    mesh, meta = JuBat.create_unit_czm_strip(param)
    materials = meta.layer_materials
    ndof = 2 * size(mesh.node, 1)
    nodes = axes(mesh.node, 1)
    force = zeros(ndof)
    no_soc_change = zeros(length(materials))
    ΔT_kelvin = 140.0
    dT = fill(ΔT_kelvin / param.scale.T_ref, length(materials))

    # Prescribe ux=0 along the whole strip and uy=0 only on the bottom edge.
    # The top is traction-free, so the layered strip has σyy=σxy=0.
    pins = Dict{Int64,Symbol}(n => :fixed_xy for n in meta.bottom_nodes)
    boundary = JuBat.MechanicalBoundary(pins, mesh.node, Dict{Int64,Vector{Symbol}}(),
        Set{Int64}(), Set{Int64}(), Set{Int64}(), Set{Int64}(), 0, 0, 0, 0)
    bc_dofs = sort!(vcat(2 .* nodes .- 1, 2 .* meta.bottom_nodes))
    bc_vals = zeros(length(bc_dofs))
    load = JuBat.MechanicalLoad(mesh; dT, Δsoc_n=no_soc_change, Δsoc_p=no_soc_change,
        F_ext=force, dt_seconds=1.0, sample_time_seconds=1.0)

    for mode in (:plane_stress, :plane_strain)
        workspace = JuBat.CZMWorkspace(mesh, param; plane_assumption=mode)
        for method in ("basic", "gp_basic", "load_substep", "arc_length")
            @testset "$mode / $method" begin
                options = JuBat.CzmOptions(plane_assumption=mode, iter_method=method,
                    geo_nonlinear=false, j2_plasticity=true, load_steps=8,
                    max_iter=50, tol=1e-8, viscous_enabled=false)
                context = (; load, options, workspace, prestress=nothing, boundary, bc_dofs, bc_vals)
                ms = JuBat.MechState(mesh)
                result = JuBat.solve_czm_step(mesh, param, ms; czm=context)
                @test result.converged && ms.mechanics_initialized
                @test result.residual_norm <= options.tol
                @test norm(result.displacement) > 0.0
                @test all(s -> iszero(s.D), ms.gp_damage_states)
                stress = JuBat.compute_macro_stress(mesh, param, ms; plasticity=true)

                for (e, material) in enumerate(materials)
                    if material in (:PCC, :NCC)
                        foil = getproperty(physical_param, material)
                        expansion = foil.alphaT * ΔT_kelvin
                        # Associated flow is (-1, 1/2, 1/2) under uniaxial compression
                        # and (-1/2, 1, -1/2) under equal x-z biaxial compression.
                        compliance = mode === :plane_stress ? 1 / foil.E : (1 - foil.nu) / foil.E
                        flow_x = mode === :plane_stress ? 1.0 : 0.5
                        κ = (expansion - compliance * foil.sigma_y) / (flow_x + compliance * foil.H)
                        @test κ > 0.0
                        flow_stress = (foil.sigma_y + foil.H * κ) / param.scale.σ_czm
                        σzz = mode === :plane_stress ? 0.0 : -flow_stress
                        for state in view(ms.plastic_states, e, :)
                            @test state.kappa ≈ κ rtol=1e-6
                            @test [state.sigma..., state.sigma_zz] ≈ [-flow_stress, 0.0, 0.0, σzz] rtol=1e-6
                        end
                        @test stress.vonMises[e] ≈ flow_stress rtol=1e-6
                    else
                        @test all(state -> iszero(state.kappa), view(ms.plastic_states, e, :))
                    end
                end

                if method == "basic"
                    κ_before = map(s -> s.kappa, ms.plastic_states)
                    repeated = JuBat.solve_czm_step(mesh, param, ms; czm=context)
                    @test repeated.converged
                    @test map(s -> s.kappa, ms.plastic_states) ≈ κ_before rtol=1e-8

                    # A positive additional y strain is on the active loading branch in both
                    # modes. Differentiate actual nodal forces while holding accepted history fixed.
                    δu = zeros(ndof)
                    δu[2:2:end] .= mesh.node[:, 2] .- first(meta.y_interfaces)
                    u = ms.u_prev + 3e-4 * δu
                    direction = copy(δu)
                    direction[1:2:end] .= 0.5 .* δu[2:2:end]
                    committed = ms.plastic_states
                    before = plastic_fixture_bytes(committed)
                    trial_states = JuBat.clone_plastic_states(committed)
                    function bulk(v)
                        f, K = JuBat.assemble_bulk_residual_tangent(mesh, v, param;
                            czm_workspace=workspace, geo_nl=false, plasticity=true,
                            committed_plastic_states=committed, trial_plastic_states=trial_states,
                            eigenstrain=(; dT, Δsn=no_soc_change, Δsp=no_soc_change))
                        return copy(f), K
                    end
                    _, tangent = bulk(u)
                    analytic = tangent * direction
                    @test all(trial_states[e, g].kappa > committed[e, g].kappa
                        for e in eachindex(materials), g in 1:4 if materials[e] in (:PCC, :NCC))
                    h = 1e-7
                    f_plus, _ = bulk(u + h * direction)
                    f_minus, _ = bulk(u - h * direction)
                    @test analytic ≈ (f_plus - f_minus) / (2h) rtol=1e-6
                    @test plastic_fixture_bytes(committed) == before
                end
            end
        end
    end

    @testset "A rejected Newton step keeps the accepted state" begin
        mode = :plane_strain
        workspace = JuBat.CZMWorkspace(mesh, param; plane_assumption=mode)
        options = JuBat.CzmOptions(plane_assumption=mode, iter_method="basic",
            j2_plasticity=true, max_iter=50, tol=1e-8)
        elastic_load = JuBat.MechanicalLoad(mesh; dT=dT / ΔT_kelvin,
            Δsoc_n=no_soc_change, Δsoc_p=no_soc_change,
            F_ext=force, dt_seconds=1.0, sample_time_seconds=0.0)
        ms = JuBat.MechState(mesh)
        context = (; load=elastic_load, options, workspace, prestress=nothing, boundary, bc_dofs, bc_vals)
        @test JuBat.solve_czm_step(mesh, param, ms; czm=context).converged
        @test all(s -> iszero(s.kappa), ms.plastic_states)
        before = plastic_fixture_bytes(ms)

        options.geo_nonlinear = true
        @test_throws ArgumentError JuBat.solve_czm_step(mesh, param, ms; czm=context)
        @test plastic_fixture_bytes(ms) == before
        options.geo_nonlinear = false

        # The one Newton correction uses the elastic tangent. Yielding at the candidate
        # means this correction cannot balance the target load.
        options.max_iter = 1
        failed = JuBat.solve_czm_step(mesh, param, ms; czm=merge(context, (; load)))
        @test !failed.converged
        @test plastic_fixture_bytes(ms) == before
    end
end

@testset "Small-strain J2 through Solve(case)" begin
    mktempdir() do output_dir
        opt = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=4,
            thermalmodel="distributed2D", thermal_enabled=true, per_element_spme=true)
        opt.mechanicalmodel = "none"
        opt.Current = _ -> 0.5
        opt.time = [0.0, 0.01]
        opt.dt = [0.01, 0.01]
        opt.dtType = "constant"
        opt.output_dir = output_dir
        opt.czm.enabled = true
        opt.czm.iter_method = "gp_basic"
        opt.czm.geo_nonlinear = false
        opt.czm.j2_plasticity = true
        opt.czm.plane_assumption = :plane_strain

        case = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), opt)
        mesh_data = JuBat.jellyroll_collector_seed_mesh(case.param; nθ=8, gsorder=2, czm_enabled=true)
        case = JuBat.setup_thermal2D_mesh(case, mesh_data)
        submesh = mesh_data.czm_submesh
        mesh = JuBat.create_czm_mesh(submesh, case.mesh["thermal2D"])
        case.mesh["czm"] = mesh
        case.mesh["mechanical boundary nodes"] = (
            bonded=JuBat.mechanical_boundary_nodes(submesh.mesh_bonded,
                submesh.mesh_bonded.element, submesh, case.param),
            czm=JuBat.mechanical_boundary_nodes(mesh, mesh.bulk_element, submesh, case.param))

        result = JuBat.Solve(case; return_final_state=true)
        final = result["final_state"]
        @test final.t_global ≈ 0.01
        @test all(isfinite, final.y)
        @test final.mech.mechanics_initialized
        @test final.mech.plane_assumption === :plane_strain
        states = final.mech.plastic_states
        @test size(states) == (size(mesh.bulk_element, 1), 4)
        @test all(s -> all(isfinite, s.sigma) && isfinite(s.sigma_zz), states)
        plastic_rows = readlines(joinpath(output_dir, "bulk_plastic_history.csv"))
        @test length(plastic_rows) > 1
    end
end
