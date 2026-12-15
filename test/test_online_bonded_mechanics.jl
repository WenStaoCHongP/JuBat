using Test, CSV

include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

function online_mechanics_case(output_dir; options=JuBat.CzmOptions(), param=JuBat.ChooseCell("Jellyroll"))
    opt = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=4,
        thermalmodel="distributed2D", thermal_enabled=true, per_element_spme=true,
        mechanicalmodel="none", Current=_ -> 0.5, time=[0.0, 0.025], dt=[0.01, 0.01],
        output_dir=output_dir, czm=options)
    case = JuBat.SetCase(param, opt)
    seed = JuBat.jellyroll_collector_seed_mesh(case.param; nθ=8, gsorder=2, czm_enabled=true)
    case = JuBat.setup_thermal2D_mesh(case, seed)
    submesh = seed.czm_submesh
    mesh = JuBat.create_czm_mesh(submesh, case.mesh["thermal2D"], opt.czm)
    bonded = submesh.mesh_bonded
    case.mesh["czm"] = mesh
    case.mesh["mechanical boundary nodes"] = (
        bonded=JuBat.mechanical_boundary_nodes(bonded, bonded.element, submesh, case.param),
        czm=JuBat.mechanical_boundary_nodes(mesh, mesh.bulk_element, submesh, case.param))
    return case
end

online_rows(directory, name) = collect(CSV.File(joinpath(directory, name * ".csv")))

function online_cutoff_case(case, output_dir, current_jump_s)
    current_schedule(t) = t < current_jump_s ? 0.5 : 1.5
    case.opt.Current = current_schedule
    y0 = JuBat.ModelInitialisation(case)
    mech = JuBat.MechState(case.mesh["czm"])
    _, _, _, before, _ = JuBat.CallModel(case, y0, 0.0; jacobi="update", mech)
    _, _, _, after, _ = JuBat.CallModel(case, y0, current_jump_s / case.param.scale.t0;
        jacobi="update", mech)
    @test before["cell voltage"] > after["cell voltage"]
    param = deepcopy(case.param_dim)
    param.cell.v_l = 0.5 * (before["cell voltage"] + after["cell voltage"]) * case.param.scale.phi
    cutoff = online_mechanics_case(output_dir; options=deepcopy(case.opt.czm), param)
    cutoff.opt.Current = current_schedule
    cutoff.opt.dtType = "auto"
    cutoff.opt.time = copy(case.opt.time)
    return cutoff
end

function check_hoop_output(case, full, plot, times)
    rows = online_rows(case.opt.output_dir, "collector_hoop")
    n_segments = size(case.mesh["thermal2D"].element, 1)
    mesh = case.mesh["czm"]
    @test length(rows) == n_segments * plot.n_steps
    @test [row.time_s for row in rows[1:n_segments:end]] == times
    @test [row.step for row in rows[1:n_segments:end]] == collect(1:plot.n_steps)
    @test plot.time_s == last(times)

    full_columns = Dict(time => j for (j, time) in enumerate(full["time [s]"]))
    function expect(e, j)
        nodes = mesh.bulk_element[e, :]
        x = sum(mesh.node[nodes, 1]) / 4
        y = sum(mesh.node[nodes, 2]) / 4
        sigma_xx_Pa = full["diffusion stress xx [Pa]"][e, j]
        sigma_xy_Pa = full["diffusion stress xy [Pa]"][e, j]
        sigma_yy_Pa = full["diffusion stress yy [Pa]"][e, j]
        return (y^2 * sigma_xx_Pa - 2x*y * sigma_xy_Pa + x^2 * sigma_yy_Pa) / ((x^2 + y^2) * 1e6)
    end
    compared = [row for row in rows if haskey(full_columns, row.time_s)]
    @test !isempty(compared)
    @test all(row -> isapprox(row.PCC_hoop_MPa, expect(row.PCC_element, full_columns[row.time_s]);
        atol=1e-10, rtol=1e-12), compared)
    @test all(row -> isapprox(row.NCC_hoop_MPa, expect(row.NCC_element, full_columns[row.time_s]);
        atol=1e-10, rtol=1e-12), compared)
    @test readdir(case.opt.output_dir) == ["collector_hoop.csv"]
end

@testset "Bonded mechanics advances from candidate right endpoints" begin
    mktempdir() do directory
        case = online_mechanics_case(directory; options=JuBat.CzmOptions(plane_assumption=:plane_strain))
        mesh = case.mesh["czm"]
        state = Dict{String,Any}()
        references = Dict{String,Union{Array{Float64},Float64}}()
        function record_endpoint(case, accepted, fields; initial)
            references["T_nodes"] = copy(fields["thermal2D temperature at nodes"])
            references["thermal2D element theta_n_vol"] = copy(fields["thermal2D element theta_n_vol"])
            references["thermal2D element theta_p_vol"] = copy(fields["thermal2D element theta_p_vol"])
            references["thermal2D element soc_n"] = copy(fields["thermal2D element soc_n"])
            references["thermal2D element soc_p"] = copy(fields["thermal2D element soc_p"])
        end
        result = JuBat.Solve(case; variables=state, return_final_state=true,
            accepted_step_callback=record_endpoint)
        accepted = result["final_state"]
        @test accepted.t_global == 0.025
        @test isempty(accepted.mech.damage_states)
        @test accepted.mech.gp_damage_states === accepted.mech.separator_contact === nothing
        @test !haskey(state, "czm_workspace")
        @test accepted.mech.plane_assumption === :plane_strain
        @test accepted.mech.mechanics_initialized
        @test mesh.node === mesh.czm_submesh.mesh_bonded.node
        @test !any(startswith("czm "), keys(result))

        submesh = mesh.czm_submesh
        load = accepted.mech.last_eigenstrain
        for (electrode, theta_key, soc_key, delta_theta) in (
                (:NE, "thermal2D element theta_n_vol", "thermal2D element soc_n", load.Δsn),
                (:PE, "thermal2D element theta_p_vol", "thermal2D element soc_p", load.Δsp))
            elements = findall(==(electrode), submesh.material_type)
            parents = submesh.thermal_elem_map[elements]
            theta_vol = references[theta_key][parents]
            soc = references[soc_key][parents]
            @test !isapprox(theta_vol, soc) &&
                delta_theta[elements] ≈ theta_vol .- getproperty(case.param, electrode).cs0
        end

        expected = JuBat.thermal_diffusion_stress_2D(case, references)
        for key in ("displacement x [m]", "displacement y [m]", "diffusion stress xx [Pa]",
                "diffusion stress yy [Pa]", "diffusion stress xy [Pa]", "diffusion stress vonMises [Pa]")
            @test all(isnan, result[key][:, 1])
            @test result[key][:, end] ≈ expected[key]
        end
        @test maximum(result["diffusion stress vonMises [Pa]"][:, end]) > 0.0
        @test readdir(directory) == ["bulk_stress.csv", "displacement.csv", "mechanical_steps.csv"]
        steps = online_rows(directory, "mechanical_steps")
        @test [row.time_s for row in steps] == vec(result["time [s]"])
        @test [row.mechanical_dt_s for row in steps[2:end]] ≈ diff(vec(result["time [s]"]))
        @test !steps[1].mechanics_initialized && all(row -> row.converged, steps[2:end])
        @test all(row -> row.method == "bonded" && ismissing(row.D_max) && ismissing(row.czm_model), steps)
        displacement = online_rows(directory, "displacement")
        bulk = online_rows(directory, "bulk_stress")
        @test all(row -> row.step > 0, displacement)
        @test all(row -> row.step > 0, bulk)
        @test length(displacement) == (length(steps)-1) * size(mesh.node, 1)
        @test length(bulk) == (length(steps)-1) * size(mesh.bulk_element, 1)
        @test [row.sigma_xx_Pa for row in bulk if row.step == last(steps).step] ≈ expected["diffusion stress xx [Pa]"]
        @test [row.ux_m for row in displacement if row.step == last(steps).step] ≈ expected["displacement x [m]"]

        # The same mesh cannot be retasked to a different interface topology.
        case.opt.czm.enabled = true
        @test_throws "requires cohesive interfaces" JuBat.Solve(case)
        case.opt.czm.enabled = false
        case.opt.czm.j2_plasticity = true
        @test_throws "requires linear elasticity" JuBat.Solve(case)
        case.opt.czm.j2_plasticity = false
        case.opt.czm.contact_resistance_enabled = true
        @test_throws "requires czm.enabled=true" JuBat.Solve(case)
        case.opt.czm.contact_resistance_enabled = false

        case.opt.output_dir = joinpath(directory, "cycle")
        case.opt.cycle = JuBat.CycleOption(n_cycles=1, half_cycle=true, t_discharge=0.02,
            t_rest1=0.01, dt_cycle=[0.01, 0.01], verbose=false)
        @test_throws "requires a single segment" JuBat.Solve(case; output=:collector_hoop)
        other_plane = deepcopy(accepted.mech)
        other_plane.plane_assumption = :plane_stress
        @test_throws "use a fresh mechanical state" JuBat.Solve(case; mechanical_seed=other_plane)
        missing_load = deepcopy(accepted.mech)
        missing_load.last_eigenstrain = nothing
        @test_throws "lacks successful eigenstrain history" JuBat.Solve(case; mechanical_seed=missing_load)
        cycle = JuBat.Solve(case)
        discharge, rest = cycle.half_cycle
        @test discharge.final_state.mech.mechanics_initialized
        @test rest.final_state.t_global ≈ 0.03
        @test rest.solve_result["diffusion stress xx [Pa]"][:, 1] ≈
            discharge.solve_result["diffusion stress xx [Pa]"][:, end]
        @test rest.solve_result["displacement x [m]"][:, 1] ≈
            discharge.solve_result["displacement x [m]"][:, end]
        steps = online_rows(case.opt.output_dir, "mechanical_steps")
        @test [row.step for row in steps] == collect(0:length(steps)-1)
        @test all(>(0.0), diff([row.time_s for row in steps]))

        current_jump_s = 0.004
        case = online_cutoff_case(case, joinpath(directory, "cutoff"), current_jump_s)
        current_schedule = case.opt.Current
        accepted_times = Float64[]
        at_step(case, state, fields; initial) = push!(accepted_times, state.t_global)
        limited = JuBat.Solve(case; return_final_state=true, phase_type=JuBat.PHASE_DISCHARGE,
            voltage_cutoff_tolerance_s=0.001, accepted_step_callback=at_step)
        bracket = limited["voltage_cutoff_bracket"]
        @test bracket.before_s < current_jump_s <= bracket.after_s < case.opt.dt[1]
        @test bracket.after_s - bracket.before_s <= 0.001
        @test [row.time_s for row in online_rows(case.opt.output_dir, "mechanical_steps")] == accepted_times
        @test limited["final_state"].t_global == bracket.after_s

        case.opt.output_dir = joinpath(directory, "cutoff_plot")
        @test_throws "does not accept keywords" JuBat.Solve(case; output=:collector_hoop, return_final_state=true)
        plot = JuBat.Solve(case; output=:collector_hoop, phase_type=JuBat.PHASE_DISCHARGE,
            voltage_cutoff_tolerance_s=0.001)
        @test keys(plot) == (:termination_reason, :time_s, :n_steps, :voltage_cutoff_bracket)
        @test plot.voltage_cutoff_bracket == bracket
        @test plot.termination_reason == limited["termination_reason"]
        check_hoop_output(case, limited, plot, accepted_times[2:end])

        csv_path = joinpath(case.opt.output_dir, "collector_hoop.csv")
        old_csv = read(csv_path)
        case.opt.Current = t -> t <= 0.001 ? 0.5 : error("test step failure")
        @test_throws "test step failure" JuBat.Solve(case; output=:collector_hoop)
        @test read(csv_path) == old_csv && readdir(case.opt.output_dir) == ["collector_hoop.csv"]
        time = case.opt.time
        case.opt.time = [0.0, 0.0]
        @test_throws ArgumentError JuBat.Solve(case; output=:collector_hoop)
        @test read(csv_path) == old_csv
        case.opt.time = time
        case.opt.Current = current_schedule

        delete!(case.mesh, "czm")
        @test_throws "requires online mechanics" JuBat.Solve(case; output=:collector_hoop)
        case.opt.output_dir = joinpath(directory, "electrothermal")
        pure = JuBat.Solve(case; return_final_state=true, phase_type=JuBat.PHASE_DISCHARGE,
            voltage_cutoff_tolerance_s=0.001)
        @test pure["final_state"].mech === nothing
        @test pure["final_state"].y == limited["final_state"].y
        @test !haskey(pure, "diffusion stress xx [Pa]") && !ispath(case.opt.output_dir)
    end
end

@testset "Frictional mechanics and electrical contact feedback at cutoff" begin
    mktempdir() do directory
        param = JuBat.ChooseCell("Jellyroll")
        param.PCC.rho_contact = 2e-5
        param.NCC.rho_contact = 3e-5
        options = JuBat.CzmOptions(enabled=true, separator_interface=:frictional, friction_mu=0.10,
            iter_method="gp_basic", fix_inner=true, start_bc=:fixed, end_bc=:fixed, tol=1e-8,
            contact_resistance_enabled=true)
        case = online_mechanics_case(directory; options, param)
        case.opt.time = [0.0, 0.01]
        current_jump_s = 0.004
        case = online_cutoff_case(case, directory, current_jump_s)
        result = JuBat.Solve(case; return_final_state=true, phase_type=JuBat.PHASE_DISCHARGE,
            voltage_cutoff_tolerance_s=0.001)
        last_step = last(online_rows(directory, "mechanical_steps")).step
        contacts = online_rows(directory, "separator_contact")
        @test all(row -> row.step > 0, contacts)
        last_rows = filter(row -> row.step == last_step, contacts)
        final_contact = result["final_state"].mech.separator_contact
        @test [row.pair_id for row in last_rows] == eachindex(final_contact)
        @test [row.pressure_Pa for row in last_rows] ≈ [state.pressure * case.param.scale.σ_czm for state in final_contact]
        @test [row.gap_m for row in last_rows] ≈ [state.gap * case.param.scale.L for state in final_contact]
        @test [row.tangential_traction_Pa for row in last_rows] ≈
            [state.tangential_traction * case.param.scale.σ_czm for state in final_contact]
        @test [row.tangential_displacement_m for row in last_rows] ≈
            [state.tangential_displacement * case.param.scale.L for state in final_contact]
        @test [Symbol(row.status) for row in last_rows] == [state.status for state in final_contact]
        @test any(>(0.0), result["thermal2D contact power [W]"][:, end])
        bracket = result["voltage_cutoff_bracket"]
        @test bracket.before_s < current_jump_s <= bracket.after_s < case.opt.time[end]
        case.opt.output_dir = joinpath(directory, "plot")
        plot = JuBat.Solve(case; output=:collector_hoop, phase_type=JuBat.PHASE_DISCHARGE,
            voltage_cutoff_tolerance_s=0.001)
        @test plot.termination_reason == result["termination_reason"] == "voltage_cutoff_low"
        @test plot.voltage_cutoff_bracket == bracket
        check_hoop_output(case, result, plot, vec(result["time [s]"])[2:end])
    end
end

@testset "Collector output retains CZM feedback and manual time points" begin
    mktempdir() do directory
        param = JuBat.ChooseCell("Jellyroll")
        param.PCC.rho_contact = 2e-5
        param.NCC.rho_contact = 3e-5
        options = JuBat.CzmOptions(enabled=true, iter_method="gp_basic", contact_resistance_enabled=true)
        case = online_mechanics_case(directory; options, param)
        case.opt.outputType = "manual"
        case.opt.time = [0.0, 0.006, 0.015]
        full = JuBat.Solve(case)
        accepted_steps = online_rows(directory, "mechanical_steps")
        @test vec(full["time [s]"]) ≈ [0.0, 0.006, 0.015]
        case.opt.output_dir = joinpath(directory, "plot")
        plot = JuBat.Solve(case; output=:collector_hoop)
        @test keys(plot) == (:termination_reason, :time_s, :n_steps)
        @test plot.termination_reason == full["termination_reason"]
        check_hoop_output(case, full, plot, [row.time_s for row in accepted_steps[2:end]])
    end
end
