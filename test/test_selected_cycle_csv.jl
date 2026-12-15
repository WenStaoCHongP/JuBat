using Test, CSV

include(joinpath(@__DIR__, "..", "example", "selected_cycle_csv.jl"))

selected_rows(path, field) = collect(CSV.File(joinpath(path, field * ".csv"); stringtype=String, strict=true))

function selected_damage_values(states)
    return map(s -> (s.D, s.D_visc, s.δ_max_n, s.δ_max_t, s.δ_max_eff,
        s.accumulated_damage, s.fractured), states)
end

function accepted_samples(reference, cycle; phase=nothing)
    cycle_record = reference.cycle_results[cycle]
    samples = NamedTuple[]
    cycle_origin = cycle_record.discharge.t_start
    phases = phase === nothing ? (:discharge, :rest1, :charge, :rest2) : (phase,)
    for name in phases
        phase_record = getproperty(cycle_record, name)
        history = phase_record.solve_result
        previous = if name === :discharge
            cycle == 1 ? nothing : reference.cycle_results[cycle - 1].rest2
        else
            predecessor = (rest1=:discharge, charge=:rest1, rest2=:charge)
            getproperty(cycle_record, getproperty(predecessor, name))
        end
        for (index, phase_time) in enumerate(history["time [s]"])
            if phase === nothing && !isempty(samples) && index == 1
                continue
            end
            time = phase_record.t_start + phase_time
            inherited_mech = index == 1 && previous !== nothing ? previous.final_state.mech : nothing
            push!(samples, (; name, index, history, phase_time, time, inherited_mech,
                cycle_time=(phase_record.t_start - cycle_origin) + phase_time))
        end
    end
    return samples
end

# Compare the selected directory to the public detailed histories at matching steps.
function check_selected_tables(path, samples, case; step=nothing)
    voltage = selected_rows(path, "voltage")
    nodes = selected_rows(path, "temperature")
    current = selected_rows(path, "current_density")
    displacement = selected_rows(path, "displacement")
    damage = selected_rows(path, "cohesive_damage")
    hoop = selected_rows(path, "collector_hoop")
    matching(rows, record) = filter(r -> r.step == record.step && r.phase == record.phase, rows)
    geometry = JuBat.collector_hoop_layout(case)
    @test length(voltage) == length(samples)
    for (row, sample) in zip(voltage, samples)
        (; index, history) = sample
        @test Symbol(row.phase) == sample.name
        @test row.time_s ≈ sample.time atol=1e-12 rtol=0
        @test row.phase_time_s ≈ sample.phase_time atol=1e-12 rtol=0
        @test row.cycle_time_s ≈ sample.cycle_time atol=1e-12 rtol=0
        step === nothing || @test(row.step == step)
        @test row.assembled_voltage_valid == history["cell voltage valid"][index]
        if row.assembled_voltage_valid
            @test row.assembled_voltage_V ≈ history["cell voltage [V]"][index] rtol=2e-15
        else
            @test ismissing(row.assembled_voltage_V)
        end
        @test row.current_A ≈ history["cell current [A]"][index] rtol=2e-15

        node_rows = matching(nodes, row)
        @test getproperty.(node_rows, :T_K) ≈ history["thermal2D temperature at nodes [K]"][:, index] rtol=2e-15
        @test getproperty.(node_rows, :node) == axes(case.mesh["thermal2D"].node, 1)
        current_rows = matching(current, row)
        for electrode in ("negative", "positive")
            electrode_rows = filter(r -> r.electrode == electrode, current_rows)
            @test getproperty.(electrode_rows, :interfacial_current_density_A_m2) ≈
                history[electrode * " electrode interfacial current density [A/m^2]"][:, index] rtol=2e-15
        end

        mechanics = matching(displacement, row)
        damage_rows = matching(damage, row)
        ux, uy, element_damage = if sample.inherited_mech !== nothing
            # The inherited accepted displacement is in the preceding phase's restart record.
            mech = sample.inherited_mech
            scale = case.param.scale.L
            (mech.u_prev[1:2:end] .* scale, mech.u_prev[2:2:end] .* scale, getproperty.(mech.damage_states, :D))
        else
            (history["czm displacement x [m]"][:, index],
                history["czm displacement y [m]"][:, index], history["czm damage [0-1]"][:, index])
        end
        @test getproperty.(mechanics, :ux_m) ≈ ux rtol=2e-15
        @test getproperty.(mechanics, :uy_m) ≈ uy rtol=2e-15
        @test getproperty.(damage_rows, :D) ≈ element_damage rtol=2e-15

        hoop_rows = matching(hoop, row)
        @test getproperty.(hoop_rows, :thermal_element) == eachindex(geometry.turns)
        for (tag, foil) in ((:PCC, geometry.pcc), (:NCC, geometry.ncc))
            # The detailed history uses global Cartesian components in Pa.
            ex, ey = foil.azimuth_x, foil.azimuth_y
            sigma_xx_Pa = history["diffusion stress xx [Pa]"][foil.elements, index]
            sigma_xy_Pa = history["diffusion stress xy [Pa]"][foil.elements, index]
            sigma_yy_Pa = history["diffusion stress yy [Pa]"][foil.elements, index]
            projected = (ex.^2 .* sigma_xx_Pa .+ 2 .* ex .* ey .* sigma_xy_Pa .+ ey.^2 .* sigma_yy_Pa) ./ 1e6
            @test getproperty.(hoop_rows, Symbol(tag, "_element")) == foil.elements
            @test getproperty.(hoop_rows, Symbol(tag, "_hoop_MPa")) ≈ projected rtol=2e-15
        end
    end
end


function check_selected_electrochemistry_csv(directory, reference)
    case = selected_cycle_csv_case(directory)
    case.opt.cycle.n_cycles = 1
    case.opt.output_fields = (:electrochemistry,)
    variables = Dict{String,Any}()
    result = JuBat.Solve(case; variables)
    @test result.n_cycles == 1
    @test !haskey(variables, "history")

    cycle_directory = joinpath(directory, "cycle_0001")
    @test readdir(cycle_directory) == ["electrochemistry.csv"]
    rows = selected_rows(cycle_directory, "electrochemistry")
    @test Tuple(propertynames(first(rows))) == (:cycle, :phase, :step, :time_s, :phase_time_s, :cycle_time_s,
        :thermal_element, :branch_current_A, :theta_n_surface, :theta_p_surface,
        :theta_n_volume_mean, :theta_p_volume_mean, :SOC_n, :SOC_p)

    samples = accepted_samples(reference, 1)
    ne = size(case.mesh["thermal2D"].element, 1)
    @test length(rows) == ne * length(samples)
    for (i, sample) in enumerate(samples)
        fields = @view rows[((i - 1) * ne + 1):(i * ne)]
        @test all(row -> row.phase == string(sample.name) &&
            isapprox(row.phase_time_s, sample.phase_time; atol=1e-12, rtol=0), fields)
        @test getproperty.(fields, :thermal_element) == 1:ne
    end

    first_history = first(samples).history
    @test all(key -> !haskey(first_history, "thermal2D element " * key),
        ("soc_n_vol", "soc_p_vol", "soc_n_nodeavg", "soc_p_nodeavg"))
    for (electrode, suffix, material, theta_column, soc_column) in
        (("negative", "n", case.param_dim.NE, :theta_n_volume_mean, :SOC_n),
         ("positive", "p", case.param_dim.PE, :theta_p_volume_mean, :SOC_p))
        mesh = case.mesh[electrode * " particle"]
        # Independently weight the detailed assembly's concentrations by the column sums of M.
        weights = vec(sum(JuBat.ElectrodeDiffusion_mass(mesh, mesh.nlen); dims=1))
        span = material.theta_100 - material.theta_0
        @test (electrode == "negative" ? span > 0 : span < 0)
        theta_key = "thermal2D element theta_$(suffix)_vol"
        soc_key = "thermal2D element soc_$(suffix)"
        nodeavg_key = "thermal2D element theta_$(suffix)_nodeavg"
        for (i, sample) in enumerate(samples)
            fields = @view rows[((i - 1) * ne + 1):(i * ne)]
            (; history, index) = sample
            concentrations = @view history[electrode * " particle lithium concentration [mol/m^3]"][:, :, index]
            theta_vol = vec(transpose(weights) * concentrations) ./ (sum(weights) * material.cs_max)
            soc = (theta_vol .- material.theta_0) ./ span
            theta_nodeavg = vec(sum(concentrations; dims=1)) ./ (mesh.nlen * material.cs_max)
            @test getproperty.(fields, theta_column) ≈ theta_vol rtol=2e-15
            @test getproperty.(fields, soc_column) ≈ soc rtol=4e-15
            @test history[theta_key][:, index] ≈ theta_vol rtol=2e-15
            @test history[soc_key][:, index] ≈ soc rtol=4e-15
            @test history[nodeavg_key][:, index] ≈ theta_nodeavg rtol=2e-15
        end
        @test all(row -> isapprox(getproperty(row, soc_column), 0.65; atol=8eps(Float64), rtol=0),
            @view rows[1:ne])
    end

    end_discharge = findlast(sample -> sample.name === :discharge, samples)
    first_fields = @view rows[1:ne]
    final_fields = @view rows[((end_discharge - 1) * ne + 1):(end_discharge * ne)]
    @test sum(row -> row.theta_p_volume_mean, final_fields) > sum(row -> row.theta_p_volume_mean, first_fields)
    @test sum(row -> row.SOC_p, final_fields) < sum(row -> row.SOC_p, first_fields)
end


function check_selected_heat_csv(directory, reference)
    case = selected_cycle_csv_case(directory)
    case.opt.cycle.n_cycles = 1
    case.opt.output_fields = (:heat_sources,)
    discharge = accepted_samples(reference, 1; phase=:discharge)
    sample = first(s for s in discharge if s.phase_time > 8.0)
    case.opt.output_snapshots = [(cycle=1, phase=:discharge, times=sample.phase_time)]
    variables = Dict{String,Any}()
    result = JuBat.Solve(case; variables)
    @test result.n_cycles == 1
    @test !haskey(variables, "history")

    snapshot = only(selected_rows(directory, "snapshot_selection"))
    @test snapshot.status == "written"
    @test snapshot.phase_time_s == sample.phase_time
    path = joinpath(directory, snapshot.path)
    @test readdir(path) == ["heat_sources.csv"]
    rows = selected_rows(path, "heat_sources")
    @test getproperty.(rows, :thermal_element) == axes(case.mesh["thermal2D"].element, 1)
    for (column, key) in ((:q_conc_el_W_m3, "thermal2D Q_conc_EL [W/m3]"),
                         (:q_ohm_e_sp_W_m3, "thermal2D Q_ohm_e_SP [W/m3]"))
        @test getproperty.(rows, column) ≈ sample.history[key][:, sample.index] rtol=2e-15
    end
    @test any(r -> !iszero(r.q_conc_el_W_m3), rows)
    @test any(r -> r.q_ohm_e_sp_W_m3 > 0, rows)
end

function check_selected_cycle_csv(directory)
    reference_case = selected_cycle_csv_case(joinpath(directory, "reference"); save_detailed=true)
    reference_state = Dict{String,Any}()
    reference = JuBat.Solve(reference_case; variables=reference_state)
    phase_samples = accepted_samples(reference, 3; phase=:discharge)
    left, right = findfirst(s -> s.phase_time > 8.0, phase_samples) .+ (0, 1)
    tie = (phase_samples[left].phase_time + phase_samples[right].phase_time) / 2

    case = selected_cycle_csv_case(joinpath(directory, "selected"))
    configure_selected_cycle_csv!(case; discharge_times=[9.0, 10.0, 15.0, tie])
    push!(case.opt.output_snapshots,
        (cycle=3, phase=:rest1, times=[1e-5]),
        (cycle=3, phase=:cycle, times=[24.0 + 1e-5]))
    selected_state = Dict{String,Any}()
    result = JuBat.Solve(case; variables=selected_state)
    @test result.n_cycles == reference.n_cycles == 3
    for field in (:capacity_charge, :capacity_discharge, :coulombic_efficiency, :soh, :T_max, :D_max, :D_mean)
        @test isequal(getproperty(result, field), getproperty(reference, field))
    end
    for cycle in 1:3, phase in (:discharge, :rest1, :charge, :rest2)
        ph = getproperty(result.cycle_results[cycle], phase)
        ref = getproperty(reference.cycle_results[cycle], phase)
        @test ph.solve_result === ph.final_state === nothing
        @test (ph.t_start, ph.t_end, ph.T_max, ph.capacity) ==
            (ref.t_start, ref.t_end, ref.T_max, ref.capacity)
    end
    final = selected_state["accepted"]
    ref = reference_state["accepted"]
    @test isequal((final.y, final.t_global), (ref.y, ref.t_global))
    @test isequal((final.mech.u_prev, final.mech.last_eigenstrain), (ref.mech.u_prev, ref.mech.last_eigenstrain))
    @test isequal(selected_damage_values(final.mech.gp_damage_states),
        selected_damage_values(ref.mech.gp_damage_states))

    root = case.opt.output_dir
    @test !ispath(joinpath(root, "cycle_0001"))
    @test isdir(joinpath(root, "cycle_0002"))
    @test isdir(joinpath(root, "cycle_0003"))
    check_selected_tables(joinpath(root, "cycle_0002"), accepted_samples(reference, 2), case)
    index_rows = selected_rows(root, "snapshot_selection")
    @test length(index_rows) == 11
    @test only(filter(r -> r.cycle == 2, index_rows)).status == "covered_by_cycle"
    @test only(filter(r -> r.cycle == 2, index_rows)).path == "cycle_0002"
    snapshots = filter(r -> r.status == "written", index_rows)
    @test length(snapshots) == 9
    @test only(filter(r -> r.status == "phase_ended_before_request", index_rows)).requested_phase == "charge"
    actual(request) = only(filter(r -> r.cycle == 3 && r.requested_phase == "discharge" &&
        parse(Float64, string(r.requested_time_s)) == request, snapshots))
    @test actual(9.0).path == actual(10.0).path == actual(tie).path
    @test actual(9.0).phase_time_s ≈ phase_samples[left].phase_time atol=1e-12
    @test actual(15.0).phase_time_s ≈ phase_samples[right].phase_time atol=1e-12
    @test length(readdir(joinpath(root, "cycle_0003"))) == length(unique(r.path for r in snapshots))

    for row in snapshots
        path = joinpath(root, row.path)
        @test isdir(path)
        phase = Symbol(row.requested_phase)
        samples = accepted_samples(reference, 3; phase=phase === :cycle ? nothing : phase)
        winner = if string(row.requested_time_s) == "end"
            last(samples)
        else
            request = parse(Float64, string(row.requested_time_s))
            errors = map(s -> abs(request - (phase === :cycle ? s.cycle_time : s.phase_time)), samples)
            samples[findfirst(d -> d <= minimum(errors) + 1e-12, errors)]
        end
        @test row.actual_phase == string(winner.name)
        @test row.phase_time_s ≈ winner.phase_time atol=1e-12 rtol=0
        @test row.time_s ≈ winner.time atol=1e-12 rtol=0
        @test row.cycle_time_s ≈ winner.cycle_time atol=1e-12 rtol=0
        phase_label = row.actual_phase * "_"
        snapshot_name = basename(path)
        @test startswith(snapshot_name, phase_label) && endswith(snapshot_name, "s")
        @test parse(Float64, snapshot_name[(length(phase_label) + 1):end-1]) == row.phase_time_s
        check_selected_tables(path, [winner], case; step=row.step)
    end

    @testset "Selected electrochemistry uses assembled stoichiometry and calibrated SOC" begin
        mktempdir() do output
            check_selected_electrochemistry_csv(output, reference)
        end
    end
    @testset "Selected heat sources preserve signed electrolyte concentration heat" begin
        mktempdir() do output
            check_selected_heat_csv(output, reference)
        end
    end
end

@testset "Selected cycle CSV follows accepted steps" begin
    if isempty(ARGS)
        mktempdir(check_selected_cycle_csv)
    else
        check_selected_cycle_csv(only(ARGS))
    end
end
