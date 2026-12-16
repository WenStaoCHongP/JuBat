using Test
include(joinpath(@__DIR__, "..", "example", "spme_lumped_cccv.jl"))

@testset "SPMe charge-control assembly" begin
    case = spme_lumped_cccv_case(; protocol=nothing)
    y = JuBat.ModelInitialisation(case)
    y[case.index["temperature"]] .+= 0.04
    electrolyte = case.index["electrolyte lithium concentration"]
    y[electrolyte] .*= range(0.95, 1.05; length=length(electrolyte))
    voltage_scale = case.param.scale.phi
    current_scale = case.param.scale.I_typ

    for amps in (-3.2, 0.0, 1.25)
        case.opt.Current = _ -> amps
        M_ref, K_ref, F_ref, vars_ref, _ = JuBat.CallModel(case, y, 0.0; jacobi="update")
        voltage_V = vars_ref["cell voltage"] * voltage_scale
        case.opt.Current = _ -> error("protocol assembly read the current waveform")
        if amps < 0
            M_cc, K_cc, F_cc, vars_cc, _ = JuBat.CallModel(case, y, 0.0;
                jacobi="update", charge_current_A=amps)
            @test M_cc == M_ref && K_cc == K_ref && F_cc == F_ref
            @test vars_cc == vars_ref
        end

        M_cv, K_cv, F_cv, vars_cv, _ = JuBat.CallModel(case, y, 0.0;
            jacobi="update", hold_voltage_V=voltage_V)
        actual_A = vars_cv["cell current"] * case.param_dim.cell.I1C
        @test isapprox(actual_A, amps; atol=1e-6, rtol=0)
        @test isapprox(vars_cv["cell voltage"] * voltage_scale, voltage_V; atol=3e-10, rtol=0)
        @test M_cv == M_ref && K_cv == K_ref

        case.opt.Current = _ -> actual_A
        _, _, F_at_actual, vars_at_actual, _ = JuBat.CallModel(case, y, 0.0; jacobi="update")
        @test F_cv ≈ F_at_actual rtol=128eps(Float64) atol=0.0
        @test vars_cv["thermal lumped internal heat"] ≈ vars_at_actual["thermal lumped internal heat"] rtol=128eps(Float64) atol=0.0
        for (electrode, layer, sign) in (("negative", case.param.NE, 1), ("positive", case.param.PE, -1))
            surface = case.index["$electrode particle surface lithium concentration"]
            j = vars_cv["$electrode electrode interfacial current density"]
            @test isapprox(j * layer.as * layer.thickness * current_scale, sign * actual_A; atol=1e-14)
            @test F_cv[surface] == -j * layer.rs^2
        end
        @test vars_cv["temperature"] == only(y[case.index["temperature"]])
    end

    @test_throws ArgumentError JuBat.CallModel(case, y, 0.0;
        jacobi="update", hold_voltage_V=4.2, charge_current_A=-1.0)
    @test_throws ArgumentError JuBat.CallModel(case, y, 0.0; jacobi="update", charge_current_A=0.0)
    @test_throws ArgumentError JuBat.CallModel(case, y, 0.0; jacobi="update", hold_voltage_V=NaN)
end

@testset "Non-finite initial charge voltage fails before switching" begin
    fixture = spme_lumped_cccv_case()
    invalid_param = deepcopy(fixture.param_dim)
    invalid_param.PE.U = _ -> Inf
    case = JuBat.SetCase(invalid_param, fixture.opt)
    initial = JuBat.ModelInitialisation(case)
    _, _, _, assembly, _ = JuBat.CallModel(case, initial, 0.0; jacobi="update", charge_current_A=-5.0)
    @test assembly["cell voltage"] === Inf
    runtime = Dict{String,Any}()
    @test_throws "non-finite defined terminal voltage" JuBat.Solve(case; variables=runtime)
    @test !haskey(runtime, "accepted")
end

@testset "Charge protocol acceptance and cycle continuation" begin
    dt = [0.05, 0.05]
    reference = spme_lumped_cccv_case(; dt, duration_s=1.0, protocol=nothing)
    reference.opt.Current = _ -> -5.0
    initial = JuBat.ModelInitialisation(reference)
    no_protocol = JuBat.Solve(reference; return_final_state=true)
    voltage(y) = JuBat.CallModel(reference, y, 0.0; jacobi="update")[4]["cell voltage"] * reference.param.scale.phi
    before = voltage(initial)
    after = voltage(no_protocol["final_state"].y)
    @test before < after < 4.2
    target = (before + after) / 2
    cutoff = 4.99
    cc_cv = JuBat.Experiment([("Charge at 5 A until $target V", "Hold at $target V until 4990 mA")])

    function check_equivalent(text_result, direct_result)
        for key in ("time [s]", "cell current [A]", "cell voltage [V]", "temperature [K]",
                "charge protocol", "termination_reason", "final_state")
            @test text_result[key] == direct_result[key]
        end
    end

    function check_hold(result, first_cv)
        current = result["cell current [A]"]
        hold = view(result["cell voltage [V]"], first_cv:length(current))
        hold_summary = result["charge protocol"]
        @test all(v -> isapprox(v, target; atol=3e-10, rtol=0), hold)
        @test result["termination_reason"] == "current_cutoff"
        @test 0 < -current[end] <= cutoff
        @test hold_summary.current_bracket.before_A < -cutoff <= hold_summary.current_bracket.after_A
        @test 0 < hold_summary.current_bracket.after_s - hold_summary.current_bracket.before_s <= 0.01
        @test hold_summary.cv_Ah > 0
    end

    cc_case = spme_lumped_cccv_case(; dt, duration_s=5.0, protocol=cc_cv)
    cc_case.opt.Current = _ -> error("charging read the current waveform")
    full = JuBat.Solve(cc_case; return_final_state=true)
    metadata = full["charge protocol"]
    times = full["time [s]"]
    @test first(times) == 0.0 && all(>(0.0), diff(times))
    @test times[end] == full["final_state"].t_global
    first_cv = findfirst(==(metadata.switch_time_s), times)
    @test first_cv !== nothing && first_cv > 1
    @test all(==(-5.0), full["cell current [A]"][1:first_cv-1])
    @test metadata.voltage_bracket.before_V < target <= metadata.voltage_bracket.after_V
    @test 0 < metadata.voltage_bracket.after_s - metadata.voltage_bracket.before_s <= 0.01
    @test isapprox(metadata.cc_Ah, 5.0 * metadata.switch_time_s / 3600; atol=1e-13, rtol=0)
    check_hold(full, first_cv)

    cc_case.opt.outputType = "manual"
    sparse_history = JuBat.Solve(cc_case)
    @test length(sparse_history["time [s]"]) < length(times)
    @test sparse_history["charge protocol"] == metadata

    cv_case = spme_lumped_cccv_case(; dt, duration_s=5.0, protocol=nothing)
    cv_case.opt.time = [3.6 8.6]
    cv_case.opt.Current = _ -> error("standalone CV read the current waveform")
    cv_case.opt.Voltage = t -> t >= 3.59 ? target : error("standalone CV evaluated before opt.time[1]")
    @test_throws "requires both opt.Voltage and opt.cutoff_current_A" JuBat.Solve(cv_case)
    cv_case.opt.cutoff_current_A = cutoff
    cv_case.opt.charge_protocol = cc_cv
    @test_throws "cannot be combined" JuBat.Solve(cv_case)
    cv_case.opt.charge_protocol = nothing
    voltage_at = cv_case.opt.Voltage
    cv_case.opt.Voltage = t -> voltage_at(t) + (t > 3.600001 ? 0.0001 : 0.0)
    @test_throws "opt.Voltage must stay at" JuBat.Solve(cv_case)
    cv_case.opt.Voltage = voltage_at
    hold_only = JuBat.Solve(cv_case; return_final_state=true)
    @test first(hold_only["time [s]"]) ≈ 3.6
    check_hold(hold_only, 1)
    @test hold_only["charge protocol"].switch_time_s === nothing
    @test hold_only["charge protocol"].cc_Ah == 0.0

    cv_case.opt.Voltage = nothing
    cv_case.opt.cutoff_current_A = nothing
    cv_case.opt.charge_protocol = JuBat.Experiment(["Hold at $target V until 4990 mA"])
    check_equivalent(JuBat.Solve(cv_case; return_final_state=true), hold_only)

    standalone_cc = JuBat.Experiment(["Charge at 5 A until $target V"])
    cc_only_case = spme_lumped_cccv_case(; dt, duration_s=5.0, protocol=standalone_cc)
    cc_only_case.opt.Current = _ -> error("string CC read the current waveform")
    text_cc = JuBat.Solve(cc_only_case; return_final_state=true)
    @test text_cc["termination_reason"] == "phase_target_high"
    @test all(==(-5.0), text_cc["cell current [A]"])
    @test text_cc["time [s]"] == times[1:first_cv]
    @test text_cc["cell voltage [V]"][1:end-1] == full["cell voltage [V]"][1:first_cv-1]
    @test text_cc["temperature [K]"] == full["temperature [K]"][1:first_cv]
    cc_summary = text_cc["charge protocol"]
    @test cc_summary.stage === :cc && cc_summary.switch_time_s === nothing
    @test cc_summary.cv_Ah == 0.0 && cc_summary.current_bracket === nothing
    @test cc_summary.cc_Ah == metadata.cc_Ah
    @test cc_summary.voltage_bracket == metadata.voltage_bracket
    @test text_cc["cell voltage [V]"][end] == cc_summary.voltage_bracket.after_V

    cc_only_case.opt.charge_protocol = nothing
    cc_only_case.opt.cutoff_voltage_V = target
    cc_only_case.opt.Current = t -> t > 0.0 ? -5.1 : -5.0
    @test_throws "opt.Current must stay at" JuBat.Solve(cc_only_case)
    cc_only_case.opt.Current = _ -> -5.0
    direct_cc = JuBat.Solve(cc_only_case; return_final_state=true)
    check_equivalent(text_cc, direct_cc)

    cyclic = spme_lumped_cccv_case(; dt, duration_s=5.0, protocol=cc_cv)
    cyclic.opt.Current = _ -> 5.0
    cyclic.opt.cycle = JuBat.CycleOption(n_cycles=1, dt_cycle=dt, save_detailed=true, verbose=false,
        t_discharge=0.15, t_rest1=0.15, t_charge=5.0, t_rest2=0.15)
    result = JuBat.Solve(cyclic)
    @test result.n_cycles == 1 && result.incomplete_cycle === nothing
    cycle = only(result.cycle_results)
    @test all(iszero, cycle.rest1.solve_result["cell current [A]"])
    @test all(iszero, cycle.rest2.solve_result["cell current [A]"])
    @test cycle.charge.t_end == cycle.rest2.t_start
    T_end = only(cycle.charge.final_state.y[cyclic.index["temperature"]]) * cyclic.param.scale.T_ref
    @test cycle.rest2.solve_result["temperature [K]"][1] == T_end
    @test cycle.charge.terminated_by == :current_cutoff
    @test cycle.capacity_charge == cycle.charge.charge_protocol.total_Ah

    cyclic.opt.cycle.charge_first = true
    cyclic.opt.cycle.t_charge = 0.15
    partial = JuBat.Solve(cyclic)
    @test partial.n_cycles == 0 && isempty(partial.soh)
    @test partial.incomplete_cycle.reason === :charge_time_limit
    @test partial.incomplete_cycle.charge.terminated_by == :time
    @test partial.incomplete_cycle.charge.charge_protocol.stage == :cc
    @test partial.incomplete_cycle.charge.duration ≈ 0.15
    @test partial.incomplete_cycle.discharge === nothing && partial.incomplete_cycle.rest1 === nothing

    cyclic.opt.cycle.charge_first = false
    cyclic.opt.cycle.t_charge = 5.0
    cyclic.opt.charge_protocol = nothing
    voltage_times = Float64[]
    cyclic.opt.Voltage = function (t)
        push!(voltage_times, t)
        return target
    end
    cyclic.opt.cutoff_current_A = cutoff
    phase_started = (n, phase, state) -> phase === :charge && empty!(voltage_times)
    direct_cycle = only(JuBat.Solve(cyclic; phase_started).cycle_results)
    @test all(==(5.0), direct_cycle.discharge.solve_result["cell current [A]"])
    @test direct_cycle.charge.t_start > 0 && first(voltage_times) == 0.0
    @test direct_cycle.charge.charge_protocol.stage === :cv
    @test direct_cycle.charge.terminated_by === :current_cutoff

    cyclic.opt.Voltage = nothing
    cyclic.opt.cutoff_current_A = nothing
    cyclic.opt.cutoff_voltage_V = target
    cc_cycle = only(JuBat.Solve(cyclic).cycle_results)
    @test cc_cycle.charge.terminated_by === :voltage
    @test all(==(-5.0), cc_cycle.charge.solve_result["cell current [A]"])
    @test all(==(5.0), cc_cycle.discharge.solve_result["cell current [A]"])
    @test cc_cycle.capacity_charge == cc_cycle.charge.charge_protocol.cc_Ah > 0

    cyclic.opt.cutoff_voltage_V = nothing
    cyclic.opt.charge_protocol = cc_cv
    mktempdir() do directory
        cyclic.opt.cycle.n_cycles = 2
        detailed_cycles = JuBat.Solve(cyclic)
        cyclic.opt.cycle.save_detailed = false
        cyclic.opt.output_fields = (:voltage,)
        cyclic.opt.output_dir = directory
        selected_cycles = JuBat.Solve(cyclic)
        @test selected_cycles.n_cycles == detailed_cycles.n_cycles == 2
        @test selected_cycles.capacity_charge == detailed_cycles.capacity_charge
        @test selected_cycles.capacity_discharge ≈ detailed_cycles.capacity_discharge
        for (compact, detailed) in zip(selected_cycles.cycle_results, detailed_cycles.cycle_results)
            compact_charge, detailed_charge = compact.charge, detailed.charge
            summary = compact_charge.charge_protocol
            @test summary == detailed_charge.charge_protocol
            @test first(detailed_charge.solve_result["cell current [A]"]) == -5.0
            @test compact_charge.t_start < summary.switch_time_s < compact_charge.t_end
            @test summary.voltage_bracket.before_s >= compact_charge.t_start
            @test summary.current_bracket.before_s >= summary.switch_time_s
            @test summary.cc_duration_s + summary.cv_duration_s ≈ compact_charge.duration
            @test summary.cc_Ah ≈ 5.0 * summary.cc_duration_s / 3600 atol=1e-13 rtol=0
            @test summary.cv_Ah > 0.0
            @test summary.cc_Ah + summary.cv_Ah == compact_charge.capacity
            @test compact_charge.terminated_by === :current_cutoff
        end
    end

    cyclic.opt.cycle.n_cycles = 1
    cyclic.opt.output_fields = nothing
    cyclic.opt.charge_protocol = nothing
    cyclic.opt.cutoff_voltage_V = target

    zero_discharge = spme_lumped_cccv_case(; dt, duration_s=5.0, protocol=standalone_cc)
    zero_discharge.opt.cycle = deepcopy(cyclic.opt.cycle)
    stopped_discharge = JuBat.Solve(zero_discharge)
    @test stopped_discharge.n_cycles == 0 && isempty(stopped_discharge.soh)
    @test stopped_discharge.incomplete_cycle.reason === :zero_discharge_capacity
    @test stopped_discharge.incomplete_cycle.discharge.capacity == 0.0
    @test stopped_discharge.incomplete_cycle.charge.capacity > 0.0

    zero_discharge.opt.Current = t -> 0.02 <= t <= 0.13 ? 5.0 : 0.0
    auto_pulse = JuBat.Solve(zero_discharge)
    zero_discharge.opt.outputType = "manual"
    manual_pulse = JuBat.Solve(zero_discharge)
    @test auto_pulse.n_cycles == manual_pulse.n_cycles == 1
    @test only(auto_pulse.capacity_discharge) == only(manual_pulse.capacity_discharge) > 0.0

    cyclic.opt.cycle.charge_first = true
    cyclic.opt.cutoff_voltage_V = before
    no_charge = JuBat.Solve(cyclic)
    @test no_charge.n_cycles == 0 && isempty(no_charge.soh)
    @test no_charge.incomplete_cycle.reason === :zero_charge_capacity
    stopped = no_charge.incomplete_cycle.charge
    @test stopped.terminated_by === :voltage
    @test stopped.duration == 0.0 && stopped.capacity == 0.0
    @test stopped.charge_protocol.switch_time_s === nothing
    @test no_charge.incomplete_cycle.discharge === nothing

    window_param = deepcopy(reference.param_dim)
    window_param.cell.v_h = target
    toward_limit = JuBat.SetCase(window_param, deepcopy(reference.opt))
    @test JuBat.Solve(toward_limit; phase_type=JuBat.PHASE_CHARGE)["termination_reason"] == "phase_target_high"
    @test JuBat.Solve(toward_limit; phase_type=JuBat.PHASE_DISCHARGE)["termination_reason"] == "voltage_cutoff_high"
    @test JuBat.Solve(toward_limit)["termination_reason"] == "voltage_cutoff_high"

    window_param.cell.v_h = before - 1e-4
    outside_at_start = JuBat.SetCase(window_param, deepcopy(reference.opt))
    rejected = JuBat.Solve(outside_at_start; phase_type=JuBat.PHASE_CHARGE)
    @test rejected["termination_reason"] == "voltage_cutoff_high"
    @test rejected["time [s]"] == [0.0]
end

@testset "P2D waveform retains same-state terminal potentials" begin
    param = JuBat.ChooseCell("Jellyroll")
    opt = JuBat.Option(model="P2D", Nn=4, Ns=4, Np=6, Nrn=8, Nrp=8,
        gsorder=2, time=[0.0 0.02], dt=[0.01, 0.01])
    opt.Current = t -> 0.3 + t
    case = JuBat.SetCase(param, opt)
    result = JuBat.Solve(case; return_final_state=true)
    state = result["final_state"]
    t = result["time [s]"][end] / case.param.scale.t0
    _, _, _, endpoint, y_phi = JuBat.CallModel(case, state.y, t; jacobi="update")
    @test result["termination_reason"] == "time_limit"
    @test result["cell current [A]"][end] ≈ opt.Current(result["time [s]"][end])
    @test result["cell voltage [V]"][end] ≈ endpoint["cell voltage"] * case.param.scale.phi atol=1e-7 rtol=0
    @test state.y[end-length(y_phi)+1:end] * case.param.scale.phi ≈ y_phi * case.param.scale.phi atol=1e-7 rtol=0
end
