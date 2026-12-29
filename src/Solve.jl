"""
    Solve(case; output=:full, kwargs...)

Solve one coupled segment when `case.opt.cycle === nothing`. In this mode,
`return_final_state=true` includes a copy of the last accepted state.
Set `opt.charge_protocol` for CC, CV or CC–CV. Standalone CC can also use
`opt.Current` and `opt.cutoff_voltage_V`, and standalone CV can use
`opt.Voltage` and `opt.cutoff_current_A`. Charge results include the duration
and Ah of each stage, the global switch time and the cutoff brackets.
Cycles whose explicit charge reaches the time limit or adds zero charge
return `incomplete_cycle` with the completed phase results.

Distributed-SPMe discharge phases check candidate surface stoichiometry and
locate the lower cutoff using same-state endpoint voltage. Full results report
`"accepted end voltage [V]"` and any `"voltage_cutoff_bracket"`. Set
`voltage_cutoff_tolerance_s` for time-only localization in standalone adaptive
discharge. Detailed histories without that option or a callback retain the
actual integration assembly.
`accepted_step_callback(case, state, assembly; initial)` observes the initial
and each subsequent accepted state. Treat its borrowed inputs as read-only.
`retain_history=false` retains the initial and latest columns in the result.
Online mechanics advances with each accepted interval using its actual duration.
Set `case.opt.output_dir` for bonded or CZM mechanics. By default, each call starts
new mechanical CSV tables with one initial row and consecutive accepted-step numbers.
Set `case.opt.output_fields`, `output_cycles` or `output_snapshots` to select CSV
fields, complete cycles or specific accepted times.

With a configured `CycleOption`, return a `CyclingResult`. The optional
`mechanical_seed` initializes the cycle mechanics. The callbacks
`phase_started(cycle, name, state)` and `phase_completed(cycle, name, result)`
observe each executed phase. Treat the state passed to `phase_started` as
read-only.

`output=:collector_hoop` streams collector hoop stress for one segment.
It accepts `phase_type` and `voltage_cutoff_tolerance_s` and returns the
termination reason, end time in seconds, accepted step count and any requested cutoff bracket.
"""
function Solve(case::Case; output::Symbol=:full, kwargs...)
    output in (:full, :collector_hoop) ||
        throw(ArgumentError("Solve output must be :full or :collector_hoop"))
    case.opt.model == "thermal" &&
        throw(ArgumentError("Use solve_thermal for pure thermal cases."))
    options = case.opt.czm
    validate_czm_arc_force_form(options; active=options.enabled)
    validate_case_separator_options(case.opt)
    validate_electrical_contact_options(case.opt)
    if options.separator_interface === :frictional && !haskey(case.mesh, "czm")
        throw(ArgumentError("frictional separator contact requires a frictional CZM mesh"))
    end
    if output === :collector_hoop
        case.opt.cycle === nothing || throw(ArgumentError("collector hoop output requires a single segment"))
        has_macro_stress_output(case) || throw(ArgumentError(
            "collector hoop output requires online mechanics with bulk stress recovery"))
    end
    if options.enabled || haskey(case.mesh, "czm")
        mesh = case.mesh["czm"]
        check_separator_mesh(mesh, options)
        if options.enabled
            isempty(mesh.cohesive_elements) && throw(ArgumentError(
                "czm.enabled=true requires cohesive interfaces; rebuild with create_czm_mesh(submesh, thermal, opt.czm)"))
        else
            submesh = mesh.czm_submesh
            submesh !== nothing && isempty(mesh.cohesive_elements) && isempty(mesh.contact_pairs) &&
                mesh.node === submesh.mesh_bonded.node && mesh.bulk_element === submesh.mesh_bonded.element ||
                throw(ArgumentError(
                    "czm.enabled=false requires a shared-node mesh; rebuild with create_czm_mesh(submesh, thermal, opt.czm)"))
            case.opt.model == "SPMe" && case.opt.per_element_spme &&
                case.opt.thermalmodel == "distributed2D" && case.opt.thermal_enabled || throw(ArgumentError(
                    "online bonded mechanics requires multi-SPMe and enabled distributed2D thermal"))
            (options.j2_plasticity || options.geo_nonlinear || options.winding_prestress) && throw(ArgumentError(
                "online bonded mechanics requires linear elasticity without geometric nonlinearity or winding prestress"))
            all(x -> isfinite(x) && x > 0, (case.param.scale.E_coat, case.param.scale.σ_czm)) ||
                throw(ArgumentError("online bonded mechanics requires finite positive coating and stress reference scales"))
        end
    end
    output === :collector_hoop && return solve_collector_hoop(case; kwargs...)
    return solve_coupled(case, case.opt.cycle; kwargs...)
end

function solve_collector_hoop(case;
        phase_type::Union{Nothing,PhaseType}=nothing, voltage_cutoff_tolerance_s::Union{Real,Nothing}=nothing,
        kwargs...)
    isempty(kwargs) || throw(ArgumentError("collector hoop output does not accept keywords $(keys(kwargs))"))
    step_inputs = coupled_step_inputs(case, phase_type; voltage_cutoff_tolerance_s)
    phase_origin_s = case.opt.time[1]
    charge = phase_type === nothing || phase_type === PHASE_CHARGE ? SetChargeProtocol(case, phase_origin_s) : nothing
    return with_results(case; output=:collector_hoop) do results
        y0 = ModelInitialisation(case)
        mech = MechState(case.mesh["czm"])
        phase = Symbol(mechanical_phase_name(phase_type))
        begin_results_phase!(results, 1, phase, phase_origin_s, phase_origin_s)
        solve_coupled_steps(case, y0, mech, phase_origin_s, step_inputs,
            nothing; results, cycle=1, phase_name=string(phase), phase_type, full_output=false, charge)
    end
end

function solve_coupled(case::Case, ::Nothing;
        return_final_state::Bool=false, phase_type::Union{Nothing,PhaseType}=nothing,
        variables::Dict{String,Any}=Dict{String,Any}(),
        voltage_cutoff_tolerance_s::Union{Real,Nothing}=nothing, accepted_step_callback=nothing,
        retain_history::Bool=true)
    phase_origin_s = case.opt.time[1]
    charge = phase_type === nothing || phase_type === PHASE_CHARGE ? SetChargeProtocol(case, phase_origin_s) : nothing
    return with_results(case) do results
        step_inputs = coupled_step_inputs(case, phase_type; voltage_cutoff_tolerance_s, accepted_step_callback)
        y0 = copy(ModelInitialisation(case))
        mech = if haskey(case.mesh, "czm")
            MechState(case.mesh["czm"])
        else
            nothing
        end
        phase_name = mechanical_phase_name(phase_type)
        phase = phase_type === PHASE_REST ? :rest1 : Symbol(phase_name)
        begin_results_phase!(results, 1, phase, phase_origin_s, phase_origin_s)
        solve_result = solve_coupled_steps(case, y0, mech, phase_origin_s, step_inputs,
            variables; results, cycle=1, phase_name, phase_type, accepted_step_callback, retain_history,
            last_phase=true, charge)
        if results.mode === :selected
            end_results_phase!(results, nothing)
            end_results_cycle!(results, nothing)
        end
        if return_final_state
            solve_result["final_state"] = deepcopy(variables["accepted"])
        end
        return solve_result
    end
end

function solve_coupled(case::Case, cycle_opt::CycleOption;
        mechanical_seed=nothing, variables::Dict{String,Any}=Dict{String,Any}(),
        phase_started=nothing, phase_completed=nothing)
    charge_protocol = cycle_opt.half_cycle ? nothing : SetChargeProtocol(case, 0.0; cycling=true)
    return with_results(case) do results
        (; n_cycles, half_cycle, charge_first, save_detailed, verbose) = cycle_opt
        if half_cycle
            n_cycles == 1 && !charge_first ||
                throw(ArgumentError("half_cycle requires n_cycles=1 and charge_first=false"))
            all(t -> isfinite(t) && t > 0, (cycle_opt.t_discharge, cycle_opt.t_rest1)) ||
                throw(ArgumentError("half_cycle requires positive finite t_discharge and t_rest1"))
        end
        cycling_result = CyclingResult(n_cycles)
        full_output = results.mode === :legacy || save_detailed || half_cycle || phase_completed !== nothing
        charge = (:charge, PHASE_CHARGE, cycle_opt.t_charge, "充电")
        discharge = (:discharge, PHASE_DISCHARGE, cycle_opt.t_discharge, "放电")
        rest1 = (:rest1, PHASE_REST, cycle_opt.t_rest1, "静置1")
        first_active, second_active = charge_first ? (charge, discharge) : (discharge, charge)
        phases = half_cycle ? (discharge, rest1) :
            (first_active, rest1, second_active, (:rest2, PHASE_REST, cycle_opt.t_rest2, "静置2"))
        last_phase_name = half_cycle ? :rest1 : cycle_opt.t_rest2 > 0 ? :rest2 : second_active[1]

        # 初始化
        if verbose
            println("="^60)
            println("开始充放电循环仿真")
            println("="^60)
            @printf("  循环次数: %d\n", n_cycles)
            @printf("  负极初始浓度 cs0: %.1f mol/m³\n", case.param_dim.NE.cs0)
            @printf("  正极初始浓度 cs0: %.1f mol/m³\n", case.param_dim.PE.cs0)
            if half_cycle
                println("  相位顺序: 放电 → 静置")
                @printf("  放电: %.0fs, 截止 %.2fV\n", cycle_opt.t_discharge, case.param.cell.v_l)
                @printf("  静置: %.0fs\n", cycle_opt.t_rest1)
            else
                println("  循环顺序: ", first_active[4], " → 静置 → ", second_active[4], " → 静置")
                @printf("  放电: %.0fs, 截止 %.2fV\n", cycle_opt.t_discharge, case.param.cell.v_l)
                if charge_protocol === nothing
                    @printf("  充电: %.0fs, 截止 %.2fV\n", cycle_opt.t_charge, case.param.cell.v_h)
                elseif charge_protocol.cutoff_current_A === nothing
                    @printf("  CC: %.0fs, 截止 %.2fV\n", cycle_opt.t_charge, charge_protocol.voltage_V)
                else
                    mode = charge_protocol.cc_current_A === nothing ? "CV" : "CC/CV"
                    @printf("  %s: %.0fs, %.2fV, 截止 %.6gA\n",
                        mode, cycle_opt.t_charge, charge_protocol.voltage_V, charge_protocol.cutoff_current_A)
                end
                @printf("  静置: %.0fs + %.0fs\n", cycle_opt.t_rest1, cycle_opt.t_rest2)
            end
        end

        y0 = copy(ModelInitialisation(case))
        mech = if mechanical_seed !== nothing
            deepcopy(mechanical_seed)
        elseif haskey(case.mesh, "czm")
            MechState(case.mesh["czm"])
        else
            nothing
        end
        uses_bonded_mechanics(case) && check_bonded_seed(case, mech)
        current_state = (; y=y0, mech, t_global=0.0)
        variables["accepted"] = current_state

        # SOH监控参数
        soh_threshold = case.opt.czm.soh_threshold
        initial_capacity = 0.0  # 初始放电容量（第一个循环结束后设置）
        soh_terminated = false  # SOH终止标志

        for cycle in 1:n_cycles
            cycle_origin_s = current_state.t_global
            if verbose
                println("\n" * "-"^40)
                @printf("循环 %d/%d\n", cycle, n_cycles)
                println("-"^40)
            end

            cycle_result = CycleResult(
                cycle,
                PhaseResult(), nothing, PhaseResult(), nothing,
                0.0, 0.0, 0.0,
                0.0, 0.0, 0,
                0.0
            )

            for (name, phase_type, duration, label) in phases
                is_rest = phase_type == PHASE_REST
                if is_rest && !(duration > 0)
                    verbose && println("  [", label, "] 跳过 (t=0，无扩散)")
                    continue
                end

                if verbose
                    print("  [", label, "] ")
                    is_rest && print("状态继承+锂扩散 ")
                end
                phase_started === nothing || phase_started(cycle, name, current_state)
                configured_current = case.opt.Current
                configured_dt = case.opt.dt
                configured_time = case.opt.time
                phase_result = PhaseResult()
                phase_charge = phase_type === PHASE_CHARGE ? charge_protocol : nothing
                measure_discharge = phase_type === PHASE_DISCHARGE && charge_protocol !== nothing
                try
                    if phase_type === PHASE_CHARGE && phase_charge === nothing
                        case.opt.Current = t -> -configured_current(t)
                    elseif phase_type === PHASE_REST
                        case.opt.Current = t -> 0.0
                    end
                    case.opt.dt = cycle_opt.dt_cycle
                    case.opt.time = [0.0 duration]
                    phase_result.phase_type = phase_type
                    phase_result.t_start = current_state.t_global

                    mech = current_state.mech
                    D_max_init = case.opt.czm.enabled ? maximum(s.D for s in mech.damage_states) : 0.0
                    D_mean_init = case.opt.czm.enabled ? mean(s.D for s in mech.damage_states) : 0.0

                    step_inputs = coupled_step_inputs(case, phase_type)
                    y0 = copy(current_state.y)
                    mech = deepcopy(mech)
                    y0 isa Vector{Float64} || throw(ArgumentError("restored chemistry must be a Float64 vector"))
                    if haskey(case.mesh, "czm")
                        mech === nothing && throw(ArgumentError("CZM topology requires mechanics"))
                    else
                        mech === nothing || throw(ArgumentError("mechanics requires CZM topology"))
                    end
                    begin_results_phase!(results, cycle, name, current_state.t_global, cycle_origin_s)
                    solve_result = solve_coupled_steps(case, y0, mech, current_state.t_global, step_inputs,
                        variables; results, cycle, phase_name=string(name), phase_type, full_output,
                        last_phase=name === last_phase_name, charge=phase_charge, measure_discharge)

                    reason = full_output ? solve_result["termination_reason"] : solve_result.termination_reason
                    valid_reasons = if phase_charge === nothing
                        ("time_limit", "phase_target_low", "phase_target_high")
                    elseif phase_charge.cutoff_current_A === nothing
                        ("time_limit", "phase_target_high")
                    else
                        ("time_limit", "current_cutoff")
                    end
                    reason in valid_reasons ||
                        error("$(phase_type) stopped with $(reason); refusing to continue cycling")

                    phase_result.final_state = full_output ? deepcopy(variables["accepted"]) : variables["accepted"]
                    if full_output
                        PostProcessPhase!(phase_result, case, solve_result, current_state, D_max_init, D_mean_init;
                            charge_protocol_active=phase_charge !== nothing, measure_discharge)
                        solve_result["final_state"] = phase_result.final_state
                        phase_result.solve_result = solve_result
                    else
                        apply_phase_statistics!(phase_result, solve_result, D_max_init, D_mean_init)
                    end
                    end_results_phase!(results, phase_csv_summary(cycle, name, phase_result))
                finally
                    case.opt.Current = configured_current
                    case.opt.dt = configured_dt
                    case.opt.time = configured_time
                end

                setproperty!(cycle_result, name, phase_result)
                current_state = phase_result.final_state
                charge_incomplete = phase_charge !== nothing &&
                    (phase_result.terminated_by === :time || iszero(phase_result.capacity))
                if !full_output && !charge_incomplete
                    phase_result.final_state = nothing
                end
                phase_completed === nothing || phase_completed(cycle, name, phase_result)

                if verbose
                    if is_rest
                        @printf("%.1fs, T_max=%.2fK\n", phase_result.duration, phase_result.T_max)
                    else
                        @printf("%.1fs, %s→%s, %.3fAh (%s)\n",
                                phase_result.duration, phase_voltage_label(phase_result.V_start),
                                phase_voltage_label(phase_result.V_end), phase_result.capacity,
                                phase_result.terminated_by)
                    end
                end
                if charge_incomplete
                    reason = phase_result.terminated_by === :time ? :charge_time_limit : :zero_charge_capacity
                    cycling_result.incomplete_cycle = incomplete_charge_cycle(cycle_result, current_state, reason)
                    end_results_cycle!(results, nothing)
                    break
                end
            end

            cycling_result.incomplete_cycle === nothing || break
            if half_cycle
                cycling_result.half_cycle = (discharge=cycle_result.discharge, rest1=cycle_result.rest1)
                end_results_cycle!(results, nothing)
                break
            end
            if charge_protocol !== nothing && iszero(cycle_result.discharge.capacity)
                cycling_result.incomplete_cycle = incomplete_charge_cycle(cycle_result, current_state, :zero_discharge_capacity)
                end_results_cycle!(results, nothing)
                break
            end

            # ============ 循环汇总与后处理 ============
            PostProcessCycle!(cycle_result, current_state.mech)
            append_cycle_result!(cycling_result, cycle, cycle_result; save_detailed=save_detailed)
            initial_capacity, current_soh = update_soh_and_capacity!(cycling_result, cycle, cycle_result, initial_capacity)
            end_results_cycle!(results, (; cycle, t_start_s=cycle_origin_s, t_end_s=current_state.t_global,
                capacity_charge_Ah=cycle_result.capacity_charge, capacity_discharge_Ah=cycle_result.capacity_discharge,
                coulombic_efficiency_percent=cycle_result.coulombic_efficiency,
                D_max=cycle_result.D_max_end, D_mean=cycle_result.D_mean_end, n_fractured=cycle_result.n_fractured,
                T_max_K=cycle_result.T_max, soh=current_soh))

            if verbose
                print_cycle_summary(cycle, cycle_result, current_soh)
            end

            should_stop, soh_hit = check_cycle_termination(cycle, cycle_result, current_state.mech, current_soh, soh_threshold; verbose=verbose)
            if soh_hit
                soh_terminated = true
                cycling_result.soh_terminated = true
            end
            if should_stop
                break
            end
        end

        cycling_result.final_mech = deepcopy(current_state.mech)
        if verbose && !half_cycle
            print_cycling_summary(cycling_result, initial_capacity, soh_terminated)
        end

        return cycling_result
    end
end

const DISCHARGE_CUTOFF_TOL_S = 1e-3
const DISCHARGE_CUTOFF_TOL_V = 1e-5

function is_distributed_discharge(case, phase_type)
    return phase_type === PHASE_DISCHARGE && case.opt.model == "SPMe" &&
        case.opt.per_element_spme && case.opt.thermalmodel == "distributed2D"
end

function coupled_step_inputs(case::Case, phase_type; voltage_cutoff_tolerance_s=nothing, accepted_step_callback=nothing)
    explicit_cutoff = voltage_cutoff_tolerance_s !== nothing
    if explicit_cutoff || accepted_step_callback !== nothing
        case.opt.model == "SPMe" && case.opt.per_element_spme && case.opt.thermalmodel == "distributed2D" ||
            throw(ArgumentError("accepted-step output requires distributed SPMe"))
    end
    if explicit_cutoff
        phase_type === PHASE_DISCHARGE && case.opt.dtType == "auto" ||
            throw(ArgumentError("voltage cutoff localization requires adaptive discharge"))
    end
    # Normalize the physical input window once; never overwrite param.
    v_l, v_h = case.param.cell.v_l / case.param.scale.phi, case.param.cell.v_h / case.param.scale.phi
    isfinite(v_l) && isfinite(v_h) && v_l < v_h ||
        throw(ArgumentError("invalid param.cell.v_l/v_h voltage window"))
    # Electrochemical time still scaled by t0
    dt_min = case.opt.dt[1] / case.param.scale.t0
    dt_max = case.opt.dt[2] / case.param.scale.t0
    RunTime = case.opt.time / case.param.scale.t0
    t_end = RunTime[end]
    cutoff_dt = if explicit_cutoff || is_distributed_discharge(case, phase_type)
        tolerance_s = explicit_cutoff ? Float64(voltage_cutoff_tolerance_s) : DISCHARGE_CUTOFF_TOL_S
        tolerance = tolerance_s / case.param.scale.t0
        isfinite(tolerance) && 0 < tolerance / 2 && t_end + tolerance / 2 > t_end ||
            throw(ArgumentError("voltage cutoff tolerance must permit a positive half step at the phase end"))
        tolerance
    else
        nothing
    end

    return (; v_l, v_h, dt_min, dt_max, RunTime, cutoff_dt, explicit_cutoff)
end

function solve_coupled_steps(case, y0, mech, phase_origin_s, step_inputs,
        variables; results, cycle, phase_name, phase_type,
        accepted_step_callback=nothing, retain_history=true, full_output=true, last_phase=false,
        charge=nothing, measure_discharge=false)
    mechanical_csv = results.mechanical_csv
    callback_mechanics = accepted_step_callback !== nothing && mech !== nothing
    callback_columns = if callback_mechanics && mechanical_csv === nothing
        (steps=mechanical_csv_columns(case.opt.czm).steps,)
    else
        nothing
    end
    selected_output = results.mode === :selected
    summarize_phase = selected_output && !full_output
    full_stress_output = full_output || results_need_bulk_stress(results)
    max_step_s = max(step_inputs.dt_min, step_inputs.dt_max, 1e-8) * case.param.scale.t0
    (; v_l, v_h, dt_min, dt_max, RunTime, cutoff_dt, explicit_cutoff) = step_inputs
    t0, t_end = RunTime[1], RunTime[end]
    locate_cutoff = cutoff_dt !== nothing
    default_cutoff = locate_cutoff && !explicit_cutoff
    same_state_output = explicit_cutoff || accepted_step_callback !== nothing
    time_scale = case.param.scale.t0
    ordinary_p2d = charge === nothing && case.opt.model == "P2D"
    if charge !== nothing
        isfinite(dt_max) && 0 < dt_min <= dt_max ||
            throw(ArgumentError("charging time steps must be finite, positive and ordered"))
        length(RunTime) >= 2 && all(isfinite, RunTime) && all(>(0), diff(vec(RunTime))) ||
            throw(ArgumentError("charging times must be finite and strictly increasing"))
    end

    # 判断是否启用多SPMe模式：与 CallModel 保持一致，由 per_element_spme 控制
    multi_spme_enabled = case.opt.per_element_spme
    compact_history = retain_history && multi_spme_enabled && case.opt.model == "SPMe" && case.opt.dtType == "auto"

    all(isfinite,y0) || throw(ArgumentError("restored chemistry is non-finite"))
    isfinite(phase_origin_s) || throw(ArgumentError("non-finite restored global time"))
    mech === nothing || require_mechanical_load_history(mech)
    if case.opt.solveType == "Crank-Nicolson"
        theta = 0.5
    elseif case.opt.solveType == "forward"
        theta = 0
    elseif case.opt.solveType == "backward"
        theta = 1
    else
        error( "Error: $(case.opt.solveType) difference scheme has not been implemented!\n ")
    end

    dt = dt_min
    history = if full_output
        history_step = compact_history ? dt_max : dt_min
        num_estimated = retain_history ? round(Int64, (t_end - t0)/history_step * 1.5) : 0
        max_steps = multi_spme_enabled ? 50000 : 100000
        num = min(num_estimated+2, max_steps) # initial column and real BE interval
        if num_estimated > max_steps
            @warn "预期时间步数 $(num_estimated) 超过最大限制 $(max_steps)，将使用动态扩展策略"
            if !compact_history
                @warn "这可能导致性能下降。建议增大时间步长 dt_min = $(dt*case.param.scale.t0) 秒"
            end
        end
        StandardVariables(case, num)
    else
        nothing
    end
    czm_active = case.opt.czm.enabled
    bonded_active = uses_bonded_mechanics(case)
    bonded_boundary = bonded_active ? bonded_mechanical_boundary(case) : nothing
    czm_workspace = if czm_active
        plane_assumption = case.opt.czm.plane_assumption
        check_mechanical_plane_history(mech, plane_assumption)
        check_mechanical_plastic_history(mech, case.opt.czm)
        CZMWorkspace(case.mesh["czm"], case.param; plane_assumption)
    else
        nothing
    end

    t = t0
    vt = 2
    v = 1
    n_steps = 0
    timing_totals = full_output ?
        Dict{String,Float64}("spme" => 0.0, "branch" => 0.0, "thermal" => 0.0, "czm" => 0.0) : nothing
    timing_call_count = 0
    function accumulate_callmodel_timing!(totals::Dict{String,Float64}, vars::Dict{String, Union{Array{Float64},Float64}})
        totals["spme"] += get(vars, "timing spme solve [s]", 0.0)
        totals["branch"] += get(vars, "timing branch solver [s]", 0.0)
        totals["thermal"] += get(vars, "timing thermal distributed [s]", 0.0)
        totals["czm"] += get(vars, "timing czm model [s]", 0.0)
        return nothing
    end

    if locate_cutoff
        violation = discharge_surface_violation(case, y0)
        violation === nothing || throw(DomainError(violation,
            "invalid discharge phase origin at $phase_origin_s s: surface stoichiometry must be in (0, 1)"))
    end
    stage = if charge !== nothing
        charge.cc_current_A === nothing ? :cv : :cc
    end
    M_old, K_old, F_old, step_variables, y_phi = assemble_phase(case, y0, t, mech, charge, stage;
        collect_output=full_output, output_fields=results_assembly_fields(results))
    if full_output
        timing_call_count += 1
        accumulate_callmodel_timing!(timing_totals, step_variables)
    end
    V_cell_init = step_variables["cell voltage"]
    V_cell_init_valid = require_terminal_voltage(case, step_variables)
    termination_reason = "time_limit"
    if V_cell_init_valid && explicit_cutoff && V_cell_init <= v_l
        termination_reason = "voltage_cutoff_low"
    elseif charge === nothing && phase_type !== nothing && V_cell_init_valid
        # An inadmissible phase origin has not traversed its operating window.
        termination_reason = phase_voltage_reason(V_cell_init, V_cell_init, v_l, v_h, nothing)
    end
    charge_state = nothing
    if charge !== nothing
        V_cell_init_valid || error("charge control requires a defined terminal voltage")
        switch_time_s = nothing
        if stage === :cc
            voltage_V = V_cell_init * case.param.scale.phi
            v_l <= V_cell_init <= v_h ||
                throw(DomainError(voltage_V, "initial charging voltage is outside the cell window"))
            if voltage_V >= charge.voltage_V
                if charge.cutoff_current_A === nothing
                    termination_reason = "phase_target_high"
                else
                    switch_time_s = phase_origin_s
                    stage = :cv
                    M_old, K_old, F_old, step_variables, y_phi = assemble_phase(case, y0, t, mech, charge, stage;
                        collect_output=full_output, output_fields=results_assembly_fields(results))
                    if full_output
                        timing_call_count += 1
                        accumulate_callmodel_timing!(timing_totals, step_variables)
                    end
                    V_cell_init_valid = require_terminal_voltage(case, step_variables)
                    V_cell_init_valid || error("charge control requires a defined terminal voltage")
                    V_cell_init = step_variables["cell voltage"]
                end
            end
        end
        current_A = GetCellCurrent(case, step_variables)
        if stage === :cv && CVStartAtCutoff(current_A, charge.cutoff_current_A)
            termination_reason = "current_cutoff"
        end
        charge_state = ChargeState(; stage, start_time_s=phase_origin_s, switch_time_s,
            left_operator_A=current_A, accepted_current_A=current_A)
    end
    set_algebraic_potentials!(y0, y_phi)
    left_contact_damage = if case.opt.czm.contact_resistance_enabled
        copy_assembly_contact_damage(step_variables)
    else
        nothing
    end
    # 相位起点的装配诊断积分；不继承或重建物理checkpoint历史。
    if full_output && multi_spme_enabled
        left_sources = copy_assembly_sources(step_variables)
        ne = length(left_sources.I_branch)
        phase_budget = (Q_branch=zeros(ne), E_collector=zeros(ne), E_contact=zeros(ne))
    else
        left_sources = nothing
        phase_budget = nothing
    end
    # 打印初始信息
    if full_output
        if V_cell_init_valid
            println("\n[Solve] 初始化完成: V*=$V_cell_init, t_end=$(t_end * case.param.scale.t0)")
        else
            println("\n[Solve] 初始化完成: 端电压未定义（全电子断路、零总流）, t_end=$(t_end * case.param.scale.t0)")
        end
    end

    terminal_initial = t0 == t_end || termination_reason != "time_limit"
    cycle_terminal_initial = terminal_initial && (last_phase || charge_state !== nothing)
    sample_initial = results_step_needed(results, 0, 0.0; next_dt_s=max_step_s,
        initial=true, terminal=terminal_initial, cycle_terminal=cycle_terminal_initial)
    macro_stress_active = has_macro_stress_output(case)
    # Recover stress at the phase origin only when an earlier mechanical solution exists.
    initial_macro_stress = if macro_stress_active && mech.mechanics_initialized &&
            (full_output || (sample_initial && (full_stress_output || results.collector_elements !== nothing)))
        compute_macro_stress(case.mesh["czm"], case.param, mech;
            plasticity=case.opt.czm.j2_plasticity,
            collector_elements=full_stress_output ? nothing : results.collector_elements)
    else
        nothing
    end
    discharge_Ah = 0.0
    discharge_left_A = measure_discharge ? GetCellCurrent(case, step_variables) : nothing
    phase_statistics = summarize_phase ? phase_step_statistics(case, y0, step_variables, t0) : nothing
    if summarize_phase
        V_start = V_cell_init * case.param.scale.phi
        capacity = 0.0
        T_max = phase_statistics.T_max
    end

    vc = 1:size(M_old,1)
    # The BE startup changes physical chemistry/temperature, so it is a real
    # first interval. Keep the original state/history at the actual start.
    dt_init = min(1e-8,RunTime[vt]-t0,t_end-t0)
    locate_cutoff && (dt_init = min(dt_init, cutoff_dt / 2))
    dt_init = min(t0+dt_init,RunTime[vt],t_end)-t0
    initial_trial = if !terminal_initial && dt_init > 0.0
        initial_be_state(y0[vc], y_phi, M_old, K_old, F_old, dt_init)
    else
        nothing
    end
    if full_output && initial_macro_stress !== nothing
        write_macro_stress!(step_variables, 1, initial_macro_stress)
        bonded_active && write_bonded_displacement!(step_variables, mech)
    end
    accepted = (; y=full_output ? copy(y0) : y0, mech, t_global=phase_origin_s)
    initial_csv = if callback_mechanics || (mechanical_csv !== nothing && mechanical_csv.next_step == 0)
        prepare_mechanical_csv_step(case, mech, initial_macro_stress; cycle=cycle,
            phase=phase_name, step=0, time_s=phase_origin_s, phase_time_s=0.0,
            mechanical_dt_s=0.0, workspace=czm_workspace, requested_columns=callback_columns)
    else
        nothing
    end
    if full_output
        Variable_update!(history,step_variables,v;debug_coupling=case.opt.debug_coupling,geometric_growth=compact_history)
        variables["history"]=history
    end
    if sample_initial
        prepared = prepare_results_step(results, case, 0, phase_origin_s, 0.0, accepted,
            step_variables, initial_macro_stress; mechanical_dt_s=0.0, workspace=czm_workspace,
            initial=true, terminal=terminal_initial, cycle_terminal=cycle_terminal_initial,
            next_dt_s=max_step_s)
        publish_results_step!(results, prepared)
    end
    if variables !== nothing
        czm_workspace===nothing || (variables["czm_workspace"]=czm_workspace)
        variables["accepted"]=accepted
    end
    mechanical_csv === nothing || initial_csv === nothing ||
        publish_mechanical_csv_step!(mechanical_csv, initial_csv.tables)
    if accepted_step_callback !== nothing
        step_variables["thermal2D transferred charge"] = phase_budget.Q_branch
        step_variables["thermal2D collector dissipated energy"] = phase_budget.E_collector
        step_variables["thermal2D contact dissipated energy"] = phase_budget.E_contact
        add_step_callback_diagnostics!(step_variables, step_variables, case, initial_csv)
        accepted_step_callback(case, accepted, step_variables; initial=true)
    end
    first_step=true
    if case.opt.jacobi == "constant"
        RecordMatrix!(case, M_old, K_old)    # record system matrix information
    end

    full_output && print("start to solve the problem \n")

    cutoff_bracket = nothing
    refining_cutoff = false
    V_cell_accepted = V_cell_init
    accepted_discharge_current = default_cutoff ? step_variables["cell current"] : nothing
    no_stress_elements = Int[]

    # run the model
    cn_factor = nothing
    while t < t_end && termination_reason == "time_limit"
        # 电化学步
        y_old=accepted.y
        t_start=t
        t_candidate=min(t+(first_step ? dt_init : dt),RunTime[vt],t_end)
        dt_used=t_candidate-t_start
        phase_time_s = (t_candidate - t0) * time_scale
        time_s = phase_origin_s + phase_time_s
        if locate_cutoff && !(dt_used > 0 && time_s > accepted.t_global)
            error("discharge time step cannot advance past $(accepted.t_global) s")
        end
        t_eval=first_step ? t_start : t_candidate
        theta_used=first_step ? 1.0 : theta
        stage = charge_state === nothing ? nothing : charge_state.stage
        if case.opt.czm.contact_resistance_enabled && theta_used != 1.0
            contact_now = map_czm_damage_to_thermal(case.mesh["czm"], accepted.mech.damage_states,
                size(case.mesh["thermal2D"].element, 1), case.param)
            if contact_now.Dp != left_contact_damage.Dp || contact_now.Dn != left_contact_damage.Dn
                # 只刷新派生左装配，不发布为新的历史列，也不改旧接受物理状态。
                _, K_left, F_left, vars_left, _ = assemble_phase(case, accepted.y, t_start, accepted.mech, charge, stage;
                    collect_output=full_output)
                require_terminal_voltage(case, vars_left)
                K_old, F_old, left_contact_damage = K_left, F_left, copy_assembly_contact_damage(vars_left)
                if charge_state !== nothing
                    charge_state.left_operator_A = GetCellCurrent(case, vars_left)
                end
                if full_output
                    left_sources = copy_assembly_sources(vars_left)
                    timing_call_count += 1
                    accumulate_callmodel_timing!(timing_totals, vars_left)
                end
            end
        end
        y_new = if first_step
            K_new, F_new = K_old, F_old
            initial_trial
        else
            M_new, K_new, F_new, step_variables, y_phi = assemble_phase(case, y_old, t_eval, accepted.mech, charge, stage;
                collect_output=full_output, output_fields=results_assembly_fields(results))
            if full_output
                timing_call_count += 1
                accumulate_callmodel_timing!(timing_totals, step_variables)
            end
            Mt = M_new - theta_used * K_new * dt_used
            Kt = (1 - theta_used) * K_old * dt_used + M_new
            Ft = theta_used * F_new * dt_used + (1 - theta_used) * F_old * dt_used
            A = convert(SparseMatrixCSC{Float64,Int}, Mt)
            rhs = Kt * y_old[vc] + Ft
            y_c = if multi_spme_enabled
                solution, cn_factor = solve_coupled_theta_system(A, rhs, cn_factor)
                solution
            else
                A \ rhs
            end
            vcat(y_c, y_phi)
        end
        all(isfinite,y_new) || error("non-finite numerical state")
        if locate_cutoff
            violation = discharge_surface_violation(case, y_new)
            if violation !== nothing
                half_step = discharge_half_step(t_start, t_candidate, t0, time_scale, phase_origin_s, accepted.t_global)
                half_step === nothing && throw(DomainError(violation,
                    "cannot reduce discharge step from $(accepted.t_global) to $time_s s: surface stoichiometry must be in (0, 1)"))
                refining_cutoff = true
                if first_step
                    dt_init = half_step
                    initial_trial = initial_be_state(y0[vc], y_phi, M_old, K_old, F_old, dt_init)
                else
                    dt = half_step
                end
                continue
            end
        end
        V_cell_assembled_valid = require_terminal_voltage(case, step_variables)

        # multi-SPMe：求解后提取温度自由度，用于记录/后处理
        if full_output && multi_spme_enabled
            T_nodes = get_thermal_dofs(y_new, case)
            step_variables["thermal2D temperature at nodes"] = T_nodes
        end
        error_y = ErrorEstimation(case, y_old, y_new, dt_min/dt_used)
        # Preserve reduced steps near the lower voltage cutoff.
        near_cutoff = locate_cutoff && (refining_cutoff ||
            (V_cell_accepted - v_l) * case.param.scale.phi < 0.05)
        if !first_step && error_y > 2 * case.opt.dtThreshold && case.opt.dtType == "auto" && t_candidate >= t_start + dt_min * 4
            # reduce dt to dt/2 and recaculate y_new
            dt = dt_used/2
        else
            V_cell_assembled=step_variables["cell voltage"]
            candidate_reason = if charge_state === nothing && !ordinary_p2d && V_cell_assembled_valid && !locate_cutoff
                phase_voltage_reason(V_cell_assembled, V_cell_accepted, v_l, v_h, phase_type)
            else
                "time_limit"
            end
            # Keep the right-end mechanical trial separate until cutoff refinement accepts it.
            candidate_mech=accepted.mech
            candidate_stress=nothing
            czm_result=nothing
            mechanical_dt_s = dt_used * time_scale
            if czm_active
                candidate_mech=deepcopy(accepted.mech)
                t_czm_ns = time_ns()
                try
                    czm_result = update_czm_damage!(case, candidate_mech, y_new;
                        dt_seconds=mechanical_dt_s,
                        sample_time_seconds=time_s,
                        czm_workspace, report_coupling=full_output)
                finally
                    full_output && (timing_totals["czm"] += (time_ns() - t_czm_ns) * 1e-9)
                end
            elseif bonded_active
                candidate_mech, candidate_stress = solve_bonded_step(case, y_new, bonded_boundary;
                    dt_seconds=mechanical_dt_s, sample_time_seconds=time_s,
                    collector_elements=full_output ? nothing : no_stress_elements)
            end

            output_variables = step_variables
            endpoint_variables = if charge_state !== nothing || ordinary_p2d || (same_state_output && full_output)
                _, _, _, output_variables, endpoint_phi = assemble_phase(case, y_new, t_candidate, candidate_mech, charge, stage;
                    collect_output=full_output)
                if full_output
                    timing_call_count += 1
                    accumulate_callmodel_timing!(timing_totals, output_variables)
                end
                output_variables
            elseif locate_cutoff || same_state_output
                sample_multispme_endpoint(case, y_new, t_candidate, candidate_mech)
            else
                step_variables
            end
            V_cell_right = endpoint_variables["cell voltage"]
            V_cell_right_valid = endpoint_variables === step_variables ?
                V_cell_assembled_valid : require_terminal_voltage(case, endpoint_variables)

            charge_event = :none
            if charge_state !== nothing
                V_cell_right_valid || error("charge control requires a defined terminal voltage")
                endpoint_current_A = GetCellCurrent(case, output_variables)
                right_operator_A = GetCellCurrent(case, step_variables)
                voltage_scale = case.param.scale.phi
                previous = (time_s=accepted.t_global, voltage_V=V_cell_accepted * voltage_scale)
                endpoint = (time_s=time_s, voltage_V=V_cell_right * voltage_scale, current_A=endpoint_current_A)
                connectivity_changed = case.opt.czm.contact_resistance_enabled &&
                    step_variables["thermal2D active_mask"] != output_variables["thermal2D active_mask"]
                time_s > accepted.t_global || error("charging time step cannot advance global time")
                charge_event, event_bracket = ChargeEvent(charge, charge_state, previous, endpoint, mechanical_dt_s,
                    connectivity_changed)
                if charge_event === :retry
                    half_step = t_start + dt_used / 2 - t_start
                    0 < half_step < dt_used || error("cannot resolve charging event at time $time_s s")
                    if first_step
                        dt_init = half_step
                        initial_trial = initial_be_state(y0[vc], y_phi, M_old, K_old, F_old, dt_init)
                    else
                        dt = half_step
                    end
                    continue
                end

                # A continuous event at the window edge can overshoot by the localization tolerance.
                if stage === :cc
                    upper_tol = charge.voltage_V == case.param_dim.cell.v_h && !connectivity_changed ?
                        CHARGE_VOLTAGE_TOL_V / voltage_scale : 0.0
                    v_l <= V_cell_right <= v_h + upper_tol ||
                        throw(DomainError(endpoint.voltage_V, "charging endpoint is outside the cell window"))
                elseif endpoint_current_A > 0
                    throw(DomainError(endpoint_current_A, "holding the charging voltage would require discharge"))
                end

                set_algebraic_potentials!(y_new, endpoint_phi)
                if charge_event === :switch
                    # The accepted interval used CC; the next left operator starts at CV.
                    _, K_new, F_new, output_variables, cv_phi = assemble_phase(case, y_new, t_candidate, candidate_mech, charge, :cv;
                        collect_output=full_output)
                    if full_output
                        timing_call_count += 1
                        accumulate_callmodel_timing!(timing_totals, output_variables)
                    end
                    require_terminal_voltage(case, output_variables) || error("charge control requires a defined terminal voltage")
                    V_cell_right = output_variables["cell voltage"]
                    endpoint_current_A = GetCellCurrent(case, output_variables)
                    set_algebraic_potentials!(y_new, cv_phi)
                    if CVStartAtCutoff(endpoint_current_A, charge.cutoff_current_A)
                        candidate_reason = "current_cutoff"
                    end
                elseif charge_event === :voltage_cutoff
                    candidate_reason = "phase_target_high"
                elseif charge_event === :cutoff
                    candidate_reason = "current_cutoff"
                end
                step_charge_Ah = ChargeIncrementAh(charge_state, right_operator_A, theta_used, mechanical_dt_s)
            elseif ordinary_p2d
                set_algebraic_potentials!(y_new, endpoint_phi)
                candidate_reason = phase_voltage_reason(V_cell_right, V_cell_accepted, v_l, v_h, phase_type)
            elseif locate_cutoff && V_cell_right_valid
                if V_cell_right <= v_l
                    voltage_scale = case.param.scale.phi
                    # With changed input current or connectivity, voltage can jump across
                    # the target. Apply the voltage tolerance to fixed-current, connected brackets.
                    voltage_refinement = default_cutoff &&
                        (v_l - V_cell_right) * voltage_scale > DISCHARGE_CUTOFF_TOL_V &&
                        endpoint_variables["cell current"] == accepted_discharge_current &&
                        (!case.opt.czm.contact_resistance_enabled ||
                            step_variables["thermal2D active_mask"] == endpoint_variables["thermal2D active_mask"])
                    if mechanical_dt_s > cutoff_dt * time_scale ||
                            time_s - accepted.t_global > cutoff_dt * time_scale || voltage_refinement
                        half_step = discharge_half_step(t_start, t_candidate, t0, time_scale, phase_origin_s, accepted.t_global)
                        half_step === nothing && error(
                            "cannot resolve discharge voltage cutoff at $time_s s (terminal voltage $(V_cell_right * voltage_scale) V)")
                        refining_cutoff = true
                        if first_step
                            dt_init = half_step
                            initial_trial = initial_be_state(y0[vc], y_phi, M_old, K_old, F_old, dt_init)
                        else
                            dt = half_step
                        end
                        continue
                    end
                    if V_cell_accepted >= v_l
                        cutoff_bracket = (before_s=accepted.t_global, before_V=V_cell_accepted * voltage_scale,
                            after_s=time_s, after_V=V_cell_right * voltage_scale)
                    end
                    candidate_reason = explicit_cutoff ? "voltage_cutoff_low" :
                        phase_voltage_reason(V_cell_right, V_cell_accepted, v_l, v_h, phase_type)
                elseif V_cell_right > v_h
                    candidate_reason = "voltage_cutoff_high"
                end
            end

            terminal = t_candidate == t_end || candidate_reason != "time_limit"
            charge_incomplete = charge_state !== nothing && (candidate_reason == "time_limit" ||
                iszero(charge_state.cc_Ah + charge_state.cv_Ah + step_charge_Ah))
            cycle_terminal = terminal && (last_phase || charge_incomplete)
            sample_step = results_step_needed(results, n_steps+1, phase_time_s; next_dt_s=max_step_s,
                terminal, cycle_terminal)
            if macro_stress_active && ((full_output && czm_active) ||
                    (sample_step && !full_output && (full_stress_output || results.collector_elements !== nothing)))
                stress = compute_macro_stress(case.mesh["czm"], case.param, candidate_mech;
                    plasticity=case.opt.czm.j2_plasticity,
                    collector_elements=full_stress_output ? nothing : results.collector_elements)
                candidate_stress = bonded_active ? (; candidate_stress..., stress...) : stress
            end

            prepared_csv = nothing
            if mechanical_csv !== nothing || callback_mechanics
                csv_step = mechanical_csv === nothing ? n_steps+1 : mechanical_csv.next_step
                prepared_csv = prepare_mechanical_csv_step(case, candidate_mech, candidate_stress;
                    cycle=cycle, phase=phase_name, step=csv_step, time_s,
                    phase_time_s, mechanical_dt_s, workspace=czm_workspace, result=czm_result,
                    requested_columns=callback_columns)
            end
            if full_output && czm_active
                # Report mechanics at the accepted right end. The operator
                # quantities below still come from their actual assembly.
                record_czm_output!(output_variables, czm_result, candidate_mech.damage_states)
                δ_max_n_vals = [s.δ_max_n for s in candidate_mech.damage_states]
                output_variables["czm δ_max_n"] = [maximum(δ_max_n_vals)]
                output_variables["czm δ_mean_n"] = [mean(δ_max_n_vals)]
            end

            full_output && (output_variables["time"]=t_candidate)
            record_point = !retain_history || case.opt.outputType == "auto" || t_candidate == RunTime[vt] ||
                terminal || charge_event === :switch
            record_history = full_output && record_point
            if record_history
                candidate_stress===nothing || write_macro_stress!(output_variables,1,candidate_stress)
                bonded_active && write_bonded_displacement!(output_variables, candidate_mech)
            end
            if t_candidate==RunTime[vt]
                vt=min(vt+1,length(RunTime))
            end
            # adjust time incremental step dt
            if !first_step && t_candidate==t_start+dt && case.opt.dtType == "auto"
                if error_y < 0.5 * case.opt.dtThreshold
                    dt = min(dt * 2, dt_max)
                elseif error_y >= 1.5 * case.opt.dtThreshold
                    dt = near_cutoff ? min(dt, dt_min) : dt_min
                elseif error_y > case.opt.dtThreshold
                    dt = max(dt / 2, min(dt, dt_min))
                end
            elseif default_cutoff && case.opt.dtType != "auto"
                # Recover the nominal step gradually after a discharge retry.
                dt = min(2 * dt, dt_min)
            end

            # Publish only after chemistry, mechanics, stress and output preparation succeed.
            candidate = (; y=full_output ? copy(y_new) : y_new, mech=candidate_mech, t_global=time_s)
            prepared = if sample_step
                # This is the actual assembly used by the integration, including the initial BE operator.
                prepare_results_step(results, case, n_steps+1, time_s, phase_time_s, candidate,
                    step_variables, candidate_stress; mechanical_dt_s, workspace=czm_workspace,
                    result=czm_result, terminal, cycle_terminal, next_dt_s=max_step_s)
            else
                nothing
            end
            prepared_K_old = full_output ? copy(K_new) : K_new
            prepared_F_old = full_output ? copy(F_new) : F_new
            next_left_variables = charge_event === :switch ? output_variables : step_variables
            prepared_contact_damage = if case.opt.czm.contact_resistance_enabled
                # 使用下一步左算子的装配损伤；普通步沿用本步右算子，切换使用新 CV 算子。
                copy_assembly_contact_damage(next_left_variables)
            else
                nothing
            end
            prepared_sources, prepared_budget = if full_output && multi_spme_enabled
                right_sources = copy_assembly_sources(step_variables)
                budget = (Q_branch=phase_budget.Q_branch + dt_used *
                        ((1-theta_used) * left_sources.I_branch + theta_used * right_sources.I_branch),
                    E_collector=phase_budget.E_collector + dt_used *
                        ((1-theta_used) * left_sources.P_collector + theta_used * right_sources.P_collector),
                    E_contact=phase_budget.E_contact + dt_used *
                        ((1-theta_used) * left_sources.P_contact + theta_used * right_sources.P_contact))
                all(isfinite, budget.Q_branch) && all(isfinite, budget.E_collector) && all(isfinite, budget.E_contact) ||
                    error("non-finite accepted assembly charge or dissipated energy")
                output_variables["thermal2D transferred charge"] = budget.Q_branch
                output_variables["thermal2D collector dissipated energy"] = budget.E_collector
                output_variables["thermal2D contact dissipated energy"] = budget.E_contact
                next_left_sources = charge_event === :switch ? copy_assembly_sources(next_left_variables) : right_sources
                (next_left_sources, budget)
            else
                (nothing, nothing)
            end
            if record_history
                v_next = retain_history ? v+1 : 2
                Variable_update!(history,output_variables,v_next;debug_coupling=case.opt.debug_coupling,geometric_growth=compact_history)
                v = v_next
            end
            if summarize_phase && record_point
                statistics_assembly = charge_state === nothing && !ordinary_p2d ? step_variables : output_variables
                next_statistics = phase_step_statistics(case, y_new, statistics_assembly, t_candidate)
                if charge_state === nothing && !measure_discharge
                    capacity += current_throughput_Ah(phase_statistics.I_app_A, next_statistics.I_app_A,
                        next_statistics.time_s - phase_statistics.time_s)
                end
                T_max = max(T_max, next_statistics.T_max)
                phase_statistics = next_statistics
            end
            if charge_state !== nothing
                UpdateCharge!(charge_state, charge_event, event_bracket, step_charge_Ah, right_operator_A, endpoint_current_A)
                charge_event === :switch && (dt = dt_min)
            elseif measure_discharge
                discharge_right_A = GetCellCurrent(case, step_variables)
                discharge_Ah += current_throughput_Ah(discharge_left_A, discharge_right_A, mechanical_dt_s)
                discharge_left_A = discharge_right_A
            end
            variables === nothing || (variables["accepted"] = candidate)
            mechanical_csv === nothing || publish_mechanical_csv_step!(mechanical_csv, prepared_csv.tables)
            prepared === nothing || publish_results_step!(results, prepared)
            n_steps += 1
            accepted = candidate
            K_old = prepared_K_old
            F_old = prepared_F_old
            initial_trial = nothing
            left_contact_damage=prepared_contact_damage
            left_sources=prepared_sources
            phase_budget=prepared_budget
            t=t_candidate
            V_cell_accepted=V_cell_right
            default_cutoff && (accepted_discharge_current = endpoint_variables["cell current"])
            first_step=false
            termination_reason=candidate_reason
            if accepted_step_callback !== nothing
                add_step_callback_diagnostics!(output_variables, step_variables, case, prepared_csv)
                accepted_step_callback(case, accepted, output_variables; initial=false)
            end
            terminal && break
        end

    end

    charge_protocol = charge_state === nothing ? nothing : ChargeSummary(charge_state, accepted.t_global)
    if summarize_phase
        if charge_protocol !== nothing
            capacity = charge_protocol.total_Ah
        elseif measure_discharge
            capacity = discharge_Ah
        end
        return (; termination_reason, V_start, V_end=V_cell_accepted*case.param.scale.phi,
            capacity, T_max, T_mean_end=phase_statistics.T_mean, charge_protocol)
    end
    if !full_output
        result = (; termination_reason, time_s=accepted.t_global, n_steps)
        if charge_protocol !== nothing
            return (; result..., charge_protocol)
        end
        return explicit_cutoff ? (; result..., voltage_cutoff_bracket=cutoff_bracket) : result
    end
    solve_result = PostProcessing(case, history, v, timing_totals, timing_call_count)
    solve_result["termination_reason"] = termination_reason
    if locate_cutoff
        solve_result["voltage_cutoff_bracket"] = cutoff_bracket
        solve_result["accepted end voltage [V]"] = V_cell_accepted * case.param.scale.phi
    end
    charge_protocol === nothing || (solve_result["charge protocol"] = charge_protocol)
    measure_discharge && (solve_result["discharge throughput [Ah]"] = discharge_Ah)

    # 附加热相关历史数据
    if case.opt.per_element_spme && case.opt.thermalmodel == "distributed2D"
        solve_result["thermal2D final temperature at nodes [K]"] =
            solve_result["thermal2D temperature at nodes [K]"][:, end]
        solve_result["thermal2D nodes xy [m]"] = case.mesh["thermal2D"].node .* case.param.scale.L
    end
    print("finish the simulation\n")
    return solve_result
end

function copy_assembly_contact_damage(assembled)
    return (Dp=copy(assembled["thermal2D positive contact damage used"]),
        Dn=copy(assembled["thermal2D negative contact damage used"]))
end

function copy_assembly_sources(assembled)
    return (I_branch=copy(assembled["thermal2D element branch current"]),
        P_collector=copy(assembled["thermal2D collector power"]),
        P_contact=copy(assembled["thermal2D contact power"]))
end

function mechanical_phase_name(phase_type)
    phase_type === nothing && return "single"
    phase_type === PHASE_DISCHARGE && return "discharge"
    phase_type === PHASE_CHARGE && return "charge"
    return "rest"
end

function add_step_callback_diagnostics!(output, assembled, case, prepared_csv)
    # Endpoint observations keep their original keys. These values are from
    # the actual right operator (the startup BE interval uses the initial operator).
    for key in ("cell current", "cell voltage", "thermal2D element branch current",
            "thermal2D q_mix_ne", "thermal2D q_mix_pe", "thermal2D q_contact",
            "thermal2D collector power", "thermal2D contact power")
        output["assembled " * key] = assembled[key]
    end
    if case.opt.foil_collection_enabled
        output["assembled thermal2D q_foil_collection"] = assembled["thermal2D q_foil_collection"]
        if case.opt.cool_method == "tab"
            output["assembled thermal2D positive tab currents"] = assembled["thermal2D positive tab currents"]
            output["assembled thermal2D negative tab currents"] = assembled["thermal2D negative tab currents"]
        end
    end
    if case.opt.czm.contact_resistance_enabled
        output["assembled thermal2D positive contact damage used"] = assembled["thermal2D positive contact damage used"]
        output["assembled thermal2D negative contact damage used"] = assembled["thermal2D negative contact damage used"]
    end
    if prepared_csv !== nothing
        (; D_max_GP, D_visc_GP_max, sigma_vm_max_Pa) = prepared_csv.diagnostics
        if !ismissing(D_max_GP)
            output["czm D_max_GP"] = D_max_GP
            output["czm D_visc_GP_max"] = D_visc_GP_max
        end
        if !ismissing(sigma_vm_max_Pa)
            key = case.opt.czm.enabled ? "czm bulk_max_von_Mises [Pa]" : "bulk_max_von_Mises [Pa]"
            output[key] = sigma_vm_max_Pa
        end
    end
    return nothing
end

function assemble_phase(case, y, t, mech, charge, stage; collect_output, output_fields=())
    if charge !== nothing && charge.input_at !== nothing
        time_s = t * case.param.scale.t0
        target = charge.input_at(time_s)
        if !(target isa Real && Float64(target) == charge.input_value)
            field, unit = stage === :cc ? ("Current", "A") : ("Voltage", "V")
            throw(ArgumentError("opt.$field must stay at $(charge.input_value) $unit, got $target at $time_s s"))
        end
    end
    if stage === :cc
        return CallModel(case, y, t; jacobi="update", mech, collect_output, output_fields,
            charge_current_A=-charge.cc_current_A)
    elseif stage === :cv
        return CallModel(case, y, t; jacobi="update", mech, collect_output, output_fields,
            hold_voltage_V=charge.voltage_V)
    end
    return CallModel(case, y, t; jacobi="update", mech, collect_output, output_fields)
end

function set_algebraic_potentials!(y, y_phi)
    isempty(y_phi) && return nothing
    copyto!(y, length(y) - length(y_phi) + 1, y_phi, 1, length(y_phi))
    return nothing
end

function phase_voltage_reason(voltage, previous_voltage, v_l, v_h, phase_type)
    if v_l <= previous_voltage <= v_h
        if phase_type === PHASE_DISCHARGE && voltage <= v_l
            return "phase_target_low"
        elseif phase_type === PHASE_CHARGE && voltage >= v_h
            return "phase_target_high"
        end
    end
    if voltage < v_l
        return "voltage_cutoff_low"
    elseif voltage > v_h
        return "voltage_cutoff_high"
    end
    return "time_limit"
end

function incomplete_charge_cycle(cycle, final_state, reason)
    discharge = cycle.discharge.terminated_by === :none ? nothing : cycle.discharge
    return (; cycle_idx=cycle.cycle_idx, reason, charge=cycle.charge, discharge,
        rest1=cycle.rest1, rest2=cycle.rest2, final_state)
end

function discharge_surface_violation(case, y)
    block_length = case.index["SPMe chemical block length"]
    surface_n = case.index["negative particle surface lithium concentration"]
    surface_p = case.index["positive particle surface lithium concentration"]
    n_elements = size(case.mesh["thermal2D"].element, 1)
    for (electrode, surface) in ((:negative, surface_n), (:positive, surface_p))
        for element in 1:n_elements
            theta = y[(element - 1) * block_length + surface]
            0.0 < theta < 1.0 || return (; electrode, element, theta)
        end
    end
    return nothing
end

function discharge_half_step(t_start, t_candidate, t0, time_scale, phase_origin_s, accepted_s)
    midpoint = t_start + (t_candidate - t_start) / 2
    t_start < midpoint < t_candidate &&
        phase_origin_s + (midpoint - t0) * time_scale > accepted_s || return nothing
    return midpoint - t_start
end

function solve_coupled_theta_system(A::SparseMatrixCSC{Float64,Int}, rhs, previous)
    # Preserve SparseArrays' triangular, Hermitian and rectangular backends.
    if size(A,1) != size(A,2) || istril(A) || istriu(A) || ishermitian(A)
        return A \ rhs, nothing
    end
    factor = if previous !== nothing && size(A) == size(previous.matrix) &&
            A.colptr == previous.matrix.colptr && A.rowval == previous.matrix.rowval
        lu!(previous.factor, A; reuse_symbolic=true)
    else
        lu(A)
    end
    return factor \ rhs, (; matrix=A, factor)
end

function initial_be_state(y, y_phi, M, K, F, dt)
    y_c = (M - K * dt) \ (M * y + F * dt)
    all(isfinite, y_c) || error("non-finite initial numerical state")
    return vcat(y_c, y_phi)
end

function require_terminal_voltage(case::Case, variables)
    valid = !case.opt.per_element_spme || variables["thermal2D terminal voltage valid"] == 1.0
    V_cell = variables["cell voltage"]
    if valid
        isfinite(V_cell) || error("non-finite defined terminal voltage")
    else
        variables["thermal2D Vsolve status"] == 4.0 && variables["cell current"] == 0.0 && isnan(V_cell) ||
            error("undefined terminal voltage requires all-disconnected zero-current mode")
    end
    return valid
end

function RecordMatrix!(case::Case, M::SparseArrays.SparseMatrixCSC{Float64, Int64}, K::SparseArrays.SparseMatrixCSC{Float64, Int64})
    if !case.opt.per_element_spme && case.opt.mechanicalmodel != "full"
        # The explicit constant mode freezes only the already-scaled particle diffusion blocks.
        l_np = case.mesh["negative particle"].nlen
        l_pp = case.mesh["positive particle"].nlen
        np = 1:l_np
        pp = (l_np + 1):(l_np + l_pp)
        case.mesh["particle diffusion matrices"] = (M[np, np], K[np, np], M[pp, pp], K[pp, pp])
    end
    return case
end

function ErrorEstimation(case::Case, y_old::Array{Float64}, y_new::Array{Float64}, coeff::Float64)
    error_y = 0.0
    if case.opt.model == "SPM" || case.opt.model == "SPMe"
        error_y = norm(y_new - y_old) / norm(y_old) * coeff
    else
        v_c_np = case.index["negative particle lithium concentration"]
        v_c_pp = case.index["positive particle lithium concentration"]
        v_c_el = case.index["electrolyte lithium concentration"]
        v_phi_np = case.index["negative electrode potential"]
        v_phi_pp = case.index["positive electrode potential"]
        v_phi_el = case.index["electrolyte potential"]
        for i in [v_c_np, v_c_pp, v_c_el, v_phi_pp, v_phi_el]
            if norm(y_old[i])>0
                error_y = max(error_y, norm(y_new[i] - y_old[i]) / norm(y_old[i]) * coeff)
            end
        end

    end
    return error_y
end
