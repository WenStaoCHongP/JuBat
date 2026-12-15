"""
    Solve(case; output=:full, kwargs...)

Solve one coupled segment when `case.opt.cycle === nothing`. In this mode,
`return_final_state=true` includes a copy of the last accepted state.

With `voltage_cutoff_tolerance_s`, adaptive distributed-SPMe discharge locates
the lower cutoff using endpoint voltage and reports a `voltage_cutoff_bracket`
in seconds and volts when there are accepted states on both sides.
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
    validate_case_separator_options(case.opt)
    validate_electrical_contact_options(case.opt)
    options = case.opt.czm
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
    return with_results(case; output=:collector_hoop) do results
        y0 = ModelInitialisation(case)
        mech = MechState(case.mesh["czm"])
        phase_origin_s = case.opt.time[1]
        phase = Symbol(mechanical_phase_name(phase_type))
        begin_results_phase!(results, 1, phase, phase_origin_s, phase_origin_s)
        solve_coupled_steps(case, y0, mech, phase_origin_s, step_inputs,
            nothing; results, cycle=1, phase_name=string(phase), phase_type, full_output=false)
    end
end

function solve_coupled(case::Case, ::Nothing;
        return_final_state::Bool=false, phase_type::Union{Nothing,PhaseType}=nothing,
        variables::Dict{String,Any}=Dict{String,Any}(),
        voltage_cutoff_tolerance_s::Union{Real,Nothing}=nothing, accepted_step_callback=nothing,
        retain_history::Bool=true)
    return with_results(case) do results
        step_inputs = coupled_step_inputs(case, phase_type; voltage_cutoff_tolerance_s, accepted_step_callback)
        phase_origin_s = case.opt.time[1]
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
            last_phase=true)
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
                @printf("  充电: %.0fs, 截止 %.2fV\n", cycle_opt.t_charge, case.param.cell.v_h)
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
                try
                    if phase_type === PHASE_CHARGE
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
                        last_phase=name === last_phase_name)

                    reason = full_output ? solve_result["termination_reason"] : solve_result.termination_reason
                    reason in ("time_limit", "phase_target_low", "phase_target_high") ||
                        error("$(phase_type) stopped with $(reason); refusing to continue cycling")

                    phase_result.final_state = full_output ? deepcopy(variables["accepted"]) : variables["accepted"]
                    if full_output
                        PostProcessPhase!(phase_result, case, solve_result, current_state, D_max_init, D_mean_init)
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
                full_output || (phase_result.final_state = nothing)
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
            end

            if half_cycle
                cycling_result.half_cycle = (discharge=cycle_result.discharge, rest1=cycle_result.rest1)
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

function coupled_step_inputs(case::Case, phase_type; voltage_cutoff_tolerance_s=nothing, accepted_step_callback=nothing)
    locate_cutoff = voltage_cutoff_tolerance_s !== nothing
    same_state_output = locate_cutoff || accepted_step_callback !== nothing
    if same_state_output
        case.opt.model == "SPMe" && case.opt.per_element_spme && case.opt.thermalmodel == "distributed2D" ||
            throw(ArgumentError("accepted-step output requires distributed SPMe"))
    end
    if locate_cutoff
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
    cutoff_dt = if locate_cutoff
        tolerance = Float64(voltage_cutoff_tolerance_s) / case.param.scale.t0
        isfinite(tolerance) && 0 < tolerance / 2 && t_end + tolerance / 2 > t_end ||
            throw(ArgumentError("voltage cutoff tolerance must permit a positive half step at the phase end"))
        tolerance
    else
        nothing
    end

    return (; v_l, v_h, dt_min, dt_max, RunTime, cutoff_dt)
end

function solve_coupled_steps(case, y0, mech, phase_origin_s, step_inputs,
        variables; results, cycle, phase_name, phase_type,
        accepted_step_callback=nothing, retain_history=true, full_output=true, last_phase=false)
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
    (; v_l, v_h, dt_min, dt_max, RunTime, cutoff_dt) = step_inputs
    t0, t_end = RunTime[1], RunTime[end]
    locate_cutoff = cutoff_dt !== nothing
    same_state_output = locate_cutoff || accepted_step_callback !== nothing

    # 判断是否启用多SPMe模式：与 CallModel 保持一致，由 per_element_spme 控制
    multi_spme_enabled = case.opt.per_element_spme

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
        num_estimated = retain_history ? round(Int64, (t_end - t0)/dt * 1.5) : 0
        max_steps = multi_spme_enabled ? 50000 : 100000
        num = min(num_estimated+2, max_steps) # initial column and real BE interval
        if num_estimated > max_steps
            @warn "预期时间步数 $(num_estimated) 超过最大限制 $(max_steps)，将使用动态扩展策略"
            @warn "这可能导致性能下降。建议增大时间步长 dt_min = $(dt*case.param.scale.t0) 秒"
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

    M_old, K_old, F_old, step_variables, y_phi = CallModel(case, y0, t; jacobi="update",
        mech, collect_output=full_output, output_fields=results_assembly_fields(results))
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
    if full_output
        timing_call_count += 1
        accumulate_callmodel_timing!(timing_totals, step_variables)
    end
    # 打印初始信息
    V_cell_init = step_variables["cell voltage"]
    V_cell_init_valid = require_terminal_voltage(case, step_variables)
    if full_output
        if V_cell_init_valid
            println("\n[Solve] 初始化完成: V*=$V_cell_init, t_end=$(t_end * case.param.scale.t0)")
        else
            println("\n[Solve] 初始化完成: 端电压未定义（全电子断路、零总流）, t_end=$(t_end * case.param.scale.t0)")
        end
    end

    termination_reason = locate_cutoff && V_cell_init_valid && V_cell_init <= v_l ? "voltage_cutoff_low" : "time_limit"
    terminal_initial = t0 == t_end || termination_reason != "time_limit"
    sample_initial = results_step_needed(results, 0, 0.0; next_dt_s=max_step_s,
        initial=true, terminal=terminal_initial, cycle_terminal=last_phase && terminal_initial)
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
    initial_trial = if dt_init > 0.0
        y_c = (M_old - K_old * dt_init) \ (M_old * y0[vc] + F_old * dt_init)
        all(isfinite,y_c) || error("non-finite initial numerical state")
        vcat(y_c,y_phi)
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
        Variable_update!(history,step_variables,v;debug_coupling=case.opt.debug_coupling)
        variables["history"]=history
    end
    if sample_initial
        prepared = prepare_results_step(results, case, 0, phase_origin_s, 0.0, accepted,
            step_variables, initial_macro_stress; mechanical_dt_s=0.0, workspace=czm_workspace,
            initial=true, terminal=terminal_initial, cycle_terminal=last_phase && terminal_initial,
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
    no_stress_elements = Int[]

    # run the model
    while t < t_end && termination_reason == "time_limit"
        # 电化学步
        y_old=accepted.y
        t_start=t
        t_candidate=min(t+(first_step ? dt_init : dt),RunTime[vt],t_end)
        dt_used=t_candidate-t_start
        t_eval=first_step ? t_start : t_candidate
        theta_used=first_step ? 1.0 : theta
        if case.opt.czm.contact_resistance_enabled && theta_used != 1.0
            contact_now = map_czm_damage_to_thermal(case.mesh["czm"], accepted.mech.damage_states,
                size(case.mesh["thermal2D"].element, 1), case.param)
            if contact_now.Dp != left_contact_damage.Dp || contact_now.Dn != left_contact_damage.Dn
                # 只刷新派生左装配，不发布为新的历史列，也不改旧接受物理状态。
                _, K_left, F_left, vars_left, _ = CallModel(case, accepted.y, t_start;
                    jacobi="update", mech=accepted.mech, collect_output=full_output)
                require_terminal_voltage(case, vars_left)
                K_old, F_old, left_contact_damage = K_left, F_left, copy_assembly_contact_damage(vars_left)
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
            M_new, K_new, F_new, step_variables, y_phi = CallModel(case, y_old, t_eval;
                jacobi="update", mech=accepted.mech, collect_output=full_output, output_fields=results_assembly_fields(results))
            if full_output
                timing_call_count += 1
                accumulate_callmodel_timing!(timing_totals, step_variables)
            end
            Mt = M_new - theta_used * K_new * dt_used
            Kt = (1 - theta_used) * K_old * dt_used + M_new
            Ft = theta_used * F_new * dt_used + (1 - theta_used) * F_old * dt_used
            y_c = convert(SparseMatrixCSC{Float64,Int}, Mt) \ (Kt * y_old[vc] + Ft)
            vcat(y_c, y_phi)
        end
        all(isfinite,y_new) || error("non-finite numerical state")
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
            candidate_reason="time_limit"
            if V_cell_assembled_valid && !locate_cutoff
                if V_cell_assembled<v_l
                    candidate_reason="voltage_cutoff_low"
                elseif V_cell_assembled>v_h
                    candidate_reason="voltage_cutoff_high"
                elseif phase_type===PHASE_DISCHARGE && V_cell_assembled<=v_l
                    candidate_reason="phase_target_low"
                elseif phase_type===PHASE_CHARGE && V_cell_assembled>=v_h
                    candidate_reason="phase_target_high"
                end
            end
            phase_time_s = (t_candidate-t0) * case.param.scale.t0
            time_s = phase_origin_s + phase_time_s

            # Keep the right-end mechanical trial separate until cutoff refinement accepts it.
            candidate_mech=accepted.mech
            candidate_stress=nothing
            czm_result=nothing
            mechanical_dt_s = dt_used * case.param.scale.t0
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
            V_cell_right = V_cell_assembled
            if same_state_output
                if full_output
                    _, _, _, output_variables, _ = CallModel(case, y_new, t_candidate;
                        jacobi="update", mech=candidate_mech)
                    timing_call_count += 1
                    accumulate_callmodel_timing!(timing_totals, output_variables)
                    V_cell_right_valid = require_terminal_voltage(case, output_variables)
                    V_cell_right = output_variables["cell voltage"]
                else
                    V_cell_right, V_cell_right_valid = sample_multispme_terminal_voltage(
                        case, y_new, t_candidate, candidate_mech)
                end
                if locate_cutoff && V_cell_right_valid
                    if V_cell_right <= v_l
                        if dt_used > cutoff_dt
                            refining_cutoff = true
                            dt = dt_used / 2
                            continue
                        end
                        cutoff_bracket = (before_s=accepted.t_global, before_V=V_cell_accepted * case.param.scale.phi,
                            after_s=time_s,
                            after_V=V_cell_right * case.param.scale.phi)
                        candidate_reason = "voltage_cutoff_low"
                    elseif V_cell_right > v_h
                        candidate_reason = "voltage_cutoff_high"
                    end
                end
            end

            terminal = t_candidate == t_end || candidate_reason != "time_limit"
            cycle_terminal = last_phase && terminal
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
            record_point = !retain_history || case.opt.outputType == "auto" || t_candidate == RunTime[vt] || terminal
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
            prepared_contact_damage = if case.opt.czm.contact_resistance_enabled
                # 右装配消费的旧接受损伤；不能替换成此后力学求得的candidate_mech损伤。
                copy_assembly_contact_damage(step_variables)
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
                (right_sources, budget)
            else
                (nothing, nothing)
            end
            if record_history
                v_next = retain_history ? v+1 : 2
                Variable_update!(history,output_variables,v_next;debug_coupling=case.opt.debug_coupling)
                v = v_next
            end
            if summarize_phase && record_point
                next_statistics = phase_step_statistics(case, y_new, step_variables, t_candidate)
                capacity += 0.5 * (abs(phase_statistics.I_app_A) + abs(next_statistics.I_app_A)) *
                    (next_statistics.time_s - phase_statistics.time_s) / 3600.0
                T_max = max(T_max, next_statistics.T_max)
                phase_statistics = next_statistics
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
            first_step=false
            termination_reason=candidate_reason
            if accepted_step_callback !== nothing
                add_step_callback_diagnostics!(output_variables, step_variables, case, prepared_csv)
                accepted_step_callback(case, accepted, output_variables; initial=false)
            end
            terminal && break
        end

    end

    if summarize_phase
        return (; termination_reason, V_start, V_end=V_cell_accepted*case.param.scale.phi,
            capacity, T_max, T_mean_end=phase_statistics.T_mean)
    end
    if !full_output
        result = (; termination_reason, time_s=accepted.t_global, n_steps)
        return locate_cutoff ? (; result..., voltage_cutoff_bracket=cutoff_bracket) : result
    end
    solve_result = PostProcessing(case, history, v, timing_totals, timing_call_count)
    solve_result["termination_reason"] = termination_reason
    locate_cutoff && (solve_result["voltage_cutoff_bracket"] = cutoff_bracket)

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
