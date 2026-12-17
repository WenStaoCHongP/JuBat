# Cycle-specific result aggregation and termination reporting.


function phase_termination_symbol(reason::String)
    if reason == "time_limit"
        return :time
    elseif reason == "phase_target_low" || reason == "phase_target_high"
        return :voltage
    elseif reason in ("voltage_cutoff_low", "voltage_cutoff_high", "current_cutoff")
        return Symbol(reason)
    end
    error("Unknown phase termination reason: $reason")
end

function state_concentration_variance(case::Case, y_state)
    y = vec(y_state)
    multi_spme = case.opt.model == "SPMe" && case.opt.per_element_spme && case.opt.thermalmodel == "distributed2D"
    Nrn = case.mesh["negative particle"].nlen
    Nrp = case.mesh["positive particle"].nlen

    if multi_spme
        ne = size(case.mesh["thermal2D"].element, 1)
        n_chem = case.index["SPMe chemical block length"]
        cs_n_all = Float64[]
        cs_p_all = Float64[]
        for e in 1:ne
            offset = (e - 1) * n_chem
            cs_n_e = y[(offset + 1):(offset + Nrn)]
            cs_p_e = y[(offset + Nrn + 1):(offset + Nrn + Nrp)]
            push!(cs_n_all, mean(cs_n_e))
            push!(cs_p_all, mean(cs_p_e))
        end
        return var(cs_n_all), var(cs_p_all)
    end

    cs_n = y[1:Nrn]
    cs_p = y[(Nrn + 1):(Nrn + Nrp)]
    return var(cs_n), var(cs_p)
end

# The lightweight path observes the same points and quantities as PostProcessing.
function phase_step_statistics(case, y, assembly, t)
    T_ref = case.param_dim.scale.T_ref
    if case.opt.thermalmodel == "distributed2D"
        T_nodes = get_thermal_dofs(y, case)
        T_max = maximum(ElementNodalMean(case.mesh["thermal2D"], T_nodes) .* T_ref)
        T_mean = mean(T_nodes .* T_ref)
    else
        T_max = T_mean = assembly["temperature"] * T_ref
    end
    return (; time_s=t*case.param.scale.t0, I_app_A=assembly["cell current"]*case.param_dim.cell.I1C,
        T_max, T_mean)
end

function current_throughput_Ah(left_A, right_A, dt_s)
    return 0.5 * (abs(left_A) + abs(right_A)) * dt_s / 3600.0
end

function phase_history_statistics(case, solve_result, phase_type;
        charge_protocol_active=false, measure_discharge=false)
    time_s = solve_result["time [s]"]
    V_cell_V = solve_result["cell voltage [V]"]
    charge_protocol = charge_protocol_active ? solve_result["charge protocol"] : nothing
    capacity = if charge_protocol !== nothing
        charge_protocol.total_Ah
    elseif measure_discharge
        solve_result["discharge throughput [Ah]"]
    else
        I_app_A = solve_result["cell current [A]"]
        sum((current_throughput_Ah(I_app_A[k-1], I_app_A[k], time_s[k]-time_s[k-1])
            for k in 2:length(time_s)); init=0.0)
    end
    if case.opt.thermalmodel == "distributed2D"
        T_max = maximum(solve_result["thermal2D temperature [K]"])
        T_mean_end = mean(solve_result["thermal2D final temperature at nodes [K]"])
    else
        temperature = solve_result["temperature [K]"]
        T_max, T_mean_end = maximum(temperature), temperature[end]
    end
    V_end = is_distributed_discharge(case, phase_type) ?
        solve_result["accepted end voltage [V]"] : V_cell_V[end]
    return (; V_start=V_cell_V[1], V_end, capacity, T_max, T_mean_end,
        termination_reason=solve_result["termination_reason"], charge_protocol)
end

function apply_phase_statistics!(result::PhaseResult, statistics, D_max_init::Float64, D_mean_init::Float64)
    final_state = result.final_state
    result.duration = final_state.t_global - result.t_start
    result.t_end = result.t_start + result.duration
    result.V_start = statistics.V_start
    result.V_end = statistics.V_end
    result.capacity = statistics.capacity
    result.charge_protocol = statistics.charge_protocol
    result.T_max = statistics.T_max
    result.T_mean_end = statistics.T_mean_end

    mech = final_state.mech
    if mech === nothing
        result.D_max = D_max_init
        result.D_mean = D_mean_init
    else
        stats = get_damage_statistics(mech.damage_states)
        result.D_max = stats.max_D
        result.D_mean = stats.mean_D
    end
    result.ΔD_max = result.D_max - D_max_init
    result.terminated_by = phase_termination_symbol(statistics.termination_reason)
    return nothing
end

function PostProcessPhase!(result::PhaseResult, case::Case, solve_result::Dict,
        initial_state::Union{NamedTuple,Nothing}, D_max_init::Float64, D_mean_init::Float64;
        charge_protocol_active=false, measure_discharge=false)
    statistics = phase_history_statistics(case, solve_result, result.phase_type;
        charge_protocol_active, measure_discharge)
    apply_phase_statistics!(result, statistics, D_max_init, D_mean_init)
    if result.phase_type == PHASE_REST
        initial_state === nothing && error("REST post-processing requires an initial state")
        y_start = initial_state.y
        y_end = result.final_state.y
        cs_n_init_var, cs_p_init_var = state_concentration_variance(case, y_start)
        cs_n_final_var, cs_p_final_var = state_concentration_variance(case, y_end)
        cs_relaxation_n = cs_n_init_var > 1e-12 ? 100.0 * (1.0 - cs_n_final_var / cs_n_init_var) : 0.0
        cs_relaxation_p = cs_p_init_var > 1e-12 ? 100.0 * (1.0 - cs_p_final_var / cs_p_init_var) : 0.0
        solve_result["diffusion_active"]=true
        solve_result["cs_relaxation_n"]=cs_relaxation_n
        solve_result["cs_relaxation_p"]=cs_relaxation_p
    end

    return nothing
end

function phase_csv_summary(cycle, phase, result)
    return (cycle=cycle, phase=phase, t_start_s=result.t_start, t_end_s=result.t_end,
        duration_s=result.duration, V_start_V=result.V_start, V_end_V=result.V_end,
        capacity_Ah=result.capacity, T_max_K=result.T_max, T_mean_end_K=result.T_mean_end,
        D_max=result.D_max, D_mean=result.D_mean, delta_D_max=result.ΔD_max, terminated_by=result.terminated_by)
end

function PostProcessCycle!(cycle_result::CycleResult, mech::Union{MechState,Nothing})
    (; charge, discharge, rest1, rest2) = cycle_result
    cycle_result.capacity_charge = charge.capacity
    cycle_result.capacity_discharge = discharge.capacity
    cycle_result.capacity_charge > 0 || throw(DomainError(cycle_result.capacity_charge, "charge capacity must be positive before computing coulombic efficiency"))
    cycle_result.coulombic_efficiency = 100.0 * cycle_result.capacity_discharge / cycle_result.capacity_charge

    if mech !== nothing
        stats = get_damage_statistics(mech.damage_states)
        cycle_result.D_max_end = stats.max_D
        cycle_result.D_mean_end = stats.mean_D
        cycle_result.n_fractured = stats.n_fractured
    end

    cycle_result.T_max = max(charge.T_max, discharge.T_max)
    rest1 === nothing || (cycle_result.T_max = max(cycle_result.T_max, rest1.T_max))
    rest2 === nothing || (cycle_result.T_max = max(cycle_result.T_max, rest2.T_max))
    return nothing
end

function append_cycle_result!(result, cycle, cycle_result; save_detailed::Bool=false)
    push!(result.cycle_idx, cycle)
    push!(result.capacity_charge, cycle_result.capacity_charge)
    push!(result.capacity_discharge, cycle_result.capacity_discharge)
    push!(result.coulombic_efficiency, cycle_result.coulombic_efficiency)
    push!(result.D_max, cycle_result.D_max_end)
    push!(result.D_mean, cycle_result.D_mean_end)
    push!(result.n_fractured, cycle_result.n_fractured)
    push!(result.T_max, cycle_result.T_max)

    if !save_detailed
        # 2026-09-26：非 detailed 也保留相位元数据（相位表与 phase_summary.csv 的
        # 数据源）；剥离重量级 solve_result（全程逐元素历史矩阵，百循环下不可存）
        # 与 final_state（跨相位传递完成后无需保留），
        # 保留内存与旧的非 detailed 行为同量级
        for ph in (cycle_result.discharge, cycle_result.rest1,
                   cycle_result.charge, cycle_result.rest2)
            ph === nothing && continue
            ph.solve_result = nothing
            ph.final_state = nothing
        end
    end
    push!(result.cycle_results, cycle_result)

    result.n_cycles = cycle
    return nothing
end

function update_soh_and_capacity!(result, cycle, cycle_result, initial_capacity::Float64)
    if cycle == 1 && cycle_result.capacity_discharge > 0
        initial_capacity = cycle_result.capacity_discharge
        result.initial_capacity = initial_capacity
    end

    current_soh = initial_capacity > 0 ? cycle_result.capacity_discharge / initial_capacity : 1.0
    push!(result.soh, current_soh)
    return initial_capacity, current_soh
end

function print_cycle_summary(cycle::Int, cycle_result, current_soh::Float64)
    @printf("  → 循环%d完成: 充%.3fAh, 放%.3fAh, CE=%.1f%%, D_max=%.2f%%, SOH=%.1f%%\n",
            cycle, cycle_result.capacity_charge, cycle_result.capacity_discharge,
            cycle_result.coulombic_efficiency, cycle_result.D_max_end * 100, current_soh * 100)
end

function check_cycle_termination(cycle::Int, cycle_result, ms, current_soh::Float64, soh_threshold::Float64; verbose::Bool=true)
    soh_terminated = false

    if current_soh <= soh_threshold && cycle > 1
        if verbose
            @warn "SOH降至$(round(current_soh*100, digits=1))%，低于阈值$(round(soh_threshold*100, digits=1))%，终止循环"
        end
        soh_terminated = true
        return true, soh_terminated
    end

    if ms !== nothing && cycle_result.n_fractured > 0.5 * length(ms.damage_states)
        if verbose
            @warn "超过50%的内聚力单元断裂，提前终止循环"
        end
        return true, soh_terminated
    end

    return false, soh_terminated
end

function print_cycling_summary(result, initial_capacity::Float64, soh_terminated::Bool)
    final_soh = initial_capacity > 0 && result.n_cycles > 0 ? result.capacity_discharge[end] / initial_capacity : 1.0
    println("\n" * "="^60)
    println("循环仿真完成")
    println("="^60)
    @printf("  完成循环数: %d\n", result.n_cycles)
    if result.n_cycles > 0
        @printf("  初始容量: %.3fAh\n", initial_capacity)
        @printf("  最终容量: 充%.3fAh, 放%.3fAh\n", result.capacity_charge[end], result.capacity_discharge[end])
        @printf("  容量保持率(SOH): %.1f%%\n", final_soh * 100)
        @printf("  最终损伤: D_max=%.2f%%, D_mean=%.2f%%\n", result.D_max[end] * 100, result.D_mean[end] * 100)
        if soh_terminated
            println("  终止原因: SOH低于阈值")
        end
    end
    return nothing
end
