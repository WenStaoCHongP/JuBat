"""
    PhaseResult - 单阶段求解结果

存储一个阶段（充电/静置/放电）的结果。
"""
mutable struct PhaseResult
    phase_type::PhaseType               # 阶段类型
    t_start::Float64                    # 起始时间 (s)
    t_end::Float64                      # 结束时间 (s)
    duration::Float64                   # 实际持续时间 (s)
    
    # 电化学
    V_start::Float64                    # 起始电压 (V)
    V_end::Float64                      # 结束电压 (V)
    capacity::Float64                   # 容量 (Ah)
    terminated_by::Symbol               # :time / :voltage目标 / 实际异常原因
    
    # 热
    T_max::Float64                      # 最高温度 (K)
    T_mean_end::Float64                 # 结束时平均温度 (K)
    
    # 损伤
    D_max::Float64                      # 最大损伤
    D_mean::Float64                     # 平均损伤
    ΔD_max::Float64                     # 损伤增量（相对于阶段开始）
    
    # 最终状态（用于传递到下一阶段）
    final_state::Union{NamedTuple, Nothing}

    # 原始相位结果（半循环和详细模式保留）
    solve_result::Any
end

# 默认构造函数
function PhaseResult()
    PhaseResult(
        PHASE_REST, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, :none,
        0.0, 0.0,
        0.0, 0.0, 0.0,
        nothing,
        nothing
    )
end

"""
    CycleResult - 单个循环的结果
"""
mutable struct CycleResult
    cycle_idx::Int                      # 循环编号
    
    # 各阶段结果
    charge::PhaseResult
    rest1::Union{PhaseResult, Nothing}
    discharge::PhaseResult
    rest2::Union{PhaseResult, Nothing}
    
    # 循环汇总
    capacity_charge::Float64            # 充电容量 (Ah)
    capacity_discharge::Float64         # 放电容量 (Ah)
    coulombic_efficiency::Float64       # 库伦效率 (%)
    
    # 损伤汇总
    D_max_end::Float64                  # 循环结束时最大损伤
    D_mean_end::Float64                 # 循环结束时平均损伤
    n_fractured::Int                    # 断裂单元数
    
    # 热汇总
    T_max::Float64                      # 循环内最高温度
end

"""
    CyclingResult - 全部循环的结果汇总

半循环的两个相位通过 `half_cycle.discharge` 和 `half_cycle.rest1` 返回。
半循环的完整循环计数为零，完整循环汇总向量为空。
"""
mutable struct CyclingResult
    n_cycles::Int                       # 完成的循环数

    # 每循环指标（向量）
    cycle_idx::Vector{Int}
    capacity_charge::Vector{Float64}
    capacity_discharge::Vector{Float64}
    coulombic_efficiency::Vector{Float64}
    D_max::Vector{Float64}
    D_mean::Vector{Float64}
    n_fractured::Vector{Int}
    T_max::Vector{Float64}
    soh::Vector{Float64}                # SOH (State of Health)
    # 详细结果（可选）
    cycle_results::Vector{CycleResult}
    half_cycle::Union{Nothing, NamedTuple{(:discharge, :rest1), Tuple{PhaseResult, PhaseResult}}}

    # CZM快照（用于CSV导出）
    czm_snapshots::Vector{CZMSnapshot}

    # 最终状态
    final_mech::Any                     # 最终的 MechState（包含损伤/位移状态）
    initial_capacity::Float64           # 初始容量（第一个循环的放电容量）
    soh_terminated::Bool                # 是否因SOH低于阈值终止
end

function CyclingResult(n_cycles::Int)
    CyclingResult(
        0,
        Int[], Float64[], Float64[], Float64[],
        Float64[], Float64[], Int[], Float64[], Float64[],
        CycleResult[], nothing,
        CZMSnapshot[],    # czm_snapshots
        nothing,          # final_mech
        0.0,              # initial_capacity
        false             # soh_terminated
    )
end


# ========================================================================
phase_voltage_label(value::Float64) = isfinite(value) ? string(round(value; digits=3), "V") : "未定义"

# 2. 单阶段求解器
# ========================================================================

function solve_phase(case::Case, phase_type::PhaseType, t_max::Float64, initial_state::Union{NamedTuple,Nothing}; dt_range::Vector{Float64}=[1.0, 10.0], czm_snapshots::Union{Vector{CZMSnapshot},Nothing}=nothing, czm_cycle::Int=1, czm_phase::String=string(phase_type),variables::Dict{String,Any}=Dict{String,Any}())
    configured_current=case.opt.Current
    configured_dt=case.opt.dt
    configured_time=case.opt.time
    if phase_type == PHASE_DISCHARGE
        case.opt.Current=configured_current
    elseif phase_type == PHASE_CHARGE
        case.opt.Current=t -> -configured_current(t)
    elseif phase_type == PHASE_REST
        case.opt.Current=t -> 0.0
    end
    try
    case.opt.dt=dt_range
    case.opt.time=[0.0 t_max]
    result = PhaseResult()
    result.phase_type = phase_type
    result.t_start = if initial_state === nothing
        0.0
    else
        initial_state.t_global
    end


    phase_state=initial_state
    D_max_init = if phase_state === nothing || phase_state.mech === nothing
        0.0
    else
        maximum(s.D for s in phase_state.mech.damage_states)
    end
    D_mean_init = if phase_state === nothing || phase_state.mech === nothing
        0.0
    else
        mean(s.D for s in phase_state.mech.damage_states)
    end
    solve_result = solve_segment(case, phase_state; variables=variables,
                                 czm_snapshots=czm_snapshots, czm_cycle=czm_cycle,
                                 czm_phase=czm_phase, phase_type=phase_type)

    reason = solve_result["termination_reason"]
    reason in ("time_limit", "phase_target_low", "phase_target_high") ||
        error("$(phase_type) stopped with $(reason); refusing to continue cycling")

    # 相位结果与会话接受态独立。下一相位从该终态另建自己的推进状态。
    result.final_state = deepcopy(variables["accepted"])
    phase_data = postprocess_phase_result(
        case, phase_type, solve_result, initial_state, result.final_state,
        result.t_start,
        D_max_init, D_mean_init
    )

    result.t_end = result.t_start + phase_data["duration"]
    result.duration = phase_data["duration"]
    result.V_start = phase_data["V_start"]
    result.V_end = phase_data["V_end"]
    result.capacity = phase_data["capacity"]
    result.terminated_by = phase_data["terminated_by"]
    result.T_max = phase_data["T_max"]
    result.T_mean_end = phase_data["T_mean_end"]
    result.D_max = phase_data["D_max"]
    result.D_mean = phase_data["D_mean"]
    result.ΔD_max = phase_data["ΔD_max"]
    solve_result["final_state"] = result.final_state
    result.solve_result = solve_result

    return result
    finally
        case.opt.Current=configured_current
        case.opt.dt=configured_dt
        case.opt.time=configured_time
    end
end


# ========================================================================
# 3. 循环求解器
# ========================================================================

function solve_cycle(case::Case, cycle_opt::CycleOption;
        mechanical_seed=nothing, variables::Dict{String,Any}=Dict{String,Any}(),
        phase_started=nothing, phase_completed=nothing,
        czm_snapshots::Union{Vector{CZMSnapshot},Nothing}=nothing)
    if case.opt.czm.enabled
        case.mesh["czm"] # Enabled mechanics requires its real topology.
    end
    (; n_cycles, half_cycle, charge_first, save_detailed, verbose) = cycle_opt
    if half_cycle
        n_cycles == 1 && !charge_first ||
            throw(ArgumentError("half_cycle requires n_cycles=1 and charge_first=false"))
        all(t -> isfinite(t) && t > 0, (cycle_opt.t_discharge, cycle_opt.t_rest1)) ||
            throw(ArgumentError("half_cycle requires positive finite t_discharge and t_rest1"))
    end
    result = CyclingResult(n_cycles)
    charge = (:charge, PHASE_CHARGE, cycle_opt.t_charge, "充电")
    discharge = (:discharge, PHASE_DISCHARGE, cycle_opt.t_discharge, "放电")
    rest1 = (:rest1, PHASE_REST, cycle_opt.t_rest1, "静置1")
    first_active, second_active = charge_first ? (charge, discharge) : (discharge, charge)
    phases = half_cycle ? (discharge, rest1) :
        (first_active, rest1, second_active, (:rest2, PHASE_REST, cycle_opt.t_rest2, "静置2"))

    # 2026-09-26 逐元素全历史导出：JUBAT_SNAPSHOT_CYCLES="1,5,10,30,50,100" 指定
    # 采集逐机械步 CZMSnapshot 的循环号；其余循环不采集（仅逐循环/逐相位汇总 CSV）。
    # 与 save_detailed 解耦：后者仍全程采集并额外保留 solve_result（内存不可行于百循环）。
    all_phase_snapshots = half_cycle || save_detailed || czm_snapshots !== nothing
    snapshot_cycles = if half_cycle || czm_snapshots !== nothing
        Set{Int}()
    else
        czm_snapshot_cycles()
    end
    czm_snaps = czm_snapshots
    if czm_snaps === nothing && haskey(case.mesh, "czm") && (all_phase_snapshots || !isempty(snapshot_cycles))
        czm_snaps = CZMSnapshot[]
    end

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
    
    current_state = initial_coupled_state(case, 0.0, mechanical_seed)
    variables["accepted"] = current_state
    
    
    # SOH监控参数
    soh_threshold = case.opt.czm.soh_threshold
    initial_capacity = 0.0  # 初始放电容量（第一个循环结束后设置）
    soh_terminated = false  # SOH终止标志

    # 循环主体（cycle_snaps 按循环号门控：仅选定循环采集全历史快照）
    for cycle in 1:n_cycles
        cycle_snaps = if all_phase_snapshots || cycle in snapshot_cycles
            czm_snaps
        else
            nothing
        end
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
            phase_result = solve_phase(
                case, phase_type, duration, current_state;
                dt_range=cycle_opt.dt_cycle, variables=variables,
                czm_snapshots=cycle_snaps, czm_cycle=cycle, czm_phase=string(name)
            )
            setproperty!(cycle_result, name, phase_result)
            current_state = phase_result.final_state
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
            result.half_cycle = (discharge=cycle_result.discharge, rest1=cycle_result.rest1)
            break
        end

        # ============ 循环汇总与后处理 ============
        postprocess_cycle_result!(cycle_result, cycle_result.charge, cycle_result.discharge,
                                  cycle_result.rest1, cycle_result.rest2, current_state.mech)
        append_cycle_result!(result, cycle, cycle_result; save_detailed=save_detailed)
        initial_capacity, current_soh = update_soh_and_capacity!(result, cycle, cycle_result, initial_capacity)

        if verbose
            print_cycle_summary(cycle, cycle_result, current_soh)
        end

        should_stop, soh_hit = check_cycle_termination(cycle, cycle_result, current_state.mech, current_soh, soh_threshold; verbose=verbose)
        if soh_hit
            soh_terminated = true
            result.soh_terminated = true
        end
        if should_stop
            break
        end
    end

    # Attach CZM snapshots to result
    if czm_snaps !== nothing
        result.czm_snapshots = czm_snaps
    end

    result.final_mech = deepcopy(current_state.mech)
    if verbose && !half_cycle
        print_cycling_summary(result, initial_capacity, soh_terminated)
    end
    
    return result
end


# ========================================================================
# 4. 辅助函数
# ========================================================================



# 2026-09-26 逐元素全历史导出：解析 JUBAT_SNAPSHOT_CYCLES（逗号分隔循环号，空=不采集）
function czm_snapshot_cycles()
    raw = get(ENV, "JUBAT_SNAPSHOT_CYCLES", "")
    isempty(raw) && return Set{Int}()
    return Set(parse(Int, strip(x)) for x in split(raw, ","))
end
