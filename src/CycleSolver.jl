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
        nothing,          # final_mech
        0.0,              # initial_capacity
        false             # soh_terminated
    )
end


# ========================================================================
phase_voltage_label(value::Float64) = isfinite(value) ? string(round(value; digits=3), "V") : "未定义"

# 2. 单阶段求解器
# ========================================================================

function solve_phase(case::Case, phase_type::PhaseType, t_max::Float64, initial_state::Union{NamedTuple,Nothing};
        kwargs...)
    return with_mechanical_csv(case) do csv
        advance_phase(case, phase_type, t_max, initial_state, csv, 1, mechanical_phase_name(phase_type); kwargs...)
    end
end

function advance_phase(case::Case, phase_type::PhaseType, t_max::Float64, initial_state::Union{NamedTuple,Nothing},
        mechanical_csv::Union{MechanicalCSV,Nothing}, cycle_index::Int, phase_name::String;
        dt_range::Vector{Float64}=[1.0, 10.0], variables::Dict{String,Any}=Dict{String,Any}())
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
    solve_result = advance_segment(case, phase_state, mechanical_csv, cycle_index, phase_name;
        variables, phase_type)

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
