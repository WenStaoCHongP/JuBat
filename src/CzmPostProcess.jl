# ========================================================================
# CZM Post-processing, Statistics & Damage Management
# ========================================================================
# 从 CzmSolve.jl 拆分出来的后处理、统计和损伤管理函数。
# 这些函数无状态、纯计算，独立于求解器主循环。
# 损伤状态自 2026-08-30 重构起存于 MechState.damage_states——
# 本文件函数直接接收 damage_states 向量（不再从 czm_mesh 读取）。
# ========================================================================

"""Validate a successful physical output; failed CZMResult remains available for diagnostics."""
function check_czm_physical_output(result::CZMResult)
    result.converged || throw(ArgumentError("cannot publish an unconverged CZM physical result"))
    n = length(result.damage)
    n > 0 && !isempty(result.displacement) && iseven(length(result.displacement)) ||
        throw(DimensionMismatch("CZM physical output requires elements and interleaved displacement"))
    all(a -> length(a) == n, (result.damage_visc, result.fractured,
        result.separation_n, result.separation_t, result.traction_n, result.traction_t)) ||
        throw(DimensionMismatch("CZM physical output element fields have different lengths"))
    all(a -> all(isfinite, a), (result.displacement, result.damage, result.damage_visc,
        result.separation_n, result.separation_t, result.traction_n, result.traction_t)) ||
        throw(ArgumentError("CZM physical output contains non-finite fields"))
    isfinite(result.residual_norm) && result.residual_norm >= 0.0 && result.iterations >= 0 ||
        throw(ArgumentError("CZM physical output has invalid solver diagnostics"))
    for i in eachindex(result.damage)
        0.0 <= result.damage_visc[i] <= result.damage[i] <= 1.0 ||
            throw(ArgumentError("CZM physical output requires 0 <= D_visc <= D <= 1"))
        result.fractured[i] && !(result.damage[i] == result.damage_visc[i] == 1.0) &&
            throw(ArgumentError("fractured CZM output requires D = D_visc = 1"))
    end
    return result
end

function check_czm_committed_output(result::CZMResult, committed_states::AbstractVector{DamageState})
    check_czm_physical_output(result)
    length(committed_states) == length(result.damage) || throw(DimensionMismatch(
        "committed CZM history must match result damage length"))
    for (i, state) in enumerate(committed_states)
        all(isfinite, (state.D, state.D_visc, state.δ_max_n, state.δ_max_t,
                       state.δ_max_eff, state.accumulated_damage)) || throw(ArgumentError(
            "committed CZM history contains non-finite values at element $i"))
        state.D == result.damage[i] && state.D_visc == result.damage_visc[i] &&
            state.fractured == result.fractured[i] || throw(ArgumentError(
            "committed CZM D/D_visc/fractured differs from result at element $i"))
    end
    return result
end

function capture_czm_gp_response(mesh, displacement, gp, param, workspace, model)
    capture = (separation_n=zeros(size(gp)), separation_t=zeros(size(gp)),
        traction_n=zeros(size(gp)), traction_t=zeros(size(gp)))
    check_czm_workspace(mesh, workspace)
    # Use the assembly kinematics and law with the accepted history frozen.
    separations, tractions = evaluate_czm_response(mesh, displacement, param;
        assemble_equilibrium=false,
        czm=(; workspace, gp_damage_states=gp, gp_trial_states=nothing,
            gp_capture=capture, gp_history_loading=nothing, visc_beta=0.0,
            options=(; model)))
    return capture, separations, tractions
end

"""
    get_damage_statistics(damage_states)
"""
function get_damage_statistics(damage_states::AbstractVector{DamageState})
    n = length(damage_states)

    if n == 0
        return (max_D=0.0, mean_D=0.0, min_D=0.0, n_fractured=0, fraction_damaged=0.0, total_accumulated=0.0)
    end

    D_vals = map(damage_states) do s
        isfinite(s.D) && 0<=s.D<=1 && isfinite(s.accumulated_damage) ||
            throw(ArgumentError("invalid damage statistics source"))
        s.D
    end
    n_fractured = count(s -> s.fractured, damage_states)
    n_damaged = count(d -> d > 0.01, D_vals)
    accumulated = [s.accumulated_damage for s in damage_states]

    return (
        max_D = maximum(D_vals),
        mean_D = mean(D_vals),
        min_D = minimum(D_vals),
        n_fractured = n_fractured,
        fraction_damaged = n_damaged / n,
        total_accumulated = sum(accumulated)
    )
end

"""
    check_fracture_criterion(damage_states; threshold=0.99)
"""
function check_fracture_criterion(damage_states::AbstractVector{DamageState}; threshold::Float64=0.99)
    stats = get_damage_statistics(damage_states)

    is_fractured_avg = stats.mean_D >= threshold
    is_fractured_count = (stats.n_fractured / max(1, length(damage_states))) > 0.5

    is_fractured = is_fractured_avg || is_fractured_count

    fracture_info = (
        is_fractured = is_fractured,
        criterion = is_fractured_avg ? :average_damage : (is_fractured_count ? :fractured_count : :none),
        stats = stats
    )

    return is_fractured, fracture_info
end

"""
    reset_damage_states!(ms)

原位重置 MechState 上的损伤状态。
"""
function reset_damage_states!(ms::MechState)
    if ms.gp_damage_states === nothing
        ms.mechanics_initialized && throw(ArgumentError("initialized mechanics lacks required GP history"))
        new_gp = nothing
    else
        size(ms.gp_damage_states,1) == length(ms.damage_states) ||
            throw(DimensionMismatch("GP and element damage history lengths differ"))
        new_gp = [DamageState() for _ in axes(ms.gp_damage_states,1), _ in axes(ms.gp_damage_states,2)]
    end
    new_elements = [DamageState() for _ in eachindex(ms.damage_states)]
    ms.damage_states = new_elements
    ms.gp_damage_states = new_gp
    return ms
end

function check_cycle_gp_history(gp_states::Matrix{DamageState}, n_elements::Int)
    size(gp_states,1) == n_elements || throw(DimensionMismatch(
        "GP and element damage history lengths differ"))
    # The cohesive assembler uses NCweight(order), whose order is the number
    # of points (2–5). The actual GP shape supplies this existing rule.
    weights, points = NCweight(size(gp_states, 2))
    for s in gp_states
        all(isfinite,(s.D,s.D_visc,s.δ_max_n,s.δ_max_t,s.δ_max_eff,s.accumulated_damage)) &&
            0.0 <= s.D_visc <= s.D <= 1.0 &&
            min(s.δ_max_n,s.δ_max_t,s.δ_max_eff,s.accumulated_damage) >= 0.0 ||
                throw(ArgumentError("invalid cycle GP damage history"))
        if s.fractured
            s.D == s.D_visc == 1.0 || throw(ArgumentError(
                "fractured GP history requires D = D_visc = 1"))
        elseif s.D == 1.0 && s.D_visc >= 1.0 - 1e-10
            throw(ArgumentError("noncanonical GP saturation history"))
        end
    end
    return weights, points
end

"""
    accumulate_cycle_damage!(ms, cycle_damage_increment)

对真实GP的 accumulated_damage 加给定非负增量；达到1则D=1。
此接口不含物理时间，故保留D_visc；仅D和D_visc均规范饱和时标记断裂。
零增量完整no-op；非零增量要求已有GP历史，不从元素均值重建。
"""
function accumulate_cycle_damage!(ms::MechState, cycle_damage_increment::Float64)
    isfinite(cycle_damage_increment) && cycle_damage_increment >= 0.0 ||
        throw(ArgumentError("cycle damage increment must be finite and nonnegative"))
    cycle_damage_increment == 0.0 && return ms
    ms.gp_damage_states === nothing && throw(ArgumentError(
        "nonzero cycle damage increment requires real GP history"))
    weights, _ = check_cycle_gp_history(ms.gp_damage_states,length(ms.damage_states))
    new_gp = clone_damage_states(ms.gp_damage_states)
    for s in new_gp
        if !s.fractured
            s.accumulated_damage += cycle_damage_increment
            if s.accumulated_damage >= 1.0
                s.D = 1.0
            end
            s.fractured = s.D == 1.0 && s.D_visc >= 1.0 - 1e-10
            s.fractured && (s.D_visc = 1.0)
        end
    end
    check_cycle_gp_history(new_gp,length(ms.damage_states))
    new_damage_states = aggregate_gp_damage_states(new_gp,weights)
    all(s->all(isfinite,(s.D,s.D_visc,s.δ_max_n,s.δ_max_t,s.δ_max_eff,s.accumulated_damage)),
        new_damage_states) || throw(ArgumentError("non-finite aggregated cycle damage history"))
    ms.damage_states = new_damage_states
    ms.gp_damage_states = new_gp
    return ms
end

"""
    czm_output_to_variables(result, variables; committed_states)

Export a successful step with its real committed element history. Equilibrium
damage alone does not determine whether viscous traction has fully vanished.
"""
function czm_output_to_variables(result::CZMResult, variables::Dict{String, Union{Array{Float64}, Float64}};
                                 committed_states::AbstractVector{DamageState})
    check_czm_committed_output(result, committed_states)
    return record_czm_output!(copy(variables), result, committed_states)
end

function record_czm_output!(variables, result, committed_states)
    variables["czm displacement x"] = result.displacement[1:2:end]
    variables["czm displacement y"] = result.displacement[2:2:end]
    variables["czm damage"] = copy(result.damage)
    variables["czm traction normal"] = copy(result.traction_n)
    variables["czm traction tangent"] = copy(result.traction_t)
    variables["czm separation normal"] = copy(result.separation_n)
    variables["czm separation tangent"] = copy(result.separation_t)
    separation_eff = hypot.(max.(result.separation_n, 0.0), result.separation_t)
    variables["czm separation effective"] = separation_eff

    variables["czm D_max"] = maximum(result.damage)
    variables["czm D_mean"] = mean(result.damage)
    variables["czm δ_max_eff"] = [maximum(s.δ_max_eff for s in committed_states)]
    variables["czm n_fractured"] = Float64(count(result.fractured))

    return variables
end

"""
    czm_max_separation_key(czm_model)

Return the physical result key corresponding to the separation measure that
drives the selected cohesive model.
"""
function czm_max_separation_key(czm_model::String)
    czm_model == "mix" && return "czm δ_max_eff [m]"
    czm_model == "model1" && return "czm δ_max_n [m]"
    throw(ArgumentError("unsupported CZM model: $czm_model"))
end
