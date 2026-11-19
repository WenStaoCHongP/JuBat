# ========================================================================
# CZM Post-processing, Statistics & Damage Management
# ========================================================================
# 从 CzmSolve.jl 拆分出来的后处理、统计和损伤管理函数。
# 这些函数无状态、纯计算，独立于求解器主循环。
# 损伤状态自 2026-08-30 重构起存于 MechState.damage_states——
# 本文件函数直接接收 damage_states 向量（不再从 czm_mesh 读取）。
# ========================================================================

# ========================================================================
# CZMSnapshot — per-step CZM state for CSV export
# ========================================================================

"""
    CZMSnapshot

Stores per-step CZM solver state for CSV export.
All physical values are stored in NORMALIZED (dimensionless) form.
Denormalization happens at CSV write time using `case.param.scale`.
"""
mutable struct CZMSnapshot
    time_s::Float64                     # phase-local physical time [s]; add PhaseResult.t_start for global CSV time
    cycle::Int                          # cycle number
    phase::String                       # phase name
    displacement::Vector{Float64}       # ndof-length, normalized
    damage::Vector{Float64}             # n_coh-length, [0,1]
    damage_visc::Vector{Float64}         # real accepted viscous damage
    fractured::BitVector               # all actual GP flags, never a D threshold
    separation_n::Vector{Float64}       # n_coh-length, normalized
    separation_t::Vector{Float64}       # n_coh-length, normalized
    traction_n::Vector{Float64}         # n_coh-length, normalized
    traction_t::Vector{Float64}         # n_coh-length, normalized
    converged::Bool
    iterations::Int
    residual_norm::Float64
    method::String                      # "basic", "load_substep", or "arc_length"
    mechanical_dt_s::Float64            # actual accumulated mechanical interval [s]
    czm_model::String                   # model used by this accepted step
    gp_damage_states::Matrix{DamageState} # copied accepted history, indexed (COH element, GP)
    gp_points::Vector{Float64}          # actual NCweight point order
    gp_separation_n::Matrix{Float64}    # current separations, not history peaks
    gp_separation_t::Matrix{Float64}
    gp_traction_n::Matrix{Float64}      # fixed accepted history, visc_beta=0
    gp_traction_t::Matrix{Float64}
    plasticity::Bool
    bulk_kappa::Union{Nothing,Matrix{Float64}} # separate (bulk element, bulk GP); absent with J2 off
end

"""Validate a successful physical output; failed CZMResult remains available for diagnostics."""
function check_czm_physical_output(result::Union{CZMResult,CZMSnapshot})
    all(a -> all(isfinite, a), (result.displacement, result.damage, result.damage_visc,
        result.separation_n, result.separation_t, result.traction_n, result.traction_t)) ||
        throw(ArgumentError("CZM physical output contains non-finite fields"))
    return result
end

"""
    CZMSnapshot(result, mech, mesh, param; time_s, mechanical_dt_s, cycle, phase, method, czm_model, plasticity, czm_workspace)

Copy the current accepted mechanical output. GP separations/tractions are captured
by the production COH loop at fixed accepted history and beta=0; no history advances.
Bulk J2 kappa keeps its own element/GP topology and is absent when plasticity is off.
"""
function CZMSnapshot(result::CZMResult, mech::MechState, mesh::CohesiveMesh, param::Params;
        time_s::Float64, mechanical_dt_s::Float64, cycle::Int, phase::String,
        method::String, czm_model::String, plasticity::Bool, czm_workspace::CZMWorkspace)
    gp = clone_damage_states(mech.gp_damage_states)
    capture = (separation_n=zeros(size(gp)), separation_t=zeros(size(gp)),
        traction_n=zeros(size(gp)), traction_t=zeros(size(gp)))
    assemble_czm_system(mesh, result.displacement, param;
        czm=(; workspace=czm_workspace, gp_damage_states=gp, gp_trial_states=nothing,
            gp_capture=capture, gp_history_loading=nothing,
            visc_beta=0.0, options=(; model=czm_model)))
    bulk_kappa = if plasticity
        map(s -> s.kappa, mech.plastic_states)
    else
        nothing
    end
    snapshot = CZMSnapshot(time_s,cycle,phase,copy(result.displacement),copy(result.damage),
        copy(result.damage_visc),copy(result.fractured),copy(result.separation_n),copy(result.separation_t),
        copy(result.traction_n),copy(result.traction_t),result.converged,result.iterations,
        result.residual_norm,method,mechanical_dt_s,czm_model,gp,
        copy(NCweight(mesh.czm_submesh.mesh_bonded.gs.order)[2]),
        capture.separation_n,capture.separation_t,capture.traction_n,capture.traction_t,plasticity,bulk_kappa)
    return check_czm_snapshot(snapshot)
end

"""Validate the physical fields shared by the step result and CSV snapshot."""
check_czm_snapshot(snapshot::CZMSnapshot) = check_czm_physical_output(snapshot)

"""
    get_damage_statistics(damage_states)
"""
function get_damage_statistics(damage_states::AbstractVector{DamageState})
    n = length(damage_states)

    if n == 0
        return (max_D=0.0, mean_D=0.0, min_D=0.0, n_fractured=0, fraction_damaged=0.0, total_accumulated=0.0)
    end

    D_vals = [s.D for s in damage_states]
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
    if !ms.mechanics_initialized && ms.gp_damage_states === nothing
        new_gp = nothing
    else
        new_gp = [DamageState() for _ in axes(ms.gp_damage_states,1), _ in axes(ms.gp_damage_states,2)]
    end
    new_elements = [DamageState() for _ in eachindex(ms.damage_states)]
    ms.damage_states = new_elements
    ms.gp_damage_states = new_gp
    return ms
end

"""
    accumulate_cycle_damage!(ms, cycle_damage_increment)

对真实GP的 accumulated_damage 加给定非负增量；达到1则D=1。
此接口不含物理时间，故保留D_visc；仅D和D_visc均规范饱和时标记断裂。
零增量完整no-op；非零增量要求已有GP历史，不从元素均值重建。
"""
function accumulate_cycle_damage!(ms::MechState, cycle_damage_increment::Float64)
    cycle_damage_increment == 0.0 && return ms
    weights = NCweight(size(ms.gp_damage_states, 2))[1]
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
    new_damage_states = aggregate_gp_damage_states(new_gp,weights)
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
    check_czm_physical_output(result)
    new_variables = copy(variables)
    new_variables["czm displacement x"] = result.displacement[1:2:end]
    new_variables["czm displacement y"] = result.displacement[2:2:end]
    new_variables["czm damage"] = copy(result.damage)
    new_variables["czm traction normal"] = copy(result.traction_n)
    new_variables["czm traction tangent"] = copy(result.traction_t)
    new_variables["czm separation normal"] = copy(result.separation_n)
    new_variables["czm separation tangent"] = copy(result.separation_t)
    separation_eff = hypot.(max.(result.separation_n, 0.0), result.separation_t)
    new_variables["czm separation effective"] = separation_eff

    new_variables["czm D_max"] = maximum(result.damage)
    new_variables["czm D_mean"] = mean(result.damage)
    new_variables["czm δ_max_eff"] = [maximum(s.δ_max_eff for s in committed_states)]
    new_variables["czm n_fractured"] = Float64(count(result.fractured))

    return new_variables
end

"""
    czm_max_separation_key(czm_model)

Return the physical result key corresponding to the separation measure that
drives the selected cohesive model.
"""
function czm_max_separation_key(czm_model::String)
    return (mix="czm δ_max_eff [m]", model1="czm δ_max_n [m]")[Symbol(czm_model)]
end
