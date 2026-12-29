using Parameters: @with_kw

"""Per-evaluation CZM inputs and trial buffers; accepted history remains in MechState."""
@with_kw mutable struct CZMVariables{B,D}
    workspace::CZMWorkspace
    options::CzmOptions
    load::MechanicalLoad

    gp_damage_states::Matrix{DamageState}
    gp_trial_states::Union{Nothing,Matrix{DamageState}}
    gp_capture::Union{Nothing,NamedTuple}
    gp_history_loading::Union{Nothing,AbstractMatrix{Bool}}

    visc_beta::Float64
    eigenstrain::Union{Nothing,NamedTuple}
    committed_plastic_states::Union{Nothing,Matrix{PlasticState}}
    trial_plastic_states::Union{Nothing,Matrix{PlasticState}}
    prestress::Union{Nothing,Vector{NTuple{3,Float64}}}

    boundary::B
    bc_dofs::D
    bc_vals::Vector{Float64}
    rhs::Vector{Float64}
    separator_contact::Union{Nothing,SeparatorContactTrial} = nothing
end

mutable struct CZMResult
    displacement::Vector{Float64}
    damage::Vector{Float64}
    damage_visc::Vector{Float64}
    fractured::BitVector
    traction_n::Vector{Float64}
    traction_t::Vector{Float64}
    separation_n::Vector{Float64}
    separation_t::Vector{Float64}
    converged::Bool
    iterations::Int64
    residual_norm::Float64
    
    CZMResult(ndof::Int, n_coh::Int) = new(
        zeros(ndof), zeros(n_coh), zeros(n_coh), falses(n_coh), zeros(n_coh), zeros(n_coh),
        zeros(n_coh), zeros(n_coh), false, 0, Inf)
end

mechanical_eigenstrain(load::MechanicalLoad) =
    (dT=load.dT, Δsn=load.Δsoc_n, Δsp=load.Δsoc_p)

bulk_embeds_eigenstrain(options::CzmOptions) = options.geo_nonlinear || options.j2_plasticity

function clone_damage_state(s::DamageState)
    new_state = DamageState()
    new_state.D = s.D
    new_state.D_visc = s.D_visc
    new_state.δ_max_n = s.δ_max_n
    new_state.δ_max_t = s.δ_max_t
    new_state.δ_max_eff = s.δ_max_eff
    new_state.fractured = s.fractured
    new_state.accumulated_damage = s.accumulated_damage
    return new_state
end

function clone_damage_states(damage_states::AbstractArray{DamageState})
    return map(clone_damage_state, damage_states)
end

"""
    same_csc_contents(A, B) -> Bool

仅当两个 CSC 矩阵的尺寸、稀疏结构和存储数值完全一致时返回 `true`。
用于判定 BC 后刚度矩阵能否安全复用已有分解。
"""
function same_csc_contents(
    A::SparseMatrixCSC{Float64, Int64},
    B::SparseMatrixCSC{Float64, Int64},
)
    return size(A) == size(B) &&
           A.colptr == B.colptr &&
           A.rowval == B.rowval &&
           isequal(A.nzval, B.nzval)
end

# Keep the scaling with its factor so all Newton and affine right-hand sides
# use the same change of variables, including when a factor is reused.
struct EquilibratedCZMFactor{F}
    factor::F
    scale::Vector{Float64}
end

function EquilibratedCZMFactor(K)
    Ks, d = equilibrate_czm_matrix(K)
    return EquilibratedCZMFactor(lu(Ks), d)
end

Base.:\(f::EquilibratedCZMFactor, rhs::Vector{Float64}) =
    f.scale .* (f.factor \ (f.scale .* rhs))

"""
    solve_czm_linear_system_cached!(ws, K_bc, R_bc; equilibrated=false) -> Δu

仅在原始 BC 后矩阵内容与均衡模式均一致时复用。分解和回代成功后才提交缓存。
"""
function solve_czm_linear_system_cached!(
    ws::CZMAssemblyWorkspace,
    K_bc::SparseMatrixCSC{Float64, Int64},
    R_bc::Vector{Float64};
    equilibrated::Bool=false,
)
    entry = czm_stiffness_factor(ws, K_bc, equilibrated)
    Δu = entry.factor \ R_bc
    cache_czm_factor!(ws, entry)
    return Δu
end

function cache_czm_factor!(ws::CZMAssemblyWorkspace, entry)
    ws.K_bc_factor_matrix = entry.matrix
    ws.K_bc_factorization = entry.factor
    return nothing
end

function czm_stiffness_factor(ws::CZMAssemblyWorkspace, K_bc::SparseMatrixCSC{Float64,Int64},
        equilibrated::Bool)
    cached_matrix = ws.K_bc_factor_matrix
    cached_factorization = ws.K_bc_factorization
    if cached_matrix !== nothing && cached_factorization !== nothing &&
       (cached_factorization isa EquilibratedCZMFactor) == equilibrated &&
       same_csc_contents(cached_matrix, K_bc)
        return (matrix=cached_matrix, factor=cached_factorization)
    end

    # 三角矩阵的 factorize 可返回原矩阵的视图，须从缓存自持的副本分解。
    matrix = copy(K_bc)
    factor = equilibrated ? EquilibratedCZMFactor(matrix) : factorize(matrix)
    return (; matrix, factor)
end

"""
    solve_equilibrated(K_bc, R_bc)

geo 路径线性求解的对角均衡化：D = diag(1/√colmax)，求解 (D·K·D)·y = D·R 后回代
Δu = D·y。装配切线在归一化体系下量级跨约 22 个数量级，直接分解时 UMFPACK 数值
主元退化（填充 ~69×，单次 ~2.5 s）；均衡化后填充 ~10×、~0.2 s（实测 12–14×）。
与 `K_bc \\ R_bc` 数学等价，仅舍入路径不同（解偏差 ~1e-9 相对）——geo 路径基线
自 2026-09-09 批次起按此数值口径重冻结。
"""
function solve_equilibrated(K_bc::SparseMatrixCSC{Float64, Int64}, R_bc::Vector{Float64})
    Ks, d = equilibrate_czm_matrix(K_bc)
    return d .* (Ks \ (d .* R_bc))
end

function equilibrate_czm_matrix(K_bc::SparseMatrixCSC{Float64, Int64})
    n = size(K_bc, 2)
    d = Vector{Float64}(undef, n)
    @inbounds for j in 1:n
        vmax = 0.0
        for p in K_bc.colptr[j]:(K_bc.colptr[j+1]-1)
            vmax = max(vmax, abs(K_bc.nzval[p]))
        end
        iszero(vmax) && throw(SingularException(j))
        isfinite(vmax) || throw(ArgumentError("non-finite CZM stiffness in column $j"))
        d[j] = 1.0 / sqrt(vmax)
    end
    nzval = similar(K_bc.nzval)
    @inbounds for j in 1:n
        dj = d[j]
        for p in K_bc.colptr[j]:(K_bc.colptr[j+1]-1)
            nzval[p] = d[K_bc.rowval[p]] * K_bc.nzval[p] * dj
        end
    end
    return SparseMatrixCSC(K_bc.m, K_bc.n, K_bc.colptr, K_bc.rowval, nzval), d
end

"""
    backtrack_line_search!(evaluate, u, Δu, R_norm_current; czm, max_halvings=8, solve_correction=nothing, contact_system=nothing, limit_contact=false, work=nothing)

回溯线搜索（零化式 BC 残差）；装配由调用算法的 evaluate 闭包提供。
返回 (u_new, R_new_norm, accepted, α_used, assembly)。
accepted 时返回的 u_new 已含 BC 赋值，外部无需再执行 u = u + α*Δu；
未 accepted 时返回原始 u（未修改），调用者须退出或在原点重建方向。
accepted 时 assembly = 被接受试探点的 (K_total, f_int, separations, tractions)。
接受试探点是本函数执行的最后一次装配，其输入（u_trial 与冻结的损伤/塑性试探态/
本征应变/预应力/粘性系数/BC）与下一轮 Newton 入口装配完全一致，故结果可被入口
逐位复用；未 accepted 时为 nothing。trial 塑性缓冲停留在接受点，同样与入口重写
逐位一致。

光滑隔膜接触预测可传入当前切线的线性求解，按试探残差产生的位移修正量判步。
伪瞬态方向受移位主导时，可传入初始不平衡力沿方向做功的绝对值 work。
返回的残差仍是试探点的力残差范数。
"""
function backtrack_line_search!(evaluate, u, Δu, R_norm_current;
        czm, max_halvings::Int=8, solve_correction=nothing, contact_system=nothing, limit_contact=false, work=nothing)
    α = 1.0
    merit_current = solve_correction === nothing ? R_norm_current : norm(Δu)
    for trial in 1:max_halvings
        u_trial = u + α * Δu
        apply_czm_dirichlet!(u_trial, czm.bc_dofs, czm.bc_vals)

        K_trial, f_int_trial, sep_trial, trac_trial = evaluate(u_trial)

        R_trial = czm.rhs - f_int_trial
        set_czm_residual!(R_trial, u_trial, czm.bc_dofs, czm.bc_vals)

        R_trial_norm = norm(R_trial)
        merit = if solve_correction === nothing
            R_trial_norm
        else
            zero_czm_bc_entries!(R_trial, czm.bc_dofs)
            norm(solve_correction(R_trial))
        end
        # Directional work is a globalization test only. A trial must
        # still satisfy the full residual and gap checks before commitment.
        if merit < merit_current || (work !== nothing && abs(dot(Δu, R_trial)) < work)
            if limit_contact
                # PorePy's global search sets the upper bound for local constraints.
                # Reassemble a shortened step within the original trial budget.
                weight = separator_constraint_weight(czm, u, u_trial)
                if weight < 1.0
                    α *= weight
                    continue
                end
            end
            return u_trial, R_trial_norm, true, α,
                (K_trial, f_int_trial, sep_trial, trac_trial)
        end

        α *= 0.5
        if contact_system !== nothing && trial == max_halvings ÷ 2
            # Reserve the remaining trials for one corrected direction, with no budget reset.
            corrected = predicted_separator_direction(czm, u, α * Δu, ldexp(1.0, 1-max_halvings) * Δu, contact_system...)
            if corrected !== nothing
                Δu = corrected
                α = 1.0
            end
        end
    end
    return u, R_norm_current, false, 0.0, nothing
end

# PorePy ContactIndicators and ConstraintLineSearch (0ee933fc), adapted to
# fixed normal multipliers and the accepted-to-trial slip path in JuBat.
function separator_constraint_indicator(contact, i, gap, slip, sliding)
    kn, kt = contact.stiffness[i]
    p = contact.multiplier[i] - kn*gap
    sliding || return p
    p > 0 || return 0.0
    old = contact.previous[i]
    fraction, _ = separator_reclosure_fraction(gap, old)
    τ = old.tangential_traction + kt*(fraction*(slip - old.tangential_displacement))
    return abs(τ) - contact.mu*p
end

# Limit changes of contact branch, not the residual or the physical time step.
# Read u directly: a rejected trial may already have overwritten contact.state.
function separator_constraint_weight(czm, u, endpoint)
    contact = czm.separator_contact
    pairs = czm.workspace.mesh.contact_pairs
    moment = 0.0
    for (i, pair) in enumerate(pairs)
        g, s = separator_contact_displacement(pair, u)
        kn, kt = contact.stiffness[i]
        old = contact.previous[i]
        fraction, _ = separator_reclosure_fraction(g, old)
        estimate = hypot(contact.multiplier[i], old.tangential_traction) +
            hypot(kn*g, kt*(fraction*(s - old.tangential_displacement)))
        moment += clamp(estimate, 1e-8, 1e8)^5
    end
    scale = (moment / length(pairs))^0.2
    α = 1.0
    for sliding in (false, true)
        sliding && iszero(contact.mu) && break
        tol = 0.3 * scale
        for pass in 1:10
            bound = α
            for (i, pair) in enumerate(pairs)
                g, s = separator_contact_displacement(pair, u)
                ge, se = separator_contact_displacement(pair, endpoint)
                dg, ds = ge - g, se - s
                a = separator_constraint_indicator(contact, i, g, s, sliding)
                b = separator_constraint_indicator(contact, i, g + α*dg, s + α*ds, sliding)
                abs(b) > tol + 8eps(max(abs(a), scale)) && a*b < -1e-8 * scale^2 || continue
                if sliding
                    # Nonlinear reclosure and absolute shear. Bracket the signed
                    # overshoot using scalar contact evaluations, without assembly.
                    lo, hi = 0.0, α
                    while hi - lo > 1e-4 * α || (lo == 0 && hi > 1e-10)
                        mid = (lo + hi)/2
                        value = separator_constraint_indicator(contact, i, g + mid*dg, s + mid*ds, true)
                        if sign(b)*value > tol
                            hi = mid
                        else
                            lo = mid
                        end
                    end
                    bound = min(bound, lo)
                else
                    target = copysign(tol, b)
                    bound = min(bound, α * ((target - a)/(b - a)))
                end
            end
            bound == α && break
            α = max(1e-10, bound)
            α == 1e-10 && return α
            # Repeat with less overshoot only for widespread remaining violations.
            remaining = 0
            for (i, pair) in enumerate(pairs)
                g, s = separator_contact_displacement(pair, u)
                ge, se = separator_contact_displacement(pair, endpoint)
                a = separator_constraint_indicator(contact, i, g, s, sliding)
                b = separator_constraint_indicator(contact, i, g + α*(ge-g), s + α*(se-s), sliding)
                remaining += abs(b) > tol + 8eps(max(abs(a), scale)) && a*b < -1e-8 * scale^2
            end
            remaining < 0.2 * length(pairs) && break
            tol *= 0.5
        end
    end
    return α
end

# Only a direction model. A strictly open pair exerts zero force at u.
# Integrate its unilateral normal tangent over the predicted closing part
# of the free Newton step. The actual trial uses the original Coulomb law.
function separator_reclosure_stiffness(mesh, contact, step, bc_dofs, residual_norm)
    rows = Int[]
    cols = Int[]
    entries = Float64[]
    closing_force = zeros(length(step))
    for (i, pair) in pairs(mesh.contact_pairs)
        state = contact.state[i]
        # g = λ = 0 already has the contact-side tangent at the touching point.
        state.pressure == 0.0 && state.gap > 0.0 || continue
        kn, _ = contact.stiffness[i]
        dg, _ = separator_contact_displacement(pair, step)
        dp = -kn * dg
        dp > 0 || continue
        p = (contact.multiplier[i] - kn * state.gap) + dp
        p > 0 || continue
        k = pair.weight * kn * (p / dp)
        nx, ny = pair.normal
        bn = (-nx, -ny, nx, ny)
        dofs = (2*pair.inner-1, 2*pair.inner, 2*pair.outer-1, 2*pair.outer)
        for a in 1:4
            closing_force[dofs[a]] -= pair.weight * p * bn[a]
            for b in 1:4
                push!(rows, dofs[a])
                push!(cols, dofs[b])
                push!(entries, k * bn[a] * bn[b])
            end
        end
    end
    isempty(entries) && return nothing
    # Only pay for a second factorization if the predicted new normal forces
    # alone exceed the current free force imbalance.
    zero_czm_bc_entries!(closing_force, bc_dofs)
    norm(closing_force) > residual_norm || return nothing
    return sparse(rows, cols, entries, length(step), length(step))
end

function predict_separator_reclosure_direction(czm, step, K, R, residual_norm)
    extra = separator_reclosure_stiffness(czm.workspace.mesh, czm.separator_contact,
        step, czm.bc_dofs, residual_norm)
    extra === nothing && return step
    A, rhs = apply_bc_czm(K + extra, R; bc_dofs=czm.bc_dofs, bc_vals=czm.bc_vals)
    d = czm_linear_solve(A, rhs, czm.bc_dofs; czm_workspace=czm.workspace)
    # Always let the caller reject non-finite linear solves. If the new
    # direction fails the base descent test, retain the original Newton step.
    all(isfinite, d) || return d
    return dot(R, K*d) > 0 ? d : step
end

# Linearize contact at the predicted endpoint while keeping bulk and CZM at u.
# Trial assemblies must not overwrite the physical history or the live search buffers.
function predicted_separator_direction(czm, u, step, min_step, K, R)
    mesh = czm.workspace.mesh
    contact = czm.separator_contact
    target = u + step
    apply_czm_dirichlet!(target, czm.bc_dofs, czm.bc_vals)
    scratch = SeparatorContactTrial(contact.previous, contact.multiplier, similar(contact.state),
        contact.stiffness, contact.mu, contact.gap_tolerance, 0.0)
    f0, fp = zero(u), zero(u)
    C0 = assemble_separator_contact!(f0, mesh, u, scratch)
    # Preserve viable small steps. Re-evaluate only the contact force at the
    # smallest admissible trial, using the base tangent for all other terms.
    small = u + min_step
    apply_czm_dirichlet!(small, czm.bc_dofs, czm.bc_vals)
    fmin = zero(u)
    base = copy(scratch.state)
    assemble_separator_contact!(fmin, mesh, small, scratch)
    v = small - u
    estimate = R - K*v + C0*v - (fmin - f0)
    set_czm_residual!(estimate, small, czm.bc_dofs, czm.bc_vals)
    norm(estimate) < norm(R) && return nothing
    Cp = assemble_separator_contact!(fp, mesh, target, scratch)
    changed = false
    for i in eachindex(base)
        a, b = base[i], scratch.state[i]
        if a.status !== b.status ||
                (a.status === :slip && sign(a.tangential_traction) != sign(b.tangential_traction)) ||
                (contact.previous[i].status === :open && contact.previous[i].gap > 0 &&
                    (a.gap < 0) != (b.gap < 0))
            changed = true
            break
        end
    end
    changed || return nothing

    # Model the force at u+d as fp + Cp*(d - (target-u)), including the affine offset.
    rhs = R - (fp - f0 - Cp*(target - u))
    set_czm_residual!(rhs, u, czm.bc_dofs, czm.bc_vals)
    K_bc, R_bc = apply_bc_czm(K + (Cp - C0), rhs; bc_dofs=czm.bc_dofs, bc_vals=czm.bc_vals)
    d = try
        czm_linear_solve(K_bc, R_bc, czm.bc_dofs; czm_workspace=czm.workspace)
    catch err
        err isa Union{SingularException,ZeroPivotException} || rethrow()
        return nothing
    end
    all(isfinite, d) || return nothing
    # Screen the direction with the base tangent. Only the actual residual can accept it.
    apply_czm_dirichlet!(d, czm.bc_dofs, zeros(length(czm.bc_dofs)))
    dot(R, K*d) > 0 || return nothing
    return d
end

function separator_affine_correction(K_bc, czm::CZMVariables)
    dofs = czm.bc_dofs
    if dofs isa MechanicalBCDOFs && dofs.gauge !== nothing
        return R -> czm_linear_solve(K_bc, R, dofs; czm_workspace=czm.workspace)
    end
    ws = assembly_workspace(czm.workspace.mesh; czm_workspace=czm.workspace)
    cached = ws.K_bc_factorization
    factorization = if cached isa EquilibratedCZMFactor &&
        ws.K_bc_factor_matrix !== nothing && same_csc_contents(ws.K_bc_factor_matrix, K_bc)
        cached
    else
        EquilibratedCZMFactor(K_bc)
    end
    return R -> factorization \ R
end

function gp_history_for_step(ms::MechState, czm_mesh::CohesiveMesh)
    require_mechanical_load_history(ms)
    weights, _ = NCweight(czm_mesh.czm_submesh.mesh_bonded.gs.order)
    shape = (length(czm_mesh.cohesive_elements), length(weights))
    if ms.gp_damage_states === nothing
        ms.mechanics_initialized && throw(ArgumentError("initialized mechanics lacks required GP history"))
        any(s -> s.D != 0.0 || s.D_visc != 0.0 || s.δ_max_eff != 0.0 ||
                 s.δ_max_n != 0.0 || s.δ_max_t != 0.0 ||
                 s.accumulated_damage != 0.0 || s.fractured,
            ms.damage_states) && throw(ArgumentError(
            "cannot reconstruct GP damage history from a nonzero element-average history"))
        return [DamageState() for _ in 1:shape[1], _ in 1:shape[2]]
    end
    size(ms.gp_damage_states) == shape || throw(DimensionMismatch(
        "GP damage history size $(size(ms.gp_damage_states)) must equal $shape"))
    all(s->all(f->isfinite(getfield(s,f)),fieldnames(typeof(s))) && 0<=s.D<=1 && 0<=s.D_visc<=1,ms.gp_damage_states) || throw(ArgumentError("invalid GP damage history"))
    return clone_damage_states(ms.gp_damage_states)
end

function aggregate_gp_damage_states(gp_states::Matrix{DamageState},
                                    weights::AbstractVector{<:Real})
    weight_sum = sum(weights)
    element_states = Vector{DamageState}(undef, size(gp_states, 1))
    for i in axes(gp_states, 1)
        state = DamageState()
        state.D = sum(weights[g] * gp_states[i, g].D for g in eachindex(weights)) / weight_sum
        state.D_visc = sum(weights[g] * gp_states[i, g].D_visc for g in eachindex(weights)) / weight_sum
        state.δ_max_n = maximum(gp_states[i, g].δ_max_n for g in eachindex(weights))
        state.δ_max_t = maximum(gp_states[i, g].δ_max_t for g in eachindex(weights))
        state.δ_max_eff = maximum(gp_states[i, g].δ_max_eff for g in eachindex(weights))
        state.fractured = all(gp_states[i, g].fractured for g in eachindex(weights))
        state.accumulated_damage = sum(weights[g] * gp_states[i, g].accumulated_damage
                                       for g in eachindex(weights)) / weight_sum
        element_states[i] = state
    end
    return element_states
end

function prepare_plastic_state_buffers(ms::MechState, czm_mesh::CohesiveMesh,
                                       plasticity::Bool)
    plasticity || return nothing, nothing
    ne = size(czm_mesh.bulk_element, 1)
    committed = if ms.plastic_states === nothing
        ms.mechanics_initialized && throw(ArgumentError("initialized mechanics lacks required plastic history"))
        [PlasticState() for _ in 1:ne, _ in 1:4]
    else
        ms.plastic_states
    end
    size(committed) == (ne, 4) || throw(DimensionMismatch(
        "plastic state size $(size(committed)) must equal ($ne, 4)"))
    all(s -> all(isfinite, s.eps_p) && 0.0 <= s.kappa < Inf, committed) ||
        throw(ArgumentError("invalid committed plastic history"))
    return committed, clone_plastic_states(committed)
end

function prepare_czm_solver_variables(czm_mesh::CohesiveMesh, param::Params,
        ms::MechState, load::MechanicalLoad, options::CzmOptions;
        czm_workspace::CZMWorkspace, visc_beta, prestress, boundary, bc_dofs, bc_vals,
        separator_contact=nothing)
    eigenstrain = mechanical_eigenstrain(load)
    u = copy(ms.u_prev)
    gp_damage_states = gp_history_for_step(ms, czm_mesh)
    gp_trial_states = similar(gp_damage_states)
    gp_weights = NCweight(czm_mesh.czm_submesh.mesh_bonded.gs.order)[1]
    damage_states = aggregate_gp_damage_states(gp_damage_states, gp_weights)
    check_mechanical_plastic_history(ms, options)
    committed_plastic_states, trial_plastic_states =
        prepare_plastic_state_buffers(ms, czm_mesh, options.j2_plasticity)
    apply_czm_dirichlet!(u, bc_dofs, bc_vals)
    validate_mechanical_boundary_mode(boundary, options.geo_nonlinear)

    rhs = if bulk_embeds_eigenstrain(options)
        copy(load.F_ext)
    else
        load.F_ext + _assemble_thermal_chemical_load(czm_mesh, param,
            load.dT, load.Δsoc_n, load.Δsoc_p, czm_workspace.plane_assumption; czm_workspace)
    end
    czm = CZMVariables(; workspace=czm_workspace, options, load,
        gp_damage_states, gp_trial_states, gp_capture=nothing,
        gp_history_loading=nothing, visc_beta, eigenstrain,
        committed_plastic_states, trial_plastic_states, prestress, boundary,
        bc_dofs, bc_vals, rhs, separator_contact)
    return czm, (; u, damage_states, gp_weights)
end

function assemble_czm_solver_system!(czm_mesh::CohesiveMesh, u,
        param::Params; czm::CZMVariables, separator_active=nothing, defer_stiffness::Bool=false)
    if bulk_embeds_eigenstrain(czm.options)
        return _assemble_coupled_system(czm_mesh, u, param; czm,
            separator_contact=czm.separator_contact, separator_active)
    end
    # The linear bulk uses an equivalent eigenstrain load on the right-hand side.
    data = linear_bulk_czm_context(czm;
        gp_trial_states=czm.gp_trial_states, gp_capture=czm.gp_capture,
        gp_history_loading=czm.gp_history_loading)
    return _assemble_coupled_system(czm_mesh, u, param; czm=data,
        separator_contact=czm.separator_contact, separator_active, defer_stiffness)
end

function apply_czm_dirichlet!(u::AbstractVector{Float64}, bc_dofs::AbstractVector{Int64}, bc_vals::AbstractVector{Float64})
    for (dof,val) in zip(bc_dofs,bc_vals)
        u[dof] = val
    end
    return u
end

# Prepare the actual successful load before publishing any mechanical field.
# The caller supplies the strain fields actually used by the accepted assembly.
function commit_czm_state!(ms, workspace::CZMWorkspace, u, damage, gp, strain::NamedTuple;
        plastic_states=ms.plastic_states, plastic_geo_nonlinear::Union{Nothing,Bool}=nothing,
        separator_contact=ms.separator_contact)
    load = (dT=copy(strain.dT),Δsn=copy(strain.Δsn),Δsp=copy(strain.Δsp))
    all(a->all(isfinite,a),(load.dT,load.Δsn,load.Δsp)) || throw(ArgumentError("non-finite successful mechanical load"))
    displacement=copy(u)
    ms.u_prev=displacement
    ms.damage_states=damage
    ms.gp_damage_states=gp
    ms.plastic_states=plastic_states
    ms.plastic_geo_nonlinear=plastic_geo_nonlinear
    ms.last_eigenstrain=load
    ms.plane_assumption=workspace.plane_assumption
    ms.separator_contact=separator_contact
    ms.mechanics_initialized=true
    return ms
end

function zero_czm_bc_entries!(v::AbstractVector{Float64}, bc_dofs::AbstractVector{Int64})
    for dof in bc_dofs
        v[dof] = 0.0
    end
    return v
end

function fill_czm_result!(result::CZMResult, u::Vector{Float64}, damage_states::AbstractVector{DamageState}, separations::Vector{Tuple{Float64, Float64}}, tractions::Vector{Tuple{Float64, Float64}})
    result.displacement = copy(u)
    for i in eachindex(damage_states)
        result.damage[i] = damage_states[i].D
        result.damage_visc[i] = damage_states[i].D_visc
        result.fractured[i] = damage_states[i].fractured
        result.separation_n[i] = separations[i][1]
        result.separation_t[i] = separations[i][2]
        result.traction_n[i] = tractions[i][1]
        result.traction_t[i] = tractions[i][2]
    end
    return result
end

