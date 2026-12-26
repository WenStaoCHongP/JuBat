"""Scratch data for the current normal augmentation. The accepted state is read-only."""
mutable struct SeparatorContactTrial
    previous::Vector{SeparatorContactState}
    multiplier::Vector{Float64}
    state::Vector{SeparatorContactState}
    stiffness::Vector{Tuple{Float64,Float64}}
    mu::Float64
    gap_tolerance::Float64
    smoothing_force::Float64
end

"""Tangential traction and branch prediction for one inner contact solve."""
struct SeparatorActivePredictor
    dual::Vector{Float64}
    side::Vector{Int}
    traction_tangent::Vector{NTuple{3,Float64}}
end

function SeparatorActivePredictor(states::Vector{SeparatorContactState})
    return SeparatorActivePredictor([s.tangential_traction for s in states],
        [s.status === :slip ? Int(sign(s.tangential_traction)) : 0 for s in states],
        Vector{NTuple{3,Float64}}(undef, length(states)))
end

function validate_separator_options(options::CzmOptions)
    mode = options.separator_interface
    mode in (:merged, :frictional) || throw(ArgumentError(
        "separator_interface must be :merged or :frictional, got $mode"))
    method = lowercase(options.iter_method)
    mode === :merged && method == "gp_ptc" && throw(ArgumentError("gp_ptc requires frictional separator contact"))
    mode === :merged && return nothing
    mu = options.friction_mu
    mu !== nothing && isfinite(mu) && mu >= 0.0 || throw(ArgumentError(
        "frictional separator contact requires an explicit finite, nonnegative friction_mu"))
    options.geo_nonlinear && throw(ArgumentError(
        "frictional separator contact uses fixed reference directions and requires geo_nonlinear=false"))
    options.winding_prestress && throw(ArgumentError(
        "winding prestress requires geometric nonlinearity and is unavailable with frictional separator contact"))
    method in ("basic", "gp_basic", "gp_ptc", "load_substep") || throw(ArgumentError(
        "frictional separator contact supports basic, gp_basic, gp_ptc, and load_substep"))
    iszero(options.wall_time_limit_seconds) || throw(ArgumentError(
        "wall_time_limit_seconds is only supported by linear-elastic cylindrical arc_length"))
    return nothing
end

function validate_case_separator_options(options::Option)
    validate_separator_options(options.czm)
    if options.czm.separator_interface === :frictional
        options.czm.enabled && options.model != "thermal" || throw(ArgumentError(
            "frictional separator contact requires a coupled case with czm.enabled=true"))
    end
    return nothing
end

function check_separator_mesh(mesh::CohesiveMesh, options::CzmOptions)
    mesh.separator_interface === options.separator_interface || throw(ArgumentError(
        "separator_interface option $(options.separator_interface) differs from mesh mode $(mesh.separator_interface)"))
    return nothing
end

function separator_contact_displacement(pair::SeparatorContactPair, u)
    x = u[2 * pair.outer - 1] - u[2 * pair.inner - 1]
    y = u[2 * pair.outer]     - u[2 * pair.inner]
    n, t = pair.normal, pair.tangent
    return (n[1]*x + n[2]*y, t[1]*x + t[2]*y)
end

function separator_reclosure_fraction(gap, previous::SeparatorContactState)
    if previous.status === :open && previous.gap > 0.0
        if gap < 0.0
            crossing = previous.gap - gap
            return (-gap / crossing, -(previous.gap / crossing) / crossing)
        end
        return 0.0, 0.0
    end
    return 1.0, 0.0
end

function check_separator_contact_history(mesh::CohesiveMesh, ms::MechState, options::CzmOptions)
    previous = ms.separator_contact
    if mesh.separator_interface === :merged
        previous === nothing || throw(ArgumentError(
            "merged separator mesh cannot use frictional contact history"))
        return nothing
    end
    previous === nothing && throw(ArgumentError("frictional separator contact history is missing"))
    isempty(mesh.contact_pairs) && throw(ArgumentError("frictional separator mesh has no contact pairs"))
    length(previous) == length(mesh.contact_pairs) || throw(DimensionMismatch("separator contact history length"))
    mu = options.friction_mu
    for (pair, state) in zip(mesh.contact_pairs, previous)
        gap, tangential_displacement = separator_contact_displacement(pair, ms.u_prev)
        p, τ = state.pressure, state.tangential_traction
        if !(state.gap == gap && state.tangential_displacement == tangential_displacement &&
             isfinite(p) && p >= 0.0 && isfinite(τ) && abs(τ) <= mu*p &&
             (p == 0.0 ? state.status === :open : state.status in (:stick, :slip)))
            throw(ArgumentError("invalid accepted separator contact history"))
        end
    end
    return nothing
end

"""
    separator_contact_response(gap, tangential_displacement, previous, multiplier, kn, kt, mu)

Return the endpoint state and local tangent of the internal traction (-pressure, τ).
The normal multiplier is fixed during Newton iterations and τ has the sign of
the elastic relative tangential displacement.
"""
function separator_contact_response(gap, tangential_displacement, previous::SeparatorContactState,
        multiplier, kn, kt, mu)
    p_trial = multiplier - kn*gap
    # At the undeformed touching state choose the contact-side derivative. This
    # gives the first compression predictor a tangent without imposing preload.
    if p_trial < 0.0 || (p_trial == 0.0 && gap > 0.0)
        state = SeparatorContactState(gap, 0.0, 0.0, tangential_displacement, :open)
        return (; state, tangent=(nn=0.0, nt=0.0, tn=0.0, tt=0.0))
    end

    p = max(0.0, p_trial)
    Δs = tangential_displacement - previous.tangential_displacement
    # If the last state was open, only retain motion after the linear
    # accepted-to-trial displacement path reaches zero normal clearance.
    fraction, d_fraction_d_gap = separator_reclosure_fraction(gap, previous)
    τ_trial = previous.tangential_traction + kt*(fraction*Δs)
    limit = mu*p
    if mu == 0.0
        τ = 0.0
        tn, tt = 0.0, 0.0
        status = iszero(τ_trial) ? :stick : :slip
    elseif abs(τ_trial) <= limit
        τ = τ_trial
        tn, tt = kt*(d_fraction_d_gap*Δs), kt*fraction
        status = :stick
    else
        τ = copysign(limit, τ_trial)
        tn, tt = -copysign(mu*kn, τ_trial), 0.0
        status = :slip
    end
    state = SeparatorContactState(gap, p, τ, tangential_displacement, p == 0.0 ? :open : status)
    return (; state, tangent=(nn=kn, nt=0.0, tn, tt))
end

# The rounded positive part provides a differentiable predictor across contact
# switches. The negative branch avoids cancellation for negative large z.
function rounded_positive_part(z, ε)
    h = hypot(z, ε)
    value = z >= 0.0 ? (z + h) / 2 : ε * (ε / (h - z)) / 2
    return value, (1 + z/h) / 2
end

function separator_predictor_response(gap, tangential_displacement, previous, multiplier, kn, kt, mu, ε)
    p, dp = rounded_positive_part(multiplier - kn*gap, ε)
    fraction, d_fraction_d_gap = if previous.status === :open && previous.gap > 0.0
        penetration, slope = rounded_positive_part(-gap, ε/kn)
        crossing = previous.gap + penetration
        (penetration/crossing, -(slope * previous.gap)/crossing^2)
    else
        (1.0, 0.0)
    end
    Δs = tangential_displacement - previous.tangential_displacement
    τ_trial = previous.tangential_traction + kt*fraction*Δs
    upper, d_upper = rounded_positive_part(τ_trial + mu*p, ε)
    lower, d_lower = rounded_positive_part(τ_trial - mu*p, ε)
    τ = upper - lower - mu*p
    nn = kn*dp
    tn = (d_upper - d_lower)*kt*d_fraction_d_gap*Δs - (d_upper + d_lower - 1)*mu*nn
    tt = (d_upper - d_lower)*kt*fraction
    return p, τ, (nn=nn, nt=0.0, tn=tn, tt=tt)
end

function advance_separator_predictor!(contact::SeparatorContactTrial, residual_norm, tolerance, iter)
    pair_scale = sqrt(length(contact.previous))
    if iter == 1 && residual_norm >= tolerance
        # Distribute the current residual scale over the pair forces.
        contact.smoothing_force = residual_norm / pair_scale
        return true
    end
    ε = contact.smoothing_force
    if ε > 0.0 && residual_norm < 0.15*pair_scale*ε
        # Reduce smoothing after balancing its force contribution. The last
        # stage always reassembles the exact Coulomb and unilateral residual.
        ε /= 4
        contact.smoothing_force = ε <= tolerance / pair_scale ? 0.0 : ε
        return true
    end
    return false
end

function separator_active_response!(active::SeparatorActivePredictor, i, state, tangent, previous, kn, kt, mu)
    p = state.pressure
    if iszero(p) || iszero(mu)
        active.side[i] = 0
        active.traction_tangent[i] = (0.0, 0.0, 0.0)
        return state.tangential_traction, tangent
    end
    Δs = state.tangential_displacement - previous.tangential_displacement
    fraction, d_fraction_d_gap = separator_reclosure_fraction(state.gap, previous)
    elastic = previous.tangential_traction + kt*fraction*Δs
    dual = active.dual[i]
    # Near convergence, give the estimated traction more weight than the full
    # elastic predictor when identifying a branch at the Coulomb bound.
    vote = dual + 1e-3*(elastic - dual)
    limit = mu*p
    side = vote > limit ? 1 : vote < -limit ? -1 : 0
    # A trial reversal first goes through the sticking branch.
    side * active.side[i] == -1 && (side = 0)
    active.side[i] = side
    τ = iszero(side) ? elastic : side*limit
    tn, tt = iszero(side) ? (kt*d_fraction_d_gap*Δs, kt*fraction) : (-side*mu*kn, 0.0)
    active.traction_tangent[i] = (τ, tn, tt)
    return τ, (nn=tangent.nn, nt=0.0, tn, tt)
end

function extrapolate_separator_traction!(active::SeparatorActivePredictor, mesh::CohesiveMesh, correction)
    for (i, pair) in pairs(mesh.contact_pairs)
        Δg, Δs = separator_contact_displacement(pair, correction)
        τ, tn, tt = active.traction_tangent[i]
        active.dual[i] = τ + tn*Δg + tt*Δs
    end
    return nothing
end

function separator_contact_entry_fraction(mesh::CohesiveMesh, contact::SeparatorContactTrial,
        correction, exact_residual_norm)
    fraction = 1.0
    for (i, pair) in pairs(mesh.contact_pairs)
        state = contact.state[i]
        iszero(state.pressure) || continue
        kn, _ = contact.stiffness[i]
        Δg, _ = separator_contact_displacement(pair, correction)
        Δp = -kn*Δg
        p_start = contact.multiplier[i] - kn*state.gap
        # An open pair can close during the correction without supplying its
        # contact stiffness to that correction. Bound its predicted new nodal
        # force by the exact residual scale until the next active-set update.
        permitted_pressure = exact_residual_norm / pair.weight
        if p_start + Δp > permitted_pressure
            fraction = min(fraction, (permitted_pressure - p_start) / Δp)
        end
    end
    return fraction
end

function prepare_separator_contact(mesh::CohesiveMesh, param::Params, plane_assumption::Symbol,
        previous::Vector{SeparatorContactState}, mu::Float64)
    thickness = (SP=param.SP.thickness, PE=param.PE.thickness, NE=param.NE.thickness)
    all(h -> 0.0 < h < Inf, thickness) || throw(ArgumentError(
        "separator contact requires positive finite SP, PE, and NE layer thicknesses"))
    coefficients = map((:SP, :PE, :NE)) do material
        E, ν = moduli_of(param, material)
        d11, _, shear = bulk_elastic_coefficients(E, ν, plane_assumption)
        all(k -> 0.0 < k < Inf, (d11, shear)) || throw(ArgumentError(
            "invalid contact penalty scale for layer $material"))
        return (d11, shear)
    end
    # Thickness compliance of the two layers in series, bounded above by the
    # softer layer. The factor is numerical and does not represent interface data.
    k_pe = ntuple(i -> 10 / (thickness.SP/coefficients[1][i] + thickness.PE/coefficients[2][i]), 2)
    k_ne = ntuple(i -> 10 / (thickness.SP/coefficients[1][i] + thickness.NE/coefficients[3][i]), 2)
    stiffness = map(mesh.contact_pairs) do pair
        pair.interface_type === :SP_PE && return k_pe
        pair.interface_type === :SP_NE && return k_ne
        throw(ArgumentError("unknown separator interface $(pair.interface_type)"))
    end
    return SeparatorContactTrial(previous, [s.pressure for s in previous], similar(previous),
        stiffness, mu, 1e-6 * minimum(thickness), 0.0)
end

struct SeparatorContactAssembly
    matrix::SparseMatrixCSC{Float64,Int}
    positions::Vector{Int}
end

separator_contact_dofs(pair) = (2 * pair.inner - 1, 2 * pair.inner, 2 * pair.outer - 1, 2 * pair.outer)

function separator_contact_coordinates(mesh::CohesiveMesh)
    nentries = 16 * length(mesh.contact_pairs)
    rows = Vector{Int}(undef, nentries)
    cols = Vector{Int}(undef, nentries)
    k = 0
    for pair in mesh.contact_pairs
        dofs = separator_contact_dofs(pair)
        for a in 1:4, b in 1:4
            k += 1
            rows[k], cols[k] = dofs[a], dofs[b]
        end
    end
    return rows, cols
end

function SeparatorContactAssembly(mesh::CohesiveMesh)
    rows, cols = separator_contact_coordinates(mesh)
    ndof = 2 * size(mesh.node, 1)
    matrix = sparse(rows, cols, zeros(length(rows)), ndof, ndof)
    positions = similar(rows)
    assigned = falses(nnz(matrix))
    for k in eachindex(rows)
        column = nzrange(matrix, cols[k])
        pos = searchsortedfirst(view(rowvals(matrix), column), rows[k]) + first(column) - 1
        # Each first contribution replaces the previous trial's value, including
        # signed zeros. Repeated contributions follow the original triplet order.
        positions[k] = assigned[pos] ? -pos : pos
        assigned[pos] = true
    end
    return SeparatorContactAssembly(matrix, positions)
end

"""Add contact internal forces and return their tangent, borrowed if assembly is supplied."""
function assemble_separator_contact!(force, mesh::CohesiveMesh, u, contact::SeparatorContactTrial;
        active::Union{Nothing,SeparatorActivePredictor}=nothing,
        assembly::Union{Nothing,SeparatorContactAssembly}=nothing)
    if assembly === nothing
        rows, cols = separator_contact_coordinates(mesh)
        values = Vector{Float64}(undef, length(rows))
        positions = eachindex(values)
    else
        values = nonzeros(assembly.matrix)
        positions = assembly.positions
    end
    k = 0
    for (i, pair) in pairs(mesh.contact_pairs)
        gap, tangential_displacement = separator_contact_displacement(pair, u)
        kn, kt = contact.stiffness[i]
        state, tangent = separator_contact_response(gap, tangential_displacement, contact.previous[i],
            contact.multiplier[i], kn, kt, contact.mu)
        contact.state[i] = state
        p, τ = state.pressure, state.tangential_traction
        if contact.smoothing_force > 0.0
            p, τ, tangent = separator_predictor_response(gap, tangential_displacement, contact.previous[i],
                contact.multiplier[i], kn, kt, contact.mu, contact.smoothing_force / pair.weight)
        elseif active !== nothing
            τ, tangent = separator_active_response!(active, i, state, tangent, contact.previous[i],
                kn, kt, contact.mu)
        end
        dofs = separator_contact_dofs(pair)
        nx, ny = pair.normal
        tx, ty = pair.tangent
        bn, bt = (-nx, -ny, nx, ny), (-tx, -ty, tx, ty)
        for a in 1:4
            force[dofs[a]] += pair.weight*(-p*bn[a] + τ*bt[a])
            for b in 1:4
                k += 1
                pos = positions[k]
                value = pair.weight*(bn[a]*(tangent.nn*bn[b] + tangent.nt*bt[b]) +
                                     bt[a]*(tangent.tn*bn[b] + tangent.tt*bt[b]))
                if pos > 0
                    values[pos] = value
                else
                    values[-pos] += value
                end
            end
        end
    end
    return assembly === nothing ? sparse(rows, cols, values, length(force), length(force)) : assembly.matrix
end

function separator_contact_gap_error(states::Vector{SeparatorContactState})
    maximum(states; init=0.0) do state
        state.pressure > 0.0 ? abs(state.gap) : max(0.0, -state.gap)
    end
end
