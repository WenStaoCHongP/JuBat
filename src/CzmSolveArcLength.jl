function build_arc_length_augmented_matrix(K_bc::SparseMatrixCSC{Float64, Int64}, load_vector::Vector{Float64}, delta_u::Vector{Float64}, delta_lambda::Float64, arc_length_alpha::Float64)
    ndof = length(load_vector)
    Base.setindex_shape_check(K_bc, ndof, ndof)
    n = ndof + 1
    colptr = Vector{Int64}(undef, n + 1)
    colptr[1] = 1

    # 区域赋值去掉刚度块中的 ±0.0，标量赋值仅省略 +0.0。
    load_count = 0
    for j in 1:ndof
        stored = 0
        for k in nzrange(K_bc, j)
            stored += K_bc.nzval[k] != 0.0
        end
        stored += 2.0 * delta_u[j] !== 0.0
        load_count += -load_vector[j] !== 0.0
        colptr[j + 1] = colptr[j] + stored
    end
    corner = 2.0 * arc_length_alpha^2 * delta_lambda
    colptr[n + 1] = colptr[n] + load_count + (corner !== 0.0)
    rowval = Vector{Int64}(undef, colptr[end] - 1)
    nzval = Vector{Float64}(undef, colptr[end] - 1)

    for j in 1:ndof
        pos = colptr[j]
        for k in nzrange(K_bc, j)
            value = K_bc.nzval[k]
            if value != 0.0
                rowval[pos] = K_bc.rowval[k]
                nzval[pos] = value
                pos += 1
            end
        end
        value = 2.0 * delta_u[j]
        if value !== 0.0
            rowval[pos] = n
            nzval[pos] = value
        end
    end

    pos = colptr[n]
    for i in 1:ndof
        value = -load_vector[i]
        if value !== 0.0
            rowval[pos] = i
            nzval[pos] = value
            pos += 1
        end
    end
    if corner !== 0.0
        rowval[pos] = n
        nzval[pos] = corner
    end
    return SparseMatrixCSC(n, n, colptr, rowval, nzval)
end

function spherical_arc_length_correction(delta_u_bar::AbstractVector{<:Real},
        delta_lambda_bar::Real, delta_u_R::AbstractVector{<:Real},
        delta_u_F::AbstractVector{<:Real}, arc_length_alpha::Real, arc_radius::Real)
    length(delta_u_bar) == length(delta_u_R) == length(delta_u_F) ||
        throw(DimensionMismatch("spherical arc correction vectors must have equal length"))
    isfinite(arc_length_alpha) && arc_length_alpha > 0.0 || throw(ArgumentError(
        "spherical arc correction requires finite positive alpha, got $arc_length_alpha"))
    isfinite(arc_radius) && arc_radius > 0.0 || throw(ArgumentError(
        "spherical arc correction requires finite positive radius, got $arc_radius"))
    g = dot(delta_u_bar, delta_u_bar) +
        arc_length_alpha^2 * delta_lambda_bar^2 - arc_radius^2
    denominator = 2.0 * dot(delta_u_bar, delta_u_F) +
                  2.0 * arc_length_alpha^2 * delta_lambda_bar
    denominator_scale = 2.0 * (norm(delta_u_bar) * norm(delta_u_F) +
                                arc_length_alpha^2 * abs(delta_lambda_bar))
    abs(denominator) > eps(Float64) * max(1.0, denominator_scale) || error(
        "spherical arc correction is singular (denominator=$denominator, g=$g)")
    delta_lambda = (-g - 2.0 * dot(delta_u_bar, delta_u_R)) / denominator
    delta_u = delta_u_R .+ delta_lambda .* delta_u_F
    all(isfinite, delta_u) && isfinite(delta_lambda) || error(
        "spherical arc correction produced a non-finite update")
    return delta_u, delta_lambda, g
end

    # A cylinder controls displacement length. Its direction therefore uses
    # displacement cosine only, independently of the spherical lambda weight.
    # The normalized dot-product rounding bound is separate from Newton tol.
    cylindrical_arc_direction_tolerance(n::Int) = 8.0 * eps(Float64) * max(n, 1)

    function cylindrical_arc_direction_cosine(path::Vector{Float64}, direction::Vector{Float64})
        path_norm, direction_norm = norm(path), norm(direction)
        isfinite(path_norm) && isfinite(direction_norm) &&
            path_norm > 0.0 && direction_norm > 0.0 || return nothing
        return dot(path ./ path_norm, direction ./ direction_norm)
    end

    function cylindrical_arc_forward(path::Vector{Float64}, direction::Vector{Float64})
        cosine = cylindrical_arc_direction_cosine(path, direction)
        return cosine !== nothing && cosine > cylindrical_arc_direction_tolerance(length(path))
    end

    function cylindrical_arc_predictor(tangent::Vector{Float64}, load_start::Float64,
            step_size::Float64, previous_u_tangent::Union{Nothing,Vector{Float64}})
        delta_lambda = step_size
        if previous_u_tangent !== nothing
            cosine = cylindrical_arc_direction_cosine(tangent, previous_u_tangent)
            cosine !== nothing && abs(cosine) >
                cylindrical_arc_direction_tolerance(length(tangent)) || return nothing
            cosine < 0.0 && (delta_lambda = -delta_lambda)
        end
        delta_u = tangent * delta_lambda
        return (delta_lambda=delta_lambda, delta_u=delta_u,
                lambda=load_start + delta_lambda, radius_sq=dot(delta_u, delta_u))
    end

    function cylindrical_arc_converged(R_norm::Float64, delta_u_sq::Float64,
            radius_sq::Float64, tol::Float64)
        isfinite(radius_sq) && radius_sq > 0.0 || return false
        return isfinite(R_norm) && R_norm < 10.0 * tol &&
               abs(delta_u_sq - radius_sq) / radius_sq < tol
    end

    function cylindrical_arc_endpoint_action(R_norm::Float64,
            delta_u_sq::Float64, radius_sq::Float64, tol::Float64,
            load_progress::Float64)
        cylindrical_arc_converged(R_norm, delta_u_sq, radius_sq, tol) &&
            R_norm < tol || return :continue
        if load_progress > 1.0 + 1e-12
            return :target
        end
        return :accept
    end

    arc_wall_expired(start_ns::UInt64, limit_seconds::Float64) =
        limit_seconds > 0.0 && (time_ns() - start_ns) * 1e-9 >= limit_seconds

    arc_merit(residual::Float64, constraint::Float64, radius_sq::Float64,
        tol::Float64) = 0.5 * ((residual / tol)^2 + (constraint / (tol * radius_sq))^2)

    function arc_gp_event_values(gaps, mesh, param, history, model)
        values = Array{Float64}(undef, size(history)..., 5)
        for i in axes(history,1), g in axes(history,2)
            ip = collector_params(param, mesh.cohesive_elements[i].interface_type)
            dn, dt = gaps.separation_n[i,g], gaps.separation_t[i,g]
            env = bilinear_opening_envelope(dn, dt, ip, model)
            D = history[i,g].D
            threshold = env.a * env.c / (env.c - D * (env.c - env.a))
            values[i,g,1] = env.e - threshold
            values[i,g,2] = env.e - env.a
            values[i,g,3] = env.e - env.c
            values[i,g,4] = dn
            values[i,g,5] = model == "mix" ? dt : 1.0
        end
        return values
    end

    function arc_gp_history_boundary(gaps, mesh, param, history, model)
        boundary = falses(size(history))
        q_n, q_t = zeros(size(history)), zeros(size(history))
        for i in axes(history,1), g in axes(history,2)
            ip = collector_params(param, mesh.cohesive_elements[i].interface_type)
            dn, dt = gaps.separation_n[i,g], gaps.separation_t[i,g]
            envelope = bilinear_opening_envelope(dn, dt, ip, model)
            if 0.0 < history[i,g].D < 1.0 && envelope.a < envelope.e < envelope.c &&
                    bilinear_envelope_damage(envelope) == history[i,g].D
                boundary[i,g] = true
                _, _, trial = cohesive_response(BilinearCohesiveLaw(ip, model), (dn, dt),
                    history[i,g], CohesiveStepData(1.0, true))
                q, _ = bilinear_damage_gradient(dn, dt, history[i,g], trial, ip, model, 1.0;
                    history_loading=true)
                q_n[i,g], q_t[i,g] = q
            end
        end
        return (;boundary, q_n, q_t)
    end

    arc_same_point(a, b) = a.lambda == b.lambda && a.u == b.u

    function arc_component_resolved(x::Float64, y::Float64, z::Float64)
        lo, hi = min(x,y,z), max(x,y,z)
        return lo == hi || nextfloat(lo) == hi
    end

    function arc_state_resolution(lo, mid, hi)
        return arc_component_resolved(lo.lambda,mid.lambda,hi.lambda) &&
            all(arc_component_resolved(lo.u[k],mid.u[k],hi.u[k]) for k in eachindex(lo.u))
    end

    arc_equal_mix_thresholds(mesh, param, model) = model == "mix" &&
        all(mesh.cohesive_elements) do element
            ip = collector_params(param, element.interface_type)
            ip.δ_0 == ip.δ_0_t && ip.δ_c == ip.δ_c_t
        end

    # Events propose steps only; every proposal still needs a real assembly.
    function arc_event_fractions(path, start_gaps, end_gaps, mesh, param,
            history, model, max_fraction, linear_path,
            wall_started_ns, wall_limit; czm_workspace::CZMWorkspace, split_data=nothing)
        if split_data !== nothing && arc_equal_mix_thresholds(mesh, param, model)
            return arc_split_event_fractions(path, start_gaps, mesh, param, history,
                max_fraction, wall_started_ns, wall_limit; czm_workspace, split_data)
        end
        roots = Tuple{Float64,CartesianIndex{3}}[]
        samples = 0
        localized_bounds = nothing
        if linear_path && all(geom -> begin
                ip = collector_params(param, mesh.cohesive_elements[geom].interface_type)
                model == "model1" || (ip.δ_0 == ip.δ_0_t && ip.δ_c == ip.δ_c_t)
            end, eachindex(mesh.cohesive_elements))
            for i in axes(history,1), g in axes(history,2)
                arc_wall_expired(wall_started_ns, wall_limit) && return (;fractions=Float64[], key=nothing, status=:wall_time_limit, samples)
                ip = collector_params(param, mesh.cohesive_elements[i].interface_type)
                n0, t0 = start_gaps.separation_n[i,g], start_gaps.separation_t[i,g]
                nv = (end_gaps.separation_n[i,g] - n0) / max_fraction
                tv = (end_gaps.separation_t[i,g] - t0) / max_fraction
                D = history[i,g].D
                levels = (ip.δ_0 * ip.δ_c / (ip.δ_c - D * (ip.δ_c - ip.δ_0)), ip.δ_0, ip.δ_c)
                for (k, level) in enumerate(levels), opening in (false, true)
                    k == 1 && D == 1.0 && continue
                    if model == "mix"
                        # Irreversibility hides old onset and saturation surfaces.
                        (D == 1.0 || (k == 1 && D == 0.0) || (k == 2 && D > 0.0)) && continue
                    end
                    aa = opening ? nv^2 : 0.0
                    bb = opening ? 2n0*nv : 0.0
                    cc = opening ? n0^2 : 0.0
                    if model == "mix"
                        aa += tv^2; bb += 2t0*tv; cc += t0^2
                    elseif !opening
                        continue
                    end
                    rr = arc_real_roots(aa, bb, cc-level^2)
                    rr === nothing && return (;fractions=Float64[], key=nothing, status=:nonfinite, samples)
                    for s in rr
                        0.0 < s < max_fraction || continue
                        (n0 + s*nv > 0.0) == opening || continue
                        push!(roots,(s,CartesianIndex(i,g,k)))
                    end
                end
                # The equal-threshold mix traction is smooth at t=0.
                if nv != 0.0
                    s = -n0/nv
                    if 0.0 < s < max_fraction &&
                            !(model == "mix" && D == 0.0 && abs(t0 + s*tv) < ip.δ_0)
                        push!(roots,(s,CartesianIndex(i,g,4)))
                    end
                end
            end
        else
            previous_s = 0.0
            start_point = path(0.0)
            start_point === nothing && return (;fractions=Float64[], key=nothing, status=:invalid_path, samples)
            previous_point = start_point
            previous = arc_gp_event_values(start_gaps, mesh, param, history, model)
            for j in 1:16
                arc_wall_expired(wall_started_ns, wall_limit) && return (;fractions=Float64[], key=nothing, status=:wall_time_limit, samples)
                s = max_fraction * j / 16
                point = path(s)
                point === nothing && return (;fractions=Float64[], key=nothing, status=:invalid_path, samples)
                gaps = j == 16 ? end_gaps : cohesive_gp_separations(mesh, point.u, param; czm_workspace=czm_workspace)
                samples += j == 16 ? 0 : 1
                values = arc_gp_event_values(gaps, mesh, param, history, model)
                keys = [key for key in CartesianIndices(values)
                    if !(key[3] == 1 && history[key[1],key[2]].D == 1.0) &&
                       previous[key] != 0.0 &&
                       (values[key] == 0.0 || signbit(previous[key]) != signbit(values[key]))]
                if !isempty(keys)
                    lo, hi, values_lo = previous_s, s, previous
                    point_lo, point_hi = previous_point, point
                    while true
                        arc_wall_expired(wall_started_ns, wall_limit) && return (;fractions=Float64[], key=first(keys), status=:wall_time_limit, samples)
                        mid = lo + (hi-lo)/2
                        hi-lo <= max(64eps(max(abs(lo),abs(hi))), 1e-8*max(abs(lo),abs(hi))) && break
                        point = path(mid)
                        point === nothing && return (;fractions=Float64[], key=first(keys), status=:invalid_path, samples)
                        if arc_state_resolution(point_lo,point,point_hi)
                            if arc_same_point(point_lo,point_hi)
                                status = arc_same_point(point_lo,start_point) ?
                                    :no_state_progress : :inconsistent_event_state
                                return (;fractions=Float64[], key=first(keys), status, samples)
                            end
                            fractions = Float64[]
                            distinct_points = [start_point]
                            for (fraction, endpoint) in ((hi,point_hi),(lo,point_lo))
                                if !any(previous -> arc_same_point(endpoint,previous), distinct_points)
                                    push!(fractions,fraction)
                                    push!(distinct_points,endpoint)
                                end
                            end
                            status = isempty(fractions) ? :no_state_progress : :state_resolution
                            return (;fractions, key=first(keys), status, samples)
                        end
                        samples < 64 || return (;fractions=Float64[], key=first(keys), status=:localization_budget, samples)
                        values_mid = arc_gp_event_values(cohesive_gp_separations(mesh, point.u, param;
                            czm_workspace=czm_workspace), mesh, param, history, model)
                        samples += 1
                        left_keys = [key for key in keys if values_mid[key] == 0.0 ||
                            signbit(values_lo[key]) != signbit(values_mid[key])]
                        if isempty(left_keys)
                            lo, values_lo = mid, values_mid
                            point_lo = point
                        else
                            hi, keys = mid, left_keys
                            point_hi = point
                        end
                    end
                    hi-lo <= max(64eps(max(abs(lo),abs(hi))), 1e-8*max(abs(lo),abs(hi))) ||
                        return (;fractions=Float64[], key=first(keys), status=:localization_precision, samples)
                    push!(roots,((lo+hi)/2,first(keys)))
                    localized_bounds = (hi, lo)
                end
                isempty(roots) || break
                previous_s, previous = s, values
                previous_point = point
            end
        end
        isempty(roots) && return (;fractions=Float64[], key=nothing, status=:unbracketed, samples)
        sort!(roots; by=first)
        event, key = first(roots)
        # An analytic root is also a candidate, so Newton can reassemble
        # at the corner. Localized nonlinear paths retain their real bracket.
        fractions = localized_bounds === nothing ?
            unique([min(max_fraction, event*1.01), event, event*0.99]) :
            unique(collect(localized_bounds))
        return (;fractions, key, status=:located, samples)
    end

    function arc_real_roots(a::Float64, b::Float64, c::Float64)
        scale = max(abs(a), abs(b), abs(c))
        isfinite(scale) || return nothing
        scale == 0.0 && return ()
        a, b, c = a / scale, b / scale, c / scale
        a == 0.0 && return b == 0.0 ? () : (-c / b,)
        disc = b^2 - 4a*c
        roundoff = 8eps(Float64) * (b^2 + abs(4a*c))
        disc >= -roundoff || return ()
        root_disc = sqrt(max(disc, 0.0))
        root_disc == 0.0 && return (-b / (2a),)
        q = -0.5 * (b + copysign(root_disc, b))
        return (q / a, c / q)
    end

    function arc_first_crossing(crosses, lower, upper)
        resolution = 64eps(upper)
        while upper - lower > resolution
            mid = lower + (upper - lower) / 2
            if crosses(mid)
                upper = mid
            else
                lower = mid
            end
        end
        return upper
    end

    function arc_cohesive_endpoint(geom, g)
        xi = geom.gauss_pts[g]
        xi == -1.0 && return (geom.nodes_bottom[1], geom.nodes_top[1])
        xi == 1.0 && return (geom.nodes_bottom[2], geom.nodes_top[2])
        return nothing
    end

    # The bulk is linear. Each GP must stay at fixed damage or follow the
    # selected compressive shear branch, whose traction is affine in |t|.
    function arc_affine_predictor_cap(mesh, param, history, gaps, u, lambda,
            predictor, selected_loading, model, bc_dofs, bc_vals,
            wall_started_ns, wall_limit; czm_workspace)
        arc_equal_mix_thresholds(mesh, param, model) || return nothing
        planned = u + predictor.delta_u
        apply_czm_dirichlet!(planned, bc_dofs, bc_vals)
        direction = planned - u
        end_gaps = cohesive_gp_separations(mesh, planned, param; czm_workspace)
        event_fraction = 1.0
        event = nothing
        for k in CartesianIndices(history)
            arc_wall_expired(wall_started_ns, wall_limit) && return nothing
            i, _ = Tuple(k)
            ip = collector_params(param, mesh.cohesive_elements[i].interface_type)
            h = history[k]
            n, t = gaps.separation_n[k], gaps.separation_t[k]
            nv, tv = end_gaps.separation_n[k] - n, end_gaps.separation_t[k] - t
            env = bilinear_opening_envelope(n, t, ip, model)
            d = bilinear_envelope_damage(env)
            d <= h.D || return nothing
            gamma = max(n, 0.0)*nv + t*tv
            loading = selected_loading !== nothing && selected_loading[k]

            if h.D > 0.0 && (n < 0.0) != (n + nv < 0.0)
                f = -n / nv
                f > 0.0 || return nothing
                if f <= event_fraction
                    event_fraction = f
                    event = (;k, ip, D=h.D, kind=n < 0.0 ? :release : :closure)
                end
            end
            h.D == 1.0 && continue
            if loading
                n < 0.0 && gamma >= 0.0 && d == h.D && env.a < env.e < env.c || return nothing
                gamma == 0.0 && continue
                f = (copysign(env.c, t) - t) / tv
                if f <= event_fraction
                    event_fraction = f
                    event = (;k, ip, D=h.D, kind=:saturation)
                end
            else
                level = h.D == 0.0 ? env.a : env.a * env.c / (env.c - h.D * (env.c - env.a))
                # The fixed-damage region is a convex sublevel set of the gap norm.
                effective(f) = hypot(max(n + f*nv, 0.0), t + f*tv)
                (nv == 0.0 && tv == 0.0 || effective(event_fraction) < level) && continue
                if env.e >= level && gamma >= 0.0
                    return nothing
                end
                f = arc_first_crossing(fraction -> effective(fraction) >= level, 0.0, event_fraction)
                event_fraction = f
                event = (;k, ip, D=h.D, kind=:damage)
            end
        end

        delta_lambda = predictor.delta_lambda
        target_fraction = (1.0 - lambda) / delta_lambda
        if delta_lambda > 0.0 && 0.0 < target_fraction <= 1.0 &&
                (event === nothing || target_fraction < event_fraction)
            du = target_fraction * direction
            capped = (delta_u=du, delta_lambda=1.0-lambda, lambda=1.0, radius_sq=dot(du,du))
            return (;predictor=capped, fraction=target_fraction)
        end
        event === nothing && return nothing
        k, ip, D, kind = event.k, event.ip, event.D, event.kind
        i, g = Tuple(k)
        geometry = cohesive_geometry(mesh; czm_workspace)
        gap_scale = param.scale.L / param.scale.δ_czm
        gap_at = cohesive_gp_gap_map(geometry[i], g, gap_scale)
        peer_gaps = typeof(gap_at)[]
        if kind == :damage && D == 0.0 && gaps.separation_n[k] > 0.0 &&
                end_gaps.separation_n[k] > 0.0
            endpoint = arc_cohesive_endpoint(geometry[i], g)
            if endpoint !== nothing
                iface = mesh.cohesive_elements[i].interface_type
                # Equal-threshold opening is the norm of the shared global gap.
                # Rotated frames can round its onset onto opposite sides.
                for peer in CartesianIndices(history)
                    j, h = Tuple(peer)
                    if peer != k && history[peer].D == 0.0 &&
                            mesh.cohesive_elements[j].interface_type == iface &&
                            gaps.separation_n[peer] > 0.0 && end_gaps.separation_n[peer] > 0.0 &&
                            arc_cohesive_endpoint(geometry[j], h) == endpoint
                        push!(peer_gaps, cohesive_gp_gap_map(geometry[j], h, gap_scale))
                    end
                end
            end
        end
        real_damage(dn, dt) = bilinear_envelope_damage(bilinear_opening_envelope(dn, dt, ip, model))
        crosses(f) = begin
            point = u + f*direction
            apply_czm_dirichlet!(point, bc_dofs, bc_vals)
            dn, dt = gap_at(point)
            kind == :closure && return dn < 0.0
            kind == :release && return dn > 0.0
            damage = real_damage(dn, dt)
            kind == :saturation && return damage == 1.0
            return damage > D && all(peer -> real_damage(peer(point)...) > D, peer_gaps)
        end
        # Use the real material switch, including rounding at the history corner.
        upper = min(1.0, 1.01event_fraction)
        delta_lambda > 0.0 && target_fraction > event_fraction && (upper = min(upper, target_fraction))
        crosses(upper) || return nothing
        lower = 0.99event_fraction
        crosses(lower) && (lower = 0.0)
        fraction = arc_first_crossing(crosses, lower, upper)
        du, dl = fraction*direction, fraction*delta_lambda
        capped = (delta_u=du, delta_lambda=dl, lambda=lambda+dl, radius_sq=dot(du,du))
        return (;predictor=capped, fraction)
    end

    # The split path exists only on the component containing s=0, eta=0.
    # Remove the current circle defect with the residual fraction:
    # g(s)=(1-s)g(0), retaining the actual target radius and current state.
    function cylindrical_arc_split_path(p::Vector{Float64}, q_R::Vector{Float64},
            q_F::Vector{Float64}, radius_sq::Float64)
        a = dot(q_F, q_F)
        b0 = 2dot(p, q_F)
        circle_defect = dot(p, p) - radius_sq
        isfinite(a) && a > 0.0 && isfinite(b0) && isfinite(circle_defect) &&
            isfinite(radius_sq) && radius_sq > 0.0 || return nothing
        abs(b0) > 64eps(Float64) * norm(p) * sqrt(a) || return nothing
        b1 = 2dot(q_R, q_F)
        c0 = 0.0 # The homotopy starts at eta=0; its real defect enters c1.
        c1, c2 = circle_defect + 2dot(p, q_R), dot(q_R, q_R)
        d0, d1, d2 = b0^2, 2b0*b1 - 4a*c1, b1^2 - 4a*c2
        roots = arc_real_roots(d2, d1, d0)
        roots === nothing && return nothing
        max_fraction = 1.0
        for root in roots
            isfinite(root) || return nothing
            if 0.0 < root <= max_fraction
                max_fraction = prevfloat(root)
            end
        end
        max_fraction > 0.0 || return nothing
        return (; a, b0, b1, c0, c1, c2, sigma=sign(b0), max_fraction)
    end

    function cylindrical_arc_correction(delta_u::Vector{Float64},
            delta_u_R::Vector{Float64}, delta_u_F::Vector{Float64},
            radius_sq::Float64, direction_u::Vector{Float64};
            residual_fraction::Float64=1.0,
            path=cylindrical_arc_split_path(delta_u, delta_u_R, delta_u_F, radius_sq))
        path === nothing && return nothing
        0.0 < residual_fraction <= path.max_fraction || return nothing
        s = residual_fraction
        a, b, c = path.a, path.b0 + s * path.b1,
            path.c0 + s * path.c1 + s^2 * path.c2
        coefficient_scale = max(abs(a), abs(b), abs(c))
        isfinite(coefficient_scale) && coefficient_scale > 0.0 || return nothing
        a, b, c = a / coefficient_scale, b / coefficient_scale, c / coefficient_scale
        a > 0.0 || return nothing
        discriminant = b^2 - 4.0 * a * c
        # Only a negative discriminant within the arithmetic rounding bound
        # represents a repeated real root; a genuinely negative one fails.
        discriminant_roundoff = 8.0 * eps(Float64) * (b^2 + abs(4.0 * a * c))
        discriminant >= -discriminant_roundoff || return nothing
        discriminant = max(discriminant, 0.0)
        sqrt_disc = sqrt(discriminant)
        delta_lambda_corr = if sign(b) == path.sigma
            -2c / (b + path.sigma * sqrt_disc)
        else
            (-b + path.sigma * sqrt_disc) / (2a)
        end
        delta_u_corr = s * delta_u_R + delta_lambda_corr * delta_u_F
        all(isfinite, delta_u_corr) && isfinite(delta_lambda_corr) || return nothing
        cylindrical_arc_forward(delta_u + delta_u_corr, direction_u) || return nothing
        return (delta_u=delta_u_corr, delta_lambda=delta_lambda_corr,
            residual_fraction=s, root_sigma=path.sigma)
    end

    struct ArcBorderedFactor
        matrix::SparseMatrixCSC{Float64,Int64}
        factor::SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}
    end

    function arc_bordered_factor(A::SparseMatrixCSC{Float64,Int64}, previous)
        if previous !== nothing && size(previous.matrix) == size(A) &&
                previous.matrix.colptr == A.colptr && previous.matrix.rowval == A.rowval
            if reinterpret(UInt64, previous.matrix.nzval) == reinterpret(UInt64, A.nzval)
                return previous.factor
            end
            return lu!(previous.factor, A; reuse_symbolic=true)
        end
        return lu(A)
    end

    function arc_scaled_bordered_system(K_bc, F_load_bc, delta_u, delta_lambda,
            arc_length_alpha, rhs_u, rhs_constraint)
        A = build_arc_length_augmented_matrix(K_bc, F_load_bc, delta_u,
            delta_lambda, arc_length_alpha)
        # 方案1（2026-09-26）约束行平衡：约束行元素（2Δu ~1e-6）与 K 行（罚刚度 ~1e10+）
        # 量级差可达 10 个数量级，∞-范数后向误差被 K 行主导而误拒可用解（Chan–Saad
        # bordered 求解的标准处理）。行缩放不改变线性系统的精确解，只改善条件与误差度量。
        constraint_row_scale = 2.0 * max(norm(delta_u),
            arc_length_alpha^2 * abs(delta_lambda))
        if isfinite(constraint_row_scale) && constraint_row_scale > 0.0
            multiplier = inv(constraint_row_scale)
            if isfinite(multiplier)
                scale_arc_constraint_row!(A, multiplier)
            else
                A[size(A, 1), :] .*= multiplier
            end
        end
        rhs = vcat(rhs_u, rhs_constraint *
            (constraint_row_scale > 0.0 ? inv(constraint_row_scale) : 1.0))
        return A, rhs
    end

    function scale_arc_constraint_row!(A, multiplier)
        n = size(A, 1)
        for j in axes(A, 2)
            p = A.colptr[j + 1] - 1
            # Stored rows in a CSC column are ordered; the last row is its tail.
            if p >= A.colptr[j] && A.rowval[p] == n
                A.nzval[p] *= multiplier
            end
        end
        return A
    end

    function arc_constraint_row(A)
        n = size(A, 1)
        row = zeros(Float64, n - 1)
        for j in eachindex(row)
            p = A.colptr[j + 1] - 1
            if p >= A.colptr[j] && A.rowval[p] == n
                row[j] = A.nzval[p]
            end
        end
        return row
    end

    function arc_bordered_backward_error(A, rhs, solution)
        all(isfinite, solution) || return nothing
        backward_scale = opnorm(A, Inf) * norm(solution, Inf) + norm(rhs, Inf)
        backward_scale > 0.0 || return nothing
        backward_error = norm(A * solution - rhs, Inf) / backward_scale
        isfinite(backward_error) && backward_error < 1e-8 || return nothing
        return backward_error
    end

    function cylindrical_arc_bordered_solve(K_bc::SparseMatrixCSC{Float64,Int64},
            F_load_bc::Vector{Float64}, delta_u::Vector{Float64},
            delta_lambda::Float64, arc_length_alpha::Float64,
            rhs_u::Vector{Float64}, rhs_constraint::Float64; bc_dofs=nothing, bordered_cache=nothing)
        # 原地重分解会覆盖旧因子。先取出条目，待回代和后向误差检查通过后再发布。
        previous = nothing
        if bordered_cache !== nothing
            previous = bordered_cache[]
            bordered_cache[] = nothing
        end
        A, rhs = arc_scaled_bordered_system(K_bc, F_load_bc, delta_u, delta_lambda,
            arc_length_alpha, rhs_u, rhs_constraint)
        gauged = bc_dofs isa MechanicalBCDOFs && bc_dofs.gauge !== nothing
        if gauged
            z = bc_dofs.gauge
            abs(dot(z,rhs_u)) <= 1e-8*max(1.0,norm(rhs_u)) || return nothing
            column = sparse(reshape(vcat(z,0.0),:,1))
            A = [A column; transpose(column) spzeros(1,1)]
            rhs = vcat(rhs,0.0)
        end
        factor = nothing
        solution = try
            if bordered_cache === nothing || gauged || istril(A) || istriu(A) || ishermitian(A)
                A \ rhs
            else
                factor = arc_bordered_factor(A, previous)
                factor \ rhs
            end
        catch err
            err isa SingularException || rethrow()
            return nothing
        end
        backward_error = arc_bordered_backward_error(A, rhs, solution)
        backward_error === nothing && return nothing
        if factor !== nothing
            # 每次构建的 A 独立持有数组，完成缩放后只读。
            bordered_cache[] = ArcBorderedFactor(A, factor)
        end
        return (delta_u=solution[1:length(rhs_u)], delta_lambda=solution[length(rhs_u)+1],
            backward_error=backward_error)
    end

    function cylindrical_arc_bordered_predictor(K_bc::SparseMatrixCSC{Float64,Int64},
            F_load_bc::Vector{Float64}, previous_u::Vector{Float64},
            radius::Float64; bc_dofs=nothing)
        radius > 0.0 || return nothing
        tangent = cylindrical_arc_bordered_solve(K_bc, F_load_bc,
            previous_u, 0.0, 0.0,
            zeros(length(F_load_bc)), 2.0; bc_dofs=bc_dofs)
        tangent === nothing && return nothing
        tangent_norm = norm(tangent.delta_u)
        tangent_norm > 0.0 || return nothing
        scale = radius / tangent_norm
        delta_u = scale * tangent.delta_u
        cylindrical_arc_forward(delta_u, previous_u) || return nothing
        return (delta_u=delta_u, delta_lambda=scale * tangent.delta_lambda,
            radius_sq=dot(delta_u, delta_u),
            backward_error=tangent.backward_error)
    end

    function cylindrical_arc_bordered_correction(K_bc::SparseMatrixCSC{Float64,Int64},
            R_bc::Vector{Float64}, F_load_bc::Vector{Float64},
            delta_u::Vector{Float64}, radius_sq::Float64; bc_dofs=nothing, bordered_cache=nothing)
        g = dot(delta_u, delta_u) - radius_sq
        return cylindrical_arc_bordered_solve(K_bc, F_load_bc,
            delta_u, 0.0, 0.0, R_bc, -g; bc_dofs, bordered_cache)
    end

    # Only for the split corrector's precision test. Solve K p = R, K q = F
    # before projecting either direction so the scaled last row sees the same
    # unknowns as the direct bordered system. At a fold only the latter may exist.
    function arc_schur_precision(ws, K_bc, R_bc, F_load_bc, delta_u, arc_constraint)
        # Only the general sparse LU branch of factorize supplies the pivot ratio.
        (istril(K_bc) || istriu(K_bc) || ishermitian(K_bc)) && return nothing
        entry, p, q = try
            candidate = czm_stiffness_factor(ws, K_bc, false)
            (candidate, candidate.factor \ R_bc, candidate.factor \ F_load_bc)
        catch err
            err isa Union{SingularException,ZeroPivotException} || rethrow()
            return nothing
        end
        A, rhs = arc_scaled_bordered_system(K_bc, F_load_bc, delta_u, 0.0, 0.0,
            R_bc, -arc_constraint)
        c = arc_constraint_row(A)
        denominator = dot(c, q)
        cosine = abs(denominator) / (norm(c) * norm(q))
        # UMFPACK reports the pivot ratio, not an error bound. Use it and
        # cancellation in cᵀq only to widen the region checked by direct LU.
        pivot_ratio = entry.factor.info[SparseArrays.LibSuiteSparse.UMFPACK_RCOND + 1]
        stability = pivot_ratio * cosine
        isfinite(stability) && stability > sqrt(eps(Float64)) || return nothing
        guard = max(sqrt(eps(Float64)), cylindrical_arc_direction_tolerance(length(q)) / stability)
        dl = (rhs[end] - dot(c, p)) / denominator
        du = p + dl * q
        arc_bordered_backward_error(A, rhs, vcat(du, dl)) === nothing && return nothing
        return (delta_u=du, delta_lambda=dl, guard=guard, entry=entry)
    end

    function cylindrical_arc_precision(mesh, param, czm, K_bc, R_bc, F_load_bc,
            delta_u, radius_sq, arc_constraint, corrector_mode, bordered_cache, costs)
        czm_workspace, bc_dofs, tol = czm.workspace, czm.bc_dofs, czm.options.tol
        if all(iszero, R_bc) && iszero(arc_constraint)
            correction = (delta_u=zeros(length(delta_u)), delta_lambda=0.0)
        else
            costs[:linear_solves] += 1
            gauged = bc_dofs isa MechanicalBCDOFs && bc_dofs.gauge !== nothing
            if corrector_mode == :split && !gauged && mesh.separator_interface !== :frictional
                ws = assembly_workspace(mesh; czm_workspace)
                estimate = arc_schur_precision(ws, K_bc, R_bc, F_load_bc, delta_u, arc_constraint)
                if estimate !== nothing
                    opening = arc_gp_correction_error(mesh, estimate.delta_u, param; czm_workspace)
                    load_error = abs(estimate.delta_lambda)
                    if abs(opening - tol) > estimate.guard * max(opening, tol) &&
                            abs(load_error - tol) > estimate.guard * max(load_error, tol)
                        passed = opening < tol && load_error < tol
                        # On rejection split solves the same K with its usual BC projection.
                        passed || cache_czm_factor!(ws, estimate.entry)
                        return (; passed, correction=nothing)
                    end
                end
            end
            correction = cylindrical_arc_bordered_correction(K_bc, R_bc, F_load_bc,
                delta_u, radius_sq; bc_dofs, bordered_cache)
            correction === nothing && return nothing
        end
        opening = arc_gp_correction_error(mesh, correction.delta_u, param; czm_workspace)
        passed = opening < tol && abs(correction.delta_lambda) < tol
        return (; passed, correction)
    end

    # A singular initial tangent has no previously accepted branch direction.
    # Later steps may use that real direction to make the augmented solve unique.
    function spherical_arc_tangent(K_bc::SparseMatrixCSC{Float64,Int64},
            f_hat::Vector{Float64}, previous_u::Union{Nothing,Vector{Float64}},
            previous_lambda::Float64, alpha::Float64; bc_dofs=nothing)
        delta_u = try
            if bc_dofs isa MechanicalBCDOFs && bc_dofs.gauge !== nothing
                czm_linear_solve(K_bc, f_hat, bc_dofs)
            else
                K_bc \ f_hat
            end
        catch err
            err isa SingularException || rethrow()
            nothing
        end
        delta_lambda = 1.0
        if delta_u === nothing
            previous_u === nothing && return nothing
            bordered = cylindrical_arc_bordered_solve(K_bc, f_hat, previous_u,
                previous_lambda, alpha, zeros(length(f_hat)), 2.0; bc_dofs=bc_dofs)
            bordered === nothing && return nothing
            delta_u, delta_lambda = bordered.delta_u, bordered.delta_lambda
        end
        all(isfinite,delta_u) && isfinite(delta_lambda) || error(
            "spherical arc tangent produced a non-finite direction")
        augmented_norm = hypot(norm(delta_u), alpha * delta_lambda)
        isfinite(augmented_norm) && augmented_norm > 0.0 || error(
            "spherical arc tangent has invalid norm $augmented_norm")
        if previous_u !== nothing
            previous_norm = hypot(norm(previous_u), alpha * previous_lambda)
            previous_norm > 0.0 || return nothing
            cosine = dot(delta_u ./ augmented_norm, previous_u ./ previous_norm) +
                (alpha * delta_lambda / augmented_norm) * (alpha * previous_lambda / previous_norm)
            abs(cosine) > cylindrical_arc_direction_tolerance(length(delta_u)+1) || return nothing
            if cosine < 0.0
                delta_u, delta_lambda = -delta_u, -delta_lambda
            end
        end
        return (;delta_u,delta_lambda,augmented_norm)
    end

    function spherical_arc_corrector(K_bc::SparseMatrixCSC{Float64,Int64},
            R_bc::Vector{Float64}, f_hat::Vector{Float64},
            delta_u::Vector{Float64}, delta_lambda::Float64,
            alpha::Float64, radius::Float64; bc_dofs=nothing)
        split = try
            if bc_dofs isa MechanicalBCDOFs && bc_dofs.gauge !== nothing
                (czm_linear_solve(K_bc, R_bc, bc_dofs), czm_linear_solve(K_bc, f_hat, bc_dofs))
            else
                directions = K_bc \ hcat(R_bc, f_hat)
                (directions[:, 1], directions[:, 2])
            end
        catch err
            err isa SingularException || rethrow()
            nothing
        end
        if split !== nothing
            delta_u_R,delta_u_F = split
            all(isfinite,delta_u_R) && all(isfinite,delta_u_F) || error(
                "spherical arc split solve produced a non-finite correction")
            denominator = 2.0 * dot(delta_u,delta_u_F) + 2.0 * alpha^2 * delta_lambda
            denominator_scale = 2.0 * (norm(delta_u) * norm(delta_u_F) + alpha^2 * abs(delta_lambda))
            if abs(denominator) > eps(Float64) * max(1.0,denominator_scale)
                return spherical_arc_length_correction(delta_u,delta_lambda,
                    delta_u_R,delta_u_F,alpha,radius)
            end
        end
        g = dot(delta_u,delta_u) + alpha^2 * delta_lambda^2 - radius^2
        bordered = cylindrical_arc_bordered_solve(K_bc,f_hat,delta_u,delta_lambda,
            alpha,R_bc,-g;bc_dofs=bc_dofs)
        bordered === nothing && return nothing
        return bordered.delta_u,bordered.delta_lambda,g
    end

    mutable struct ArcIncrementalForce
        const u0::Vector{Float64}
        const K_bulk::SparseMatrixCSC{Float64,Int64}
        const f_coh0::Union{Nothing,Vector{Float64}}
        const F_delta::Vector{Float64}
        tangent_cache::Union{Nothing,Tuple{SparseMatrixCSC{Float64,Int64},SparseMatrixCSC{Float64,Int64}}}

        ArcIncrementalForce(u0, K_bulk, f_coh0, F_delta) =
            new(u0, K_bulk, f_coh0, F_delta, nothing)
    end

    # K_bulk is fixed during this elastic physical step; internal callers borrow
    # the owned total tangent read-only. Preserve earlier trial tangents on a miss.
    function incremental_arc_tangent(increment::ArcIncrementalForce, K_coh)
        cached = increment.tangent_cache
        if cached !== nothing && same_csc_contents(cached[1], K_coh)
            return cached[2]
        end
        K_total = increment.K_bulk + K_coh
        # The assembly workspace rewrites K_coh at the very next trial.
        increment.tangent_cache = (copy(K_coh), K_total)
        return K_total
    end

    function arc_incremental_residual(increment::ArcIncrementalForce, u, f_coh, lambda::Float64)
        R = lambda * increment.F_delta - increment.K_bulk * (u - increment.u0)
        f_coh === nothing && return R
        return R - (f_coh - increment.f_coh0)
    end

    function assemble_arc_force_system(mesh, u, param; czm, gp_trial_states, gp_capture,
            increment, lambda)
        linear = linear_bulk_czm_context(czm; gp_trial_states, gp_capture,
            gp_history_loading=czm.gp_history_loading)
        if increment === nothing
            K_total, f_int, separations, tractions = _assemble_coupled_system(mesh, u, param; czm=linear)
            return K_total, czm.rhs - f_int, separations, tractions
        end

        # Only the elastic bulk uses a displacement increment. The same
        # cohesive evaluation supplies its current force and tangent.
        if isempty(mesh.cohesive_elements)
            R = arc_incremental_residual(increment, u, nothing, lambda)
            return copy(increment.K_bulk), R, Tuple{Float64,Float64}[], Tuple{Float64,Float64}[]
        end
        K_coh, f_coh, separations, tractions = assemble_czm_system(mesh, u, param; czm=linear)
        R = arc_incremental_residual(increment, u, f_coh, lambda)
        return incremental_arc_tangent(increment, K_coh), R, separations, tractions
    end

    # Each Newton candidate derives its damage from the last accepted substep.
    # A rejected candidate must not become the history for the next candidate.
    function arc_equilibrium_trial(czm_mesh::CohesiveMesh, u, param::Params;
            czm, increment=nothing, lambda=nothing)
        weights = NCweight(czm_mesh.czm_submesh.mesh_bonded.gs.order)[1]
        gp_trial_states = similar(czm.gp_damage_states)
        capture = (separation_n=zeros(size(czm.gp_damage_states)),
            separation_t=zeros(size(czm.gp_damage_states)),
            traction_n=zeros(size(czm.gp_damage_states)), traction_t=zeros(size(czm.gp_damage_states)))
        K_total, R, separations, tractions = assemble_arc_force_system(
            czm_mesh, u, param; czm, gp_trial_states, gp_capture=capture, increment, lambda)
        trial_damage = aggregate_gp_damage_states(gp_trial_states, weights)
        set_czm_residual!(R, u, czm.bc_dofs, czm.bc_vals)
        return (damage_states=trial_damage,
            gp_damage_states=gp_trial_states, K_total=K_total, R=R,
            residual_norm=norm(R), separations=separations,
            tractions=tractions, gp_separations=capture)
    end

    # Resolve the remaining Newton opening correction on each material's
    # damage-initiation scale; a small force residual alone does not bound it.
    function arc_gp_correction_error(czm_mesh::CohesiveMesh,
            delta_u::Vector{Float64}, param::Params; czm_workspace::CZMWorkspace)
        gaps = cohesive_gp_separations(czm_mesh, delta_u, param;
            czm_workspace=czm_workspace)
        error = 0.0
        for i in axes(gaps.separation_n,1)
            ip = collector_params(param,czm_mesh.cohesive_elements[i].interface_type)
            isfinite(ip.δ_0) && ip.δ_0 > 0.0 &&
                isfinite(ip.δ_0_t) && ip.δ_0_t > 0.0 || throw(ArgumentError(
                    "arc opening precision requires finite positive initiation gaps"))
            for g in axes(gaps.separation_n,2)
                error = max(error,abs(gaps.separation_n[i,g])/ip.δ_0,
                    abs(gaps.separation_t[i,g])/ip.δ_0_t)
            end
        end
        return error
    end

    function arc_shared_opening_interval_clear(mesh, param, history, gaps, direction, group, limit)
        for i in axes(history, 1), g in axes(history, 2)
            key = CartesianIndex(i, g)
            ip = collector_params(param, mesh.cohesive_elements[i].interface_type)
            n, t = gaps.separation_n[key], gaps.separation_t[key]
            nv, tv = direction.separation_n[key], direction.separation_t[key]
            D = history[key].D
            if D > 0.0
                n == 0.0 && nv < 0.0 && return false
                if nv != 0.0
                    s = -n / nv
                    0.0 < s <= limit && return false
                end
            end
            key in group && continue # This same positively loading history germ.
            D == 1.0 && continue
            if 0.0 < D < 1.0
                # Predictor-line eligibility only: in the continuous formula the
                # effective norm is convex, so strict unloading at both endpoints
                # and no normal switch retain this nonselected fixed-D sector.
                before = bilinear_opening_envelope(n, t, ip, "mix")
                after = bilinear_opening_envelope(n + limit * nv, t + limit * tv, ip, "mix")
                bilinear_envelope_damage(before) < D && bilinear_envelope_damage(after) < D ||
                    return false
                continue
            end
            D == 0.0 || return false
            env = bilinear_opening_envelope(n, t, ip, "mix")
            env.e < env.a || return false
            for opening in (false, true)
                roots = arc_real_roots(
                    tv^2 + (opening ? nv^2 : 0.0),
                    2t * tv + (opening ? 2n * nv : 0.0),
                    t^2 + (opening ? n^2 : 0.0) - ip.δ_0^2)
                roots === nothing && throw(ArgumentError("nonfinite gap-chart event"))
                any(s -> 0.0 < s <= limit && (n + s * nv > 0.0) == opening, roots) &&
                    return false
            end
        end
        return true
    end

    # At the same displacement and load, identical GP tractions give the same
    # assembled force. The frozen tangent need not equal the trial tangent.
    function arc_bridge_frozen_force_matches(mesh, param, trial, model)
        capture = trial.gp_separations
        history = trial.gp_damage_states
        step = CohesiveStepData(0.0, false)
        for k in CartesianIndices(history)
            ip = collector_params(param, mesh.cohesive_elements[k[1]].interface_type)
            gap = (capture.separation_n[k], capture.separation_t[k])
            all(isfinite, gap) || return false
            state = history[k]
            traction, _, frozen_state = cohesive_response(BilinearCohesiveLaw(ip, model), gap, state, step)
            all(isfinite, traction) &&
                isequal(traction, (capture.traction_n[k], capture.traction_t[k])) || return false
            for field in fieldnames(DamageState)
                value = getfield(state, field)
                isfinite(value) && isequal(value, getfield(frozen_state, field)) || return false
            end
        end
        return true
    end

    uncached_arc_boundary(dofs, vals) = (K, F) -> apply_bc_czm(K, F; bc_dofs=dofs, bc_vals=vals)

    # One physical step owns the entry and its already resolved boundary.
    # Only the arc's internal solvers borrow the projected matrix, read-only.
    function arc_step_boundary(dofs, vals)
        uncached = uncached_arc_boundary(dofs, vals)
        dofs isa MechanicalBCDOFs || return uncached
        entry = Ref{Union{Nothing,Tuple{SparseMatrixCSC{Float64,Int64},SparseMatrixCSC{Float64,Int64}}}}(nothing)
        return function (K, F)
            cached = entry[]
            if cached !== nothing && same_csc_contents(cached[1], K)
                check_mechanical_bc_inputs(K, F, dofs, vals)
                return cached[2], dofs.projector * F
            end
            K_bc, F_bc = uncached(K, F)
            entry[] = (copy(K), K_bc)
            return K_bc, F_bc
        end
    end

    function arc_shared_opening_bridge(mesh, param, u0, lambda0, gaps0, history0,
            loading, predictor, f_ref, f_delta, f_bc, budget, wall_started_ns, costs;
            czm, increment=nothing, apply_boundary=uncached_arc_boundary(czm.bc_dofs, czm.bc_vals))
        model = czm.options.model
        loading === nothing && return nothing
        predictor.delta_lambda < 0.0 && count(loading) == 2 &&
            arc_equal_mix_thresholds(mesh, param, model) || return nothing
        first, second = findall(loading)
        i, g = Tuple(first)
        j, h = Tuple(second)
        iface = mesh.cohesive_elements[i].interface_type
        mesh.cohesive_elements[j].interface_type == iface || return nothing
        workspace, bc, vals = czm.workspace, czm.bc_dofs, czm.bc_vals
        geometry = cohesive_geometry(mesh; czm_workspace=workspace)
        geom = geometry[i]
        endpoint = arc_cohesive_endpoint(geom, g)
        endpoint !== nothing && arc_cohesive_endpoint(geometry[j], h) == endpoint || return nothing
        gaps0.separation_n[first] > 0.0 && gaps0.separation_n[second] > 0.0 || return nothing
        ip = collector_params(param, iface)
        scale = param.scale.L / param.scale.δ_czm
        B = cohesive_gp_gap_matrix!(zeros(2,8), zeros(2,8), geom, g)
        row = zeros(length(u0))

        function opening_row(gaps)
            n, t = gaps.separation_n[first], gaps.separation_t[first]
            e = hypot(n, t)
            n > 0.0 && gaps.separation_n[second] > 0.0 || return nothing
            fill!(row, 0.0)
            for k in eachindex(geom.dofs)
                row[geom.dofs[k]] += scale*(n*B[1,k] + t*B[2,k])/e
            end
            zero_czm_bc_entries!(row, bc)
            return e
        end

        e0 = opening_row(gaps0)
        span = ip.δ_c - e0
        du = copy(predictor.delta_u)
        zero_czm_bc_entries!(du, bc)
        rate = dot(row, du)
        span > 0.0 && rate > 0.0 || return nothing
        direction = cohesive_gp_separations(mesh, du, param; czm_workspace=workspace)
        n, t = gaps0.separation_n[first], gaps0.separation_t[first]
        nv, tv = direction.separation_n[first], direction.separation_t[first]
        function radial_crossings(target)
            roots = arc_real_roots(nv^2 + tv^2, 2n * nv + 2t * tv, n^2 + t^2 - target^2)
            roots === nothing && throw(ArgumentError("nonfinite opening chart"))
            return roots
        end
        saturation = filter(s -> isfinite(s) && s > 0.0 && n + s * nv > 0.0, radial_crossings(ip.δ_c))
        length(saturation) == 1 || return nothing
        endpoint_fraction = only(saturation)
        interval_limit = endpoint_fraction
        if endpoint_fraction > 1.0
            # The initial opening is below δ_c, so the forward root is unique.
            # Extend this chart only through the original finite exit target.
            exits = filter(s -> isfinite(s) && s > endpoint_fraction,
                radial_crossings(ip.δ_c + czm.options.tol * span))
            length(exits) == 1 || return nothing
            interval_limit = only(exits)
            all(k -> gaps0.separation_n[k] + interval_limit * direction.separation_n[k] > 0.0,
                (first, second)) || return nothing
        end
        arc_shared_opening_interval_clear(mesh, param, history0, gaps0, direction,
            (first, second), interval_limit) || return nothing
        tol, wall_limit = czm.options.tol, czm.options.wall_time_limit_seconds
        used = 0
        function evaluate(u, lambda, history, beta)
            used < budget && !arc_wall_expired(wall_started_ns, wall_limit) || return nothing
            czm.gp_damage_states = history
            czm.visc_beta = beta
            czm.gp_history_loading = nothing
            increment === nothing && (czm.rhs = f_ref + lambda*f_delta)
            used += 1
            costs[:assemblies] += 1
            costs[:corrections] += 1
            return arc_equilibrium_trial(mesh, u, param; czm, increment, lambda)
        end

        function stage(u, lambda, history, anchor_gaps, target, span, saturating)
            apply_czm_dirichlet!(u, bc, vals)
            trial = evaluate(u, lambda, history, 1.0)
            while trial !== nothing && used < budget
                e = opening_row(trial.gp_separations)
                e === nothing && return nothing
                residual = trial.residual_norm
                defect = e - target
                K, R = apply_boundary(trial.K_total, trial.R)
                costs[:linear_solves] += 1
                correction = cylindrical_arc_bordered_solve(K, f_bc, row, 0.0, 0.0, R,
                    -2defect; bc_dofs=bc)
                correction === nothing && return nothing
                if residual < tol && abs(defect) < tol*span && abs(correction.delta_lambda) < tol &&
                        arc_gp_correction_error(mesh, correction.delta_u, param; czm_workspace=workspace) < tol
                    lambda < 1.0 || return nothing
                    gp = trial.gp_damage_states
                    if saturating
                        gp[first].fractured && gp[second].fractured || return nothing
                    else
                        all(history[k].D < gp[k].D < 1.0 for k in (first, second)) || return nothing
                    end
                    # The bridge may only advance this shared opening. Any other
                    # damage or damaged contact event belongs to the main path.
                    all(k == first || k == second || (gp[k].D == history[k].D &&
                        (gp[k].D == 0.0 || (anchor_gaps.separation_n[k] < 0.0) ==
                            (trial.gp_separations.separation_n[k] < 0.0))) for k in CartesianIndices(gp)) || return nothing
                    arc_wall_expired(wall_started_ns, wall_limit) && return nothing
                    frozen_residual = residual
                    if !arc_bridge_frozen_force_matches(mesh, param, trial, model)
                        frozen = evaluate(u, lambda, gp, 0.0)
                        frozen === nothing && return nothing
                        frozen_residual = frozen.residual_norm
                    end
                    frozen_residual < tol || return nothing
                    return (;u, lambda, trial, frozen_residual, e)
                end
                merit = arc_merit(residual, defect, span, tol)
                next = nothing
                for k in 0:10
                    fraction = 2.0^-k
                    uc = u + fraction*correction.delta_u
                    lc = lambda + fraction*correction.delta_lambda
                    apply_czm_dirichlet!(uc, bc, vals)
                    candidate = evaluate(uc, lc, history, 1.0)
                    candidate === nothing && break
                    ec = opening_row(candidate.gp_separations)
                    ec === nothing && continue
                    costs[:candidates] += 1
                    mc = arc_merit(candidate.residual_norm, ec-target, span, tol)
                    if mc < merit && mc <= (1.0 - 2e-4*fraction)*merit
                        u, lambda, next = uc, lc, candidate
                        break
                    end
                end
                trial = next
            end
            return nothing
        end

        # Open both contributions through an intermediate equilibrium before
        # leaving the softening law at a finite post-saturation coordinate.
        middle = e0 + span/2
        midpoint = filter(s -> 0.0 < s < endpoint_fraction, radial_crossings(middle))
        length(midpoint) == 1 || return nothing
        f_mid = only(midpoint)
        mid = stage(u0 + f_mid * du, lambda0 + f_mid * predictor.delta_lambda,
            history0, gaps0, middle, middle - e0, false)
        mid === nothing && return (;used, result=nothing)
        target = ip.δ_c + tol*span
        f_end = (target-mid.e)/(mid.e-e0)
        last = stage(mid.u + f_end*(mid.u-u0), mid.lambda + f_end*(mid.lambda-lambda0),
            mid.trial.gp_damage_states, mid.trial.gp_separations, target, target-mid.e, true)
        last === nothing && return (;used, result=nothing)
        return (;used, result=last, direction=last.u-mid.u)
    end

    function prepare_czm_arc_target_variables(czm_mesh::CohesiveMesh, param::Params,
            ms::MechState, load::MechanicalLoad, options::CzmOptions;
            czm_workspace::CZMWorkspace, visc_beta, boundary, bc_dofs, bc_vals, initial_u=nothing,
            wall_started_ns=time_ns(), target_load::Union{Nothing,Vector{Float64}}=nothing)
        u_start = copy(ms.u_prev)
        u = initial_u === nothing ? copy(u_start) : copy(initial_u)
        gp_damage_start = gp_history_for_step(ms, czm_mesh)
        weights = NCweight(czm_mesh.czm_submesh.mesh_bonded.gs.order)[1]
        damage_start = aggregate_gp_damage_states(gp_damage_start, weights)
        result = CZMResult(length(u), length(czm_mesh.cohesive_elements))
        apply_czm_dirichlet!(u,bc_dofs,bc_vals)
        F_target = if target_load === nothing
            load.F_ext + _assemble_thermal_chemical_load(czm_mesh, param,
                load.dT, load.Δsoc_n, load.Δsoc_p, czm_workspace.plane_assumption; czm_workspace)
        else
            copy(target_load)
        end
        check_czm_external_load(bc_dofs,F_target)
        czm = CZMVariables(;workspace=czm_workspace,options,load,
            gp_damage_states=gp_damage_start,gp_trial_states=nothing,
            gp_capture=nothing,gp_history_loading=nothing,visc_beta,eigenstrain=nothing,
            committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing,
            boundary,bc_dofs,bc_vals,rhs=F_target)
        return czm, (;u,u_start,weights,damage_start,result,wall_started_ns)
    end

    # Fixed-load endpoint of the nongeometric arc path. Every line-search
    # candidate uses the same accepted history, including after a rejected
    # candidate; only a balanced candidate advances MechState.
    function solve_czm_arc_target_step(czm_mesh::CohesiveMesh, param::Params,
            ms::MechState, initial; czm::CZMVariables, increment=nothing,
            wall_started_ns=initial.wall_started_ns,
            apply_boundary=uncached_arc_boundary(czm.bc_dofs, czm.bc_vals),
            costs=Dict(:assemblies=>0,:candidates=>0,:event_samples=>0,:linear_solves=>0,:corrections=>0))
        bulk_embeds_eigenstrain(czm.options) && throw(ArgumentError(
            "the cylindrical arc endpoint requires linear elasticity; use solve_czm_step for arc_length"))
        czm.options.arc_force_form === :incremental && increment === nothing && throw(ArgumentError(
            "the incremental arc endpoint requires the physical-step reference from solve_czm_step"))
        u, u_start = initial.u, initial.u_start
        damage_start, result = initial.damage_start, initial.result
        gp_damage_start = czm.gp_damage_states
        max_iter, tol = czm.options.max_iter, czm.options.tol
        visc_beta, czm_model = czm.visc_beta, czm.options.model
        wall_time_limit_seconds = czm.options.wall_time_limit_seconds
        bc_dofs, bc_vals, czm_workspace = czm.bc_dofs, czm.bc_vals, czm.workspace

        corrections = 0
        next_trial = nothing

        for iter in 0:max_iter
            arc_wall_expired(wall_started_ns, wall_time_limit_seconds) && break
            czm.gp_damage_states = gp_damage_start
            czm.visc_beta = visc_beta
            if next_trial === nothing
                trial = arc_equilibrium_trial(czm_mesh, u, param; czm, increment, lambda=1.0)
                costs[:assemblies] += 1
            else
                # 紧邻的接受候选仍持有本轮所需的完整试算，工作区尚未被其他装配覆盖。
                trial = next_trial
                next_trial = nothing
            end
            last_residual = trial.residual_norm
            K_bc, R_bc = apply_boundary(trial.K_total, trial.R)
            Δu = if all(iszero,R_bc)
                # The exact homogeneous Newton equation has the zero correction.
                zeros(length(u))
            else
                try
                    costs[:linear_solves] += 1
                    czm_linear_solve(K_bc, R_bc, bc_dofs; czm_workspace=czm_workspace)
                catch err
                    err isa Union{SingularException,ZeroPivotException} || rethrow()
                    break
                end
            end
            all(isfinite, Δu) || break
            opening_error = arc_gp_correction_error(czm_mesh,Δu,param;
                czm_workspace=czm_workspace)
            if last_residual < tol && opening_error < tol
                czm.gp_damage_states = trial.gp_damage_states
                czm.visc_beta = 0.0
                committed = arc_equilibrium_trial(czm_mesh, u, param; czm, increment, lambda=1.0)
                costs[:assemblies] += 1
                committed.residual_norm < tol || break
                result.converged = true
                result.iterations = corrections
                result.residual_norm = committed.residual_norm
                fill_czm_result!(result, u, trial.damage_states,
                    committed.separations, committed.tractions)
                commit_czm_state!(ms,czm.workspace,u,trial.damage_states,trial.gp_damage_states,
                    mechanical_eigenstrain(czm.load))
                return result
            end
            iter == max_iter && break

            corrections += 1
            costs[:corrections] += 1

            accepted = false
            fractions = [2.0^-j for j in 0:10]
            path = alpha -> begin
                alpha == 0.0 && return (u=copy(u),lambda=1.0)
                candidate = u + alpha * Δu
                apply_czm_dirichlet!(candidate, bc_dofs, bc_vals)
                (u=candidate, lambda=1.0)
            end
            for evaluation in 1:11
                arc_wall_expired(wall_started_ns, wall_time_limit_seconds) && break
                isempty(fractions) && break
                α = popfirst!(fractions)
                candidate = path(α).u
                candidate == u && break
                czm.gp_damage_states = gp_damage_start
                czm.visc_beta = visc_beta
                candidate_trial = arc_equilibrium_trial(czm_mesh, candidate, param; czm, increment, lambda=1.0)
                costs[:assemblies] += 1
                costs[:candidates] += 1
                phi = 0.5 * (last_residual/tol)^2
                candidate_phi = 0.5 * (candidate_trial.residual_norm/tol)^2
                candidate_ok = isfinite(candidate_phi) && candidate_phi < phi &&
                    candidate_phi <= (1.0 - 2e-4*α)*phi
                if candidate_ok
                    u = candidate
                    next_trial = candidate_trial
                    accepted = true
                    break
                end
                if evaluation == 1
                    events = arc_event_fractions(path, trial.gp_separations,
                        candidate_trial.gp_separations, czm_mesh, param, gp_damage_start,
                        czm_model, 1.0, true, wall_started_ns, wall_time_limit_seconds; czm_workspace=czm_workspace)
                    costs[:event_samples] += events.samples
                    @debug "arc target event" status=events.status key=events.key samples=events.samples
                    events.status in (:wall_time_limit,:localization_budget,:localization_precision,:nonfinite,:invalid_path,
                        :no_state_progress,:inconsistent_event_state) && break
                    prepend!(fractions, events.fractions)
                end
            end
            accepted || break
        end

        czm.gp_damage_states = gp_damage_start
        czm.gp_trial_states = nothing
        czm.visc_beta = 0.0
        _, R_start, separations, tractions = assemble_arc_force_system(czm_mesh, u_start, param;
            czm, gp_trial_states=nothing, gp_capture=czm.gp_capture, increment, lambda=1.0)
        costs[:assemblies] += 1
        set_czm_residual!(R_start, u_start, bc_dofs, bc_vals)
        result.converged = false
        result.iterations = corrections
        result.residual_norm = norm(R_start)
        fill_czm_result!(result, u_start, damage_start, separations, tractions)
        return result
    end

    # 方案1（2026-09-26）实验口径：JUBAT_ARC_CORRECTOR=bordered 时增广系统作主校正器。
    # 环境变量门控以保持缺省行为与公开 API 不变；实验通过后应提升为正式选项。
    arc_bordered_primary_corrector() =
        lowercase(get(ENV, "JUBAT_ARC_CORRECTOR", "split")) == "bordered"

    function prepare_czm_arc_length_variables(czm_mesh::CohesiveMesh, param::Params,
            ms::MechState, load::MechanicalLoad, options::CzmOptions;
            czm_workspace::CZMWorkspace, visc_beta, boundary, bc_dofs, bc_vals)
        F_ext = load.F_ext
        wall_time_limit_seconds = options.wall_time_limit_seconds
        isfinite(visc_beta) && visc_beta == 1.0 || throw(ArgumentError(
            "nongeometric arc_length requires rate-independent visc_beta=1"))
        isfinite(wall_time_limit_seconds) && wall_time_limit_seconds >= 0.0 ||
            throw(ArgumentError("arc wall-time limit must be finite and nonnegative"))
        wall_started_ns = time_ns()
        nnode = size(czm_mesh.node, 1)
        ndof = 2 * nnode
        n_coh = length(czm_mesh.cohesive_elements)

        result = CZMResult(ndof, n_coh)
        u = copy(ms.u_prev)
        gp_states = gp_history_for_step(ms, czm_mesh)
        any(s -> s.D_visc != s.D, gp_states) && throw(ArgumentError(
            "nongeometric arc_length cannot advance lagged GP viscous damage without physical-time relaxation"))
        weights = NCweight(czm_mesh.czm_submesh.mesh_bonded.gs.order)[1]
        damage_states = aggregate_gp_damage_states(gp_states, weights)

        apply_czm_dirichlet!(u,bc_dofs,bc_vals)

        F_thermo_chem_total = _assemble_thermal_chemical_load(czm_mesh, param,
            load.dT, load.Δsoc_n, load.Δsoc_p, czm_workspace.plane_assumption; czm_workspace)
        czm = CZMVariables(;workspace=czm_workspace,options,load,
            gp_damage_states=gp_states,gp_trial_states=nothing,
            gp_capture=nothing,gp_history_loading=nothing,visc_beta,eigenstrain=nothing,
            committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing,
            boundary,bc_dofs,bc_vals,rhs=F_ext + F_thermo_chem_total)
        return czm, (;u,damage_states,weights,result,wall_started_ns)
    end

    function solve_czm_arc_length_step(czm_mesh::CohesiveMesh, param::Params,
            ms::MechState, initial; czm::CZMVariables)
        arc_force_form = czm.options.arc_force_form
        if arc_force_form !== :total
            validate_czm_arc_force_form(czm.options; prestress=czm.prestress)
            check_separator_mesh(czm_mesh, czm.options)
        end
        bulk_embeds_eigenstrain(czm.options) && throw(ArgumentError(
            "the cylindrical arc solver requires linear elasticity; use solve_czm_step for arc_length"))
        u, damage_states = initial.u, initial.damage_states
        result = initial.result
        wall_started_ns = initial.wall_started_ns
        gp_states = czm.gp_damage_states
        ndof = length(u)
        load, boundary = czm.load, czm.boundary
        bc_dofs, bc_vals, czm_workspace = czm.bc_dofs, czm.bc_vals, czm.workspace
        apply_boundary = arc_step_boundary(bc_dofs, bc_vals)
        max_iter, tol, n_load_steps = czm.options.max_iter, czm.options.tol, czm.options.load_steps
        visc_beta, czm_model = czm.visc_beta, czm.options.model
        wall_time_limit_seconds = czm.options.wall_time_limit_seconds

        costs = Dict(:assemblies=>1,:candidates=>0,:event_samples=>0,:linear_solves=>0,:corrections=>0)
        # 增量载荷参考
        czm.visc_beta = 0.0
        _, f_int_ref, _, _ = assemble_czm_solver_system!(czm_mesh, u, param; czm)
        czm.visc_beta = visc_beta
        F_target = czm.rhs
        check_czm_external_load(bc_dofs,F_target)
        F_delta = F_target - f_int_ref
        increment = if arc_force_form === :incremental
            # The reference assembly used the physical-step displacement and
            # frozen GP history. The next assembly overwrites this force buffer.
            f_coh0 = isempty(czm_mesh.cohesive_elements) ? nothing :
                copy((czm_workspace.ws::CZMAssemblyWorkspace).f_int_coh)
            K_bulk = bulk_stiffness(czm_mesh, param; czm_workspace)
            ArcIncrementalForce(copy(u), K_bulk, f_coh0, F_delta)
        else
            nothing
        end
        F_load_bc = copy(F_delta)
        zero_czm_bc_entries!(F_load_bc, bc_dofs)
        if all(iszero, F_load_bc)
            target_czm, target_initial = prepare_czm_arc_target_variables(czm_mesh,
                param, ms, load, czm.options; czm_workspace, visc_beta, boundary, bc_dofs, bc_vals,
                wall_started_ns, target_load=F_target)
            return solve_czm_arc_target_step(czm_mesh, param, ms, target_initial;
                czm=target_czm, increment, apply_boundary, costs)
        end

        # 仅本物理步的精度校正与历史切线跨尝试共享最近一次增广分解。
        bordered_cache = Ref{Union{Nothing,ArcBorderedFactor}}(nothing)
        total_iter = 0
        load_progress = 0.0
        load_step = 0
        max_substep_attempts = max(100, 20 * n_load_steps)
        # A failed physical step must not consume an unbounded sequence of
        # expensive sparse solves while repeatedly shrinking arc substeps.
        max_total_iter = max(2 * max_iter, 8 * n_load_steps)
        initial_increment = 1.0 / max(1, n_load_steps)
        step_size = initial_increment
        step_size_min = initial_increment / 128.0
        target_neighborhood = initial_increment
        previous_u_tangent = nothing
        previous_arc_control = nothing
        target_seeds = Vector{Float64}[]
        opening_bridge_attempted = false
        stop_reason = :none

        function attempt_target_step(u0, damage0, gp0, target_max_iter; initial_u=nothing)
            seed = copy(initial_u === nothing ? u0 : initial_u)
            apply_czm_dirichlet!(seed, bc_dofs, bc_vals)
            any(previous -> isequal(previous, seed), target_seeds) && return nothing
            push!(target_seeds, seed)
            target_ms = MechState(czm_mesh)
            target_ms.u_prev = copy(u0)
            target_ms.damage_states = clone_damage_states(damage0)
            target_ms.gp_damage_states = clone_damage_states(gp0)
            target_options = deepcopy(czm.options)
            target_options.max_iter = target_max_iter
            target_czm, target_initial = prepare_czm_arc_target_variables(czm_mesh,
                param, target_ms, load, target_options;
                czm_workspace, visc_beta, boundary, bc_dofs, bc_vals, initial_u, wall_started_ns,
                target_load=F_target)
            target_result = solve_czm_arc_target_step(czm_mesh, param, target_ms,
                target_initial; czm=target_czm, increment, apply_boundary, costs)
            return target_result, target_ms
        end

        while load_progress < 1.0 - 1e-12
            if arc_wall_expired(wall_started_ns, wall_time_limit_seconds)
                stop_reason = :wall_time_limit
                break
            end
            if total_iter >= max_total_iter
                stop_reason = :correction_budget
                break
            end
            load_step += 1
            if load_step > max_substep_attempts
                stop_reason = :substep_budget
                break
            end
            load_start = load_progress
            target_progress = min(1.0, load_start + step_size)
            # Keep the continuation scale independent of the remaining load;
            # an equilibrated overshoot is handled by the strict target solve.
            delta_nom_current = step_size
            requested_nominal = step_size

            u_start = copy(u)
            damage_start = clone_damage_states(damage_states)   # 子步试探回滚（ms 不受影响）
            gp_start = clone_damage_states(gp_states)
            converged_substep = false
            overshoot_u = nothing
            last_residual = Inf
            corrector_mode = arc_bordered_primary_corrector() ? :bordered : :split
            predictor_iterations = 0
            selected_loading = nothing

            czm.gp_damage_states = gp_start
            # Total-force history trials also use this substep's reference load.
            increment === nothing && (czm.rhs = f_int_ref + load_start * F_delta)
            czm.visc_beta = 0.0
            czm.gp_history_loading = nothing
            start_trial = arc_equilibrium_trial(czm_mesh, u, param; czm, increment, lambda=load_start)
            K_total, R = start_trial.K_total, start_trial.R
            costs[:assemblies] += 1

            K_bc, _ = apply_boundary(K_total, R)

            branch = arc_gp_history_boundary(start_trial.gp_separations,
                czm_mesh, param, gp_start, czm_model)
            # Without incoming damage growth, resume the prescribed load direction.
            incoming_loading = false
            if previous_u_tangent !== nothing && any(branch.boundary)
                incoming_gaps = cohesive_gp_separations(czm_mesh, previous_u_tangent, param;
                    czm_workspace=czm_workspace)
                incoming_gamma = branch.q_n .* incoming_gaps.separation_n +
                    branch.q_t .* incoming_gaps.separation_t
                incoming_loading = any(branch.boundary .& (incoming_gamma .> 0.0))
            end
            tangent = try
                costs[:linear_solves] += 1
                czm_linear_solve(K_bc, F_load_bc, bc_dofs; czm_workspace=czm_workspace)
            catch err
                err isa SingularException || rethrow()
                nothing
            end

            predictor = nothing
            if tangent !== nothing && all(isfinite, tangent)
                predictor = cylindrical_arc_predictor(tangent, load_start,
                    delta_nom_current, incoming_loading ? previous_u_tangent : nothing)
            elseif incoming_loading
                # At a fold K can be singular although the bordered arc
                # system remains invertible. Use the accepted direction.
                radius = previous_arc_control.radius *
                    (delta_nom_current / previous_arc_control.nominal_increment)
                bordered = cylindrical_arc_bordered_predictor(K_bc,
                    F_load_bc, previous_u_tangent, radius; bc_dofs=bc_dofs)
                costs[:linear_solves] += 1
                if bordered !== nothing
                    predictor = (delta_u=bordered.delta_u,
                        delta_lambda=bordered.delta_lambda,
                        lambda=load_start + bordered.delta_lambda,
                        radius_sq=bordered.radius_sq)
                end
            else
                stop_reason = :invalid_target_predictor_solve
                break
            end
            if predictor !== nothing
                if previous_arc_control !== nothing
                    radius = previous_arc_control.radius *
                        (delta_nom_current / previous_arc_control.nominal_increment)
                    factor = radius / sqrt(predictor.radius_sq)
                    du = factor * predictor.delta_u
                    dl = factor * predictor.delta_lambda
                    predictor = (delta_u=du,delta_lambda=dl,
                        lambda=load_start+dl,radius_sq=dot(du,du))
                end
                if any(branch.boundary)
                    seed_direction = incoming_loading ?
                        previous_u_tangent : predictor.delta_u
                    secant_gaps = cohesive_gp_separations(czm_mesh, seed_direction, param;
                        czm_workspace=czm_workspace)
                    gamma = branch.q_n .* secant_gaps.separation_n +
                        branch.q_t .* secant_gaps.separation_t
                    loading = branch.boundary .& (gamma .> 0.0)
                    seen = BitMatrix[]
                    pending = BitMatrix[copy(loading)]
                    radius = sqrt(predictor.radius_sq)
                    predictor = nothing
                    for _ in 1:max_iter
                        if arc_wall_expired(wall_started_ns, wall_time_limit_seconds)
                            stop_reason = :wall_time_limit
                            break
                        end
                        if total_iter >= max_total_iter
                            stop_reason = :correction_budget
                            break
                        end
                        if isempty(pending)
                            stop_reason = :history_branch_exhausted
                            break
                        end
                        loading = popfirst!(pending)
                        push!(seen,copy(loading))
                        total_iter += 1
                        predictor_iterations += 1
                        costs[:corrections] += 1
                        czm.visc_beta = 1.0
                        czm.gp_history_loading = loading
                        branch_trial = arc_equilibrium_trial(czm_mesh, u_start, param;
                            czm, increment, lambda=load_start)
                        costs[:assemblies] += 1
                        branch_K, _ = apply_boundary(branch_trial.K_total, branch_trial.R)
                        costs[:linear_solves] += 1
                        branch_tangent = cylindrical_arc_bordered_solve(branch_K,
                            F_load_bc, seed_direction, 0.0, 0.0,
                            zeros(ndof), 2.0; bc_dofs, bordered_cache)
                        if branch_tangent === nothing
                            stop_reason = :invalid_history_tangent
                            break
                        end
                        tangent_gaps = cohesive_gp_separations(czm_mesh, branch_tangent.delta_u, param;
                            czm_workspace=czm_workspace)
                        gamma = branch.q_n .* tangent_gaps.separation_n +
                            branch.q_t .* tangent_gaps.separation_t
                        orientation = 0.0
                        for orientation_sign in (1.0,-1.0)
                            consistent = all(!branch.boundary[k] ||
                                (loading[k] ? orientation_sign*gamma[k] >= 0.0 : orientation_sign*gamma[k] <= 0.0)
                                for k in eachindex(loading))
                            corner_forward = any(loading[k] && orientation_sign*gamma[k] > 0.0
                                for k in eachindex(loading))
                            if consistent && (orientation_sign > 0.0 || corner_forward)
                                orientation = orientation_sign
                                break
                            end
                        end
                        if orientation != 0.0
                            factor = orientation * radius / norm(branch_tangent.delta_u)
                            du = factor * branch_tangent.delta_u
                            dl = factor * branch_tangent.delta_lambda
                            predictor = (delta_u=du,delta_lambda=dl,
                                lambda=load_start+dl,radius_sq=dot(du,du))
                            selected_loading = loading
                            @debug "arc history predictor" load_start loading_count=count(loading) orientation
                            break
                        end
                        for next_loading in (branch.boundary .& (gamma .> 0.0),
                                branch.boundary .& (gamma .< 0.0))
                            if !any(previous -> previous == next_loading, seen) &&
                                    !any(queued -> queued == next_loading, pending)
                                push!(pending,next_loading)
                            end
                        end
                    end
                    if predictor === nothing
                        stop_reason == :none && (stop_reason = :history_branch_budget)
                        break
                    end
                end
            end
            if predictor === nothing
                step_size *= 0.5
                if step_size < step_size_min
                    stop_reason = :invalid_predictor_solve
                    break
                end
                continue
            end
            if !isfinite(predictor.radius_sq) || predictor.radius_sq <= 0.0
                stop_reason = :invalid_arc_radius
                break
            end
            if !opening_bridge_attempted
                bridge = arc_shared_opening_bridge(czm_mesh, param, u_start, load_start,
                    start_trial.gp_separations, gp_start, selected_loading, predictor,
                    f_int_ref, F_delta, F_load_bc,
                    min(max_iter-predictor_iterations, max_total_iter-total_iter), wall_started_ns,
                    costs; czm, increment, apply_boundary)
                if bridge !== nothing
                    opening_bridge_attempted = true
                    total_iter += bridge.used
                    predictor_iterations += bridge.used
                    if bridge.result !== nothing
                        point = bridge.result
                        u, load_progress = point.u, point.lambda
                        damage_states = point.trial.damage_states
                        gp_states = point.trial.gp_damage_states
                        czm.gp_damage_states = gp_states
                        empty!(target_seeds)
                        opening_bridge_attempted = false
                        previous_u_tangent = bridge.direction
                        radius = norm(u-u_start)
                        previous_arc_control = (nominal_increment=delta_nom_current*radius/sqrt(predictor.radius_sq),
                            radius=radius)
                        step_size = 1.25 * requested_nominal
                        @debug "arc shared opening balanced" load_start load_progress work=bridge.used true_residual=point.trial.residual_norm frozen_residual=point.frozen_residual
                        continue
                    end
                end
            end
            cap = arc_affine_predictor_cap(czm_mesh, param, gp_start, start_trial.gp_separations,
                u_start, load_start, predictor, selected_loading, czm_model, bc_dofs, bc_vals,
                wall_started_ns, wall_time_limit_seconds; czm_workspace)
            if cap !== nothing
                predictor = cap.predictor
                if !isfinite(predictor.radius_sq) || predictor.radius_sq <= 0.0
                    stop_reason = :invalid_arc_radius
                    break
                end
                delta_nom_current *= cap.fraction
                step_size = delta_nom_current
            end
            delta_u_pred = predictor.delta_u
            arc_target_sq = predictor.radius_sq

            u = u_start + delta_u_pred
            apply_czm_dirichlet!(u, bc_dofs, bc_vals)
            load_progress = predictor.lambda
            next_trial = nothing

            for _ in 1:(max_iter - predictor_iterations)
                if arc_wall_expired(wall_started_ns, wall_time_limit_seconds)
                    stop_reason = :wall_time_limit
                    break
                end
                if total_iter >= max_total_iter
                    stop_reason = :correction_budget
                    break
                end
                total_iter += 1
                costs[:corrections] += 1

                czm.gp_damage_states = gp_start
                czm.visc_beta = visc_beta
                czm.gp_history_loading = nothing
                if next_trial === nothing
                    increment === nothing && (czm.rhs = f_int_ref + load_progress * F_delta)
                    trial = arc_equilibrium_trial(czm_mesh, u, param; czm, increment, lambda=load_progress)
                    costs[:assemblies] += 1
                else
                    # No assembly or history update intervenes after an accepted
                    # search point. Consume its full trial once in this substep.
                    trial = next_trial
                    next_trial = nothing
                end
                K_total, R = trial.K_total, trial.R

                delta_u = u - u_start
                delta_u_sq = dot(delta_u, delta_u)
                arc_constraint = delta_u_sq - arc_target_sq
                residual_norm = sqrt(trial.residual_norm^2 + arc_constraint^2)
                last_residual = residual_norm

                endpoint_action = cylindrical_arc_endpoint_action(
                    trial.residual_norm, delta_u_sq, arc_target_sq,
                    tol, load_progress)
                direction_u = delta_u_pred
                direction_ok = cylindrical_arc_forward(delta_u, direction_u)
                direction_ok || (endpoint_action = :continue)
                K_bc, R_bc = apply_boundary(K_total, R)
                if endpoint_action == :target
                    # The overshoot supplies only a displacement guess. Fixed-load
                    # correction checks its precision with history anchored at u_start.
                    last_residual = trial.residual_norm
                    overshoot_u = copy(u)
                    break
                end

                # A bordered correction may leave the circle. This attempt
                # therefore never returns to split after entering that mode.
                phi = arc_merit(trial.residual_norm, arc_constraint, arc_target_sq, tol)
                candidate_accepted = false
                candidate_search_failed = false
                evaluations = 0
                precision_correction = nothing
                while evaluations < 11
                    if endpoint_action == :accept && precision_correction === nothing
                        precision = cylindrical_arc_precision(czm_mesh, param, czm, K_bc, R_bc,
                            F_load_bc, delta_u, arc_target_sq, arc_constraint, corrector_mode,
                            bordered_cache, costs)
                        if precision === nothing
                            stop_reason = :invalid_arc_precision_correction
                            break
                        end
                        if precision.passed
                            damage_states = trial.damage_states
                            gp_states = trial.gp_damage_states
                            czm.gp_damage_states = gp_states
                            empty!(target_seeds)
                            opening_bridge_attempted = false
                            converged_substep = true
                            @debug "arc accepted" load_start load_progress u_norm=norm(u) damage_max=maximum(s.D for s in gp_states)
                            previous_u_tangent = delta_u
                            previous_arc_control = (nominal_increment=delta_nom_current,
                                radius=sqrt(delta_u_sq))
                            step_size = 1.25 * requested_nominal
                            break
                        end
                        # A rejected Schur test returns no update. If split fails,
                        # repeat both tests with the direct solve before using it.
                        precision_correction = precision.correction
                    end
                    arc_wall_expired(wall_started_ns, wall_time_limit_seconds) && break
                    split_data = nothing
                    if corrector_mode == :split
                        split_path = nothing
                        split = try
                            costs[:linear_solves] += 1
                            q_R = czm_linear_solve(K_bc, R_bc, bc_dofs; czm_workspace=czm_workspace)
                            costs[:linear_solves] += 1
                            (q_R, czm_linear_solve(K_bc, F_load_bc, bc_dofs; czm_workspace=czm_workspace))
                        catch err
                            err isa Union{SingularException,ZeroPivotException} || rethrow()
                            nothing
                        end
                        if split !== nothing && all(isfinite, split[1]) && all(isfinite, split[2])
                            split_path = cylindrical_arc_split_path(delta_u, split[1], split[2], arc_target_sq)
                        end
                        if split_path === nothing
                            corrector_mode = :bordered
                            continue
                        end
                        max_fraction = split_path.max_fraction
                        split_data = (;conic=split_path, q_R=split[1], q_F=split[2],
                            bc_dofs, bc_vals)
                        path = fraction -> begin
                            fraction == 0.0 && return (u=copy(u),lambda=load_progress,eta=0.0)
                            corr = cylindrical_arc_correction(delta_u, split[1], split[2],
                                arc_target_sq, direction_u; residual_fraction=fraction, path=split_path)
                            corr === nothing && return nothing
                            candidate = u + corr.delta_u
                            apply_czm_dirichlet!(candidate, bc_dofs, bc_vals)
                            (u=candidate, lambda=load_progress+corr.delta_lambda,
                                eta=corr.delta_lambda)
                        end
                    else
                        if precision_correction === nothing
                            costs[:linear_solves] += 1
                            correction = cylindrical_arc_bordered_correction(K_bc, R_bc,
                                F_load_bc, delta_u, arc_target_sq; bc_dofs=bc_dofs)
                        else
                            correction = precision_correction
                            precision_correction = nothing
                        end
                        correction === nothing && break
                        max_fraction = 1.0
                        path = fraction -> begin
                            fraction == 0.0 && return (u=copy(u),lambda=load_progress)
                            candidate = u + fraction * correction.delta_u
                            apply_czm_dirichlet!(candidate, bc_dofs, bc_vals)
                            (u=candidate, lambda=load_progress+fraction*correction.delta_lambda)
                        end
                    end
                    fractions = [max_fraction * 2.0^-j for j in 0:10]
                    first_evaluation = true
                    while evaluations < 11 && !isempty(fractions)
                        if arc_wall_expired(wall_started_ns, wall_time_limit_seconds)
                            candidate_search_failed = true
                            stop_reason = :wall_time_limit
                            break
                        end
                        fraction = popfirst!(fractions)
                        candidate = path(fraction)
                        if candidate === nothing
                            break
                        end
                        candidate.u == u && candidate.lambda == load_progress && break
                        czm.gp_damage_states = gp_start
                        increment === nothing && (czm.rhs = f_int_ref + candidate.lambda * F_delta)
                        czm.visc_beta = visc_beta
                        czm.gp_history_loading = nothing
                        candidate_trial = arc_equilibrium_trial(czm_mesh, candidate.u, param;
                            czm, increment, lambda=candidate.lambda)
                        costs[:assemblies] += 1
                        costs[:candidates] += 1
                        evaluations += 1
                        candidate_p = candidate.u - u_start
                        candidate_g = dot(candidate_p,candidate_p) - arc_target_sq
                        candidate_phi = arc_merit(candidate_trial.residual_norm, candidate_g, arc_target_sq, tol)
                        direction_ok = cylindrical_arc_forward(candidate_p, direction_u)
                        candidate_ok = direction_ok && isfinite(candidate_phi) && candidate_phi < phi &&
                            candidate_phi <= (1.0 - 2e-4*fraction)*phi
                        if candidate_ok
                            u, load_progress = candidate.u, candidate.lambda
                            next_trial = candidate_trial
                            candidate_accepted = true
                            break
                        end
                        if first_evaluation
                            events = arc_event_fractions(path, trial.gp_separations,
                                candidate_trial.gp_separations, czm_mesh, param, gp_start,
                                czm_model, max_fraction, corrector_mode == :bordered,
                                wall_started_ns, wall_time_limit_seconds; czm_workspace, split_data)
                            costs[:event_samples] += events.samples
                            @debug "arc correction event" attempt=load_step mode=corrector_mode status=events.status key=events.key samples=events.samples
                            if events.status in (:wall_time_limit,:localization_budget,:localization_precision,:nonfinite,:invalid_path,
                                    :no_state_progress,:inconsistent_event_state)
                                candidate_search_failed = true
                                stop_reason = events.status
                                break
                            end
                            prepend!(fractions, events.fractions)
                            first_evaluation = false
                        end
                    end
                    candidate_accepted && break
                    candidate_search_failed && break
                    corrector_mode == :bordered && break
                    corrector_mode = :bordered
                end
                converged_substep && break
                candidate_accepted || break
            end

            if !converged_substep
                u = u_start
                damage_states = damage_start
                gp_states = gp_start
                czm.gp_damage_states = gp_states
                load_progress = load_start
                if arc_wall_expired(wall_started_ns, wall_time_limit_seconds)
                    stop_reason = :wall_time_limit
                    break
                end
                if (target_progress == 1.0 || overshoot_u !== nothing) &&
                   (load_start >= 1.0 - target_neighborhood || overshoot_u !== nothing) &&
                   total_iter < max_total_iter
                    target_attempt = attempt_target_step(u_start, damage_start, gp_start,
                        min(max_iter, max_total_iter - total_iter); initial_u=overshoot_u)
                    if target_attempt !== nothing
                        corrected, trial_ms = target_attempt
                        total_iter += corrected.iterations
                        if corrected.converged
                            @debug "arc target correction accepted" load_start target_progress u_norm=norm(corrected.displacement) damage_max=maximum(s.D for s in trial_ms.gp_damage_states)
                            commit_czm_state!(ms,czm.workspace,trial_ms.u_prev,trial_ms.damage_states,
                                trial_ms.gp_damage_states,mechanical_eigenstrain(load))
                            corrected.iterations = total_iter
                            return corrected
                        end
                    end
                end
                if total_iter >= max_total_iter
                    stop_reason = :correction_budget
                    break
                end
                step_size *= 0.5

                if step_size < step_size_min
                    stop_reason = :minimum_step_size
                    break
                end

                @debug "Arc-length substep $load_step failed, reducing step size and retrying..." load_progress=load_progress target_progress=target_progress residual=last_residual step_size=step_size
                continue
            end
        end

        czm.gp_damage_states = gp_states
        czm.gp_trial_states = nothing
        czm.gp_history_loading = nothing
        czm.visc_beta = 0.0
        czm.rhs = F_target
        _, R, separations, tractions = assemble_arc_force_system(czm_mesh, u, param;
            czm, gp_trial_states=nothing, gp_capture=czm.gp_capture, increment, lambda=1.0)
        costs[:assemblies] += 1

        # On failure report the residual against the requested target load;
        # the accepted continuation point may itself be perfectly balanced.
        set_czm_residual!(R, u, bc_dofs, bc_vals)
        R_norm = norm(R)

        result.converged = false
        result.iterations = total_iter
        result.residual_norm = R_norm

        fill_czm_result!(result, u, damage_states, separations, tractions)
        if load_progress >= 1.0 - target_neighborhood &&
           load_progress <= 1.0 + 1e-12 &&
           total_iter < max_total_iter &&
           !arc_wall_expired(wall_started_ns, wall_time_limit_seconds)
            # The arc constraint no longer applies at the prescribed final
            # load. A stalled final arc substep may still have reached the
            # target's neighborhood; only the strict fixed-load correction
            # may accept and commit that state.
            target_attempt = attempt_target_step(u, damage_states, gp_states,
                min(max_iter, max_total_iter - total_iter))
            if target_attempt !== nothing
                corrected, trial_ms = target_attempt
                corrected.iterations += total_iter
                if corrected.converged
                    commit_czm_state!(ms,czm.workspace,trial_ms.u_prev,trial_ms.damage_states,
                        trial_ms.gp_damage_states,mechanical_eigenstrain(load))
                end
                return corrected
            end
        end
        @warn "CZM arc-length path did not reach a balanced target load" reason=stop_reason load_progress=load_progress attempts=load_step corrections=total_iter residual=R_norm
        return result
    end

function prepare_czm_arc_geo_variables(czm_mesh::CohesiveMesh, param::Params,
        ms::MechState, load::MechanicalLoad, options::CzmOptions;
        czm_workspace::CZMWorkspace, visc_beta, prestress, boundary, bc_dofs, bc_vals,
        eigenstrain_ref=nothing)
    F_ext = load.F_ext
    eigenstrain = mechanical_eigenstrain(load)
    max_iter, tol, n_load_steps = options.max_iter, options.tol, options.load_steps
    arc_length_alpha = options.arc_length_alpha
    plasticity = options.j2_plasticity
    arc_mode = options.geo_nonlinear ? "geometric" : "small-strain J2"
    isfinite(visc_beta) && visc_beta == 1.0 || throw(ArgumentError(
        "$arc_mode arc_length requires rate-independent visc_beta=1"))
    isfinite(arc_length_alpha) && arc_length_alpha > 0.0 || throw(ArgumentError(
        "solve_czm_arc_geo_step: arc_length_alpha must be finite and positive, got $arc_length_alpha"))
    max_iter > 0 || throw(ArgumentError(
        "solve_czm_arc_geo_step: max_iter must be positive, got $max_iter"))
    n_load_steps > 0 || throw(ArgumentError(
        "solve_czm_arc_geo_step: n_load_steps must be positive, got $n_load_steps"))
    isfinite(tol) && tol > 0.0 || throw(ArgumentError(
        "solve_czm_arc_geo_step: tol must be finite and positive, got $tol"))
    ndof = 2 * size(czm_mesh.node, 1)
    ne = size(czm_mesh.bulk_element, 1)
    n_coh = length(czm_mesh.cohesive_elements)
    result = CZMResult(ndof, n_coh)
    u = copy(ms.u_prev)
    gp_start = gp_history_for_step(ms, czm_mesh)
    any(s -> s.D_visc != s.D, gp_start) && throw(ArgumentError(
        "$arc_mode arc_length cannot advance lagged GP viscous damage without physical-time relaxation"))
    gp_trial_states = similar(gp_start)
    gp_weights = NCweight(czm_mesh.czm_submesh.mesh_bonded.gs.order)[1]
    damage_states = aggregate_gp_damage_states(gp_start, gp_weights)
    check_mechanical_plastic_history(ms, options)
    committed_plastic_states, trial_plastic_states =
        prepare_plastic_state_buffers(ms, czm_mesh, plasticity)
    validate_mechanical_boundary_mode(boundary, options.geo_nonlinear)
    options.geo_nonlinear || check_czm_external_load(bc_dofs, F_ext)
    zero_bc_vals = zeros(Float64, length(bc_vals))

    successful_load = require_mechanical_load_history(ms)
    if ms.mechanics_initialized
        eigenstrain_ref === nothing || eigenstrain_ref == successful_load || throw(ArgumentError(
            "$arc_mode arc reference differs from the last successful mechanical load"))
        eigenstrain_ref = successful_load
    end
    # A fresh explicit reference is an initialization input. Only a truly
    # fresh state without that input has the defined zero-load reference.
    if eigenstrain_ref === nothing
        eigenstrain_ref = (dT=zeros(ne), Δsn=zeros(ne), Δsp=zeros(ne))
    end
    for strain in (eigenstrain,eigenstrain_ref)
        all(a -> length(a)==ne,(strain.dT,strain.Δsn,strain.Δsp)) || throw(DimensionMismatch(
            "$arc_mode arc eigenstrain shape"))
        all(a -> all(isfinite,a),(strain.dT,strain.Δsn,strain.Δsp)) || throw(ArgumentError(
            "$arc_mode arc eigenstrain must be finite"))
    end
    czm = CZMVariables(;workspace=czm_workspace,options,load,
        gp_damage_states=gp_start,gp_trial_states,gp_capture=nothing,gp_history_loading=nothing,
        visc_beta,eigenstrain,committed_plastic_states,trial_plastic_states,prestress,
        boundary,bc_dofs,bc_vals,rhs=F_ext)
    return czm, (;u,gp_weights,damage_states,result,zero_bc_vals,eigenstrain_ref)
end

"""
    solve_czm_arc_geo_step(czm_mesh, param, ms, initial; czm::CZMVariables) -> CZMResult

Crisfield 球面弧长（几何非线性或小变形 J2；λ 缩放本征应变增量）。
约束为 `‖Δu‖² + α²Δλ² = Δl²`。平衡残差采用代码约定
`R = F_ext - f_int`，故修正分解为 `δu = K⁻¹R + δλ K⁻¹f̂`，
其中 `f̂ = ∂R/∂λ = -∂f_int/∂λ` 在每个当前迭代状态重新差分。
接受的率无关子步推进私有损伤/塑性历史；失败试算不晋级。
外部 MechState 只在最终 `λ=1` 平衡验收后发布一次。
"""
function solve_czm_arc_geo_step(czm_mesh::CohesiveMesh, param::Params,
        ms::MechState, initial; czm::CZMVariables)
    u, result = initial.u, initial.result
    gp_weights = initial.gp_weights
    zero_bc_vals, eigenstrain_ref = initial.zero_bc_vals, initial.eigenstrain_ref
    gp_start, gp_trial_states = czm.gp_damage_states, czm.gp_trial_states
    committed_plastic_states, trial_plastic_states = czm.committed_plastic_states, czm.trial_plastic_states
    F_ext, eigenstrain = czm.load.F_ext, czm.eigenstrain
    max_iter, tol, n_load_steps = czm.options.max_iter, czm.options.tol, czm.options.load_steps
    arc_length_alpha, plasticity = czm.options.arc_length_alpha, czm.options.j2_plasticity
    visc_beta = czm.visc_beta
    geo_nl = czm.options.geo_nonlinear
    arc_mode = geo_nl ? "geometric" : "small-strain J2"
    bc_dofs, bc_vals = czm.bc_dofs, czm.bc_vals
    ndof = length(u)
    mix(lam) = (dT=eigenstrain_ref.dT .+ lam .* (eigenstrain.dT .- eigenstrain_ref.dT),
                Δsn=eigenstrain_ref.Δsn .+ lam .* (eigenstrain.Δsn .- eigenstrain_ref.Δsn),
                Δsp=eigenstrain_ref.Δsp .+ lam .* (eigenstrain.Δsp .- eigenstrain_ref.Δsp))
    function assemble_at(ul, lam; gp=gp_start, plastic=committed_plastic_states,
            gp_trial=gp_trial_states, plastic_trial=trial_plastic_states, beta=visc_beta)
        czm.gp_damage_states = gp
        czm.gp_trial_states = gp_trial
        czm.committed_plastic_states = plastic
        czm.trial_plastic_states = plastic_trial
        czm.visc_beta = beta
        czm.eigenstrain = mix(lam)
        czm.rhs = F_ext
        return _assemble_coupled_system(czm_mesh, ul, param; czm)
    end
    function residual_at(f_int, ul)
        R = czm.rhs .- f_int
        if geo_nl
            for dof in bc_dofs
                R[dof] = 0.0
            end
        else
            set_czm_residual!(R, ul, bc_dofs, bc_vals)
        end
        return R
    end
    newton_direction(K, R) = geo_nl ? K \ R : czm_linear_solve(K, R, bc_dofs)
    function load_direction_at(ul, lam)
        hλ = cbrt(eps(Float64)) * max(1.0, abs(lam))
        f_plus = copy(assemble_at(ul, lam + hλ)[2])
        f_minus = copy(assemble_at(ul, lam - hλ)[2])
        f_hat = -(f_plus .- f_minus) ./ (2.0 * hλ)
        zero_czm_bc_entries!(f_hat, bc_dofs)
        all(isfinite, f_hat) || error(
            "solve_czm_arc_geo_step: non-finite load direction at λ=$lam")
        return f_hat
    end

    # λ=0 参考态可能含卷绕预应力；自由芯部下通常需要多次非线性 Newton，
    # 不能只做一次修正后就判失败。损伤/塑性在此仍为 trial，不提交历史状态。
    local K0, R0
    reference_iter = 0
    reference_converged = false
    if ms.mechanics_initialized
        boundary_residual = if geo_nl
            norm(u[bc_dofs] - bc_vals)
        else
            norm(u - apply_czm_dirichlet!(copy(u), bc_dofs, bc_vals))
        end
        boundary_residual <= tol || throw(ArgumentError(
            "$arc_mode arc reference displacement is incompatible with the current Dirichlet boundary"))
        K0,f0,_,_ = assemble_at(u,0.0;gp_trial=nothing,beta=0.0)
        R0 = residual_at(f0,u)
        norm(R0) <= tol || throw(ArgumentError(
            "$arc_mode arc accepted reference is not in equilibrium under the current load/boundary " *
            "(residual=$(norm(R0)), tol=$tol)"))
        if plasticity
            all(zip(trial_plastic_states,committed_plastic_states)) do (trial,committed)
                history_roundoff = 16eps(Float64) * max(1.0,abs(committed.kappa))
                abs(trial.kappa-committed.kappa) <= history_roundoff &&
                    norm(collect(trial.eps_p).-collect(committed.eps_p)) <= history_roundoff
            end || throw(ArgumentError("$arc_mode arc accepted reference would advance plastic history"))
        end
        reference_converged = true
    else
        apply_czm_dirichlet!(u,bc_dofs,bc_vals)
    end
    for _ in 1:(reference_converged ? 0 : max_iter)
        K0, f0, _, _ = assemble_at(u, 0.0)
        R0 = residual_at(f0, u)
        R0_norm = norm(R0)
        isfinite(R0_norm) || error(
            "solve_czm_arc_geo_step: non-finite reference residual")
        if R0_norm <= tol
            reference_converged = true
            break
        end

        K0_bc, R0_bc = apply_bc_czm(
            K0, R0; bc_dofs=bc_dofs, bc_vals=zero_bc_vals)
        delta_u = newton_direction(K0_bc, R0_bc)
        all(isfinite, delta_u) || error(
            "solve_czm_arc_geo_step: non-finite reference-state Newton correction")
        u_trial, _, accepted, _, _ = backtrack_line_search!(
            ul -> assemble_at(ul, 0.0), u, delta_u, R0_norm;
            czm, max_halvings=12)
        accepted || error(
            "solve_czm_arc_geo_step: reference-state line search failed " *
            "(iteration=$(reference_iter + 1), residual=$R0_norm)")
        u .= u_trial
        reference_iter += 1
    end
    if !reference_converged
        _, f0, _, _ = assemble_at(u, 0.0)
        R0 = residual_at(f0, u)
        reference_converged = norm(R0) <= tol
    end
    reference_converged || error(
        "solve_czm_arc_geo_step: reference state is not in equilibrium " *
        "after $max_iter iterations (residual=$(norm(R0)))")
    if !ms.mechanics_initialized
        # Explicit fresh initialization can itself create irreversible state.
        # Accept that equilibrated reference privately before following its path.
        assemble_at(u,0.0)
        reference_gp = clone_damage_states(gp_trial_states)
        reference_plastic = plasticity ? clone_plastic_states(trial_plastic_states) : nothing
        K0,f0,_,_ = assemble_at(u,0.0;gp=reference_gp,plastic=reference_plastic,
            gp_trial=nothing,plastic_trial=plasticity ? clone_plastic_states(reference_plastic) : nothing,beta=0.0)
        R0 = residual_at(f0,u)
        norm(R0) <= tol || error(
            "solve_czm_arc_geo_step: committed fresh reference is not in equilibrium (residual=$(norm(R0)))")
        gp_start = reference_gp
        committed_plastic_states = reference_plastic
    end
    f_hat0 = load_direction_at(u, 0.0)
    K0_bc, _ = apply_bc_czm(K0, zeros(Float64, ndof);
                            bc_dofs=bc_dofs, bc_vals=zero_bc_vals)
    tangent0 = spherical_arc_tangent(K0_bc,f_hat0,nothing,0.0,arc_length_alpha;bc_dofs=bc_dofs)
    tangent0 === nothing && error(
        "solve_czm_arc_geo_step: singular initial tangent has no accepted branch direction")
    tangent_norm0 = tangent0.augmented_norm

    λ = 0.0
    Δl0 = tangent_norm0 / n_load_steps
    Δl = Δl0
    Δl_min = Δl0 / 128.0
    previous_u_tangent = nothing
    previous_lambda_tangent = 0.0
    total_iter = reference_iter
    step_count = 0
    residual_history = Float64[]
    lambda_history = Float64[λ]
    step_history = Float64[]
    arc_step_tol = 10.0 * tol  # 中间路径点容差；最终 λ=1 平衡仍严格使用 tol

    while λ < 1.0 - 1e-10
        step_count += 1
        step_count <= 10000 || error(
            "solve_czm_arc_geo_step: exceeded 10000 arc steps " *
            "(λ_history=$lambda_history, residual_history=$residual_history)")
        u_start = copy(u)
        λ_start = λ

        K_start, _, _, _ = assemble_at(u_start, λ_start)
        f_hat_start = load_direction_at(u_start, λ_start)
        K_start_bc, _ = apply_bc_czm(K_start, zeros(Float64, ndof);
                                     bc_dofs=bc_dofs, bc_vals=zero_bc_vals)
        tangent = spherical_arc_tangent(K_start_bc,f_hat_start,previous_u_tangent,
            previous_lambda_tangent,arc_length_alpha;bc_dofs=bc_dofs)
        tangent === nothing && error(
            "solve_czm_arc_geo_step: no usable augmented predictor at λ=$λ_start")
        predictor_scale = Δl / tangent.augmented_norm
        dλ_pred = predictor_scale * tangent.delta_lambda
        if dλ_pred > 1.0 - λ_start
            predictor_scale *= (1.0 - λ_start) / dλ_pred
            dλ_pred = 1.0 - λ_start
        end
        Δl_step = predictor_scale * tangent.augmented_norm
        Δl_step > 0.0 || error(
            "solve_czm_arc_geo_step: zero predictor step at λ=$λ_start")
        u .= u_start .+ predictor_scale .* tangent.delta_u
        λ = λ_start + dλ_pred
        apply_czm_dirichlet!(u, bc_dofs, bc_vals)

        step_ok = false
        last_residual = Inf
        last_step_error = nothing
        for _ in 1:max_iter
            total_iter += 1
            K, f_int, _, _ = assemble_at(u, λ)
            R = residual_at(f_int, u)
            Δu_bar = u .- u_start
            Δλ_bar = λ - λ_start
            g = dot(Δu_bar, Δu_bar) +
                arc_length_alpha^2 * Δλ_bar^2 - Δl_step^2
            last_residual = norm(R)
            isfinite(last_residual) || error(
                "solve_czm_arc_geo_step: non-finite substep residual")
            push!(residual_history, last_residual)
            if last_residual <= arc_step_tol &&
               abs(g) <= arc_step_tol * max(Δl_step^2, eps(Float64))
                step_ok = true
                break
            end

            K_bc, R_bc = apply_bc_czm(
                K, R; bc_dofs=bc_dofs, bc_vals=zero_bc_vals)
            f_hat = load_direction_at(u, λ)
            correction = spherical_arc_corrector(K_bc,R_bc,f_hat,Δu_bar,Δλ_bar,
                arc_length_alpha,Δl_step;bc_dofs=bc_dofs)
            if correction === nothing
                last_step_error = "singular augmented correction"
                break
            end
            Δu,dλ,_ = correction
            u .+= Δu
            λ += dλ
            apply_czm_dirichlet!(u, bc_dofs, bc_vals)
        end

        # Reaching/overshooting the endpoint supplies only a Newton guess.
        # Its history is accepted only after the strict final tolerance gate.
        step_ok && λ >= 1.0 && break

        if step_ok
            candidate_gp = clone_damage_states(gp_trial_states)
            candidate_plastic = plasticity ? clone_plastic_states(trial_plastic_states) : nothing
            _,f_committed,_,_ = assemble_at(u,λ;gp=candidate_gp,plastic=candidate_plastic,
                gp_trial=nothing,plastic_trial=plasticity ? clone_plastic_states(candidate_plastic) : nothing,
                beta=0.0)
            last_residual = norm(residual_at(f_committed,u))
            if last_residual <= arc_step_tol
                gp_start = candidate_gp
                committed_plastic_states = candidate_plastic
            else
                step_ok = false
                last_step_error = "committed substep is not in equilibrium"
            end
        end
        if step_ok
            Δu_step = u .- u_start
            Δλ_step = λ - λ_start
            previous_norm = hypot(norm(Δu_step),arc_length_alpha * Δλ_step)
            previous_norm > 0.0 || error(
                "solve_czm_arc_geo_step: accepted a zero arc step at λ=$λ")
            previous_u_tangent = Δu_step ./ previous_norm
            previous_lambda_tangent = Δλ_step / previous_norm
            push!(lambda_history, λ)
            push!(step_history, Δl_step)
            continue
        end

        u .= u_start
        λ = λ_start
        Δl *= 0.5
        if Δl < Δl_min
            error("solve_czm_arc_geo_step: arc stepping stalled at λ=$λ " *
                  "(residual=$last_residual, Δl=$Δl, λ_history=$lambda_history, " *
                  "step_error=$(repr(last_step_error)), step_history=$step_history, " *
                  "residual_history=$residual_history)")
        end
    end

    # 精确落到 λ=1，并以固定 λ Newton 复算最终平衡；不能用弧长预测残差代替。
    λ = 1.0
    final_residual = Inf
    for iter in 1:(max_iter + 1)
        iter <= max_iter && (total_iter += 1)
        K, f_int, _, _ = assemble_at(u, λ)
        R = residual_at(f_int, u)
        final_residual = norm(R)
        push!(residual_history, final_residual)
        final_residual <= tol && break
        iter > max_iter && break
        K_bc, R_bc = apply_bc_czm(K, R;
            bc_dofs=bc_dofs, bc_vals=zero_bc_vals)
        Δu = newton_direction(K_bc, R_bc)
        all(isfinite, Δu) || error(
            "solve_czm_arc_geo_step: non-finite final λ=1 correction")
        u .+= Δu
        apply_czm_dirichlet!(u, bc_dofs, bc_vals)
    end
    final_residual <= tol || error(
        "solve_czm_arc_geo_step: final λ=1 equilibrium did not converge " *
        "(residual=$final_residual, λ_history=$lambda_history, " *
        "step_history=$step_history, residual_history=$residual_history)")

    _, f_final, _, _ = assemble_at(u, 1.0)
    final_residual = norm(residual_at(f_final, u))
    final_residual <= tol || error(
        "solve_czm_arc_geo_step: final residual recomputation failed (residual=$final_residual)")
    # load_direction_at overwrites the shared trial buffer at λ±h; only the
    # actual final λ=1 assembly immediately above defines the accepted GP state.
    committed_gp = clone_damage_states(gp_trial_states)
    damage_states = aggregate_gp_damage_states(committed_gp, gp_weights)
    committed_plastic = plasticity ? clone_plastic_states(trial_plastic_states) : ms.plastic_states
    _, f_committed, separations, tractions = assemble_at(u,1.0;
        gp=committed_gp,plastic=plasticity ? committed_plastic : nothing,gp_trial=nothing,
        plastic_trial=plasticity ? clone_plastic_states(committed_plastic) : nothing,beta=0.0)
    final_residual = norm(residual_at(f_committed,u))
    final_residual <= tol || error(
        "solve_czm_arc_geo_step: committed damage is not in equilibrium (residual=$final_residual)")
    result.converged = true
    result.iterations = total_iter
    result.residual_norm = final_residual
    fill_czm_result!(result, u, damage_states, separations, tractions)
    commit_czm_state!(ms,czm.workspace,u,damage_states,committed_gp,mix(1.0);
        plastic_states=committed_plastic, plastic_geo_nonlinear=plasticity ? geo_nl : nothing)
    return result
end

