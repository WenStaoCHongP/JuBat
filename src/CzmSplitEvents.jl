# The split corrector uses a selected sheet of
# a*eta^2 + (b0+b1*x)*eta + c1*x + c2*x^2 = 0, x = s/max_fraction.
# Elimination locates proposals on both sheets. Only the original projected
# correction path can confirm a proposal for the constitutive event.
function arc_split_event_fractions(path, start_gaps, mesh, param, history,
        max_fraction, wall_started_ns, wall_limit; czm_workspace, split_data)
    samples = 0
    arc_wall_expired(wall_started_ns, wall_limit) &&
        return (;fractions=Float64[], key=nothing, status=:wall_time_limit, samples)
    start_point = path(0.0)
    start_point === nothing &&
        return (;fractions=Float64[], key=nothing, status=:invalid_path, samples)
    (;conic, q_R, q_F, bc_dofs, bc_vals) = split_data
    raw_circle = (conic.a, conic.b0, max_fraction*conic.b1,
        max_fraction*conic.c1, max_fraction^2*conic.c2)
    circle_scale = maximum(abs, raw_circle)
    isfinite(circle_scale) && circle_scale > 0.0 ||
        return (;fractions=Float64[], key=nothing, status=:nonfinite, samples)
    circle = raw_circle ./ circle_scale
    a, b0, b1, _, _ = circle

    # The original path projects the displacement, including the rotational
    # gauge. Keep that affine map separate from the unprojected circle.
    base_u = apply_czm_dirichlet!(copy(start_point.u), bc_dofs, bc_vals)
    if base_u != start_point.u
        start_gaps = cohesive_gp_separations(mesh, base_u, param; czm_workspace)
        samples += 1
    end
    zeros_bc = zeros(length(bc_dofs))
    r = apply_czm_dirichlet!(max_fraction*q_R, bc_dofs, zeros_bc)
    f = apply_czm_dirichlet!(copy(q_F), bc_dofs, zeros_bc)
    r_gaps = cohesive_gp_separations(mesh, r, param; czm_workspace)
    f_gaps = cohesive_gp_separations(mesh, f, param; czm_workspace)
    samples += 2
    geom = cohesive_geometry(mesh; czm_workspace)
    gap_scale = param.scale.L / param.scale.δ_czm
    first_event = first_unresolved = 1.0
    event_key = unresolved_key = nothing
    unresolved_status = :localization_precision

    for i in axes(history, 1), g in axes(history, 2)
        arc_wall_expired(wall_started_ns, wall_limit) &&
            return (;fractions=Float64[], key=nothing, status=:wall_time_limit, samples)
        ip = collector_params(param, mesh.cohesive_elements[i].interface_type)
        D = history[i,g].D
        n = (start_gaps.separation_n[i,g], r_gaps.separation_n[i,g], f_gaps.separation_n[i,g])
        t = (start_gaps.separation_t[i,g], r_gaps.separation_t[i,g], f_gaps.separation_t[i,g])
        all(isfinite, n) && all(isfinite, t) ||
            return (;fractions=Float64[], key=nothing, status=:nonfinite, samples)

        # For equal mix thresholds, t=0 has a smooth traction tangent. The
        # active radial surfaces are virgin onset, partial reload, and saturation.
        reload_level = ip.δ_0 / (1.0 - D*(1.0 - ip.δ_0/ip.δ_c))
        levels = ((1, reload_level), (2, ip.δ_0), (3, ip.δ_c), (4, 0.0))
        for (kind, level) in levels
            kind == 1 && !(0.0 < D < 1.0) && continue
            kind == 2 && D != 0.0 && continue
            kind == 3 && D == 1.0 && continue
            sectors = kind == 4 ? (0,) : (1, -1, 2)
            key = CartesianIndex(i, g, kind)
            for sector in sectors
                roots = if sector == 0
                    arc_split_line_roots(circle, n...)
                elseif sector == 2
                    arc_split_opening_roots(circle, n, t, level)
                else
                    arc_split_line_roots(circle, t[1]-sector*level, t[2], t[3])
                end
                roots === nothing &&
                    return (;fractions=Float64[], key, status=:nonfinite, samples)
                for x in roots
                    0.0 < x < first_event || continue
                    arc_wall_expired(wall_started_ns, wall_limit) &&
                        return (;fractions=Float64[], key, status=:wall_time_limit, samples)
                    point = path(x*max_fraction)
                    if point === nothing
                        if x < first_unresolved
                            first_unresolved, unresolved_key, unresolved_status = x, key, :invalid_path
                        end
                        continue
                    end
                    eta = point.eta
                    # Absolute terms in the GP displacement map set the
                    # roundoff scale even when the relative gap cancels.
                    err_scale = max(level, gap_scale*sum(k -> abs(point.u[k]), geom[i].dofs),
                        abs(n[1]), abs(t[1]), abs(x*n[2]), abs(x*t[2]), abs(eta*n[3]), abs(eta*t[3]))
                    gap_error = 32eps(Float64)*err_scale
                    nr = muladd(eta, n[3], muladd(x, n[2], n[1]))
                    tr = muladd(eta, t[3], muladd(x, t[2], t[1]))
                    all(isfinite, (gap_error,nr,tr)) ||
                        return (;fractions=Float64[], key, status=:nonfinite, samples)
                    sector == 2 && nr < -gap_error && continue
                    abs(sector) == 1 && nr > gap_error && continue
                    if abs(arc_split_event_value(nr, tr, level, sector)) > gap_error
                        other_eta = -(b0 + b1*x)/a - eta
                        no = muladd(other_eta, n[3], muladd(x, n[2], n[1]))
                        to = muladd(other_eta, t[3], muladd(x, t[2], t[1]))
                        other_error = max(gap_error, 32eps(Float64)*abs(other_eta)*max(abs(n[3]), abs(t[3])))
                        isfinite(other_error) && abs(arc_split_event_value(no, to, level, sector)) <= other_error && continue
                        if x < first_unresolved
                            first_unresolved, unresolved_key, unresolved_status = x, key, :localization_precision
                        end
                        continue
                    end

                    δ_n, δ_t = cohesive_gp_gap_map(geom[i], g, gap_scale)(point.u)
                    samples += 1
                    all(isfinite, (δ_n,δ_t)) ||
                        return (;fractions=Float64[], key, status=:nonfinite, samples)
                    env = bilinear_opening_envelope(δ_n, δ_t, ip, "mix")
                    value = kind == 4 ? δ_n : env.e - level
                    if abs(value) > gap_error
                        if x < first_unresolved
                            first_unresolved, unresolved_key, unresolved_status = x, key, :localization_precision
                        end
                        continue
                    end
                    sector == 2 && δ_n < -gap_error && continue
                    abs(sector) == 1 && δ_n > gap_error && continue
                    kind == 4 && D == 0.0 && bilinear_envelope_damage(env) == 0.0 && continue
                    first_event, event_key = x, key
                end
            end
        end
    end
    if first_unresolved < first_event
        return (;fractions=Float64[], key=unresolved_key, status=unresolved_status, samples)
    end
    event_key === nothing &&
        return (;fractions=Float64[], key=nothing, status=:unbracketed, samples)

    event = first_event*max_fraction
    fractions = Float64[]
    previous_points = [start_point]
    for fraction in (min(max_fraction, 1.01event), event, 0.99event)
        candidate = path(fraction)
        candidate === nothing && continue
        any(previous -> arc_same_point(previous, candidate), previous_points) && continue
        push!(previous_points, candidate)
        push!(fractions, fraction)
    end
    status = isempty(fractions) ? :no_state_progress : :located
    return (;fractions, key=event_key, status, samples)
end

function arc_split_event_value(n, t, level, sector)
    sector == 0 && return n
    sector == 2 && return hypot(n, t) - level
    return t - sector*level
end

# The plane can be independent of eta. Preserve that lower-degree case.
function arc_split_line_roots(circle, offset, r, f)
    scale = max(abs(offset), abs(r), abs(f))
    scale == 0.0 && return ()
    offset, r, f = offset/scale, r/scale, f/scale
    f == 0.0 && return arc_real_roots(0.0, r, offset)
    a, b0, b1, c1, c2 = circle
    return arc_real_roots(a*r^2 - b1*f*r + c2*f^2,
        2a*r*offset - b0*f*r - b1*f*offset + c1*f^2,
        a*offset^2 - b0*f*offset)
end

function arc_split_opening_roots(circle, n, t, level)
    gap_scale = max(maximum(abs, n), maximum(abs, t), level)
    n0, nr, nf = n ./ gap_scale
    t0, tr, tf = t ./ gap_scale
    radius = level/gap_scale
    radial_a = nf^2 + tf^2
    radial_b = (2(n0*nf + t0*tf), 2(nr*nf + tr*tf))
    radial_c = (n0^2 + t0^2 - radius^2, 2(n0*nr + t0*tr), nr^2 + tr^2)
    radial_a == 0.0 && return arc_real_roots(reverse(radial_c)...)

    # Eliminating eta^2 gives l(x)*eta + m(x) = 0. Its resultant with
    # the circle is a*m^2 - b*l*m + c*l^2, even when l vanishes at a root.
    a, b0, b1, c1, c2 = circle
    b, c = (b0,b1), (0.0,c1,c2)
    l_raw = ntuple(i -> muladd(a, radial_b[i], -radial_a*b[i]), 2)
    m_raw = ntuple(i -> muladd(a, radial_c[i], -radial_a*c[i]), 3)
    scale = max(maximum(abs, l_raw), maximum(abs, m_raw))
    scale == 0.0 && return () # Coincident surfaces have no isolated event.
    l, m = l_raw ./ scale, m_raw ./ scale
    polynomial = zeros(5)
    for i in eachindex(m), j in eachindex(m)
        polynomial[i+j-1] += a*m[i]*m[j]
    end
    for i in eachindex(b), j in eachindex(l), k in eachindex(m)
        polynomial[i+j+k-2] -= b[i]*l[j]*m[k]
    end
    for i in 2:3, j in eachindex(l), k in eachindex(l)
        polynomial[i+j+k-2] += c[i]*l[j]*l[k]
    end
    # With a common conic component, the distinct sheet can only meet this
    # event where the eliminated linear equation vanishes on both sheets.
    all(iszero, polynomial) && return arc_real_roots(0.0, l[2], l[1])
    # Use the expanded coefficients for derivative roots only. Near a joint
    # zero of l and m, their squared factors preserve the scale of the
    # resultant and avoid creating separated roots by cancellation.
    function resultant(x)
        lx, mx = evalpoly(x,l), evalpoly(x,m)
        return a*mx^2 - evalpoly(x,b)*lx*mx + evalpoly(x,c)*lx^2
    end
    return arc_split_unit_roots(polynomial; evaluate=resultant)
end

# Derivative roots partition [0,1] into monotone intervals. Interior extrema
# are tested explicitly so a double root does not depend on a sign change.
function arc_split_unit_roots(p::Vector{Float64}; evaluate=x -> evalpoly(x,p))
    degree = findlast(!iszero, p)
    degree === nothing && return Float64[]
    degree <= 1 && return Float64[]
    degree == 2 && return arc_real_roots(0.0, p[2], p[1])
    degree == 3 && return arc_real_roots(p[3], p[2], p[1])
    p = p[1:degree]
    derivative = [i*p[i+1] for i in 1:degree-1]
    critical = arc_split_unit_roots(derivative)
    critical === nothing && return nothing
    bounds = sort!(unique!([0.0; Float64[x for x in critical if 0.0 < x < 1.0]; 1.0]))
    abs_coefficients = abs.(p)
    roots = Float64[]
    for i in 2:length(bounds)
        lo, hi = bounds[i-1], bounds[i]
        flo, fhi = evaluate(lo), evaluate(hi)
        critical_error = 8eps(Float64)*evalpoly(hi, abs_coefficients)
        abs(fhi) <= critical_error && push!(roots, hi)
        (iszero(flo) || iszero(fhi) || signbit(flo) == signbit(fhi)) && continue
        while true
            mid = lo + (hi-lo)/2
            if mid == lo || mid == hi
                push!(roots, abs(flo) < abs(fhi) ? lo : hi)
                break
            end
            fmid = evaluate(mid)
            if iszero(fmid)
                push!(roots, mid)
                break
            elseif signbit(flo) == signbit(fmid)
                lo, flo = mid, fmid
            else
                hi, fhi = mid, fmid
            end
        end
    end
    return roots
end
