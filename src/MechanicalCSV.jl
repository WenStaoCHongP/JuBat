const MECHANICAL_CSV_COLUMNS = (
    steps=("mechanical_steps", "method,czm_model,plasticity_enabled,converged,iterations,residual_norm,mechanics_initialized,D_max,D_max_GP,D_visc_GP_max,bulk_max_von_Mises_Pa"),
    displacement=("displacement", "node,ux_m,uy_m"),
    bulk=("bulk_stress", "element,sigma_xx_Pa,sigma_yy_Pa,sigma_xy_Pa,von_Mises_Pa"),
    damage=("cohesive_damage", "element,D,D_visc,fractured,separation_n_m,separation_t_m,traction_n_Pa,traction_t_Pa,delta_max_n_m,delta_max_t_m,delta_max_eff_m,accumulated_damage"),
    gp=("cohesive_gp_history", "element,gp,xi,D,D_visc,fractured,separation_n_m,separation_t_m,traction_n_Pa,traction_t_Pa,delta_max_n_m,delta_max_t_m,delta_max_eff_m,accumulated_damage,czm_model,plasticity_enabled"),
    plastic=("bulk_plastic_history", "bulk_elem_id,gp_id,kappa"),
)

mutable struct MechanicalCSV
    files::Vector{IOStream}
    next_step::Int
end

function open_mechanical_csv(case::Case)
    case.opt.czm.enabled || return nothing
    directory = case.opt.output_dir
    isempty(strip(directory)) && throw(ArgumentError("CZM requires an explicit case.opt.output_dir"))
    case.mesh["czm"] # Check actual topology before opening output files.
    mkpath(directory)
    files = IOStream[]
    try
        for (name, columns) in MECHANICAL_CSV_COLUMNS
            io = open(joinpath(directory, name * ".csv"), "w")
            push!(files, io)
            println(io, "cycle,phase,step,time_s,phase_time_s,mechanical_dt_s,", columns)
            flush(io)
        end
        return MechanicalCSV(files, 0)
    catch
        foreach(close, files)
        rethrow()
    end
end

function close_mechanical_csv(csv::Union{MechanicalCSV,Nothing})
    csv === nothing || foreach(close, csv.files)
    return nothing
end

function with_mechanical_csv(run, case::Case)
    csv = open_mechanical_csv(case)
    try
        return run(csv)
    finally
        close_mechanical_csv(csv)
    end
end

function write_mechanical_csv_row(io, prefix, values)
    print(io, prefix)
    for value in values
        value isa AbstractFloat && !isfinite(value) &&
            throw(ArgumentError("non-finite physical value in mechanical CSV row $prefix"))
        print(io, ',')
        ismissing(value) || print(io, value)
    end
    println(io)
end

function publish_mechanical_csv_step!(csv::MechanicalCSV, tables)
    # A step is complete only when its summary is visible after all field tables.
    for index in 2:length(csv.files)
        write(csv.files[index], take!(tables[index]))
        flush(csv.files[index])
    end
    write(csv.files[1], take!(tables.steps))
    flush(csv.files[1])
    csv.next_step += 1
    return nothing
end

function prepare_mechanical_csv_step(case, mech::MechState, stress;
        cycle, phase, step, time_s, phase_time_s, mechanical_dt_s, workspace, result=nothing)
    mesh = case.mesh["czm"]
    scale = case.param.scale
    (; model, iter_method, j2_plasticity) = case.opt.czm
    initial = step == 0
    isfinite(time_s) && isfinite(phase_time_s) && isfinite(mechanical_dt_s) &&
        (initial ? phase_time_s == mechanical_dt_s == 0.0 : phase_time_s > 0.0 && mechanical_dt_s > 0.0) ||
        throw(ArgumentError("invalid mechanical CSV step time or duration"))
    model in ("model1", "mix") || throw(ArgumentError("invalid CZM model for mechanical CSV"))
    if initial
        result === nothing || throw(ArgumentError("initial CSV row cannot have step solver diagnostics"))
    else
        result isa CZMResult && mech.mechanics_initialized ||
            throw(ArgumentError("positive CSV interval requires a successful mechanical step"))
        check_czm_committed_output(result, mech.damage_states)
        result.displacement == mech.u_prev || throw(ArgumentError("mechanical CSV displacement differs from accepted mechanics"))
    end
    n_nodes = size(mesh.node, 1)
    n_elements = length(mesh.cohesive_elements)
    size(mesh.bulk_element, 1) > 0 && n_elements > 0 ||
        throw(DimensionMismatch("mechanical CSV requires bulk and cohesive elements"))
    length(mech.u_prev) == 2n_nodes || throw(DimensionMismatch("mechanical CSV displacement differs from its mesh"))
    length(mech.damage_states) == n_elements || throw(DimensionMismatch("mechanical CSV damage differs from its mesh"))

    gp = mech.gp_damage_states
    response = separations = tractions = nothing
    points = ()
    if gp === nothing
        mech.mechanics_initialized && throw(ArgumentError("initialized mechanics lacks required GP history"))
    else
        order = mesh.czm_submesh.mesh_bonded.gs.order
        size(gp) == (n_elements, order) ||
            throw(DimensionMismatch("mechanical CSV GP history differs from its mesh quadrature"))
        weights, points = check_cycle_gp_history(gp, n_elements)
        if mech.mechanics_initialized
            aggregate = aggregate_gp_damage_states(gp, weights)
            all(i -> aggregate[i].D == mech.damage_states[i].D &&
                aggregate[i].D_visc == mech.damage_states[i].D_visc &&
                aggregate[i].fractured == mech.damage_states[i].fractured, eachindex(aggregate)) ||
                throw(ArgumentError("mechanical CSV GP aggregation differs from accepted element damage"))
            response, separations, tractions = capture_czm_gp_response(mesh, mech.u_prev, gp,
                case.param, workspace, model)
            check_csv_gp_response(response, separations, tractions, weights, result)
        end
    end

    plastic = j2_plasticity ? mech.plastic_states : nothing
    if j2_plasticity
        if plastic === nothing
            mech.mechanics_initialized && throw(ArgumentError("initialized J2 mechanics lacks required plastic history"))
        else
            size(plastic) == (size(mesh.bulk_element, 1), 4) ||
                throw(DimensionMismatch("mechanical CSV J2 history differs from its mesh quadrature"))
        end
    end

    tables = map(_ -> IOBuffer(), MECHANICAL_CSV_COLUMNS)
    prefix = join((cycle, phase, step, time_s, phase_time_s, mechanical_dt_s), ',')
    blank_response = (missing, missing, missing, missing)
    for i in axes(mesh.node, 1)
        write_mechanical_csv_row(tables.displacement, prefix, (i, mech.u_prev[2i-1] * scale.L, mech.u_prev[2i] * scale.L))
    end
    for (e, state) in enumerate(mech.damage_states)
        if initial
            0.0 <= state.D_visc <= state.D <= 1.0 &&
                (!state.fractured || state.D_visc == state.D == 1.0) ||
                throw(ArgumentError("invalid mechanical CSV element damage at element $e"))
        end
        fields = if result !== nothing
            (result.separation_n[e] * scale.δ_czm, result.separation_t[e] * scale.δ_czm,
                result.traction_n[e] * scale.σ_czm, result.traction_t[e] * scale.σ_czm)
        elseif response !== nothing
            δ_n, δ_t = separations[e]
            T_n, T_t = tractions[e]
            (δ_n * scale.δ_czm, δ_t * scale.δ_czm, T_n * scale.σ_czm, T_t * scale.σ_czm)
        else
            blank_response
        end
        write_mechanical_csv_row(tables.damage, prefix, (e, state.D, state.D_visc, state.fractured,
            fields..., state.δ_max_n * scale.δ_czm, state.δ_max_t * scale.δ_czm,
            state.δ_max_eff * scale.δ_czm, state.accumulated_damage))
    end
    if gp !== nothing
        for e in axes(gp, 1), g in axes(gp, 2)
            state = gp[e, g]
            fields = if response === nothing
                blank_response
            else
                (response.separation_n[e, g] * scale.δ_czm, response.separation_t[e, g] * scale.δ_czm,
                    response.traction_n[e, g] * scale.σ_czm, response.traction_t[e, g] * scale.σ_czm)
            end
            write_mechanical_csv_row(tables.gp, prefix, (e, g, points[g], state.D, state.D_visc, state.fractured,
                fields..., state.δ_max_n * scale.δ_czm, state.δ_max_t * scale.δ_czm,
                state.δ_max_eff * scale.δ_czm, state.accumulated_damage, model, j2_plasticity))
        end
    end
    if plastic !== nothing
        for e in axes(plastic, 1), g in axes(plastic, 2)
            kappa = plastic[e, g].kappa
            kappa >= 0.0 || throw(ArgumentError("invalid accepted J2 kappa at element $e point $g"))
            write_mechanical_csv_row(tables.plastic, prefix, (e, g, kappa))
        end
    end
    max_stress = missing
    if stress !== nothing
        ne = size(mesh.bulk_element, 1)
        all(a -> length(a) == ne, (stress.xx, stress.yy, stress.xy, stress.vonMises)) ||
            throw(DimensionMismatch("mechanical CSV stress differs from its bulk mesh"))
        for e in 1:ne
            write_mechanical_csv_row(tables.bulk, prefix, (e, stress.xx[e] * scale.σ_czm,
                stress.yy[e] * scale.σ_czm, stress.xy[e] * scale.σ_czm, stress.vonMises[e] * scale.σ_czm))
        end
        max_stress = maximum(stress.vonMises) * scale.σ_czm
    end
    D_max = maximum(s -> s.D, mech.damage_states)
    D_max_GP = gp === nothing ? missing : maximum(s -> s.D, gp)
    D_visc_GP_max = gp === nothing ? missing : maximum(s -> s.D_visc, gp)
    solver = result === nothing ? (missing, missing, missing) : (result.converged, result.iterations, result.residual_norm)
    write_mechanical_csv_row(tables.steps, prefix, (iter_method, model, j2_plasticity, solver...,
        mech.mechanics_initialized, D_max, D_max_GP, D_visc_GP_max, max_stress))
    return (; tables, diagnostics=(; D_max_GP, D_visc_GP_max, max_stress))
end

function check_csv_gp_response(response, separations, tractions, weights, result)
    for e in eachindex(separations)
        if result !== nothing
            separations[e] == (result.separation_n[e], result.separation_t[e]) &&
                tractions[e] == (result.traction_n[e], result.traction_t[e]) ||
                throw(ArgumentError("mechanical CSV GP response differs from accepted result at element $e"))
        end
        for (field, element) in zip(response, (separations[e]..., tractions[e]...))
            total = 0.0
            for g in eachindex(weights)
                total += weights[g] * field[e, g]
            end
            total / sum(weights) == element ||
                throw(ArgumentError("mechanical CSV GP response differs from the weighted element output at element $e"))
        end
    end
end
