const MECHANICAL_CSV_COLUMNS = (
    steps=("mechanical_steps", "method,czm_model,plasticity_enabled,converged,iterations,residual_norm,mechanics_initialized,D_max,D_max_GP,D_visc_GP_max,bulk_element_max_von_Mises_Pa"),
    displacement=("displacement", "node,ux_m,uy_m"),
    bulk=("bulk_stress", "element,sigma_xx_Pa,sigma_yy_Pa,sigma_xy_Pa,von_Mises_Pa"),
    damage=("cohesive_damage", "element,D,D_visc,fractured,separation_n_m,separation_t_m,traction_n_Pa,traction_t_Pa,delta_max_n_m,delta_max_t_m,delta_max_eff_m,accumulated_damage"),
    gp=("cohesive_gp_history", "element,gp,xi,D,D_visc,fractured,separation_n_m,separation_t_m,traction_n_Pa,traction_t_Pa,delta_max_n_m,delta_max_t_m,delta_max_eff_m,accumulated_damage,czm_model,plasticity_enabled"),
    plastic=("bulk_plastic_history", "bulk_elem_id,gp_id,kappa"),
)

function mechanical_csv_columns(options::CzmOptions)
    columns = MECHANICAL_CSV_COLUMNS
    if !options.enabled
        return (; columns.steps, columns.displacement, columns.bulk)
    elseif options.separator_interface === :frictional
        return merge(columns, (contact=("separator_contact",
            "pair_id,gap_m,pressure_Pa,tangential_traction_Pa,tangential_displacement_m,status"),))
    end
    return columns
end

mutable struct MechanicalCSV
    files::Dict{Symbol,IOStream}
    next_step::Int
end

function open_mechanical_csv(case::Case)
    case.opt.czm.enabled || uses_bonded_mechanics(case) || return nothing
    directory = case.opt.output_dir
    isempty(strip(directory)) && throw(ArgumentError("online mechanics requires an explicit case.opt.output_dir"))
    mkpath(directory)
    files = Dict{Symbol,IOStream}()
    try
        for (key, (name, columns)) in pairs(mechanical_csv_columns(case.opt.czm))
            io = open(joinpath(directory, name * ".csv"), "w")
            files[key] = io
            println(io, "cycle,phase,step,time_s,phase_time_s,mechanical_dt_s,", columns)
            flush(io)
        end
        return MechanicalCSV(files, 0)
    catch
        foreach(close, values(files))
        rethrow()
    end
end

function close_mechanical_csv(csv::Union{MechanicalCSV,Nothing})
    csv === nothing || foreach(close, values(csv.files))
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
    foreach(values) do value
        value isa AbstractFloat && !isfinite(value) &&
            throw(ArgumentError("non-finite physical value in mechanical CSV row $prefix"))
        write(io, UInt8(','))
        ismissing(value) || print(io, value)
    end
    write(io, UInt8('\n'))
    return nothing
end

function publish_mechanical_csv_step!(csv::MechanicalCSV, tables)
    # A step is complete only when its summary is visible after all field tables.
    for field in keys(tables)
        field === :steps && continue
        write(csv.files[field], take!(tables[field]))
        flush(csv.files[field])
    end
    write(csv.files[:steps], take!(tables.steps))
    flush(csv.files[:steps])
    csv.next_step += 1
    return nothing
end

function prepare_mechanical_csv_step(case, mech::MechState, stress;
        cycle, phase, step, time_s, phase_time_s, mechanical_dt_s, workspace, result=nothing,
        requested_columns=nothing, cycle_time_s=nothing, initial=step == 0)
    mesh = case.mesh["czm"]
    scale = case.param.scale
    (; model, iter_method, j2_plasticity) = case.opt.czm
    isfinite(time_s) && isfinite(phase_time_s) && isfinite(mechanical_dt_s) &&
        (initial ? phase_time_s == mechanical_dt_s == 0.0 : phase_time_s > 0.0 && mechanical_dt_s > 0.0) ||
        throw(ArgumentError("invalid mechanical CSV step time or duration"))
    columns = requested_columns === nothing ? mechanical_csv_columns(case.opt.czm) : requested_columns
    tables = map(_ -> IOBuffer(), columns)
    times = cycle_time_s === nothing ? (phase_time_s,) : (phase_time_s, cycle_time_s)
    prefix = join((cycle, phase, step, time_s, times..., mechanical_dt_s), ',')
    if !case.opt.czm.enabled
        if initial
            result === nothing || throw(ArgumentError("initial CSV row cannot have step solver diagnostics"))
        else
            mech.mechanics_initialized || throw(ArgumentError(
                "positive CSV interval requires a successful bonded mechanical step"))
            if stress !== nothing
                stress.u == mech.u_prev || throw(ArgumentError(
                    "mechanical CSV displacement differs from accepted mechanics"))
            elseif hasproperty(tables, :steps) || hasproperty(tables, :bulk)
                throw(ArgumentError("bonded stress is required for the requested mechanical tables"))
            end
        end
        sigma_vm_max_Pa = missing
        if mech.mechanics_initialized
            if hasproperty(tables, :displacement)
                write_mechanical_displacement_rows!(tables.displacement, prefix, mech.u_prev, mesh, scale)
            end
            if hasproperty(tables, :bulk)
                sigma_vm_max_Pa = write_mechanical_bulk_rows!(tables.bulk, prefix, stress, mesh, scale)
            elseif hasproperty(tables, :steps)
                sigma_vm_max_Pa = maximum(stress.sigma_vm) * scale.σ_czm
            end
        end
        if hasproperty(tables, :steps)
            solver = initial ? (missing, missing, missing) : (true, 1, stress.residual_norm)
            write_mechanical_csv_row(tables.steps, prefix, ("bonded", missing, false, solver...,
                mech.mechanics_initialized, missing, missing, missing, sigma_vm_max_Pa))
        end
        return (; tables, diagnostics=(D_max_GP=missing, D_visc_GP_max=missing, sigma_vm_max_Pa=sigma_vm_max_Pa))
    end

    model in ("model1", "mix") || throw(ArgumentError("invalid CZM model for mechanical CSV"))
    if initial
        result === nothing || throw(ArgumentError("initial CSV row cannot have step solver diagnostics"))
    else
        result isa CZMResult && mech.mechanics_initialized ||
            throw(ArgumentError("positive CSV interval requires a successful mechanical step"))
        check_czm_committed_output(result, mech.damage_states)
        result.displacement == mech.u_prev || throw(ArgumentError("mechanical CSV displacement differs from accepted mechanics"))
    end
    n_elements = length(mesh.cohesive_elements)
    size(mesh.bulk_element, 1) > 0 && n_elements > 0 ||
        throw(DimensionMismatch("mechanical CSV requires bulk and cohesive elements"))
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
        if mech.mechanics_initialized &&
                (hasproperty(tables, :gp) || (result === nothing && hasproperty(tables, :damage)))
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

    blank_response = (missing, missing, missing, missing)
    available = requested_columns === nothing || mech.mechanics_initialized
    if available && hasproperty(tables, :displacement)
        write_mechanical_displacement_rows!(tables.displacement, prefix, mech.u_prev, mesh, scale)
    end
    damage = available && hasproperty(tables, :damage) ? mech.damage_states : ()
    for (e, state) in enumerate(damage)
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
    if available && hasproperty(tables, :gp) && gp !== nothing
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
    if available && hasproperty(tables, :plastic) && plastic !== nothing
        for e in axes(plastic, 1), g in axes(plastic, 2)
            kappa = plastic[e, g].kappa
            kappa >= 0.0 || throw(ArgumentError("invalid accepted J2 kappa at element $e point $g"))
            write_mechanical_csv_row(tables.plastic, prefix, (e, g, kappa))
        end
    end
    if hasproperty(tables, :contact) && mech.mechanics_initialized
        contact = mech.separator_contact
        contact === nothing && throw(ArgumentError("initialized mechanics lacks separator contact history"))
        length(contact) == length(mesh.contact_pairs) || throw(DimensionMismatch(
            "mechanical CSV contact history differs from its mesh pairs"))
        for (i, state) in enumerate(contact)
            write_mechanical_csv_row(tables.contact, prefix, (i, state.gap * scale.L,
                state.pressure * scale.σ_czm, state.tangential_traction * scale.σ_czm,
                state.tangential_displacement * scale.L, state.status))
        end
    end
    sigma_vm_max_Pa = missing
    if stress !== nothing && (requested_columns === nothing || hasproperty(stress, :sigma_vm))
        if hasproperty(tables, :bulk)
            sigma_vm_max_Pa = write_mechanical_bulk_rows!(tables.bulk, prefix, stress, mesh, scale)
        elseif hasproperty(tables, :steps)
            sigma_vm_max_Pa = maximum(stress.sigma_vm) * scale.σ_czm
        end
    elseif mech.mechanics_initialized && requested_columns !== nothing && hasproperty(tables, :bulk)
        throw(ArgumentError("bulk stress is required for the requested stress table"))
    end
    D_max_GP = D_visc_GP_max = missing
    if hasproperty(tables, :steps)
        D_max = maximum(s -> s.D, mech.damage_states)
        D_max_GP = gp === nothing ? missing : maximum(s -> s.D, gp)
        D_visc_GP_max = gp === nothing ? missing : maximum(s -> s.D_visc, gp)
        solver = result === nothing ? (missing, missing, missing) : (result.converged, result.iterations, result.residual_norm)
        write_mechanical_csv_row(tables.steps, prefix, (iter_method, model, j2_plasticity, solver...,
            mech.mechanics_initialized, D_max, D_max_GP, D_visc_GP_max, sigma_vm_max_Pa))
    end
    return (; tables, diagnostics=(; D_max_GP, D_visc_GP_max, sigma_vm_max_Pa))
end

function write_mechanical_displacement_rows!(io, prefix, u, mesh, scale)
    length(u) == 2size(mesh.node, 1) || throw(DimensionMismatch(
        "mechanical CSV displacement differs from its mesh"))
    for i in axes(mesh.node, 1)
        write_mechanical_csv_row(io, prefix, (i, u[2i-1] * scale.L, u[2i] * scale.L))
    end
    return nothing
end

function write_mechanical_bulk_rows!(io, prefix, stress, mesh, scale)
    ne = size(mesh.bulk_element, 1)
    all(a -> length(a) == ne, (stress.sigma_xx, stress.sigma_yy, stress.sigma_xy, stress.sigma_vm)) ||
        throw(DimensionMismatch("mechanical CSV stress differs from its bulk mesh"))
    for e in 1:ne
        write_mechanical_csv_row(io, prefix, (e, stress.sigma_xx[e] * scale.σ_czm,
            stress.sigma_yy[e] * scale.σ_czm, stress.sigma_xy[e] * scale.σ_czm, stress.sigma_vm[e] * scale.σ_czm))
    end
    return maximum(stress.sigma_vm) * scale.σ_czm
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

const COLLECTOR_HOOP_CSV_COLUMNS = "thermal_element,turn,PCC_element,PCC_position_pct,PCC_hoop_MPa,NCC_element,NCC_position_pct,NCC_hoop_MPa"

function collector_hoop_layout(case::Case)
    mesh = case.mesh["czm"]
    submesh = mesh.czm_submesh
    n_segments = size(case.mesh["thermal2D"].element, 1)
    pcc = collector_hoop_geometry(mesh, :PCC, n_segments, case.param.scale.L)
    ncc = collector_hoop_geometry(mesh, :NCC, n_segments, case.param.scale.L)
    turns = submesh.winding_turn[pcc.elements]
    turns == submesh.winding_turn[ncc.elements] ||
        throw(ArgumentError("PCC and NCC must have matching winding turns"))
    return (; pcc, ncc, turns)
end

function write_collector_hoop_rows!(io, prefix, stress, layout, scale)
    (; pcc, ncc, turns) = layout
    compact = !hasproperty(stress, :sigma_vm)
    n_segments = length(turns)
    for k in eachindex(turns)
        p = compact ? k : pcc.elements[k]
        n = compact ? n_segments + k : ncc.elements[k]
        write_mechanical_csv_row(io, prefix, (k, turns[k],
            pcc.elements[k], pcc.position_pct[k], collector_hoop_mpa(stress, pcc, k, p, scale.σ_czm),
            ncc.elements[k], ncc.position_pct[k], collector_hoop_mpa(stress, ncc, k, n, scale.σ_czm)))
    end
    return nothing
end

function collector_hoop_geometry(mesh::CohesiveMesh, material::Symbol, n_segments::Int, length_scale)
    submesh = mesh.czm_submesh
    thermal_elem_map = submesh.thermal_elem_map
    elements = sort!(findall(==(material), submesh.material_type); by=i -> thermal_elem_map[i])
    length(elements) == n_segments && all(thermal_elem_map[e] == k for (k, e) in enumerate(elements)) ||
        throw(ArgumentError("expected one $material element per thermal segment"))

    lengths = Vector{Float64}(undef, n_segments)
    azimuth_x = similar(lengths)
    azimuth_y = similar(lengths)
    node = mesh.node
    for (k, e) in enumerate(elements)
        n1, n2, n3, n4 = view(mesh.bulk_element, e, :)
        x_start = (node[n1, 1] * length_scale + node[n2, 1] * length_scale) / 2
        y_start = (node[n1, 2] * length_scale + node[n2, 2] * length_scale) / 2
        x_end = (node[n3, 1] * length_scale + node[n4, 1] * length_scale) / 2
        y_end = (node[n3, 2] * length_scale + node[n4, 2] * length_scale) / 2
        lengths[k] = hypot(x_end - x_start, y_end - y_start)
        xc, yc = (x_start + x_end) / 2, (y_start + y_end) / 2
        radius = hypot(xc, yc)
        azimuth_x[k], azimuth_y[k] = -yc / radius, xc / radius
    end
    position_pct = (cumsum(lengths) .- lengths ./ 2) ./ sum(lengths) .* 100
    return (; elements, position_pct, azimuth_x, azimuth_y)
end

function collector_hoop_mpa(stress, foil, k, e, sigma_scale)
    ex, ey = foil.azimuth_x[k], foil.azimuth_y[k]
    sigma_xx_Pa, sigma_xy_Pa, sigma_yy_Pa =
        stress.sigma_xx[e] * sigma_scale, stress.sigma_xy[e] * sigma_scale, stress.sigma_yy[e] * sigma_scale
    return (ex^2 * sigma_xx_Pa + 2 * ex * ey * sigma_xy_Pa + ey^2 * sigma_yy_Pa) / 1e6
end


const RESULT_STEP_COLUMNS = "cycle,phase,step,time_s,phase_time_s,cycle_time_s"
const RESULT_SNAPSHOT_COLUMNS = "cycle,requested_phase,requested_time_s,status,actual_phase,step,time_s,phase_time_s,cycle_time_s,path"
const RESULT_PHASE_COLUMNS = "cycle_idx,phase,t_start_s,t_end_s,duration_s,V_start_V,V_end_V,V_start_valid,V_end_valid,capacity_Ah,terminated_by,T_max_K,T_mean_end_K,D_max,D_mean,dD_max"
const RESULT_CYCLE_COLUMNS = "cycle_idx,capacity_charge_Ah,capacity_discharge_Ah,coulombic_efficiency_pct,D_max,D_mean,n_fractured,T_max_K,soh_fraction"
const SelectedTime = Union{Float64,Symbol}

mutable struct ResultsSession
    mode::Symbol
    directory::String
    mechanical_csv::Union{Nothing,MechanicalCSV}
    collector::Union{Nothing,NamedTuple}
    collector_elements::Union{Nothing,Vector{Int}}
    tab_calibration::Union{Nothing,NamedTuple}
    mechanical_columns::NamedTuple
    select_all_cycles::Bool
    summarize::Bool
    files::Dict{Symbol,IOStream}
    cycle_files::Dict{Symbol,IOStream}
    fields::Tuple{Vararg{Symbol}}
    cycles::Union{Nothing,Set{Int}}
    requests::Dict{Tuple{Int,Symbol},Vector{SelectedTime}}
    cycle::Int
    phase::Symbol
    cycle_origin_s::Float64
    phase_origin_s::Float64
    step_base::Int
    last_step::Int
    previous::Union{Nothing,NamedTuple}
    cycle_boundary::Union{Nothing,NamedTuple}
    last_snapshot::Union{Nothing,Tuple{Int,Symbol,Int}}
    whole_cycle::Bool
    cycle_start_written::Bool
end

function available_result_fields(case)
    opt = case.opt
    distributed = opt.thermalmodel == "distributed2D" && opt.per_element_spme
    names = (:voltage, :temperature, :current_density)
    if distributed
        names = (names..., :heat_sources, :electrochemistry)
        opt.cool_method == "tab" && opt.thermal_enabled && (names = (names..., :tab_heat_current))
    end
    if opt.czm.enabled || uses_bonded_mechanics(case)
        names = (names..., :mechanical_steps, :displacement)
        has_macro_stress_output(case) && (names = (names..., :bulk_stress, :collector_hoop))
        if opt.czm.enabled
            names = (names..., :cohesive_damage, :cohesive_gp_history)
            opt.czm.j2_plasticity && (names = (names..., :bulk_plastic_history))
            opt.czm.separator_interface === :frictional && (names = (names..., :separator_contact))
        end
    end
    return names
end

function selected_result_options(case)
    opt = case.opt
    available = available_result_fields(case)
    fields = opt.output_fields === nothing ? available : unique(opt.output_fields)
    bad = setdiff(fields, available)
    isempty(bad) || throw(ArgumentError("CSV output fields unavailable for the configured model: $(join(bad, ", "))"))
    isempty(fields) && throw(ArgumentError("output_fields must contain at least one field"))
    max_cycle = opt.cycle === nothing ? 1 : opt.cycle.n_cycles
    cycles = opt.output_cycles === nothing ? nothing : Set(opt.output_cycles)
    if cycles !== nothing
        all(c -> 1 <= c <= max_cycle, cycles) ||
            throw(ArgumentError("output_cycles must be within 1:$max_cycle"))
    end
    requests = Dict{Tuple{Int,Symbol},Vector{SelectedTime}}()
    if opt.output_snapshots !== nothing
        for snapshot in opt.output_snapshots
            all(k -> haskey(snapshot, k), (:cycle, :phase, :times)) ||
                throw(ArgumentError("each output snapshot needs cycle, phase and times"))
            (; cycle, phase, times) = snapshot
            cycle isa Integer && 1 <= cycle <= max_cycle ||
                throw(ArgumentError("snapshot cycle must be within 1:$max_cycle"))
            phase in (:discharge, :charge, :rest1, :rest2, :single, :cycle) ||
                throw(ArgumentError("invalid output snapshot phase $phase"))
            times = times isa Union{Tuple,AbstractVector} ? times : (times,)
            isempty(times) && throw(ArgumentError("snapshot times cannot be empty"))
            requested = get!(() -> SelectedTime[], requests, (cycle, phase))
            for t in times
                value = if t === :end
                    :end
                elseif t isa Real && !(t isa Bool) && isfinite(Float64(t)) && t >= 0
                    iszero(t) ? 0.0 : Float64(t)
                else
                    throw(ArgumentError("snapshot times must be nonnegative seconds or phase :end"))
                end
                value in requested || push!(requested, value)
            end
        end
    end
    return Tuple(fields), cycles, requests
end

function with_results(run, case::Case; output=:full)
    opt = case.opt
    selected = opt.output_fields !== nothing || opt.output_cycles !== nothing || opt.output_snapshots !== nothing
    output === :collector_hoop && selected &&
        throw(ArgumentError("collector hoop shortcut cannot be combined with selected CSV options"))
    mode = output === :collector_hoop ? :collector_hoop : selected ? :selected : :legacy
    fields, cycles, requests = if selected
        selected_result_options(case)
    else
        (), nothing, Dict{Tuple{Int,Symbol},Vector{SelectedTime}}()
    end
    collector = (output === :collector_hoop || :collector_hoop in fields) ? collector_hoop_layout(case) : nothing
    compact = collector !== nothing && !any(f -> f in fields, (:bulk_stress, :mechanical_steps))
    collector_elements = compact ? vcat(collector.pcc.elements, collector.ncc.elements) : nothing
    directory = opt.output_dir
    if mode !== :legacy
        isempty(strip(directory)) && throw(ArgumentError("selected CSV output requires case.opt.output_dir"))
        mkpath(directory)
    end
    legacy = mode === :legacy ? open_mechanical_csv(case) : nothing
    calibration = :tab_heat_current in fields ? tab_result_calibration(case) : nothing
    select_all_cycles = opt.output_cycles === nothing && opt.output_snapshots === nothing
    mech_columns = mechanical_csv_columns(opt.czm)
    mech_fields = filter(k -> Symbol(mech_columns[k][1]) in fields, keys(mech_columns))
    selected_columns = NamedTuple{mech_fields}(map(k -> mech_columns[k], mech_fields))
    summarize = opt.cycle !== nothing
    session = ResultsSession(mode, directory, legacy, collector, collector_elements, calibration, selected_columns,
        select_all_cycles, summarize, Dict{Symbol,IOStream}(), Dict{Symbol,IOStream}(), fields, cycles, requests,
        0, :single, 0.0, 0.0, 0, 0, nothing, nothing, nothing, false, false)
    try
        if mode === :collector_hoop
            return mktemp(directory) do temporary_path, io
                session.files[:collector_hoop] = io
                println(io, "step,time_s,", COLLECTOR_HOOP_CSV_COLUMNS)
                result = run(session)
                result.n_steps > 0 || throw(ArgumentError("no positive-duration accepted steps for collector hoop output"))
                close(io)
                Base.Filesystem.rename(temporary_path, joinpath(directory, "collector_hoop.csv"))
                result
            end
        end

        if selected
            isempty(requests) || result_csv_stream!(session.files, directory, :snapshot_selection, RESULT_SNAPSHOT_COLUMNS)
            write_result_space_indexes(case, joinpath(directory, "mesh"), fields; calibration)
        end
        result = run(session)
        for ((cycle, phase), times) in sort!(collect(requests); by=first)
            report_missed_snapshots!(session, cycle, phase, times, "cycle_not_run")
        end
        return result
    finally
        close_mechanical_csv(legacy)
        foreach(close, values(session.cycle_files))
        foreach(close, values(session.files))
    end
end

function result_csv_stream!(files, directory, name, columns)
    return get!(files, name) do
        io = open(joinpath(directory, string(name) * ".csv"), "w")
        println(io, columns)
        io
    end
end

function results_assembly_fields(session)
    if session.mode === :selected && (session.whole_cycle ||
            haskey(session.requests, (session.cycle, session.phase)) ||
            haskey(session.requests, (session.cycle, :cycle)))
        return session.fields
    end
    return ()
end

results_need_bulk_stress(session) = session.mode === :legacy ||
    :bulk_stress in session.fields || :mechanical_steps in session.fields

function begin_results_phase!(session, cycle::Int, phase::Symbol, phase_origin_s, cycle_origin_s)
    session.mode === :selected || return nothing
    if session.cycle !== cycle
        session.cycle = cycle
        session.cycle_origin_s = cycle_origin_s
        session.whole_cycle = session.select_all_cycles || (session.cycles !== nothing && cycle in session.cycles)
        session.previous = nothing
        session.cycle_boundary = nothing
        session.cycle_start_written = false
    end
    session.phase = phase
    session.phase_origin_s = phase_origin_s
    session.step_base = session.last_step
    return nothing
end

function results_step_needed(session, step, phase_time_s;
        next_dt_s=Inf, initial=false, terminal=false, cycle_terminal=false)
    session.mode === :legacy && return false
    session.mode === :collector_hoop && return !initial
    session.last_step = session.step_base + step
    session.whole_cycle && (!initial || !session.cycle_start_written) && return true
    cycle_time_s = (session.phase_origin_s - session.cycle_origin_s) + phase_time_s
    for (phase, actual_s) in ((session.phase, phase_time_s), (:cycle, cycle_time_s))
        times = get(session.requests, (session.cycle, phase), ())
        for request in times
            if request === :end
                (phase === :cycle ? cycle_terminal : terminal) && return true
            # If the next accepted interval cannot reach the target's reflection
            # across this step, the next endpoint is closer than this step.
            elseif request <= actual_s + next_dt_s / 2 + 4eps(max(abs(actual_s), request, 1.0))
                return true
            end
        end
    end
    return false
end

function prepare_results_step(session, case, step, time_s, phase_time_s, state, assembly, stress;
        mechanical_dt_s, workspace, result=nothing, initial=false, terminal=false,
        cycle_terminal=false, next_dt_s=Inf)
    if session.mode === :collector_hoop
        bytes = IOBuffer()
        write_collector_hoop_rows!(bytes, join((step, time_s), ','), stress, session.collector, case.param.scale)
        return (; bytes)
    end

    cycle_time_s = (session.phase_origin_s - session.cycle_origin_s) + phase_time_s
    whole_cycle_row = session.whole_cycle && (!initial || !session.cycle_start_written)
    sample = (; cycle=session.cycle, phase=session.phase, step=session.last_step, time_s, phase_time_s,
        cycle_time_s, mechanical_dt_s, state, assembly, stress, workspace, result, initial, next_dt_s,
        whole_cycle_row)
    resolutions = NamedTuple[]
    snapshots = NamedTuple[]
    whole = whole_cycle_row ? prepare_selected_result_tables(session, case, sample) : nothing

    for phase in (session.phase, :cycle)
        previous = phase === :cycle && session.cycle_boundary !== nothing ? session.cycle_boundary : session.previous
        key = (session.cycle, phase)
        times = get(session.requests, key, ())
        for requested in times
            actual_time = phase === :cycle ? sample.cycle_time_s : sample.phase_time_s
            tolerance = 4eps(max(abs(actual_time), requested === :end ? 0.0 : requested, 1.0))
            reached = requested === :end ? (phase === :cycle ? cycle_terminal : terminal) :
                requested <= actual_time + tolerance
            reached || continue
            winner = sample
            if requested !== :end && requested != actual_time &&
                    previous !== nothing && (phase === :cycle || previous.phase === phase)
                previous_time = phase === :cycle ? previous.cycle_time_s : previous.phase_time_s
                if abs(requested - previous_time) <= abs(actual_time - requested) + tolerance
                    winner = previous
                end
            end
            id = (winner.cycle, winner.phase, winner.step)
            covered = winner.whole_cycle_row
            cycle_dir = @sprintf("cycle_%04d", winner.cycle)
            path = covered ? cycle_dir : joinpath(cycle_dir, "$(winner.phase)_$(winner.phase_time_s)s")
            status = covered ? "covered_by_cycle" : "written"
            if !covered && id != session.last_snapshot && !any(x -> x.id == id, snapshots)
                tables = prepare_selected_result_tables(session, case, winner)
                if any(table -> position(table[3]) > 0, tables)
                    push!(snapshots, (; id, path, tables))
                else
                    status = winner.initial && winner.state.mech !== nothing &&
                        !winner.state.mech.mechanics_initialized ? "mechanics_uninitialized" : "no_field_data"
                    path = missing
                end
            elseif covered && winner.initial && winner.state.mech !== nothing &&
                    !winner.state.mech.mechanics_initialized &&
                    all(f -> f in (:collector_hoop, :displacement, :bulk_stress, :cohesive_damage,
                        :cohesive_gp_history, :bulk_plastic_history, :separator_contact), session.fields)
                status = "mechanics_uninitialized"
                path = missing
            end
            push!(resolutions, (; key, requested, winner, path, status))
        end
    end
    return (; sample, whole, snapshots, resolutions)
end

function publish_results_step!(session, prepared)
    if session.mode === :collector_hoop
        write(session.files[:collector_hoop], take!(prepared.bytes))
        return nothing
    end

    (; sample, whole, snapshots, resolutions) = prepared
    if whole !== nothing
        directory = session.summarize || !session.select_all_cycles ?
            joinpath(session.directory, @sprintf("cycle_%04d", sample.cycle)) : session.directory
        mkpath(directory)
        publish_selected_result_tables!(session.cycle_files, directory, whole)
        session.cycle_start_written = true
    end
    # A previous and a current endpoint can both be selected by the same interval.
    sort!(snapshots; by=x -> x.id[3])
    for (; id, path, tables) in snapshots
        directory = joinpath(session.directory, path)
        mkpath(directory)
        files = Dict{Symbol,IOStream}()
        try
            publish_selected_result_tables!(files, directory, tables)
        finally
            foreach(close, values(files))
        end
        session.last_snapshot = id
    end
    for (; key, requested, winner, path, status) in resolutions
        io = session.files[:snapshot_selection]
        relative_path = ismissing(path) ? missing : replace(path, Char(92) => '/')
        write_result_csv(io, ((key..., requested, status, winner.phase, winner.step, winner.time_s,
            winner.phase_time_s, winner.cycle_time_s, relative_path),))
        flush(io)
        times = session.requests[key]
        deleteat!(times, findfirst(==(requested), times))
        isempty(times) && delete!(session.requests, key)
    end
    phase_pending = get(session.requests, (sample.cycle, sample.phase), ())
    cycle_pending = get(session.requests, (sample.cycle, :cycle), ())
    near(requests, t) = any(r -> r isa Float64 && t < r <= t + sample.next_dt_s / 2 +
        4eps(max(abs(t), r, 1.0)), requests)
    near_phase = near(phase_pending, sample.phase_time_s)
    near_cycle = near(cycle_pending, sample.cycle_time_s)
    prior_boundary = session.cycle_boundary === nothing ? session.previous : session.cycle_boundary
    # A phase origin and the preceding endpoint share state and time, but
    # their instantaneous assemblies differ. Keep the earlier view only
    # while a cycle-clock request can still select that boundary.
    session.cycle_boundary = if sample.initial && near_cycle && prior_boundary !== nothing &&
            prior_boundary.time_s == sample.time_s
        prior_boundary
    else
        nothing
    end
    session.previous = near_phase || near_cycle ? sample : nothing
    return nothing
end

function report_missed_snapshots!(session, cycle, phase, times, status)
    isempty(times) && return nothing
    io = session.files[:snapshot_selection]
    write_result_csv(io, ((cycle, phase, time, status, ntuple(_ -> missing, 6)...) for time in times))
    flush(io)
    return nothing
end

function end_results_phase!(session, summary)
    session.mode === :selected || return nothing
    if session.summarize && summary !== nothing
        io = result_csv_stream!(session.files, session.directory, :phase_summary, RESULT_PHASE_COLUMNS)
        write_result_csv(io, (phase_result_values(summary),))
        flush(io)
    end
    key = (session.cycle, session.phase)
    report_missed_snapshots!(session, key..., pop!(session.requests, key, ()), "phase_ended_before_request")
    return nothing
end

function end_results_cycle!(session, summary)
    session.mode === :selected || return nothing
    if session.summarize && summary !== nothing
        io = result_csv_stream!(session.files, session.directory, :cycle_summary, RESULT_CYCLE_COLUMNS)
        write_result_csv(io, (cycle_result_values(summary),))
        flush(io)
    end
    cycle = session.cycle
    for key in filter(k -> k[1] == cycle, collect(keys(session.requests)))
        status = key[2] === :cycle ? "cycle_ended_before_request" : "phase_not_run"
        report_missed_snapshots!(session, key..., pop!(session.requests, key), status)
    end
    foreach(close, values(session.cycle_files))
    empty!(session.cycle_files)
    session.previous = nothing
    session.cycle_boundary = nothing
    return nothing
end


const SELECTED_HEAT_COMPONENTS = ("rxn_ne", "rev_ne", "ohm_s_ne", "ohm_e_ne", "ohm_e_sp",
    "rxn_pe", "rev_pe", "ohm_s_pe", "ohm_e_pe", "pcc", "ncc", "contact", "conc_el", "mix_ne", "mix_pe")

function prepare_selected_result_tables(session, case, sample)
    (; cycle, phase, step, time_s, phase_time_s, cycle_time_s, mechanical_dt_s, state, assembly,
        stress, workspace, result, initial) = sample
    prefix = join((cycle, phase, step, time_s, phase_time_s, cycle_time_s), ',')
    scale = case.param.scale
    opt = case.opt
    distributed = opt.thermalmodel == "distributed2D" && opt.per_element_spme
    tables = Tuple{Symbol,String,IOBuffer}[]
    for field in session.fields
        any(column -> Symbol(column[1]) === field, session.mechanical_columns) && continue
        io = IOBuffer()
        columns = if field === :voltage
            valid = require_terminal_voltage(case, assembly)
            V_cell_V = valid ? assembly["cell voltage"] * scale.phi : missing
            I_app_A = assembly["cell current"] * case.param_dim.cell.I1C
            write_mechanical_csv_row(io, prefix, (V_cell_V, valid, I_app_A))
            "assembled_voltage_V,assembled_voltage_valid,current_A"
        elseif field === :temperature
            if distributed
                for (node, T) in enumerate(get_thermal_dofs(state.y, case))
                    write_mechanical_csv_row(io, prefix, (node, T * scale.T_ref))
                end
            else
                T = opt.thermalmodel == "lumped" ? only(state.y[case.index["temperature"]]) :
                    first(assembly["temperature"])
                write_mechanical_csv_row(io, prefix, (missing, T * scale.T_ref))
            end
            "node,T_K"
        elseif field === :current_density
            for electrode in ("negative", "positive")
                j = assembly[electrode * " electrode interfacial current density"]
                for (i, j_e) in enumerate(j)
                    element = distributed ? i : missing
                    write_mechanical_csv_row(io, prefix, (electrode, element, i, j_e * scale.j))
                end
            end
            "electrode,thermal_element,electrode_index,interfacial_current_density_A_m2"
        elseif field === :heat_sources
            components = opt.foil_collection_enabled ? (SELECTED_HEAT_COMPONENTS..., "foil_collection") : SELECTED_HEAT_COMPONENTS
            q = map(k -> assembly["thermal2D q_" * k], components)
            for e in axes(case.mesh["thermal2D"].element, 1)
                write_mechanical_csv_row(io, prefix, (e, map(v -> v[e] * scale.q, q)...))
            end
            "thermal_element," * join(("q_$(k)_W_m3" for k in components), ',')
        elseif field === :electrochemistry
            # 电流、归一化表面浓度和体平均化学计量比来自本次装配。
            I_branch = assembly["thermal2D element branch current"]
            csn_surf = assembly["negative particle surface lithium concentration"]
            csp_surf = assembly["positive particle surface lithium concentration"]
            theta_n_vol = assembly["thermal2D element theta_n_vol"]
            theta_p_vol = assembly["thermal2D element theta_p_vol"]
            soc_n = assembly["thermal2D element soc_n"]
            soc_p = assembly["thermal2D element soc_p"]
            for e in eachindex(I_branch)
                write_mechanical_csv_row(io, prefix, (e, I_branch[e] * scale.I_typ,
                    csn_surf[e], csp_surf[e], theta_n_vol[e], theta_p_vol[e], soc_n[e], soc_p[e]))
            end
            "thermal_element,branch_current_A,theta_n_surface,theta_p_surface,theta_n_volume_mean,theta_p_volume_mean,SOC_n,SOC_p"
        elseif field === :tab_heat_current
            # 温度来自接受态，电流沿用本次装配。
            T_nodes_K = get_thermal_dofs(state.y, case) .* scale.T_ref
            I_app_A = assembly["cell current"] * case.param_dim.cell.I1C
            tab = tab_result_rows(case, T_nodes_K, I_app_A, assembly; calibration=session.tab_calibration)
            for row in tab.rows
                write_mechanical_csv_row(io, prefix, row)
            end
            "polarity,tab,weld_current_A,joule_heat_W,cooling_W"
        elseif field === :collector_hoop
            if stress !== nothing
                write_collector_hoop_rows!(io, prefix, stress, session.collector, scale)
            end
            COLLECTOR_HOOP_CSV_COLUMNS
        else
            continue
        end
        push!(tables, (field, RESULT_STEP_COLUMNS * "," * columns, io))
    end
    columns = session.mechanical_columns
    if !isempty(columns)
        prepared = prepare_mechanical_csv_step(case, state.mech, stress;
            cycle, phase, step, time_s, phase_time_s, mechanical_dt_s, workspace, result,
            requested_columns=columns, cycle_time_s, initial)
        # The step table is the completion marker for the field rows.
        for k in keys(columns)
            k === :steps && continue
            name, header = columns[k]
            push!(tables, (Symbol(name), RESULT_STEP_COLUMNS * ",mechanical_dt_s," * header, prepared.tables[k]))
        end
        if hasproperty(columns, :steps)
            name, header = columns.steps
            push!(tables, (Symbol(name), RESULT_STEP_COLUMNS * ",mechanical_dt_s," * header, prepared.tables.steps))
        end
    end
    return tables
end

function publish_selected_result_tables!(files, directory, tables)
    for (name, columns, bytes) in tables
        io = result_csv_stream!(files, directory, name, columns)
        write(io, take!(bytes))
        flush(io)
    end
    return nothing
end

function write_result_space_indexes(case, directory, fields; legacy_tab=false, calibration=nothing)
    scale = case.param.scale
    tables = Tuple{String,String,Any}[]
    thermal_fields = (:temperature, :current_density, :heat_sources, :electrochemistry, :tab_heat_current)
    if haskey(case.mesh, "thermal2D") && (legacy_tab || any(f -> f in fields, thermal_fields))
        thermal = case.mesh["thermal2D"]
        push!(tables, ("thermal_nodes", "node,x_m,y_m",
            ((i, x * scale.L, y * scale.L) for (i, (x, y)) in enumerate(eachrow(thermal.node)))))
        push!(tables, ("thermal_elements", "element,n1,n2,n3,n4",
            ((i, conn...) for (i, conn) in enumerate(eachrow(thermal.element)))))
    end
    if legacy_tab || :electrochemistry in fields
        ne, pe = case.param_dim.NE, case.param_dim.PE
        pushfirst!(tables, ("soc_mapping", "electrode,theta_at_SOC_0,theta_at_SOC_1",
            (("negative", ne.theta_0, ne.theta_100), ("positive", pe.theta_0, pe.theta_100))))
    end
    mechanics = legacy_tab ? case.opt.czm.enabled :
        any(f -> f in fields, (:displacement, :bulk_stress, :cohesive_damage,
            :cohesive_gp_history, :bulk_plastic_history, :separator_contact))
    if mechanics
        mesh = case.mesh["czm"]
        submesh = mesh.czm_submesh
        push!(tables, ("mechanical_nodes", "node,x_m,y_m",
            ((i, x * scale.L, y * scale.L) for (i, (x, y)) in enumerate(eachrow(mesh.node)))))
        push!(tables, ("bulk_elements", "element,thermal_element,turn,material,n1,n2,n3,n4",
            ((i, submesh.thermal_elem_map[i], submesh.winding_turn[i], submesh.material_type[i], conn...)
                for (i, conn) in enumerate(eachrow(mesh.bulk_element)))))
        if case.opt.czm.enabled && (legacy_tab || any(f -> f in fields, (:cohesive_damage, :cohesive_gp_history)))
            push!(tables, ("cohesive_elements", "element,interface,inner_bulk,outer_bulk,bottom_n1,bottom_n2,top_n1,top_n2,length_m",
                ((i, e.interface_type, e.host_inner_elem, e.host_outer_elem, e.nodes_bottom...,
                  e.nodes_top..., e.length * scale.L) for (i, e) in enumerate(mesh.cohesive_elements))))
        end
        if :separator_contact in fields
            push!(tables, ("separator_contact_pairs",
                "pair_id,inner_node,outer_node,interface_type,interturn,normal_x,normal_y,tangent_x,tangent_y,weight_m",
                ((i, pair.inner, pair.outer, pair.interface_type, pair.interturn, pair.normal..., pair.tangent...,
                    pair.weight * scale.L) for (i, pair) in enumerate(mesh.contact_pairs))))
        end
    end
    if calibration !== nothing
        rows = ((polarity, i, node, share)
            for (polarity, groups, shares) in
                (("positive", calibration.positive, calibration.shares_positive),
                 ("negative", calibration.negative, calibration.shares_negative))
            for (i, (group, weights)) in enumerate(zip(groups, shares))
            for (node, share) in zip(group, weights))
        push!(tables, ("tab_nodes", "polarity,tab,node,cooling_share", rows))
    end
    isempty(tables) || mkpath(directory)
    for (name, header, rows) in tables
        open(joinpath(directory, name * ".csv"), "w") do io
            println(io, header)
            write_result_csv(io, rows)
        end
    end
    return nothing
end



function tab_result_calibration(case)
    thermal = case.mesh["thermal2D"]
    seed = case.mesh["thermal2D seed theta"]
    positive, negative = jellyroll_tab_node_groups(thermal, case.param, seed)
    shares = tab_cooling_group_shares(thermal, [positive; negative])
    return (; positive, negative, shares_positive=shares[1:length(positive)],
        shares_negative=shares[length(positive)+1:end])
end

function tab_result_rows(case, T_nodes_K, I_app_A, assembly; calibration, assembly_prefix="")
    ptab = case.param_dim.tab
    ear_hA = ptab.h * ptab.area
    T_amb_K = case.param_dim.cell.T_amb
    rows = Tuple{String,Int,Float64,Float64,Float64}[]
    P_tabs_W = P_tabs_cooling_W = 0.0
    for (polarity, conductivity, expected_sign, groups, shares) in
        (("positive", ptab.sig_pos, 1, calibration.positive, calibration.shares_positive),
         ("negative", ptab.sig_neg, -1, calibration.negative, calibration.shares_negative))
        I_weld_A = if case.opt.foil_collection_enabled
            assembly[assembly_prefix * "thermal2D " * polarity * " tab currents"] .* case.param.scale.I_typ
        else
            isempty(groups) && continue
            # This boundary distributes each polarity's total current equally across its tabs.
            fill(expected_sign * I_app_A / length(groups), length(groups))
        end
        length(I_weld_A) == length(groups) || error("weld and thermal group counts differ")
        isempty(groups) && continue
        isapprox(sum(I_weld_A), expected_sign * I_app_A; atol=1e-7, rtol=1e-7) ||
            error("weld current does not close on the $polarity foil")
        R_tab_Ohm = ptab.length / (conductivity * ptab.width * ptab.thickness)
        P_tab_W = R_tab_Ohm .* abs2.(I_weld_A)
        P_tab_cooling_W = [ear_hA * sum((w * (T_nodes_K[n] - T_amb_K) for (n, w) in zip(g, weights)); init=0.0)
            for (g, weights) in zip(groups, shares)]
        P_tabs_W += sum(P_tab_W)
        P_tabs_cooling_W += sum(P_tab_cooling_W)
        for i in eachindex(I_weld_A)
            push!(rows, (polarity, i, I_weld_A[i], P_tab_W[i], P_tab_cooling_W[i]))
        end
    end
    return (; rows, P_tabs_W, P_tabs_cooling_W)
end

function phase_result_values(summary)
    (; cycle, phase, t_start_s, t_end_s, duration_s, V_start_V, V_end_V, capacity_Ah,
        T_max_K, T_mean_end_K, D_max, D_mean, delta_D_max, terminated_by) = summary
    return (cycle, phase, t_start_s, t_end_s, duration_s, V_start_V, V_end_V,
        isfinite(V_start_V), isfinite(V_end_V), capacity_Ah, terminated_by, T_max_K,
        T_mean_end_K, D_max, D_mean, delta_D_max)
end

function cycle_result_values(summary)
    (; cycle, capacity_charge_Ah, capacity_discharge_Ah, coulombic_efficiency_percent, D_max,
        D_mean, n_fractured, T_max_K, soh) = summary
    return (cycle, capacity_charge_Ah, capacity_discharge_Ah, coulombic_efficiency_percent,
        D_max, D_mean, n_fractured, T_max_K, soh)
end

function write_cycle_summary_csv(directory, result)
    open(joinpath(directory, "cycle_summary.csv"), "w") do io
        println(io, RESULT_CYCLE_COLUMNS)
        write_result_csv(io, ((result.cycle_idx[i], result.capacity_charge[i], result.capacity_discharge[i],
            result.coulombic_efficiency[i], result.D_max[i], result.D_mean[i], result.n_fractured[i],
            result.T_max[i], result.soh[i]) for i in eachindex(result.cycle_idx)))
    end
    open(joinpath(directory, "phase_summary.csv"), "w") do io
        println(io, RESULT_PHASE_COLUMNS)
        for cr in result.cycle_results
            phases = filter(x -> !isnothing(x[2]), [(:discharge, cr.discharge), (:rest1, cr.rest1),
                (:charge, cr.charge), (:rest2, cr.rest2)])
            sort!(phases; by=x -> x[2].t_start)
            write_result_csv(io, (phase_result_values(phase_csv_summary(cr.cycle_idx, phase, ph))
                for (phase, ph) in phases))
        end
    end
    return nothing
end

# Each field table is keyed by step. The scalar history is flushed last and acts
# as the list of complete steps if the writer itself is interrupted.
function with_tab_results_csv(run, case::Case, directory::AbstractString; charge=false)
    case.opt.cool_method == "tab" || error("Tab diagnostics require tab cooling")
    mkpath(directory)
    thermal = case.mesh["thermal2D"]
    scale = case.param.scale
    write_result_space_indexes(case, directory, (); legacy_tab=true)
    history_name = charge ? "charge_history" : "discharge_history"
    capacity_name = charge ? "charge_Ah" : "capacity_Ah"
    surface_columns = charge ? ",theta_n_surface_min,theta_n_surface_max,theta_p_surface_min,theta_p_surface_max" : ""
    headers = (
        history=(history_name, "step,time_s,dt_s,current_A,accepted_terminal_voltage_V,$capacity_name,T_mean_K,T_std_K,T_node_max_K,hotspot_node,foil_heat_W,tab_heat_W,tab_cooling_W,mechanics_initialized,D_max,D_max_GP,D_visc_GP_max,damaged_PCC_elements,damaged_NCC_elements,fractured_elements,branch_current_min_A,branch_current_max_A,SOC_n_min,SOC_n_max,SOC_p_min,SOC_p_max,bulk_element_max_von_Mises_Pa$surface_columns,assembled_voltage_V,collector_dissipated_energy_J,contact_dissipated_energy_J,T_node_min_K"),
        temperature=("temperature", "step,time_s,node,T_K"),
        elements=("electrochemistry", "step,time_s,thermal_element,T_mean_K,branch_current_A,negative_equipotential_return_current_A,theta_n_surface,theta_p_surface,theta_n_volume_mean,theta_p_volume_mean,SOC_n,SOC_p,foil_heat_W_m3,mix_heat_n_W_m3,mix_heat_p_W_m3,contact_heat_W_m3,transferred_charge_C,collector_dissipated_energy_J,contact_dissipated_energy_J"),
        tabs=("tab_heat_current", "step,time_s,polarity,tab,weld_current_A,joule_heat_W,cooling_W"),
    )
    streams = map(_ -> IOBuffer(), headers)
    files = IOStream[]
    try
        for (name, header) in headers
            io = open(joinpath(directory, name * ".csv"), "w")
            push!(files, io)
            println(io, header)
        end
        gp_nodes = thermal.element[thermal.gs.ele, :]
        weights = thermal.gs.weight .* thermal.gs.detJ
        areas = case.mesh["thermal2D element area"]
        volumes = areas .* (scale.L^2 * case.param_dim.cell.width)
        if case.opt.czm.enabled
            cohesive = case.mesh["czm"].cohesive_elements
            pcc = findall(e -> e.interface_type === :PE_PCC, cohesive)
            ncc = findall(e -> e.interface_type === :NE_NCC, cohesive)
        end
        calibration = tab_result_calibration(case)
        equipotential_return = case.opt.foil_collection_negative_return === :equipotential
        step = 0
        previous_time_s = 0.0
        function observe(active_case, state, assembly; initial=false)
            active_case === case || error("CSV observer received a different case")
            time_s = state.t_global
            dt_s = initial ? 0.0 : time_s - previous_time_s
            initial || dt_s > 0 || error("CSV observer received a non-increasing time")
            # 电流与热源取实际装配，节点温度和表面浓度取接受态。
            I_app_A = assembly["assembled cell current"] * case.param_dim.cell.I1C
            Q_branch_C = vec(assembly["thermal2D transferred charge"]) .* (scale.I_typ * scale.t0)
            E_collector_J = vec(assembly["thermal2D collector dissipated energy"]) .* (scale.P_ref * scale.t0)
            E_contact_J = vec(assembly["thermal2D contact dissipated energy"]) .* (scale.P_ref * scale.t0)
            capacity_Ah = (charge ? -sum(Q_branch_C) : sum(Q_branch_C)) / 3600
            T_nodes_K = vec(assembly["thermal2D temperature at nodes"]) .* scale.T_ref
            T_gs_K = vec(sum(thermal.gs.Ni .* T_nodes_K[gp_nodes]; dims=2))
            T_mean_K = sum(weights .* T_gs_K) / sum(weights)
            T_std_K = sqrt(sum(weights .* abs2.(T_gs_K .- T_mean_K)) / sum(weights))
            T_node_max_K, hotspot = findmax(T_nodes_K)
            T_element_K = zeros(length(areas))
            for q in eachindex(weights)
                T_element_K[thermal.gs.ele[q]] += weights[q] * T_gs_K[q]
            end
            T_element_K ./= areas
            I_branch_A = vec(assembly["assembled thermal2D element branch current"]) .* scale.I_typ
            isapprox(sum(I_branch_A), I_app_A; atol=1e-7, rtol=1e-7) || error("branch currents do not close")
            chemical_block = case.index["SPMe chemical block length"]
            surface_n = case.index["negative particle surface lithium concentration"]
            surface_p = case.index["positive particle surface lithium concentration"]
            csn_surf = @view state.y[surface_n:chemical_block:(length(areas)-1)*chemical_block+surface_n]
            csp_surf = @view state.y[surface_p:chemical_block:(length(areas)-1)*chemical_block+surface_p]
            theta_n_vol = assembly["thermal2D element theta_n_vol"]
            theta_p_vol = assembly["thermal2D element theta_p_vol"]
            soc_n = assembly["thermal2D element soc_n"]
            soc_p = assembly["thermal2D element soc_p"]
            q_foil_W_m3 = if case.opt.foil_collection_enabled
                vec(assembly["assembled thermal2D q_foil_collection"]) .* scale.q
            else
                zeros(length(areas))
            end
            q_mix_n_W_m3 = vec(assembly["assembled thermal2D q_mix_ne"]) .* scale.q
            q_mix_p_W_m3 = vec(assembly["assembled thermal2D q_mix_pe"]) .* scale.q
            q_contact_W_m3 = vec(assembly["assembled thermal2D q_contact"]) .* scale.q
            all(isfinite, q_foil_W_m3) && all(isfinite, T_nodes_K) || error("invalid thermal output")
            write_result_csv(streams.temperature, ((step, time_s, i, T) for (i, T) in enumerate(T_nodes_K)))
            write_result_csv(streams.elements, ((step, time_s, i, T_element_K[i], I_branch_A[i],
                equipotential_return ? -I_branch_A[i] : missing, csn_surf[i], csp_surf[i],
                theta_n_vol[i], theta_p_vol[i], soc_n[i], soc_p[i], q_foil_W_m3[i], q_mix_n_W_m3[i], q_mix_p_W_m3[i], q_contact_W_m3[i],
                Q_branch_C[i], E_collector_J[i], E_contact_J[i]) for i in eachindex(areas)))
            tabs = tab_result_rows(case, T_nodes_K, I_app_A, assembly; calibration, assembly_prefix="assembled ")
            P_tabs_W, P_tabs_cooling_W = tabs.P_tabs_W, tabs.P_tabs_cooling_W
            write_result_csv(streams.tabs, ((step, time_s, row...) for row in tabs.rows))
            D_max_GP = D_visc_GP_max = sigma_vm_max_Pa = missing
            if state.mech !== nothing
                if state.mech.gp_damage_states !== nothing
                    D_max_GP = assembly["czm D_max_GP"]
                    D_visc_GP_max = assembly["czm D_visc_GP_max"]
                end
                (; j2_plasticity, geo_nonlinear, winding_prestress) = case.opt.czm
                if state.mech.mechanics_initialized && (j2_plasticity || !(geo_nonlinear || winding_prestress))
                    sigma_vm_max_Pa = assembly["czm bulk_max_von_Mises [Pa]"]
                end
            end
            mechanical = if state.mech === nothing
                ntuple(_ -> missing, 7)
            else
                states = state.mech.damage_states
                (state.mech.mechanics_initialized, maximum(d -> d.D, states),
                    D_max_GP, D_visc_GP_max,
                    count(i -> states[i].D > 0, pcc), count(i -> states[i].D > 0, ncc),
                    count(d -> d.fractured, states))
            end
            surface = charge ? (extrema(csn_surf)..., extrema(csp_surf)...) : ()
            V_cell_V = assembly["cell voltage"] * scale.phi
            write_result_csv(streams.history, ((step, time_s, dt_s, I_app_A, V_cell_V,
                capacity_Ah, T_mean_K, T_std_K, T_node_max_K, hotspot,
                sum(q_foil_W_m3 .* volumes), P_tabs_W, P_tabs_cooling_W,
                mechanical..., extrema(I_branch_A)..., extrema(soc_n)..., extrema(soc_p)..., sigma_vm_max_Pa, surface...,
                assembly["assembled cell voltage"] * scale.phi, sum(E_collector_J), sum(E_contact_J), minimum(T_nodes_K)),))
            for i in vcat(2:length(files), 1)
                write(files[i], take!(streams[i]))
                flush(files[i])
            end
            step += 1
            previous_time_s = time_s
            return nothing
        end
        return run(observe)
    finally
        foreach(close, files)
    end
end

function write_result_csv(io::IO, rows)
    for row in rows
        join(io, (ismissing(x) ? "" : x for x in row), ',')
        println(io)
    end
end
