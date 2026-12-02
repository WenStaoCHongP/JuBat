# Join field rows to the final, flushed record for each complete mechanical step.
function completed_mechanical_steps(directory)
    path = joinpath(directory, "mechanical_steps.csv")
    lines = readlines(path; keep=true)
    isempty(lines) && error("Missing mechanical step header in $path")
    endswith(last(lines), '\n') || pop!(lines)
    rows = collect(JuBat.CSV.File(IOBuffer(join(lines)); strict=true))
    [row.step for row in rows] == 0:length(rows)-1 || error("Invalid mechanical step sequence in $path")
    return rows
end

function completed_mechanical_rows(directory, file, steps; fields)
    path = joinpath(directory, file)
    types = Dict(:cycle => Int, :phase => String, :step => Int, fields...)
    rows = JuBat.CSV.Rows(path; select=collect(keys(types)), types, silencewarnings=true)
    complete = Iterators.takewhile(row -> !ismissing(row.step) && row.step < length(steps), rows)
    return (begin
        row.step >= 0 || error("Negative step in $path")
        step = steps[row.step + 1]
        isequal((row.cycle, row.phase), (step.cycle, step.phase)) || error("Invalid step key in $path for step $(row.step)")
        all(key -> begin
            value = getproperty(row, key)
            !ismissing(value) && (!(value isa Real) || isfinite(value))
        end, first.(fields)) || error("Invalid field in $path for step $(row.step)")
        row
    end for row in complete)
end

function write_cohesive_element_map(case, outdir)
    mesh = case.mesh["czm"]
    scale = case.param.scale
    open(joinpath(outdir,"element_map.csv"),"w") do io
        println(io,"elem_id,interface,x_m,y_m")
        for (j,elem) in enumerate(mesh.cohesive_elements)
            ns = vcat(elem.nodes_bottom,elem.nodes_top)
            x = sum(mesh.node[ns,1]) / length(ns) * scale.L
            y = sum(mesh.node[ns,2]) / length(ns) * scale.L
            println(io,"$j,$(string(elem.interface_type)),$x,$y")
        end
    end
end

function cycling_csv_phases(result)
    Dict((cr.cycle_idx, name) => ph for cr in result.cycle_results
        for (name, ph) in (("discharge", cr.discharge), ("rest1", cr.rest1),
                           ("charge", cr.charge), ("rest2", cr.rest2)) if ph !== nothing)
end

function cycling_csv_times(phase, ncols)
    local_time = vec(phase.solve_result["time [s]"])
    length(local_time) == ncols || throw(DimensionMismatch("CSV field columns differ from recorded times"))
    all(isfinite, local_time) && issorted(local_time) || error("invalid recorded CSV times")
    return phase.t_start .+ local_time
end
