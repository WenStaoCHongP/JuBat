#=
Jellyroll / PyECN comparison: 3600 s, nominal fixed 1 s, h=30 W/(m² K).
Based on testexample.jl; CZM, area loss, plasticity and geometric nonlinearity OFF.
Native BE startup is retained; integer-second CSV selects real states, without interpolation.
=#
using Printf, LinearAlgebra, SHA, TOML, CSV, DataFrames
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

const REPO = normpath(joinpath(@__DIR__, ".."))
const OUTPUT = joinpath(REPO, "output", splitext(basename(@__FILE__))[1])

function source_identity()
    paths = String["Project.toml", "Manifest.toml", "example/testexample.jl", "example/pyecn_comparison.jl"]
    for (directory, _, files) in walkdir(joinpath(REPO, "src"))
        for file in files
            endswith(file, ".jl") && push!(paths, relpath(joinpath(directory, file), REPO))
        end
    end
    return Dict(path => bytes2hex(sha256(read(joinpath(REPO, path)))) for path in paths)
end

function save_metadata(metadata)
    open(joinpath(OUTPUT, "run_metadata.toml"), "w") do io
        TOML.print(io, metadata; sorted=true)
    end
end

function main()
    mkpath(OUTPUT)
    identity = source_identity()
    metadata = Dict{String,Any}(
        "status" => "running",
        "git_head" => strip(read(`git -C $REPO rev-parse HEAD`, String)),
        "git_branch" => strip(read(`git -C $REPO branch --show-current`, String)),
        "julia_version" => string(VERSION), "julia_threads" => Threads.nthreads(),
        "blas_threads" => BLAS.get_num_threads(), "requested_end_s" => 3600.0,
        "nominal_dt_s" => 1.0, "native_startup_s" => 3.6e-5,
        "current_A" => 5.0, "h_W_m2K" => 30.0, "n_theta" => 20,
        "czm_enabled" => false, "area_loss_enabled" => false,
        "j2_plasticity" => false, "geo_nonlinear" => false,
        "mechanicalmodel" => "none", "thermalmodel" => "distributed2D",
        "cool_method" => "surface", "voltage_window_V" => [2.5, 4.2],
        "source_sha256_before" => identity,
        "temperature_definition" => "End-state FE volume integral over the jellyroll; not the lagged scalar temperature result.",
        "heat_definition" => "Q_new from native CallModel, evaluated with accepted left state; native CN uses old/new source half-sum.",
        "initial_heat" => "Native CallModel evaluates t=0 heat; initial heat values are real, not filled zeros.",
        "comparison_limits" => "PyECN shell/3D boundary, material properties, initial SOC and entropy heat are not matched by changing h alone.",
    )
    save_metadata(metadata)
    # Preserve the actual dirty working tree used by this run, not only HEAD.
    for path in keys(identity)
        destination = joinpath(OUTPUT, "source_snapshot", path)
        mkpath(dirname(destination))
        cp(joinpath(REPO, path), destination; force=true)
    end
    write(joinpath(OUTPUT, "source_worktree.patch"), read(`git -C $REPO diff HEAD -- src Project.toml Manifest.toml`, String))

    try
        param_dim = JuBat.ChooseCell("Jellyroll")
        param_dim.cell.v_l = 2.5
        param_dim.cell.v_h = 4.2
        param_dim.cell.h = 30.0

        opt = JuBat.Option()
        opt.Current = t -> 5.0
        opt.model = "SPMe"
        opt.Nn = 10; opt.Ns = 5; opt.Np = 10
        opt.Nrn = 10; opt.Nrp = 10
        opt.gsorder = 2
        opt.dimension = 1
        opt.mechanicalmodel = "none"
        opt.time = collect(0.0:1.0:3600.0)
        opt.dt = [1.0, 1.0]
        opt.dtType = "constant"
        opt.outputType = "auto"
        opt.jacobi = "update"
        opt.solveType = "Crank-Nicolson"
        opt.thermal_enabled = true
        opt.thermalmodel = "distributed2D"
        opt.thermal_dim = "2D"
        opt.cool_method = "surface"
        opt.per_element_spme = true
        opt.debug_coupling = false
        opt.czm.enabled = false
        opt.czm.area_loss_enabled = false
        opt.czm.j2_plasticity = false
        opt.czm.geo_nonlinear = false

        case = JuBat.SetCase(param_dim, opt)
        mesh_data = JuBat.jellyroll_collector_seed_mesh(case.param; nθ=20, czm_enabled=false, gsorder=2)
        case = JuBat.setup_thermal2D_mesh(case, mesh_data)
        mesh = case.mesh["thermal2D"]
        element_volumes = case.mesh["thermal2D element area"] .* case.param.scale.L^2 .* case.param_dim.cell.width
        all(isfinite, element_volumes) && all(>(0.0), element_volumes) || error("Invalid mesh volumes")
        volume = sum(element_volumes)
        metadata["thermal_elements"] = size(mesh.element, 1)
        metadata["thermal_nodes"] = mesh.nlen
        metadata["jellyroll_volume_m3"] = volume
        metadata["T_initial_K"] = case.param_dim.cell.T0
        metadata["T_ambient_K"] = case.param_dim.cell.T_amb
        save_metadata(metadata)
        @printf("COMPARISON_CONFIG end=3600s dt=1s h=30 ntheta=20 ne=%d nT=%d CZM/area/J2/geo=OFF\n", size(mesh.element, 1), mesh.nlen)
        flush(stdout)

        # Observe accepted times before conversion to seconds loses tiny alignment intervals.
        solver_times = [0.0]
        solver_dts = Union{Missing,Float64}[missing]
        function record_time(event)
            if event.kind == :accepted_commit
                push!(solver_times, event.t_end)
                push!(solver_dts, event.h_used * case.param.scale.t0)
            end
        end
        started = time_ns()
        result = JuBat.Solve(case; chemical_step_observer=record_time)
        metadata["solve_wall_s"] = (time_ns() - started) * 1e-9
        times = vec(result["time [s]"])
        temperatures = result["thermal2D temperature at nodes [K]"]
        length(solver_times) == length(times) || error("Accepted/output history length mismatch")
        all(isfinite, temperatures) && all(isfinite, times) || error("Non-finite temperature/time history")
        all(>(0.0), diff(solver_times)) || error("Non-increasing accepted solver times")
        times == solver_times .* case.param.scale.t0 || error("Accepted/output times disagree")
        Tmean = [JuBat.thermal2D_volume_average_temperature(mesh, @view temperatures[:, k]) for k in eachindex(times)]
        Qtotal = vec(result["total heat source [W]"])
        Qcheck = vec(transpose(element_volumes) * (result["heat_source_fields"] .* case.param.scale.q))
        all(isapprox.(Qtotal, Qcheck; rtol=1e-11, atol=1e-12)) || error("Total source units/integration mismatch")
        Qrev = vec(transpose(element_volumes) * (result["thermal2D Q_rev_NE [W/m3]"] + result["thermal2D Q_rev_PE [W/m3]"]))
        Qirr = Qtotal - Qrev
        all(isfinite, Qtotal) && all(isfinite, Qrev) || error("Non-finite source history")

        # The native source arrays are Q_new. Also expose what CN actually applies.
        Qapplied = Vector{Union{Missing,Float64}}(missing, length(times))
        interval_start = Vector{Union{Missing,Float64}}(missing, length(times))
        for k in 2:length(times)
            interval_start[k] = times[k-1]
            if k == 2  # Physical backward-Euler startup interval.
                Qapplied[k] = Qtotal[k]
            else
                Qapplied[k] = (Qtotal[k-1] + Qtotal[k]) / 2
            end
        end
        raw = DataFrame(
            time_s=times, heat_interval_start_s=interval_start,
            T_jellyroll_volume_avg_K=Tmean,
            Q_irreversible_W=Qirr, Q_reversible_W=Qrev, Q_total_W=Qtotal,
            q_jellyroll_volume_avg_W_m3=Qtotal ./ volume,
            Q_applied_interval_avg_W=Qapplied,
            cell_voltage_V=vec(result["cell voltage [V]"]),
            cell_current_A=vec(result["cell current [A]"]),
            solver_time_normalized=solver_times, solver_interval_dt_s=solver_dts,
        )
        CSV.write(joinpath(OUTPUT, "thermal_comparison_raw.csv"), raw)
        requested_times = Set(case.opt.time ./ case.param.scale.t0)
        integer_rows = findall(t -> t in requested_times, solver_times)
        comparison = raw[integer_rows, :]
        all(isapprox.(diff(comparison.time_s), 1.0; atol=1e-7, rtol=0)) || error("Integer output grid has missing states")
        CSV.write(joinpath(OUTPUT, "thermal_comparison.csv"), comparison)

        components = DataFrame(time_s=times)
        for component in ("rxn_NE", "rev_NE", "ohm_s_NE", "ohm_e_NE", "SP", "rxn_PE", "rev_PE", "ohm_s_PE", "ohm_e_PE", "PCC", "NCC", "EL")
            components[!, "Q_$(component)_W"] = vec(transpose(element_volumes) * result["thermal2D Q_$(component) [W/m3]"])
        end
        all(isapprox.(vec(sum(Matrix(components[:, 2:end]); dims=2)), Qtotal; rtol=1e-11, atol=1e-12)) || error("Source components do not sum to total")
        CSV.write(joinpath(OUTPUT, "heat_components_W.csv"), components)

        identity_after = source_identity()
        identity_after == identity || error("Source changed during the run; retain outputs but do not certify the run identity")
        metadata["source_sha256_after"] = identity_after
        metadata["termination_reason"] = result["termination_reason"]
        metadata["actual_end_s"] = last(times)
        metadata["raw_rows"] = nrow(raw)
        metadata["comparison_rows"] = nrow(comparison)
        metadata["roundoff_alignment_substeps"] = count(dt -> dt < 1e-9, solver_dts[2:end])
        metadata["T_final_K"] = last(Tmean)
        metadata["Q_total_final_W"] = last(Qtotal)
        metadata["voltage_final_V"] = last(raw.cell_voltage_V)
        metadata["csv_sha256"] = Dict(name => bytes2hex(sha256(read(joinpath(OUTPUT, name)))) for name in ("thermal_comparison.csv", "thermal_comparison_raw.csv", "heat_components_W.csv"))
        if isapprox(last(times), 3600.0; atol=1e-7, rtol=0)
            nrow(comparison) == 3601 || error("Missing integer-second comparison rows")
            metadata["status"] = "complete"
        else
            metadata["status"] = "terminated_early"
        end
        save_metadata(metadata)
        @printf("CSV_EXPORTED raw=%d comparison=%d end=%.9f s reason=%s\n", nrow(raw), nrow(comparison), last(times), result["termination_reason"])
        @printf("FINAL Tmean=%.9f K Qtotal=%.9f W V=%.9f V\n", last(Tmean), last(Qtotal), last(raw.cell_voltage_V))
        println("OUTPUT: ", OUTPUT)
        metadata["status"] == "complete" || error("Solver stopped before requested duration; actual data exported without padding or relaxed cutoff")
    catch err
        if metadata["status"] != "terminated_early"
            metadata["status"] = "failed"
        end
        metadata["error"] = sprint(showerror, err)
        save_metadata(metadata)
        rethrow()
    end
end

main()
