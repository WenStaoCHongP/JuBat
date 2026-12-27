# Run out of process with Julia 1.11.2, -t1 --startup-file=no and --project=<JuBat>.
# Set OPENBLAS_NUM_THREADS=1 and GKSwstype=100 before launching Julia.
# The profiling methods exist only in this Julia process and invoke the original methods.
const SCRIPT_START_NS = time_ns()
Base.cumulative_compile_timing(true)
using LinearAlgebra, SparseArrays, TOML
include(joinpath(@__DIR__, "czm_tab_discharge_n20.jl"))

const ROOT = dirname(@__DIR__)
const SECONDS = 60.0
const DT = 8.0
const N_THETA = 80
const PARAMETER_SET = "Jellyroll_pyecn"

mutable struct Meter
    calls::Int
    wall_ns::UInt64
    allocated_bytes::Int
    gc_ns::Int
end
Meter() = Meter(0, 0, 0, 0)

const PARENT = (
    electrothermal_assembly=:solve,
    electrothermal_initial_BE=:solve,
    electrothermal_endpoint=:solve,
    mechanics=:solve,
    mechanics_assembly=:mechanics,
    cohesive_assembly=:mechanics_assembly,
    separator_assembly=:mechanics_assembly,
    mechanics_linear_solve=:mechanics,
    mechanics_equilibration_and_LU=:mechanics_linear_solve,
    stress_recovery=:solve,
    csv_mesh_indexes=:solve,
    csv_prepare=:solve,
    csv_publish=:solve,
)
const METERS = map(_ -> Meter(), PARENT)
const ENDPOINT_V = Ref{Float64}(NaN)
const ENDPOINT_I = Ref{Float64}(NaN)

function measure(f, meter::Meter)
    before = Base.gc_num()
    started = time_ns()
    try
        return f()
    finally
        wall_ns = time_ns() - started
        gc = Base.GC_Diff(Base.gc_num(), before)
        meter.calls += 1
        meter.wall_ns += wall_ns
        meter.allocated_bytes += gc.allocd
        meter.gc_ns += gc.total_time
    end
end

# Narrow one argument of each existing method. invoke selects the production
# definition even when the profile specialization is the normal dispatch winner.
function JuBat.assemble_phase(case::JuBat.Case, y, t, mech, charge, stage; kwargs...)
    return measure(METERS.electrothermal_assembly) do
        invoke(JuBat.assemble_phase, NTuple{6,Any}, case, y, t, mech, charge, stage; kwargs...)
    end
end

function JuBat.initial_be_state(y::Vector{Float64}, y_phi, M, K, F, dt)
    return measure(METERS.electrothermal_initial_BE) do
        invoke(JuBat.initial_be_state, NTuple{6,Any}, y, y_phi, M, K, F, dt)
    end
end

function JuBat.sample_multispme_endpoint(case::JuBat.Case, y, t, mech)
    vars = measure(METERS.electrothermal_endpoint) do
        invoke(JuBat.sample_multispme_endpoint, NTuple{4,Any}, case, y, t, mech)
    end
    ENDPOINT_V[] = case.param.scale.phi * vars["cell voltage"]
    ENDPOINT_I[] = JuBat.GetCellCurrent(case, vars)
    return vars
end

function JuBat.update_czm_damage!(case::JuBat.Case, mech::JuBat.MechState, y; kwargs...)
    return measure(METERS.mechanics) do
        invoke(JuBat.update_czm_damage!, Tuple{Any,JuBat.MechState,Any}, case, mech, y; kwargs...)
    end
end

function JuBat.assemble_czm_solver_system!(mesh::JuBat.CohesiveMesh, u::Vector{Float64}, param::JuBat.Params; kwargs...)
    return measure(METERS.mechanics_assembly) do
        invoke(JuBat.assemble_czm_solver_system!, Tuple{JuBat.CohesiveMesh,Any,JuBat.Params}, mesh, u, param; kwargs...)
    end
end

function JuBat.assemble_czm_system(mesh::JuBat.CohesiveMesh, u::Vector{Float64}, param::JuBat.Params; kwargs...)
    return measure(METERS.cohesive_assembly) do
        invoke(JuBat.assemble_czm_system, Tuple{JuBat.CohesiveMesh,Any,JuBat.Params}, mesh, u, param; kwargs...)
    end
end

function JuBat.assemble_separator_contact!(force, mesh::JuBat.CohesiveMesh, u::Vector{Float64}, contact::JuBat.SeparatorContactTrial; kwargs...)
    return measure(METERS.separator_assembly) do
        invoke(JuBat.assemble_separator_contact!, Tuple{Any,JuBat.CohesiveMesh,Any,JuBat.SeparatorContactTrial},
            force, mesh, u, contact; kwargs...)
    end
end

function JuBat.czm_linear_solve(K::SparseMatrixCSC{Float64,Int}, R, d::JuBat.MechanicalBCDOFs; kwargs...)
    return measure(METERS.mechanics_linear_solve) do
        invoke(JuBat.czm_linear_solve, Tuple{Any,Any,JuBat.MechanicalBCDOFs}, K, R, d; kwargs...)
    end
end

function JuBat.EquilibratedCZMFactor(K::SparseMatrixCSC{Float64,Int})
    return measure(METERS.mechanics_equilibration_and_LU) do
        invoke(JuBat.EquilibratedCZMFactor, Tuple{Any}, K)
    end
end

function JuBat.compute_macro_stress(mesh::JuBat.CohesiveMesh, param, mech::JuBat.MechState; kwargs...)
    return measure(METERS.stress_recovery) do
        invoke(JuBat.compute_macro_stress, Tuple{Any,Any,JuBat.MechState}, mesh, param, mech; kwargs...)
    end
end

function JuBat.write_result_space_indexes(case::JuBat.Case, directory, fields; kwargs...)
    return measure(METERS.csv_mesh_indexes) do
        invoke(JuBat.write_result_space_indexes, NTuple{3,Any}, case, directory, fields; kwargs...)
    end
end

function JuBat.prepare_results_step(session::JuBat.ResultsSession, case, step, t, phase_t, state, assembly, stress; kwargs...)
    return measure(METERS.csv_prepare) do
        invoke(JuBat.prepare_results_step, NTuple{8,Any}, session, case, step, t, phase_t, state, assembly, stress; kwargs...)
    end
end

function JuBat.publish_results_step!(session::JuBat.ResultsSession, prepared)
    result = measure(METERS.csv_publish) do
        invoke(JuBat.publish_results_step!, Tuple{Any,Any}, session, prepared)
    end
    record_accepted_step!(ACTIVE[], prepared.sample)
    return result
end

# Windows PROCESS_MEMORY_COUNTERS_EX. The two initial DWORDs share one
# machine word on this x64 measurement platform.
function process_memory()
    counters = Ref{NTuple{10,Csize_t}}()
    handle = ccall((:GetCurrentProcess, "kernel32"), Ptr{Cvoid}, ())
    ok = ccall((:K32GetProcessMemoryInfo, "kernel32"), Cint,
        (Ptr{Cvoid}, Ref{NTuple{10,Csize_t}}, UInt32), handle, counters, sizeof(NTuple{10,Csize_t}))
    iszero(ok) && error("K32GetProcessMemoryInfo failed")
    values = counters[]
    return (working_set_bytes=Int(values[3]), peak_working_set_bytes=Int(values[2]),
        private_commit_bytes=Int(values[10]), peak_private_commit_bytes=Int(values[9]))
end

stats_now() = (ns=time_ns(), gc=Base.gc_num(), compile_ns=first(Base.cumulative_compile_time_ns()))
function stats_delta(stop, start)
    gc = Base.GC_Diff(stop.gc, start.gc)
    return (wall_s=(stop.ns - start.ns) * 1e-9, allocated_bytes=gc.allocd, gc_s=gc.total_time * 1e-9,
        compile_s=(stop.compile_ns - start.compile_ns) * 1e-9)
end

meter_values(m) = (m.calls, m.wall_ns, m.allocated_bytes, m.gc_ns)

mutable struct Recorder
    steps::IOStream
    modules::IOStream
    case::JuBat.Case
    previous::typeof(stats_now())
    previous_modules::typeof(map(meter_values, METERS))
    last_t::Float64
    last_V::Float64
    last_I::Float64
    T_peak::Float64
    charge_Ah::Float64
    steps_accepted::Int
end
const ACTIVE = Ref{Recorder}()

write_row(io, row) = JuBat.write_result_csv(io, (row,))

function record_accepted_step!(rec, sample)
    stopped = stats_now()
    mem = process_memory()
    now_modules = map(meter_values, METERS)
    case = rec.case
    result = sample.result
    if sample.initial
        ENDPOINT_V[] = case.param.scale.phi * sample.assembly["cell voltage"]
        ENDPOINT_I[] = JuBat.GetCellCurrent(case, sample.assembly)
    end
    interval = stats_delta(stopped, rec.previous)
    T = JuBat.get_thermal_dofs(sample.state.y, case)
    T_max = maximum(T) * case.param.scale.T_ref
    D_max = maximum(s -> s.D, sample.state.mech.damage_states)
    accepted_voltage = ENDPOINT_V[]
    accepted_current = ENDPOINT_I[]
    isfinite(accepted_voltage) && isapprox(accepted_current, 10.0; rtol=1e-10) ||
        error("Unexpected accepted discharge endpoint: $accepted_voltage V, $accepted_current A")
    if !sample.initial
        result.converged && sample.state.mech.mechanics_initialized || error("Unconverged published mechanical state")
        rec.charge_Ah += JuBat.current_throughput_Ah(rec.last_I, accepted_current, sample.mechanical_dt_s)
    end
    rec.last_t = sample.time_s
    rec.last_V = accepted_voltage
    rec.last_I = accepted_current
    rec.T_peak = max(T_max, rec.T_peak)
    rec.steps_accepted = sample.step
    solver = sample.initial ? (missing, missing, missing) : (result.converged, result.iterations, result.residual_norm)
    write_row(rec.steps, (sample.step, sample.time_s, sample.mechanical_dt_s, interval..., solver...,
        accepted_voltage, accepted_current, T_max, D_max, rec.charge_Ah, mem...))
    for name in keys(PARENT)
        calls, ns, bytes, gc_ns = now_modules[name] .- rec.previous_modules[name]
        write_row(rec.modules, (sample.step, sample.time_s, name, PARENT[name], calls, ns * 1e-9, bytes, gc_ns * 1e-9))
    end
    flush(rec.steps)
    flush(rec.modules)
    @printf("PROFILE step=%d t=%.6f s dt=%.6f s wall=%.2f s V=%.6f T_peak_step=%.4f K iterations=%s\n",
        sample.step, sample.time_s, sample.mechanical_dt_s, interval.wall_s, accepted_voltage, T_max, string(solver[2]))
    flush(stdout)
    rec.previous = stats_now()
    rec.previous_modules = now_modules
    return nothing
end

function discharge_case(outdir)
    param = JuBat.ChooseCell(PARAMETER_SET)
    initial_soc, initial_ocv = tab_discharge_initial_soc(param, 4.2)
    layout = only(select_tab_discharge_layouts(:case1, ["middle"]))
    seed = JuBat.jellyroll_collector_seed_mesh(JuBat.NormaliseParam(param); nθ=N_THETA, gsorder=2, czm_enabled=true)
    scale_tab_interfaces!(param, 1.0)
    function configure_czm!(options)
        options.plane_assumption = :plane_strain
        options.separator_interface = :frictional
        options.friction_mu = 0.1
        options.iter_method = "gp_ptc"
        options.max_iter = 1000
    end
    phase_times = (discharge=SECONDS, rest1=0.0, charge=0.0, rest2=0.0)
    dt_range = [DT, DT]
    (; case) = build_tab_halfcycle_case(1, layout, param, seed, outdir;
        n_theta=N_THETA, phase_times, initial_soc, dt_range,
        mixing_heat=true, contact_resistance=true, parameter_set=PARAMETER_SET,
        casedir=joinpath(outdir, "case1"), configure_czm!)
    case.opt.Current = _ -> 2 * case.param_dim.cell.I1C
    case.opt.time = [0.0 SECONDS]
    case.opt.dt = dt_range
    case.opt.output_cycles = [1]
    o, p = case.opt, case.param_dim
    z = o.czm
    thermal, mech = case.mesh["thermal2D"], case.mesh["czm"]
    (o.Current(0.0), p.cell.v_l, p.cell.v_h, length(mech.contact_pairs)) == (10.0, 2.5, 4.2, 6652) ||
        error("The discharge preset no longer matches the reference current, voltage window or mesh")
    o.cycle === nothing && o.charge_protocol === nothing || error("This script requires a standalone discharge")
    fields, _, _ = JuBat.selected_result_options(case)
    config = (; parameter_set=PARAMETER_SET, layout=layout.name, initial_soc, initial_ocv_V=initial_ocv,
        initial_cs_n_mol_m3=p.NE.cs0, initial_cs_p_mol_m3=p.PE.cs0, T0_K=p.cell.T0, T_amb_K=p.cell.T_amb,
        n_theta=N_THETA, gauss_order=o.gsorder, current_A=o.Current(0.0), cutoff_V=p.cell.v_l,
        target_time_s=SECONDS, dt_min_s=o.dt[1], dt_max_s=o.dt[2], dt_type=o.dtType, integration=o.solveType,
        electrochemistry=o.model, per_element_spme=o.per_element_spme, thermal=o.thermalmodel, mixing_heat=o.mix,
        cooling=o.cool_method, positive_anchor_over_pi=only(p.tab.theta_pos) / π, tab_width_m=p.tab.width,
        tab_length_m=p.tab.length, tab_h_W_m2K=p.tab.h, foil_collection=o.foil_collection_enabled,
        foil_negative_return=string(o.foil_collection_negative_return), czm_model=z.model,
        contact_resistance=z.contact_resistance_enabled, czm_method=z.iter_method,
        plane_assumption=string(z.plane_assumption), separator_interface=string(z.separator_interface),
        friction_mu=z.friction_mu, czm_tolerance=z.tol, czm_max_iter=z.max_iter, czm_viscous_tau_s=z.viscous_tau,
        j2_plasticity=z.j2_plasticity, geo_nonlinear=z.geo_nonlinear, winding_prestress=z.winding_prestress,
        fix_inner=z.fix_inner, outer_bc=string(z.outer_bc), start_bc=string(z.start_bc), end_bc=string(z.end_bc),
        thermal_nodes=size(thermal.node, 1), thermal_elements=size(thermal.element, 1),
        mechanical_nodes=size(mech.node, 1), bulk_elements=size(mech.bulk_element, 1),
        cohesive_elements=length(mech.cohesive_elements), separator_pairs=length(mech.contact_pairs),
        selected_output_fields=string.(collect(fields)), retain_history=false)
    return case, config
end

function write_run_identity(outdir)
    git(args...) = readchomp(`git -C $ROOT --no-optional-locks $args`)
    head = git("rev-parse", "HEAD")
    branch = git("branch", "--show-current")
    status = git("status", "--porcelain=v1", "--", "src", "example", "Project.toml", "Manifest.toml")
    solve_file, _ = Base.functionloc(JuBat.Solve, Tuple{JuBat.Case})
    realpath(String(solve_file)) == realpath(joinpath(ROOT, "src", "Solve.jl")) || error("JuBat loaded from another checkout")
    open(joinpath(outdir, "source_identity.txt"), "w") do io
        println(io, "source_root=", ROOT, "\nbranch=", branch, "\nHEAD=", head)
        println(io, "Julia=", VERSION, "\nJulia_threads=", Threads.nthreads(), "\nBLAS_threads=", BLAS.get_num_threads())
        println(io, "start_utc=", Dates.now(Dates.UTC), "\ncommand (PowerShell):")
        println(io, raw"$env:OPENBLAS_NUM_THREADS = '1'", '\n', raw"$env:GKSwstype = '100'")
        println(io, "& '", joinpath(Sys.BINDIR, Base.julia_exename()), "' '--project=$ROOT' -t1 --startup-file=no '$(@__FILE__)'")
        println(io, "git_status:\n", status, "\nSHA256:")
        files = ["Project.toml", "Manifest.toml", relpath(@__FILE__, ROOT)]
        for file in ("czm_tab_discharge_n20", "czm_tab_halfcycle_common", "czm_tab_study_n20",
                "czm_tab_discharge_csv", "czm_cycling_n20", "cycling_csv_time", "tab_count_layouts", "tab_thermal_config")
            push!(files, "example/$file.jl")
        end
        for (dir, _, names) in walkdir(joinpath(ROOT, "src")), name in names
            endswith(name, ".jl") && push!(files, relpath(joinpath(dir, name), ROOT))
        end
        for path in sort!(files)
            println(io, bytes2hex(open(sha256, joinpath(ROOT, path))), ' ', replace(path, '\\' => '/'))
        end
    end
end

function main()
    isempty(ARGS) || error("Usage: julia --project=<JuBat> -t1 --startup-file=no example/profile_discharge_60s.jl")
    Sys.iswindows() && Sys.WORD_SIZE == 64 || error("Process-memory counters require x64 Windows")
    VERSION == v"1.11.2" && Threads.nthreads() == 1 && BLAS.get_num_threads() == 1 ||
        error("Use Julia 1.11.2 with -t1 and OPENBLAS_NUM_THREADS=1")
    run_id = Dates.format(Dates.now(Dates.UTC), "yyyymmddTHHMMSS_sss") * "Z_$(getpid())"
    outdir = joinpath(ROOT, "output", "profile_discharge_60s", run_id)
    mkpath(outdir)
    println("PROFILE output=", outdir)
    flush(stdout)
    write_run_identity(outdir)
    open(joinpath(outdir, "process_stages.csv"), "w") do stages
        println(stages, "stage,script_wall_s,working_set_bytes,peak_working_set_bytes,private_commit_bytes,peak_private_commit_bytes")
        log_stage(stage) = (write_row(stages, (stage, (time_ns() - SCRIPT_START_NS) * 1e-9, process_memory()...)); flush(stages))
        log_stage("source_loaded")
        setup_start = stats_now()
        case, config = discharge_case(outdir)
        setup_stats = stats_delta(stats_now(), setup_start)
        log_stage("case_ready")
        open(joinpath(outdir, "run_config.toml"), "w") do io
            TOML.print(io, Dict(pairs(config)); sorted=true)
        end
        variables = Dict{String,Any}()
        open(joinpath(outdir, "step_timing.csv"), "w") do steps
            println(steps, "step,time_s,dt_s,wall_s,allocated_bytes,gc_s,compile_s,converged,czm_iterations,czm_residual,accepted_voltage_V,accepted_current_A,T_node_max_K,D_max,charge_Ah,working_set_bytes,peak_working_set_bytes,private_commit_bytes,peak_private_commit_bytes")
            open(joinpath(outdir, "module_timing.csv"), "w") do modules
                println(modules, "step,time_s,section,parent,calls,wall_s,allocated_bytes,gc_s")
                rec = Recorder(steps, modules, case, stats_now(), map(meter_values, METERS), 0.0, NaN, NaN, -Inf, 0.0, 0)
                ACTIVE[] = rec
                verdict = "failed"
                solve_start = stats_now()
                rec.previous = solve_start
                solve_stop = solve_start
                try
                    result = try
                        JuBat.Solve(case; phase_type=JuBat.PHASE_DISCHARGE, variables, retain_history=false)
                    finally
                        solve_stop = stats_now()
                    end
                    verdict = result["termination_reason"]
                    (verdict == "time_limit" && rec.last_t ≈ SECONDS || verdict == "phase_target_low") &&
                        rec.steps_accepted > 0 ||
                        error("Standalone discharge ended at $(rec.last_t) s ($verdict)")
                    isapprox(rec.last_V, result["accepted end voltage [V]"]; atol=1e-10, rtol=0) ||
                        error("Final profiling voltage disagrees with Solve's accepted voltage")
                    variables["accepted"].t_global == rec.last_t || error("Published and returned final time differ")
                    open(joinpath(outdir, "native_timings.csv"), "w") do io
                        println(io, "section,value")
                        for key in sort!(collect(keys(result)))
                            startswith(key, "timing ") && write_row(io, (key, result[key]))
                        end
                    end
                catch err
                    open(joinpath(outdir, "solver_failure.txt"), "w") do io
                        println(io, "last_published_time_s=", rec.last_t)
                        showerror(io, err, catch_backtrace())
                        println(io)
                    end
                    rethrow()
                finally
                    solve_stats = stats_delta(solve_stop, solve_start)
                    log_stage("solve_exit")
                    open(joinpath(outdir, "module_totals.csv"), "w") do io
                        println(io, "section,parent,calls,wall_s,allocated_bytes,gc_s")
                        for name in keys(PARENT)
                            calls, ns, bytes, gc_ns = meter_values(METERS[name])
                            write_row(io, (name, PARENT[name], calls, ns * 1e-9, bytes, gc_ns * 1e-9))
                        end
                    end
                    open(joinpath(outdir, "summary.toml"), "w") do io
                        result = Dict("termination" => verdict, "last_published_time_s" => rec.last_t,
                            "accepted_steps" => rec.steps_accepted, "last_voltage_V" => rec.last_V,
                            "last_current_A" => rec.last_I, "peak_node_temperature_K" => rec.T_peak,
                            "discharge_Ah" => rec.charge_Ah, "solve" => Dict(pairs(solve_stats)),
                            "case_setup" => Dict(pairs(setup_stats)), "process_at_exit" => Dict(pairs(process_memory())))
                        TOML.print(io, result; sorted=true)
                    end
                end
            end
        end
    end
    return outdir
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
