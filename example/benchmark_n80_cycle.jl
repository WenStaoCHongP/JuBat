# Thin task63 BRIDGE_1 timing entry; production solve_cycling owns all phase/state transitions.
include(joinpath(@__DIR__, "check_mechanical_boundary_branches.jl"))

function benchmark_n80_cycle(outdir)
    isdir(outdir) || error("output directory must be created by the process timing launcher")
    Threads.nthreads() == 8 || error("benchmark requires 8 Julia threads")
    BLAS.get_num_threads() == 8 || error("benchmark requires 8 BLAS threads")
    isempty(JuBat.czm_snapshot_cycles()) || error("benchmark requires snapshots disabled")
    runtime = Dict{String,Any}()
    manifest = Dict{String,Any}(
        "created_at" => string(now()), "julia_version" => string(VERSION),
        "julia_threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads(),
        "cpu_name" => Sys.CPU_NAME, "cpu_info" => string(Sys.cpu_info()),
        "case" => "BRIDGE_1 current production solve_cycling", "ntheta" => 80,
        "temperature_policy" => "continuous inheritance; no reset", "save_detailed" => false,
        "diagnostics" => "production stdout and phase metadata; no per-step observers, snapshots, plots, or current/GP exports",
        "timing_note" => "first solve JIT included in solve_wall_s; process timing also includes Julia startup/loading",
        "status" => "initializing")
    runner_start = time_ns()
    try
        case = build_collection_case(outdir)
        czm = case.opt.czm
        czm.outer_bc, czm.fix_inner, czm.fix_start, czm.fix_end = :fixed_xy, false, false, true
        czm.endpoint_variant = :omit_a
        boundary = JuBat.resolve_mechanical_bc(case.mesh["czm"], case.param, czm; opt=case.opt)
        length(boundary.nodes) == 92 || error("BRIDGE_1 requires 92 constrained nodes")
        !haskey(boundary.nodes, boundary.a) || error("BRIDGE_1 requires a free")
        haskey(boundary.nodes, boundary.b) || error("BRIDGE_1 requires b fixed")
        cycle_opt = diagnostic_cycle_options()
        manifest["options"] = options_identity(case.opt)
        manifest["czm_options"] = options_identity(czm)
        manifest["cycle_options"] = options_identity(cycle_opt)
        manifest["thermal_elements"] = size(case.mesh["thermal2D"].element, 1)
        manifest["cohesive_elements"] = length(case.mesh["czm"].cohesive_elements)
        manifest["bulk_elements"] = size(case.mesh["czm"].bulk_element, 1)
        manifest["constrained_nodes"] = length(boundary.nodes)
        write_csv(joinpath(outdir, "constraint_nodes.csv"), ("node", "mode"), sort(collect(boundary.nodes)))
        println("BENCHMARK_SOLVE_START Julia=$(VERSION) Julia_threads=$(Threads.nthreads()) BLAS_threads=$(BLAS.get_num_threads())")
        flush(stdout)
        solve_start = time_ns()
        result = try
            JuBat.solve_cycling(case, cycle_opt; verbose=true, save_detailed=false, variables=runtime)
        finally
            manifest["solve_wall_s"] = (time_ns() - solve_start) / 1e9
        end
        result.n_cycles == 1 || error("expected one completed cycle, got $(result.n_cycles)")
        cycle = only(result.cycle_results)
        phases = (("discharge", cycle.discharge, 1800.0), ("rest1", cycle.rest1, 600.0),
                  ("charge", cycle.charge, 1800.0), ("rest2", cycle.rest2, 600.0))
        write_csv(joinpath(outdir, "phase_summary.csv"),
            ("phase", "t_start_s", "t_end_s", "duration_s", "terminated_by", "V_start", "V_end", "capacity_Ah", "T_max_K", "T_mean_end_K", "D_max", "D_mean"),
            ((label, p.t_start, p.t_end, p.duration, p.terminated_by, p.V_start, p.V_end,
              p.capacity, p.T_max, p.T_mean_end, p.D_max, p.D_mean) for (label,p,_) in phases))
        for (label, p, duration) in phases
            p.terminated_by == :time || error("$label ended early: $(p.terminated_by)")
            isapprox(p.duration, duration; atol=1e-6, rtol=0) || error("$label duration $(p.duration) != $duration")
        end
        isapprox(runtime["accepted"].t_global, 4800.0; atol=1e-6, rtol=0) || error("accepted state did not reach 4800s")
        manifest["completed_cycles"] = result.n_cycles
        manifest["completed_phases"] = length(phases)
        manifest["final_t_global_s"] = runtime["accepted"].t_global
        manifest["D_max_end"] = only(result.D_max)
        manifest["T_max_K"] = only(result.T_max)
        manifest["SOH"] = only(result.soh)
        manifest["status"] = "completed_4_phases_4800s"
        println("BENCHMARK_COMPLETE phases=4 t_global_s=$(runtime["accepted"].t_global) solve_wall_s=$(manifest["solve_wall_s"])")
    catch err
        manifest["status"] = "failed"
        manifest["error"] = sprint(showerror, err, catch_backtrace())
        rethrow()
    finally
        if haskey(runtime, "accepted")
            save_binary(joinpath(outdir, "last_accepted_state.bin"), runtime["accepted"])
            manifest["last_accepted_t_global_s"] = runtime["accepted"].t_global
        end
        flush(stdout)
        manifest["runner_wall_s"] = (time_ns() - runner_start) / 1e9
        open(joinpath(outdir, "run_manifest.toml"), "w") do io
            TOML.print(io, manifest)
        end
    end
end

length(ARGS) == 1 || error("usage: benchmark_n80_cycle.jl <new-output-directory>")
benchmark_n80_cycle(abspath(only(ARGS)))
