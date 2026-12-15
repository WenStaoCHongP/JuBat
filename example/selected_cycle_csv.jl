# julia --project=. -t1 --startup-file=no example/selected_cycle_csv.jl [OUTPUT_DIR] [selected|reference]
include(joinpath(@__DIR__, "czm_tab_discharge_n20.jl"))

function selected_cycle_csv_case(output_dir; n_theta=20, save_detailed=false)
    output_dir = abspath(output_dir)
    parameter_set = "Jellyroll_pyecn"
    param = JuBat.ChooseCell(parameter_set)
    layout = only(select_tab_discharge_layouts(:case1, ["middle"]))
    seed = JuBat.jellyroll_collector_seed_mesh(JuBat.NormaliseParam(param);
        nθ=n_theta, gsorder=2, czm_enabled=true)
    phase_times = (discharge=24.0, rest1=8.0, charge=24.0, rest2=8.0)
    (; case, cycle_opt) = build_tab_halfcycle_case(1, layout, param, seed, output_dir;
        n_theta, phase_times, initial_soc=0.65, dt_range=[8.0, 8.0], mixing_heat=true,
        parameter_set, casedir=output_dir,
        configure_czm! = options -> (options.plane_assumption = :plane_strain))
    cycle_opt.n_cycles = 3
    cycle_opt.save_detailed = save_detailed
    cycle_opt.verbose = false
    case.opt.Current = _ -> 5.0
    case.opt.dtType = "constant"
    case.opt.cycle = cycle_opt
    return case
end

function configure_selected_cycle_csv!(case; discharge_times=[9.0, 10.0, 15.0])
    # 编辑下面三项可以改变输出字段、整圈选择和快照请求。
    case.opt.output_fields = (:voltage, :temperature, :current_density, :displacement,
        :cohesive_damage, :collector_hoop)
    case.opt.output_cycles = [2]
    case.opt.output_snapshots = [
        (cycle=2, phase=:discharge, times=[9.0]),
        (cycle=3, phase=:discharge, times=discharge_times),
        (cycle=3, phase=:rest1, times=:end),
        (cycle=3, phase=:cycle, times=[44.0, :end]),
        # 充电仅持续 24 s，此请求演示未达到时只写索引状态。
        (cycle=3, phase=:charge, times=[30.0]),
    ]
    return case
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 2 ||
        throw(ArgumentError("usage: selected_cycle_csv.jl [OUTPUT_DIR] [selected|reference]"))
    output_dir = isempty(ARGS) ? joinpath(@__DIR__, "..", "output", "selected_cycle_csv") : ARGS[1]
    mode = length(ARGS) < 2 ? "selected" : ARGS[2]
    mode in ("selected", "reference") || throw(ArgumentError("mode must be selected or reference"))
    case = selected_cycle_csv_case(output_dir; save_detailed=mode == "reference")
    mode == "selected" && configure_selected_cycle_csv!(case)
    result = @timed JuBat.Solve(case)
    csv_bytes = sum(filesize(joinpath(directory, file))
        for (directory, _, files) in walkdir(case.opt.output_dir) for file in files if endswith(file, ".csv"))
    println((; mode, output_dir=case.opt.output_dir, cycles=result.value.n_cycles,
        discharge_Ah=result.value.capacity_discharge, SOH=result.value.soh,
        peak_temperature_K=result.value.T_max, solve_seconds=result.time,
        solve_allocated_bytes=result.bytes, csv_bytes))
end
