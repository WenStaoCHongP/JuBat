# julia --project=. -t1 --startup-file=no example/collector_hoop.jl A|B|C OUTPUT_DIR [END_S]
include(joinpath(@__DIR__, "czm_tab_discharge_n20.jl"))

function collector_hoop_case(arm::AbstractString, output_dir::AbstractString; end_time=3600.0)
    arm in ("A", "B", "C") || throw(ArgumentError("arm must be A, B, or C"))
    isfinite(end_time) && end_time > 0 || throw(ArgumentError("END_S must be finite and positive"))
    isempty(strip(output_dir)) && throw(ArgumentError("an output directory is required"))
    output_dir = abspath(output_dir)

    parameter_set = "Jellyroll_pyecn"
    param = JuBat.ChooseCell(parameter_set)
    n_theta = 80
    layout = only(select_tab_discharge_layouts(:case1, ["middle"]))
    initial_soc, _ = tab_discharge_initial_soc(param, TAB_CASE_VOLTAGE_LIMITS.high)
    seed = JuBat.jellyroll_collector_seed_mesh(JuBat.NormaliseParam(param);
        nθ=n_theta, gsorder=2, czm_enabled=true)
    scale_tab_interfaces!(param, 1.0)
    phase_times = (discharge=end_time, rest1=0.0, charge=0.0, rest2=0.0)
    dt_range = [8.0, 8.0]

    function configure_czm!(options)
        options.enabled = arm != "A"
        options.plane_assumption = :plane_strain
        if arm == "C"
            options.separator_interface = :frictional
            options.friction_mu = 0.1
            options.iter_method = "gp_ptc"
        end
    end
    (; case) = build_tab_halfcycle_case(1, layout, param, seed, output_dir;
        n_theta, phase_times, initial_soc, dt_range, mixing_heat=true,
        contact_resistance=arm != "A", parameter_set, casedir=output_dir, configure_czm!)
    current = param.cell.I1C
    case.opt.Current = _ -> current
    case.opt.time = [0.0 Float64(end_time)]
    case.opt.dt = dt_range
    return case
end

if abspath(PROGRAM_FILE) == @__FILE__
    2 <= length(ARGS) <= 3 ||
        throw(ArgumentError("usage: collector_hoop.jl A|B|C OUTPUT_DIR [END_S]"))
    end_time = length(ARGS) == 3 ? parse(Float64, ARGS[3]) : 3600.0
    case = collector_hoop_case(ARGS[1], ARGS[2]; end_time)
    println(JuBat.Solve(case; output=:collector_hoop, phase_type=JuBat.PHASE_DISCHARGE,
        voltage_cutoff_tolerance_s=0.1))
end
