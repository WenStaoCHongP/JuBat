# Case 2 的 24 mm 起点单正极耳。Jellyroll 每圈 80 个角段，界面参数 ×0.15，
# 接触电阻开启，混合热关闭。从 SOC 0.05 以 1C（-5 A）充至 4.2 V，时长上限 3600 s。
# julia --project=. -t1 --startup-file=no example/czm_tab_charge_case2.jl [新结果目录]
include(joinpath(@__DIR__, "czm_tab_halfcycle_common.jl"))

function tab_charge_case2(outdir=joinpath("D:/OneDrive/Desktop/output/data", "czm_tab_charge_n80",
        "case2", Dates.format(now(), "yyyymmdd_HHMMSS_sss")))
    layout = only(layout for layout in TAB_COUNT_LAYOUTS if layout.name == "count_1_start")
    validate_tab_study_batch([layout], outdir)
    parameter_set = "Jellyroll"
    initial_soc, interface_scale, n_theta = 0.05, 0.15, 80
    t_end, dt_range = 3600.0, [1.0, 10.0]
    param = JuBat.ChooseCell(parameter_set)
    seed = JuBat.jellyroll_collector_seed_mesh(JuBat.NormaliseParam(param);
        nθ=n_theta, gsorder=2, czm_enabled=true)
    scale_tab_interfaces!(param, interface_scale)
    phase_times = (discharge=0.0, rest1=0.0, charge=t_end, rest2=0.0)
    (; case, casedir) = build_tab_halfcycle_case(1, layout, param, seed, outdir;
        n_theta, phase_times, initial_soc, dt_range, mixing_heat=false, contact_resistance=true, parameter_set)
    p, opt = case.param_dim, case.opt
    current = -p.cell.I1C
    opt.Current = _ -> current
    opt.time = [0.0 t_end]
    opt.dt = dt_range
    theta_n, theta_p = p.NE.cs0 / p.NE.cs_max, p.PE.cs0 / p.PE.cs_max
    initial_ocv = Base.invokelatest(p.PE.U, theta_p) - Base.invokelatest(p.NE.U, theta_n)
    cfg = (parameter_set=parameter_set, study_case=:case2, layout=layout.name, phase=JuBat.PHASE_CHARGE,
        current_A=current, initial_soc=initial_soc, initial_OCV_V=initial_ocv,
        initial_cs_n_mol_m3=p.NE.cs0, initial_cs_p_mol_m3=p.PE.cs0, initial_theta_n=theta_n, initial_theta_p=theta_p,
        ntheta=n_theta, foil_end_over_pi=last(seed.theta) / π, n_positive_tabs=length(p.tab.theta_pos),
        n_negative_tabs=length(p.tab.theta_neg), width_m=p.tab.width,
        low_V=p.cell.v_l, target_V=p.cell.v_h, time_limit_s=t_end,
        dt_min_s=opt.dt[1], dt_max_s=opt.dt[2], dt_type=opt.dtType, integration=opt.solveType,
        CZM=opt.czm.enabled, interface_scale=interface_scale, CZM_method=opt.czm.iter_method,
        CZM_viscous_tau_s=opt.czm.viscous_tau, CZM_load_steps=opt.czm.load_steps, CZM_tol=opt.czm.tol,
        CZM_max_iter=opt.czm.max_iter, CZM_update_interval=opt.czm.update_interval,
        mix=opt.mix, contact_resistance=opt.czm.contact_resistance_enabled,
        foil_collection=opt.foil_collection_enabled, foil_negative_return=opt.foil_collection_negative_return)
    write_tab_charge_record(joinpath(outdir, "run_config.csv"), cfg)
    write_tab_case_source_records(outdir, p, parameter_set, @__FILE__)
    root = dirname(@__DIR__)
    open(joinpath(outdir, "source_identity.txt"), "a") do io
        println(io, "HEAD ", readchomp(Cmd(`git rev-parse HEAD`; dir=root)))
        print(io, read(Cmd(`git status --short -- src example Project.toml Manifest.toml`; dir=root), String))
    end
    write_tab_halfcycle_windows(case, seed.theta, casedir)
    println("结果目录：", abspath(outdir))
    @printf("SOC=%.3f；平衡 OCV=%.9f V；I=%.1f A；充电上限=%.2f V\n", initial_soc, initial_ocv, current, p.cell.v_h)
    flush(stdout)

    variables = Dict{String,Any}()
    result = try
        with_tab_discharge_csv(case, casedir; charge=true) do callback
            JuBat.Solve(case; phase_type=JuBat.PHASE_CHARGE, variables,
                accepted_step_callback=callback, retain_history=false)
        end
    catch err
        err isa ErrorException && startswith(err.msg, "CZM solve did not converge after ") || rethrow()
        bt = catch_backtrace()
        open(joinpath(casedir, "solver_failure.txt"), "w") do io
            showerror(io, err, bt)
            println(io)
        end
        println(err.msg)
        nothing
    end
    reason = result === nothing ? "czm_nonconvergence" : result["termination_reason"]
    summarize_tab_charge(outdir, casedir, reason, variables["accepted"].t_global, cfg)
    reason in ("time_limit", "phase_target_high", "voltage_cutoff_high") ||
        error("$(layout.name) 充电终止：$(reason)。见记录 $(abspath(outdir))")
    return outdir
end

function summarize_tab_charge(outdir, casedir, reason, accepted_time, cfg)
    rows = open(joinpath(casedir, "charge_history.csv")) do io
        Row = NamedTuple{Tuple(Symbol.(split(readline(io), ',')))}
        [Row(Tuple(split(line, ','))) for line in eachline(io)]
    end
    time, voltage, current, capacity = (parse.(Float64, getproperty.(rows, col)) for col in
        (:time_s, :voltage_V, :current_A, :charge_Ah))
    first(time) == 0 && all(>(0), diff(time)) && last(time) == accepted_time ||
        error("历史时刻与已接受充电状态不匹配")
    all(i -> isapprox(i, cfg.current_A; atol=1e-10, rtol=0), current) &&
        isapprox(last(capacity), -cfg.current_A * accepted_time / 3600; atol=1e-10, rtol=0) ||
        error("历史电流或累计充入量与 1C 恒流不匹配")
    all(col -> isapprox(parse(Float64, getproperty(first(rows), col)), cfg.initial_soc; atol=1e-12, rtol=0),
        (:SOC_n_min, :SOC_n_max, :SOC_p_min, :SOC_p_max)) || error("历史起始 SOC 与设定不符")
    upper = findfirst(v -> v >= cfg.target_V, voltage)
    before_s, before_V, after_s, after_V, estimated_s = if upper !== nothing && upper > 1
        lo, hi = upper - 1, upper
        estimated = time[lo] + (time[hi] - time[lo]) * (cfg.target_V - voltage[lo]) / (voltage[hi] - voltage[lo])
        (time[lo], voltage[lo], time[hi], voltage[hi], estimated)
    else
        ("", "", "", "", "")
    end
    onset = findfirst(r -> !isempty(r.D_max_GP) && parse(Float64, r.D_max_GP) > 0, rows)
    peak, peak_step = findmax(parse.(Float64, getproperty.(rows, :T_node_max_K)))
    last_row = last(rows)
    summary = (layout=cfg.layout, case_dir=basename(casedir), termination_reason=reason,
        accepted_steps=length(rows)-1, t_end_s=accepted_time, start_loaded_V=first(voltage), end_V=last(voltage),
        charge_Ah=last(capacity), current_min_A=minimum(current), current_max_A=maximum(current),
        T_node_peak_K=peak, t_node_peak_s=time[peak_step], D_max=last_row.D_max, D_max_GP=last_row.D_max_GP,
        damaged_PCC_elements=last_row.damaged_PCC_elements, damaged_NCC_elements=last_row.damaged_NCC_elements,
        fractured_elements=last_row.fractured_elements, reached_upper_V=upper !== nothing, cutoff_before_s=before_s,
        cutoff_before_V=before_V, cutoff_after_s=after_s, cutoff_after_V=after_V, cutoff_linear_estimate_s=estimated_s,
        surface_stoichiometry_limit=reason == "surface_stoichiometry_limit",
        theta_n_surface_min=last_row.theta_n_surface_min, theta_n_surface_max=last_row.theta_n_surface_max,
        theta_p_surface_min=last_row.theta_p_surface_min, theta_p_surface_max=last_row.theta_p_surface_max,
        first_damage_before_s=onset === nothing ? "" : time[onset-1],
        first_damage_after_s=onset === nothing ? "" : time[onset])
    write_tab_charge_record(joinpath(outdir, "tab_charge_summary.csv"), summary)
    @printf("%s | %.6f s | %.6f V | %.6f Ah | %s\n", cfg.layout, accepted_time, last(voltage), last(capacity), reason)
end

function write_tab_charge_record(path, fields)
    open(path, "w") do io
        println(io, join(keys(fields), ','))
        println(io, join(values(fields), ','))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(tab_charge_case2(ARGS...))
end
