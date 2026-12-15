#=
在每圈 80 个角段的卷芯上比较极耳布局。沿用 1C、3600 s 上限与 2.5 V 下限，
由 Jellyroll_pyecn 的平衡开路电压 4.2 V 定义初始浓度。启用混合热、CZM、
损伤接触电阻与正极沿箔汇流热源。负极箔为理想等电势回流边界，无负极耳。
每个接受步直接写入 CSV。

运行：julia --project=. -t1 --startup-file=no example/czm_tab_discharge_n20.jl
默认运行 case2 的十个展开弧长布局（固定正极耳总宽 24 mm）。
传 case1 选择原八个等角布局，组名后可指定工况名（如 case1 middle full2）。
Case 2 起点单耳 Jellyroll 基准（界面参数 ×0.15，接触电阻开启，混合热关闭，满充 OCV）：
julia --project=. -t1 --startup-file=no example/czm_tab_discharge_n20.jl case2 --parameter-set=Jellyroll --interface-scale=0.15 --no-mixing-heat --initial-ocv=4.1999880493286526 count_1_start
可用 --no-mixing-heat 和 --no-contact-resistance 分别关闭混合热和界面接触电阻。
可用 --parameter-set=Jellyroll 和 --initial-ocv=4.1999880493286526 选择参数集及初始开路电压。
结果在 D:/OneDrive/Desktop/output/data/czm_tab_discharge_n80/<组名>/<时刻>。
若 CZM 未收敛，导出该工况直至最后接受步的记录，写明失败并继续独立工况；
任一工况未完成会使批次以非零状态退出。
=#
include(joinpath(@__DIR__, "czm_tab_halfcycle_common.jl"))

function tab_discharge_study(; layouts=nothing,
        study_case=(layouts !== nothing && !isempty(layouts) && hasproperty(first(layouts), :pos_pi) ? :case1 : :case2),
        t_end=3600.0, interface_scale=1.0, mixing_heat=true, contact_resistance=true,
        parameter_set="Jellyroll_pyecn", initial_ocv_target=TAB_CASE_VOLTAGE_LIMITS.high,
        n_theta=80, cutoff_tolerance_s=0.1, dt_range=[1.0, 10.0],
        outdir=joinpath("D:/OneDrive/Desktop/output/data", "czm_tab_discharge_n80", string(study_case),
            Dates.format(now(), "yyyymmdd_HHMMSS_sss")))
    isfinite(t_end) && t_end > 0 || throw(ArgumentError("放电时长须为正的有限秒数"))
    isfinite(interface_scale) && interface_scale > 0 ||
        throw(ArgumentError("界面参数倍率须为正的有限值"))
    catalog = select_tab_discharge_layouts(study_case, String[])
    layouts === nothing && (layouts = catalog)
    design_field = study_case === :case1 ? :pos_pi : :arc_fractions
    all(layout -> hasproperty(layout, design_field), layouts) ||
        throw(ArgumentError("极耳布局与所选研究组不匹配"))
    validate_tab_study_batch(layouts, outdir)
    parameter_set in ("Jellyroll", "Jellyroll_pyecn") || throw(ArgumentError("未知参数集 $parameter_set"))
    param = JuBat.ChooseCell(String(parameter_set))
    initial_soc, initial_ocv = tab_discharge_initial_soc(param, initial_ocv_target)
    current = param.cell.I1C
    seed = JuBat.jellyroll_collector_seed_mesh(JuBat.NormaliseParam(param);
        nθ=n_theta, gsorder=2, czm_enabled=true)
    scale_tab_interfaces!(param, interface_scale)
    phase_times = (discharge=t_end, rest1=0.0, charge=0.0, rest2=0.0)
    mkpath(outdir)
    println("结果目录：", abspath(outdir))
    summary_path = joinpath(outdir, "tab_discharge_summary.csv")
    write(summary_path, "case,case_dir,status,design,n_pos,n_neg,current_A,initial_soc_parameter,initial_OCV_V,upper_bound_V,cutoff_V,t_limit_s,t_end_s,termination_reason,V_start_V,V_end_V,discharge_Ah,T_node_peak_K,t_node_peak_s,D_max,D_max_GP,damaged_PCC_elements,damaged_NCC_elements,fractured_elements,reached_2p5,cutoff_before_s,cutoff_before_V,cutoff_after_s,cutoff_after_V,cutoff_linear_estimate_s\n")
    incomplete = String[]

    for (index, layout) in enumerate(layouts)
        id = study_case === :case1 ? index : findfirst(entry -> entry.name == layout.name, catalog)
        id === nothing && throw(ArgumentError("未知工况 $(layout.name)"))
        setup = build_tab_halfcycle_case(id, layout, param, seed, outdir;
            n_theta, phase_times, initial_soc, dt_range, mixing_heat, contact_resistance, parameter_set)
        (; case, casedir) = setup
        if index == 1
            write_result_csv(outdir, case.param_dim, n_theta, dt_range, cutoff_tolerance_s, t_end, seed.theta;
                study_case, interface_scale, mixing_heat=case.opt.mix,
                contact_resistance=case.opt.czm.contact_resistance_enabled,
                parameter_set, initial_ocv_target)
        end
        write_result_csv(case, seed.theta, casedir)
        case.opt.Current = _ -> current
        case.opt.time = [0.0 Float64(t_end)]
        case.opt.dt = dt_range
        variables = Dict{String,Any}()
        status = "complete"
        result = try
            write_result_csv(case, casedir) do callback
                JuBat.Solve(case; return_final_state=true, phase_type=JuBat.PHASE_DISCHARGE,
                    variables, voltage_cutoff_tolerance_s=cutoff_tolerance_s,
                    accepted_step_callback=callback, retain_history=false)
            end
        catch err
            err isa ErrorException && startswith(err.msg, "CZM solve did not converge after ") || rethrow()
            bt = catch_backtrace()
            open(joinpath(casedir, "solver_failure.txt"), "w") do io
                showerror(io, err, bt)
                println(io)
            end
            status = "partial_accepted_history"
            push!(incomplete, layout.name)
            println(err.msg)
            nothing
        end
        state = variables["accepted"]
        empty!(variables)
        reason = result === nothing ? "czm_nonconvergence" : result["termination_reason"]
        status == "partial_accepted_history" || reason in ("time_limit", "phase_target_low", "voltage_cutoff_low") ||
            error("$(layout.name) 放电异常终止：$reason")
        recorded = tab_discharge_recorded_end(casedir)
        recorded.time == state.t_global || error("CSV 最后接受时刻与求解状态不匹配")
        interface = case.mesh["czm"].cohesive_elements
        damage = state.mech.damage_states
        bracket = result === nothing ? nothing : result["voltage_cutoff_bracket"]
        bracket_fields = bracket === nothing ? ("", "", "", "") : Tuple(bracket)
        cutoff_estimate = if bracket === nothing
            ""
        else
            before_s, before_V, after_s, after_V = bracket_fields
            before_s + (after_s - before_s) * (before_V - case.param_dim.cell.v_l) / (before_V - after_V)
        end
        row = (layout.name, basename(casedir), status, layout.design,
            length(case.param_dim.tab.theta_pos), length(case.param_dim.tab.theta_neg),
            current, initial_soc, initial_ocv, case.param_dim.cell.v_h, case.param_dim.cell.v_l,
            t_end, state.t_global, reason, recorded.first_voltage, recorded.last_voltage, recorded.capacity,
            recorded.peak, recorded.peak_time, maximum(s.D for s in damage),
            state.mech.mechanics_initialized ? maximum(s.D for s in state.mech.gp_damage_states) : "",
            count(i -> interface[i].interface_type == :PE_PCC && damage[i].D > 0, eachindex(damage)),
            count(i -> interface[i].interface_type == :NE_NCC && damage[i].D > 0, eachindex(damage)),
            count(s -> s.fractured, damage), bracket !== nothing, bracket_fields..., cutoff_estimate)
        open(summary_path, "a") do io
            println(io, join(row, ','))
        end
        @printf("  %s: %.3f s | %.4f V | %.3f K | %s\n",
            layout.name, state.t_global, recorded.last_voltage, recorded.peak, reason)
    end
    isempty(incomplete) || error("以下工况只导出 CZM 未收敛前的已接受记录：$(join(incomplete, ", "))")
    return outdir
end

function write_result_csv(outdir::AbstractString, param, n_theta, dt_range, cutoff_tolerance_s, t_end, theta;
        study_case=:case1, interface_scale=1.0, mixing_heat, contact_resistance=true, parameter_set="Jellyroll_pyecn",
        initial_ocv_target=TAB_CASE_VOLTAGE_LIMITS.high)
    open(joinpath(outdir, "run_config.csv"), "w") do io
        println(io, "parameter_set,ntheta,foil_end_over_pi,n_negative_tabs,time_limit_s,dt_min_s,dt_max_s,cutoff_tolerance_s,CZM_method,CZM_viscous_tau_s,mix,CZM,contact_resistance,foil_collection,foil_negative_return,study_case,interface_scale,initial_ocv_target_V")
        println(io, join((parameter_set, n_theta, last(theta) / π, 0, t_end, dt_range...,
            cutoff_tolerance_s, "gp_basic", 5, mixing_heat, true, contact_resistance, true, "equipotential", study_case,
            interface_scale, initial_ocv_target), ','))
    end
    write_tab_case_source_records(outdir, param, parameter_set, @__FILE__)
end

function tab_discharge_recorded_end(path)
    open(joinpath(path, "discharge_history.csv")) do io
        header = split(readline(io), ',')
        idx(key) = only(findall(==(key), header))
        time_idx, voltage_idx, peak_idx, capacity_idx =
            idx("time_s"), idx("accepted_terminal_voltage_V"), idx("T_node_max_K"), idx("capacity_Ah")
        time, first_voltage, last_voltage, peak, peak_time, capacity = NaN, NaN, NaN, -Inf, NaN, NaN
        for (step, line) in enumerate(eachline(io))
            fields = split(line, ',')
            time = parse(Float64, fields[time_idx])
            last_voltage = parse(Float64, fields[voltage_idx])
            capacity = parse(Float64, fields[capacity_idx])
            step == 1 && (first_voltage = last_voltage)
            temperature = parse(Float64, fields[peak_idx])
            if temperature > peak
                peak, peak_time = temperature, time
            end
        end
        all(isfinite, (time, first_voltage, last_voltage, peak, peak_time, capacity)) || error("缺少有效的接受步 CSV")
        return (; time, first_voltage, last_voltage, peak, peak_time, capacity)
    end
end

function tab_discharge_initial_soc(param, target_V)
    function ocv(soc)
        cn, cp = JuBat.compute_cs0_from_soc(param, soc)
        # ChooseCell 动态加载参数函数，按 NormaliseParam 的方式调用。
        Up = Base.invokelatest(param.PE.U, cp / param.PE.cs_max)
        Un = Base.invokelatest(param.NE.U, cn / param.NE.cs_max)
        return Up - Un
    end
    # 规定的充满状态按研究的电压上限定义，沿用材料参数集的化学计量映射。
    lo, hi = 0.0, 1.0
    min_ocv, max_ocv = ocv(lo), ocv(hi)
    min_ocv <= target_V <= max_ocv || error("初始开路电压 $target_V V 不在化学计量映射 [$min_ocv, $max_ocv] V 内")
    target_V == max_ocv && return hi, max_ocv
    while hi - lo > 1e-12
        mid = (lo + hi) / 2
        if ocv(mid) <= target_V
            lo = mid
        else
            hi = mid
        end
    end
    return lo, ocv(lo)
end

function select_tab_discharge_layouts(study_case, names)
    study_case === :case1 && return select_tab_study_layouts(names, TAB_STUDY_LEGACY_LAYOUTS)
    study_case === :case2 || throw(ArgumentError("研究组须为 case1 或 case2"))
    isempty(names) && return TAB_COUNT_LAYOUTS
    layouts = filter(layout -> layout.name in names, TAB_COUNT_LAYOUTS)
    length(layouts) == length(names) ||
        throw(ArgumentError("工况未知或重复；可选 $(join([layout.name for layout in TAB_COUNT_LAYOUTS], ", "))"))
    return layouts
end

if abspath(PROGRAM_FILE) == @__FILE__
    names = copy(ARGS)
    mix_index = findfirst(==("--no-mixing-heat"), names)
    mixing_heat = mix_index === nothing
    mixing_heat || deleteat!(names, mix_index)
    contact_index = findfirst(==("--no-contact-resistance"), names)
    contact_resistance = contact_index === nothing
    contact_resistance || deleteat!(names, contact_index)
    scale_index = findfirst(arg -> startswith(arg, "--interface-scale="), names)
    interface_scale = scale_index === nothing ? 1.0 : parse(Float64, split(popat!(names, scale_index), '='; limit=2)[2])
    parameter_index = findfirst(arg -> startswith(arg, "--parameter-set="), names)
    parameter_set = parameter_index === nothing ? "Jellyroll_pyecn" :
        split(popat!(names, parameter_index), '='; limit=2)[2]
    ocv_index = findfirst(arg -> startswith(arg, "--initial-ocv="), names)
    initial_ocv_target = ocv_index === nothing ? TAB_CASE_VOLTAGE_LIMITS.high :
        parse(Float64, split(popat!(names, ocv_index), '='; limit=2)[2])
    study_case = if !isempty(names) && first(names) in ("case1", "case2")
        Symbol(popfirst!(names))
    elseif !isempty(names) && all(name -> any(layout -> layout.name == name, TAB_STUDY_LEGACY_LAYOUTS), names)
        :case1
    else
        :case2
    end
    println(tab_discharge_study(; study_case, layouts=select_tab_discharge_layouts(study_case, names),
        interface_scale, mixing_heat, contact_resistance, parameter_set, initial_ocv_target))
end
