#=
固定正极耳总宽 24 mm，比较按正极箔展开弧长布置的十组 1–6 耳工况。
满充 Jellyroll，1C 放电，混合热、CZM、接触电阻和沿箔汇流关闭。

julia --project=. -t1 --startup-file=no example/jellyroll_tab_count_scan.jl
=#
include(joinpath(@__DIR__, "jellyroll_tab_position_scan.jl"))
include(joinpath(@__DIR__, "tab_count_layouts.jl"))

function tab_count_case(fractions, duration, ntheta)
    count = length(fractions)
    p, opt = tab_discharge_parameters(duration)
    p.tab.width = TAB_COUNT_WIDTH / count
    p.tab.area = TAB_COUNT_WIDTH * p.tab.length
    p.tab.h = p.cell.h * p.cell.cooling_surface / p.tab.area

    seed = JuBat.jellyroll_collector_seed_mesh(JuBat.SetCase(p, opt).param;
        nθ=ntheta, gsorder=2, czm_enabled=true)
    theta = seed.theta
    (; anchors, windows, window_fractions) = tab_count_welds(fractions, theta, p, p.tab.width)
    p.tab.theta_pos = anchors

    case = JuBat.setup_thermal2D_mesh(JuBat.SetCase(p, opt), seed)
    mesh = case.mesh["thermal2D"]
    groups, neg = JuBat.jellyroll_tab_node_groups(mesh, case.param, theta)
    length(groups) == count && isempty(neg) || error("热边界极耳数量错误")
    all(g -> !isempty(g), groups) || error("正极焊窗内没有热网格节点，请提高 ntheta")
    rin = case.param.cell.Rin
    pitch_nd = case.param.cell.layer / (2π)
    for ((left, right), group) in zip(windows, groups)
        expected = findall(axes(mesh.node, 1)) do i
            radius = hypot(mesh.node[i, 1], mesh.node[i, 2])
            left - 5e-13 <= (radius - rin) / pitch_nd <= right + 5e-13
        end
        group == expected || error("热边界节点不对应指定焊窗")
    end
    return (; case, submesh=seed.czm_submesh, groups, fractions, windows, anchors, window_fractions)
end

function write_result_csv(setup::NamedTuple, solved::NamedTuple, path::AbstractString)
    p = setup.case.param_dim
    node_offsets = [0; cumsum(length.(setup.groups))]
    write_result_csv(joinpath(path, "tab_window.csv"),
        "tab,design_arc_fraction,start_arc_fraction,end_arc_fraction,anchor_over_pi,start_over_pi,end_over_pi,width_m,length_m,node_count,hA_W_K",
        ((j, setup.fractions[j], setup.window_fractions[j]..., setup.anchors[j] / π, (setup.windows[j] ./ π)...,
            p.tab.width, p.tab.length, length(g), solved.hA * sum(solved.weights[node_offsets[j]+1:node_offsets[j+1]]))
            for (j, g) in enumerate(setup.groups)))
    write_result_csv(joinpath(path, "tab_nodes.csv"), "tab,node_id,cooling_share",
        ((j, node, solved.weights[node_offsets[j]+k]) for (j, g) in enumerate(setup.groups) for (k, node) in enumerate(g)))
    write_result_csv(joinpath(path, "tab_heat_history.csv"), "time_s,tab,current_A,joule_heat_W,cooling_W",
        ((solved.time[i], j, solved.ear_current, solved.ear_heat,
            solved.hA * sum(solved.weights[node_offsets[j]+k] * (solved.T[node, i] - p.cell.T_amb)
                           for (k, node) in enumerate(g)))
            for i in eachindex(solved.time) for (j, g) in enumerate(setup.groups)))
end

function jellyroll_tab_count_scan(; duration=3600.0, ntheta=20,
        outdir=joinpath("D:/OneDrive/Desktop/output/data", "jellyroll_tab_count_scan",
            Dates.format(now(), "yyyymmdd_HHMMSS_sss")))
    isfinite(duration) && duration > 0 || throw(ArgumentError("放电时长必须为正数"))
    ntheta > 0 || throw(ArgumentError("ntheta 必须为正整数"))
    ispath(outdir) && throw(ArgumentError("输出目录已经存在 $outdir"))
    setups = [layout.name => tab_count_case(layout.arc_fractions, Float64(duration), ntheta)
        for layout in TAB_COUNT_LAYOUTS]
    mkpath(outdir)
    first_case = last(first(setups)).case
    p, opt = first_case.param_dim, first_case.opt
    write_result_csv(joinpath(outdir, "scan_config.csv"),
        "parameter_set,initial_SOC,C_rate,current_A,time_limit_s,cutoff_V,dt_min_s,dt_max_s,ntheta,total_positive_width_m,n_negative,mix,czm,contact_resistance,foil_collection",
        [("Jellyroll", 1, 1, p.cell.I1C, duration, p.cell.v_l, opt.dt..., ntheta, TAB_COUNT_WIDTH, 0,
            opt.mix, opt.czm.enabled, opt.czm.contact_resistance_enabled, opt.foil_collection_enabled)])
    open(joinpath(outdir, "count_summary.csv"), "w") do io
        println(io, "case,n_positive,width_per_tab_m,total_width_m,hA_W_K,tab_heat_W,solver_termination,t_end_s,end_voltage_V,cutoff_before_s,cutoff_after_s,cutoff_linear_s,T_mean_end_K,T_std_end_K,T_peak_K,T_peak_time_s,hotspot_node")
        for (name, setup) in setups
            count = length(setup.fractions)
            println(name, "  s/L=", setup.fractions)
            path = joinpath(outdir, name)
            solved = solve_tab_layout(setup.case, setup.submesh, setup.groups, path)
            write_result_csv(setup, solved, path)
            println(io, join((name, count, setup.case.param_dim.tab.width, TAB_COUNT_WIDTH, solved.hA, solved.tab_heat,
                solved.termination, solved.t_end, solved.end_voltage, solved.cutoff...,
                solved.mean_end, solved.std_end, solved.peak, solved.peak_time, solved.hotspot_node), ','))
            flush(io)
        end
    end
    return outdir
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || error("用法：julia --project=. example/jellyroll_tab_count_scan.jl [新输出目录]")
    println(isempty(ARGS) ? jellyroll_tab_count_scan() : jellyroll_tab_count_scan(; outdir=only(ARGS)))
end
