#=
固定正极耳总焊窗宽 24 mm，复用极耳数量扫描按正极箔展开弧长定义的十组 1–6 耳布局。
本算例仅设置正极耳热窗口。混合热和正极沿箔汇流开启，负极局部等势回流。
每个研究组固定双面散热总面积，单耳权重按该耳焊区节点弧长归一。改变单耳长度也会改变其电阻。

放电先，初始 SOC = 0.65。
运行：julia --project=. -t1 --startup-file=no example/czm_tab_study_n20.jl
可传一个或多个工况名（例如 count_1 count_2_start_end）；省略时运行全部十组。
输出目录 D:/OneDrive/Desktop/output/data/czm_tab_study_n20/<时刻>，每个工况保存所有已接受力学步及末圈统计。
=#
include(joinpath(@__DIR__, "czm_cycling_n20.jl"))
include(joinpath(@__DIR__, "tab_count_layouts.jl"))
using Dates

const TAB_STUDY_LEGACY_LAYOUTS = [
    (name="start", design="position", pos_pi=[0], split_width=false),
    (name="middle", design="position", pos_pi=[21], split_width=false),
    (name="end", design="position", pos_pi=[42], split_width=false),
    (name="split2", design="split", pos_pi=[0, 42], split_width=true),
    (name="split3", design="split", pos_pi=[0, 21, 42], split_width=true),
    (name="full2", design="full", pos_pi=[10.5, 31.5], split_width=false),
    (name="full3", design="full", pos_pi=[10.5, 21, 31.5], split_width=false),
    (name="full5", design="full", pos_pi=[0, 10.5, 21, 31.5, 42], split_width=false),
]

function tab_study(; layouts=TAB_COUNT_LAYOUTS,
        outdir=joinpath("D:/OneDrive/Desktop/output/data", "czm_tab_study_n20", Dates.format(now(), "yyyymmdd_HHMMSS_sss")),
        n_cycles=5, phase_times=(discharge=1800.0, rest1=600.0, charge=1800.0, rest2=600.0),
        initial_soc=0.65, charge_first=false, record_all_phases=false)
    validate_tab_study_batch(layouts, outdir)
    by_arc_length = hasproperty(first(layouts), :arc_fractions)
    all(layout -> hasproperty(layout, :arc_fractions) == by_arc_length, layouts) ||
        throw(ArgumentError("同一批次必须使用相同的总散热面积基准，请分开运行 4 mm 与 24 mm 布局"))
    reference = tab_study_reference()
    mkpath(outdir)
    println("结果目录：", abspath(outdir))
    summary_path = joinpath(outdir, "tab_study_summary.csv")
    open(summary_path, "w") do io
        println(io, "case,case_dir,design,cycle,n_pos,n_neg,pos_design_marker,pos_reference_over_pi,pos_window_start_over_pi,pos_window_end_over_pi,pos_nodes_per_tab,neg_nodes_per_tab,width_per_tab_m,length_per_tab_m,tab_area_m2,tab_h_W_m2K,tab_hA_W_K,pos_cooling_share,t_end_s,discharge_Ah,T_max_K,D_max,D_mean,D_max_GP,damaged_elements,damaged_PCC_elements,damaged_NCC_elements,D_eq_1_elements,fractured_elements,pos_design_arc_fraction")
    end
    for (id, layout) in enumerate(layouts)
        (; setup, W, pos, neg, windows, area, h_tab, groups, shares) =
            build_tab_study_case(id, layout, reference, outdir; n_cycles, phase_times, initial_soc)
        case = setup.case

        result = solve_tab_study_case(setup, charge_first, record_all_phases)
        result.n_cycles == n_cycles || error("$(layout.name) 提前停在第 $(result.n_cycles) 圈")
        cycle = result.cycle_results[end]
        open(joinpath(setup.casedir, "phase_summary.csv"), "w") do io
            println(io, "cycle,phase,start_s,end_s,end_voltage_V,stop,T_max_K,D_max")
            active_phases = charge_first ? (:charge, :discharge) : (:discharge, :charge)
            for name in (active_phases[1], :rest1, active_phases[2], :rest2)
                phase = getproperty(cycle, name)
                println(io, join((n_cycles, name, phase.t_start, phase.t_end, phase.V_end,
                    phase.terminated_by, phase.T_max, phase.D_max), ','))
            end
        end
        state = result.final_mech
        mesh = case.mesh["czm"]
        damaged_pcc = damaged_ncc = 0
        open(joinpath(setup.casedir, "final_cohesive_damage.csv"), "w") do io
            println(io, "coh_id,interface,x_m,y_m,D,fractured")
            for (i, elem) in enumerate(mesh.cohesive_elements)
                s = state.damage_states[i]
                nodes = vcat(elem.nodes_bottom, elem.nodes_top)
                x = sum(mesh.node[nodes, 1]) / length(nodes) * case.param.scale.L
                y = sum(mesh.node[nodes, 2]) / length(nodes) * case.param.scale.L
                println(io, join((i, elem.interface_type, x, y, s.D, s.fractured), ','))
                damaged_pcc += s.D > 0 && elem.interface_type == :PE_PCC
                damaged_ncc += s.D > 0 && elem.interface_type == :NE_NCC
            end
        end
        # 保留旧设计角列的 θ/π 语义；弧长分数单列记录。实际锚角及焊窗仍用 θ/π。
        by_arc_length = hasproperty(layout, :arc_fractions)
        design_angle = by_arc_length ? "" : join(layout.pos_pi, ';')
        design_fraction = by_arc_length ? join(layout.arc_fractions, ';') : ""
        row = (layout.name, basename(setup.casedir), layout.design, n_cycles, length(pos), length(neg), design_angle,
            join(pos ./ π, ';'), join(first.(windows) ./ π, ';'), join(last.(windows) ./ π, ';'),
            join(length.(groups[1]), ';'), join(length.(groups[2]), ';'), W, case.param_dim.tab.length, area, h_tab, h_tab * area, join(shares, ';'),
            cycle.rest2.t_end, result.capacity_discharge[end], result.T_max[end], result.D_max[end],
            result.D_mean[end], maximum(s.D for s in state.gp_damage_states),
            damaged_pcc + damaged_ncc, damaged_pcc, damaged_ncc, count(s -> s.D == 1, state.damage_states),
            count(s -> s.fractured, state.damage_states), design_fraction)
        open(summary_path, "a") do io
            println(io, join(row, ','))
        end
    end
    return outdir
end

function solve_tab_study_case(setup, charge_first, record_all_phases)
    (; case, cycle_opt, mechanical_seed, casedir) = setup
    cycle_opt.verbose = false
    cycle_opt.charge_first = charge_first
    case.opt.cycle = cycle_opt
    if !record_all_phases
        return JuBat.Solve(case; mechanical_seed)
    end
    variables = Dict{String,Any}()
    open(joinpath(casedir, "all_phase_summary.csv"), "w") do io
        println(io, "cycle,phase,start_s,end_s,end_voltage_V,termination_reason,T_max_K,D_max")
        phase_completed = (cycle, name, phase) -> begin
            println(io, join((cycle, name, phase.t_start, phase.t_end, phase.V_end,
                phase.solve_result["termination_reason"], phase.T_max, phase.D_max), ','))
            flush(io)
        end
        try
            return JuBat.Solve(case; mechanical_seed, variables, phase_completed)
        catch err
            open(joinpath(casedir, "failure_state.txt"), "w") do state
                println(state, "error=", sprint(showerror, err))
                if haskey(variables, "accepted")
                    println(state, "accepted_t_s=", variables["accepted"].t_global)
                end
                if haskey(variables, "history")
                    history = variables["history"]
                    index = findlast(>(0), history["time"])
                    if index !== nothing
                        println(state, "last_recorded_phase_time_s=", history["time"][index] * case.param.scale.t0)
                        println(state, "last_recorded_voltage_V=", history["cell voltage"][index] * case.param.scale.phi)
                    end
                end
            end
            rethrow()
        end
    end
end

function validate_tab_study_batch(layouts, outdir)
    isempty(layouts) && throw(ArgumentError("至少选择一个极耳工况"))
    names = [layout.name for layout in layouts]
    length(unique(names)) == length(names) || throw(ArgumentError("极耳工况名必须唯一"))
    ispath(outdir) && throw(ArgumentError("结果目录已存在：$outdir"))
end

function tab_study_reference()
    probe = JuBat.ChooseCell("Jellyroll_pyecn")
    probe.tab.theta_pos = Float64[]
    probe.tab.theta_neg = Float64[]
    seed = JuBat.jellyroll_collector_seed_mesh(JuBat.NormaliseParam(probe); nθ=20, gsorder=2)
    return (; probe, theta=seed.theta)
end

# The total two-sided area across tabs stays fixed within each layout family.
# Width sets the weld window and length also changes the ear's electrical resistance.
function tab_study_dimensions(layout)
    if hasproperty(layout, :arc_fractions)
        return (width=TAB_COUNT_WIDTH / length(layout.arc_fractions), tab_length=L_BASE)
    end
    n_tabs = length(layout.pos_pi)
    return layout.split_width ? (width=4e-3 / n_tabs, tab_length=L_BASE) :
        (width=4e-3, tab_length=L_BASE / n_tabs)
end

function build_tab_study_case(id, layout, reference, outdir; n_cycles, phase_times, initial_soc=0.65,
        foil_collection=true, foil_negative_return=:equipotential)
    pcc = (6.670e6, 2.4e16, 2.50)
    # 用确认的原始 PyECN 基线，逐项把 PCC 的相对降幅施加到 NCC。
    ncc = (92e6 * (pcc[1] / 82e6), 1.2e17 * (pcc[2] / 2.4e17), 6.2 * (pcc[3] / 25.3))
    (; width, tab_length) = tab_study_dimensions(layout)
    if hasproperty(layout, :arc_fractions)
        welds = tab_count_welds(layout.arc_fractions, reference.theta, reference.probe, width)
        pos, windows = welds.anchors, welds.windows
    else
        pos = layout.pos_pi .* π
        windows = tab_study_windows(pos, reference.theta, reference.probe, width)
    end
    neg = Float64[]
    h_tab = reference.probe.tab.h
    tc = TabCase(id, "极耳研究", length(pos), width, tab_length, :t50, nothing, layout.name)
    setup = build_tab_case(tc, pos, h_tab, outdir, nothing;
        n_theta=20, n_cycles, iter_method="gp_basic", tau_seconds="5",
        cell_type="Jellyroll_pyecn", mixing_heat=true,
        pcc_interface=pcc, ncc_interface=ncc, negative_angles=neg, contact_resistance=true,
        phase_times, initial_soc, foil_collection, foil_negative_return)
    case = setup.case
    groups = validate_tab_study_layout(windows, case)
    group_shares = JuBat.tab_cooling_group_shares(case.mesh["thermal2D"], groups[1])
    area = length(pos) * case.param_dim.tab.area
    cooling_weights = reduce(vcat, group_shares) ./ length(pos)
    offsets = cumsum([0; length.(groups[1])])
    shares = sum.(group_shares) ./ length(pos)
    for ip in (case.param_dim.PCC, case.param_dim.NCC)
        0 < ip.δ_0 < ip.δ_c && 0 < ip.δ_0_t < ip.δ_c_t ||
            throw(ArgumentError("界面起裂开度必须小于完全损伤开度"))
    end
    return (; setup, W=width, pos, neg, windows, area, h_tab, groups, shares, cooling_weights, offsets)
end

function tab_study_windows(anchors, theta, p, width)
    b = p.cell.layer / (2π)
    return [only(JuBat.foil_tab_windows(theta, [anchor], p.cell.Rin, b, width, "positive"))
        for anchor in anchors]
end

function validate_tab_study_layout(windows, case)
    order = sortperm(windows)
    all(windows[order[i]][2] < windows[order[i+1]][1] for i in 1:length(windows)-1) ||
        throw(ArgumentError("正极耳窗口重叠或相接"))
    groups = JuBat.jellyroll_tab_node_groups(case.mesh["thermal2D"], case.param, case.mesh["thermal2D seed theta"])
    all(g -> !isempty(g), groups[1]) ||
        throw(ArgumentError("有极耳窗口在当前热网格上没有节点"))
    isempty(groups[2]) || error("本算例不应生成负极耳热节点")
    return groups
end

function select_tab_study_layouts(names, available=TAB_COUNT_LAYOUTS)
    layouts = isempty(names) ? available : filter(c -> c.name in names, available)
    all(name -> any(c -> c.name == name, layouts), names) ||
        throw(ArgumentError("未知工况；可选 $(join([c.name for c in available], ", "))"))
    return layouts
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(tab_study(; layouts=select_tab_study_layouts(ARGS)))
end



