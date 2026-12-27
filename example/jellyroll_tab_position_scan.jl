#=
单正极耳位置扫描。累计角以 π rad 为单位，单耳宽度 4 mm，总 hA 固定。
Jellyroll 满充 SOC=1，1C 放电，CZM、接触电阻、混合热及沿箔集流关闭。
力学 CSV 为相同接受态在完美粘结网格上的单向线弹性静力解。

julia --project=. -t1 --startup-file=no example/jellyroll_tab_position_scan.jl
julia --project=. -t1 --startup-file=no example/jellyroll_tab_position_scan.jl 0 21 42
=#
using JuBat, Dates
include(joinpath(@__DIR__, "tab_thermal_config.jl"))

function position_case(angle_over_pi, duration, ntheta)
    p, opt = tab_discharge_parameters(duration)
    p.tab.theta_pos = [angle_over_pi * π]
    set_example_tab_geometry!(p.tab, 4e-3, p.tab.length)

    case = JuBat.SetCase(p, opt)
    # The bonded postprocessor uses the layered mesh built from these same thermal arcs.
    seed = JuBat.jellyroll_collector_seed_mesh(case.param; nθ=ntheta, gsorder=2, czm_enabled=true)
    case = JuBat.setup_thermal2D_mesh(case, seed)
    pitch = p.cell.layer / (2π)
    window = only(JuBat.foil_tab_windows(seed.theta, p.tab.theta_pos, p.cell.Rin, pitch, p.tab.width, "positive"))
    pos, neg = JuBat.jellyroll_tab_node_groups(case.mesh["thermal2D"], case.param, case.mesh["thermal2D seed theta"])
    nodes = only(pos)
    isempty(nodes) && error("正极焊窗内没有热网格节点，请提高 ntheta")
    isempty(neg) || error("单正极耳扫描不应生成负极耳热节点")
    submesh = seed.czm_submesh
    return (; case, submesh, nodes, window,
        arc_fraction=JuBat.spiral_arc_length(p.cell.Rin, pitch, first(seed.theta), p.tab.theta_pos[1]) /
            JuBat.spiral_arc_length(p.cell.Rin, pitch, first(seed.theta), last(seed.theta)))
end

function tab_discharge_parameters(duration)
    p = JuBat.ChooseCell("Jellyroll")
    p.NE.cs0, p.PE.cs0 = JuBat.compute_cs0_from_soc(p, 1.0)
    p.cell.v_h = 4.2
    p.cell.v_l = 2.5
    p.tab.theta_neg = Float64[]
    p.tab.length = 7.425e-3

    opt = JuBat.Option()
    opt.model = "SPMe"
    opt.Current = _ -> p.cell.I1C
    opt.Nn, opt.Ns, opt.Np = 10, 5, 10
    opt.Nrn, opt.Nrp = 10, 10
    opt.gsorder = 2
    opt.dimension = 1
    opt.mechanicalmodel = "none"
    opt.time = [0.0 duration]
    opt.dt = [1.0, 10.0]
    opt.dtType = "auto"
    opt.jacobi = "update"
    opt.solveType = "Crank-Nicolson"
    opt.outputType = "auto"
    opt.thermal_enabled = true
    opt.thermalmodel = "distributed2D"
    opt.thermal_dim = "2D"
    opt.cool_method = "tab"
    opt.per_element_spme = true
    opt.mix = false
    opt.czm.enabled = false
    opt.czm.contact_resistance_enabled = false
    opt.foil_collection_enabled = false

    return p, opt
end

function write_result_csv(path::AbstractString, header::AbstractString, rows)
    open(path, "w") do io
        println(io, header)
        for row in rows
            println(io, join(row, ','))
        end
    end
end

function write_result_csv(path::AbstractString, prefix::AbstractString, mesh, L::Real)
    write_result_csv(joinpath(path, prefix * "_nodes.csv"), "node_id,x_m,y_m",
        ((n, mesh.node[n, 1] * L, mesh.node[n, 2] * L) for n in axes(mesh.node, 1)))
    write_result_csv(joinpath(path, prefix * "_elements.csv"), "element_id,n1,n2,n3,n4",
        ((e, mesh.element[e, :]...) for e in axes(mesh.element, 1)))
end

function solve_tab_position(setup, path)
    (; case, submesh, nodes, window) = setup
    solved = solve_tab_layout(case, submesh, [nodes], path)
    write_result_csv(joinpath(path, "tab_window.csv"), "start_over_pi,end_over_pi,width_m,length_m,hA_W_K,node_count",
        [(window[1] / π, window[2] / π, case.param_dim.tab.width, case.param_dim.tab.length, solved.hA, length(nodes))])
    write_result_csv(joinpath(path, "tab_nodes.csv"), "node_id,cooling_share", zip(nodes, solved.weights))
    return solved.hA, solved.tab_heat, solved.termination, solved.t_end, solved.end_voltage,
        solved.cutoff..., solved.peak, solved.peak_time, solved.hotspot_node
end

function solve_tab_layout(case, submesh, groups, path)
    p = case.param_dim
    scale = case.param.scale
    thermal = case.mesh["thermal2D"]
    result = JuBat.Solve(case; return_final_state=true, phase_type=JuBat.PHASE_DISCHARGE)
    time = result["time [s]"]
    state = result["final_state"]
    current = p.cell.I1C
    all(isapprox(current), result["cell current [A]"]) || error("放电电流与 1C 设置不一致")
    all(>(0), diff(time)) && all(result["cell voltage valid"]) || error("接受态时间或电压无效")
    state.mech === nothing || error("放电中意外生成力学状态")
    _, _, _, final, _ = JuBat.CallModel(case, state.y, last(time) / scale.t0; jacobi="update", mech=nothing)
    JuBat.require_terminal_voltage(case, final) || error("末态端电压无效")

    # Under constant applied current each interval assembly is evaluated at the accepted
    # left state. Pair its electrical/chemical values with that earlier time.
    recorded = result["cell voltage [V]"]
    V_cell_V = [recorded[2:end]; final["cell voltage"] * scale.phi]
    function aligned(history_key, assembly_key, factor)
        return hcat(result[history_key][:, 2:end], vec(final[assembly_key]) .* factor)
    end
    I_branch_A = aligned("thermal2D element branch current [A]", "thermal2D element branch current", scale.I_typ)
    csn_surf = aligned("negative particle surface lithium concentration [mol/m^3]",
        "negative particle surface lithium concentration", scale.cn_max) ./ scale.cn_max
    csp_surf = aligned("positive particle surface lithium concentration [mol/m^3]",
        "positive particle surface lithium concentration", scale.cp_max) ./ scale.cp_max
    all(x -> 0 < x < 1, csn_surf) && all(x -> 0 < x < 1, csp_surf) || error("表面化学计量比无效")
    all(i -> isapprox(sum(@view I_branch_A[:, i]), current; atol=1e-8), eachindex(time)) ||
        error("逐支路电流与外加电流不守恒")
    theta_n_vol_key, theta_p_vol_key = "thermal2D element theta_n_vol", "thermal2D element theta_p_vol"
    theta_n_vol, theta_p_vol = aligned(theta_n_vol_key, theta_n_vol_key, 1.0), aligned(theta_p_vol_key, theta_p_vol_key, 1.0)
    T = result["thermal2D temperature at nodes [K]"]
    crossing = findfirst(i -> V_cell_V[i] > p.cell.v_l >= V_cell_V[i+1], 1:length(time)-1)
    cutoff = if crossing === nothing
        (missing, missing, missing)
    else
        i = crossing
        (time[i], time[i+1], time[i] + (time[i+1] - time[i]) * (V_cell_V[i] - p.cell.v_l) /
            (V_cell_V[i] - V_cell_V[i+1]))
    end

    mkpath(path)
    nodes = reduce(vcat, groups)
    weights = reduce(vcat, JuBat.tab_cooling_group_shares(thermal, groups)) ./ length(groups)
    hA = length(groups) * p.tab.h * p.tab.area
    ear_current = current / length(groups)
    ear_heat = ear_current^2 * p.tab.length / (p.tab.sig_pos * p.tab.width * p.tab.thickness)
    tab_heat = length(groups) * ear_heat
    gnodes = thermal.element[thermal.gs.ele, :]
    volume = JuBat.IntV(ones(length(thermal.gs.ele)), thermal)
    open(joinpath(path, "history.csv"), "w") do io
        println(io, "time_s,current_A,voltage_V,solver_recorded_voltage_V,discharge_Ah,T_min_K,T_mean_K,T_max_K,T_std_K,hotspot_node,tab_heat_W,tab_cooling_W")
        for i in eachindex(time)
            Ti = @view T[:, i]
            Tg = vec(sum(thermal.gs.Ni .* Ti[gnodes]; dims=2))
            mean_T = JuBat.IntV(Tg, thermal) / volume
            std_T = sqrt(JuBat.IntV((Tg .- mean_T).^2, thermal) / volume)
            peak, hot_node = findmax(Ti)
            cooling = hA * sum(weights .* (Ti[nodes] .- p.cell.T_amb))
            println(io, join((time[i], current, V_cell_V[i], recorded[i], current * time[i] / 3600,
                minimum(Ti), mean_T, peak, std_T, hot_node, tab_heat, cooling), ','))
        end
    end

    write_result_csv(path, "thermal", thermal, scale.L)
    # Full node temperatures and branch fields use the same accepted-state timestamps.
    write_result_csv(joinpath(path, "temperature.csv"), "time_s,node_id,T_K",
        ((time[i], j, T[j, i]) for i in eachindex(time) for j in axes(T, 1)))
    write_result_csv(joinpath(path, "electrochemistry.csv"),
        "time_s,thermal_element_id,branch_current_A,theta_n_surface,theta_p_surface,theta_n_volume_mean,theta_p_volume_mean",
        ((time[i], e, I_branch_A[e, i], csn_surf[e, i], csp_surf[e, i], theta_n_vol[e, i], theta_p_vol[e, i])
         for i in eachindex(time) for e in axes(I_branch_A, 1)))

    # Attach the mesh only for the standalone bonded solve, after electrothermal time integration.
    case.mesh["czm"] = JuBat.create_czm_mesh(submesh, thermal;
        separator_interface=case.opt.czm.separator_interface)
    bonded = submesh.mesh_bonded
    case.mesh["mechanical boundary nodes"] =
        (bonded=JuBat.mechanical_boundary_nodes(bonded, bonded.element, submesh, case.param),)
    write_result_csv(path, "bonded", bonded, scale.L)
    openings = unique([searchsortedlast(time, t) for t in (0, 60, 900, 1800, 2700, last(time)) if t <= last(time)])
    open(joinpath(path, "bonded_stress.csv"), "w") do stress_io
        println(stress_io, "time_s,bonded_element_id,thermal_element_id,material,sigma_xx_Pa,sigma_yy_Pa,sigma_xy_Pa,von_Mises_Pa")
        open(joinpath(path, "bonded_displacement.csv"), "w") do disp_io
            println(disp_io, "time_s,bonded_node_id,ux_m,uy_m")
            for i in openings
                load = Dict{String, Union{Array{Float64},Float64}}(
                    "T_nodes" => T[:, i] ./ scale.T_ref, theta_n_vol_key => theta_n_vol[:, i], theta_p_vol_key => theta_p_vol[:, i])
                mech = JuBat.thermal_diffusion_stress_2D(case, load)
                sigma_xx_Pa, sigma_yy_Pa, sigma_xy_Pa, sigma_vm_Pa = (mech["diffusion stress " * s * " [Pa]"] for s in ("xx", "yy", "xy", "vonMises"))
                ux, uy = mech["displacement x [m]"], mech["displacement y [m]"]
                all(isfinite, sigma_vm_Pa) && all(isfinite, ux) && all(isfinite, uy) || error("完美粘结解含非有限值")
                for e in eachindex(sigma_vm_Pa)
                    println(stress_io, join((time[i], e, submesh.thermal_elem_map[e], submesh.material_type[e],
                        sigma_xx_Pa[e], sigma_yy_Pa[e], sigma_xy_Pa[e], sigma_vm_Pa[e]), ','))
                end
                for n in eachindex(ux)
                    println(disp_io, join((time[i], n, ux[n], uy[n]), ','))
                end
            end
        end
    end

    peak, at = findmax(T)
    final_gp_temperature = vec(sum(thermal.gs.Ni .* T[gnodes, end]; dims=2))
    mean_end = JuBat.IntV(final_gp_temperature, thermal) / volume
    std_end = sqrt(JuBat.IntV((final_gp_temperature .- mean_end).^2, thermal) / volume)
    return (; hA, tab_heat, ear_current, ear_heat, weights, time, T, termination=result["termination_reason"],
        t_end=last(time), end_voltage=V_cell_V[end], cutoff, mean_end, std_end, peak, peak_time=time[at[2]], hotspot_node=at[1])
end

function jellyroll_tab_position_scan(angles=[0.0, 10.5, 21.0, 31.5, 42.0];
        duration=3600.0, ntheta=20,
        outdir=joinpath("D:/OneDrive/Desktop/output/data", "jellyroll_tab_position_scan",
            Dates.format(now(), "yyyymmdd_HHMMSS_sss")))
    isfinite(duration) && duration > 0 || throw(ArgumentError("放电时长必须为正数"))
    ntheta > 0 || throw(ArgumentError("ntheta 必须为正整数"))
    !isempty(angles) && all(isfinite, angles) && allunique(angles) ||
        throw(ArgumentError("请提供互异的有限累计角"))
    ispath(outdir) && throw(ArgumentError("输出目录已经存在 $outdir"))
    setups = [position_case(angle, Float64(duration), ntheta) for angle in angles]
    mkpath(outdir)
    open(joinpath(outdir, "scan_config.csv"), "w") do io
        println(io, "parameter_set,initial_SOC,C_rate,current_A,time_limit_s,cutoff_V,dt_min_s,dt_max_s,ntheta,n_positive,n_negative,mix,czm,contact_resistance,foil_collection,bonded_outer_bc,bonded_fix_inner,bonded_start_bc,bonded_end_bc")
        case = first(setups).case
        p, opt = case.param_dim, case.opt
        println(io, join(("Jellyroll", 1, 1, p.cell.I1C, duration, p.cell.v_l, opt.dt..., ntheta, 1, 0,
            opt.mix, opt.czm.enabled, opt.czm.contact_resistance_enabled, opt.foil_collection_enabled,
            opt.czm.outer_bc, opt.czm.fix_inner, opt.czm.start_bc, opt.czm.end_bc), ','))
    end
    open(joinpath(outdir, "position_summary.csv"), "w") do io
        println(io, "case,angle_over_pi,azimuth_deg,anchor_arc_fraction,hA_W_K,tab_heat_W,solver_termination,t_end_s,end_voltage_V,cutoff_before_s,cutoff_after_s,cutoff_linear_s,T_peak_K,T_peak_time_s,hotspot_node")
        for (i, (angle, setup)) in enumerate(zip(angles, setups))
            name = "position_" * lpad(string(i), 2, '0')
            println(name, "  θ/π=", angle)
            solved = solve_tab_position(setup, joinpath(outdir, name))
            println(io, join((name, angle, mod(180angle, 360), setup.arc_fraction, solved...), ','))
            flush(io)
        end
    end
    return outdir
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(isempty(ARGS) ? jellyroll_tab_position_scan() : jellyroll_tab_position_scan(parse.(Float64, ARGS)))
end
