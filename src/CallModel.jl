"""
    map_czm_damage_to_thermal(czm_mesh, damage_states, ne_thermal, param)

沿 host_outer_elem → thermal_elem_map 一次归约两极无量纲无损接触电阻和损伤。
每极基准取两面电阻算术平均；每面D沿用既有GP加权平均，再取同极两面最大。
"""
function map_czm_damage_to_thermal(czm_mesh::CohesiveMesh, damage_states::AbstractVector{DamageState},
        ne_thermal::Int, param::Params)
    thermal_elem_map = czm_mesh.czm_submesh.thermal_elem_map
    ρp = param.PCC.rho_contact::Float64
    ρn = param.NCC.rho_contact::Float64
    # L²/A_cell：界面面积与 rho_contact 共用 A_cell 归一化。
    area_ratio = param.scale.L * param.scale.sig * param.scale.R_cell
    Rp0, Rn0 = zeros(ne_thermal), zeros(ne_thermal)
    # 归约哨兵只用于识别缺覆盖，不作为损伤状态返回。
    Dp, Dn = fill(-Inf, ne_thermal), fill(-Inf, ne_thermal)
    for i in eachindex(czm_mesh.cohesive_elements, damage_states)
        elem = czm_mesh.cohesive_elements[i]
        e = thermal_elem_map[elem.host_outer_elem]
        D = damage_states[i].D
        isfinite(D) && 0.0 <= D <= 1.0 || error(
            "map_czm_damage_to_thermal: cohesive $i has invalid irreversible damage $D")
        area = elem.length * param.cell.width * area_ratio
        isfinite(area) && area > 0 || error("invalid computed cohesive interface area at cohesive $i")
        if elem.interface_type == :PE_PCC
            Rp0[e] += 0.5 * ρp / area
            Dp[e] = max(Dp[e], D)
        elseif elem.interface_type == :NE_NCC
            Rn0[e] += 0.5 * ρn / area
            Dn[e] = max(Dn[e], D)
        else
            error("unsupported electrical interface type $(elem.interface_type)")
        end
    end
    all(isfinite, Dp) && all(isfinite, Dn) || error(
        "map_czm_damage_to_thermal: thermal element lacks positive or negative cohesive coverage")
    return (; Rp0, Rn0, Dp, Dn)
end

"""Actual fixed metal paths and optional accepted contact state, with resistances scaled by R_cell."""
function electrical_resistance_data(case::Case, mech::Union{Nothing,MechState})
    inverse_area = case.mesh["thermal2D collector inverse area"]
    p, n = case.param.PCC, case.param.NCC
    Rcc_p = (p.thickness / p.sig) .* inverse_area.PCC
    Rcc_n = (n.thickness / n.sig) .* inverse_area.NCC
    contact = if case.opt.czm.contact_resistance_enabled
        map_czm_damage_to_thermal(case.mesh["czm"], mech.damage_states,
            size(case.mesh["thermal2D"].element, 1), case.param)
    else
        nothing
    end
    return (; Rcc_p, Rcc_n, contact)
end

# 任务63 R0-c/M0：球体积平均（FE/高斯口径，与 ElectrodeDiffusion 的 r² 质量装配同一
# 积分：q = gs.x²·weight·detJ，c_bar = Σ q_gp·c_h(r_gp)/Σ q_gp = 1ᵀMc/1ᵀM1）。
# 网格必须是 NE/PE 对应的 negative/positive particle 径向网格（Nrn/Nrp 决定），
# 不得使用电极厚度坐标网格。
function particle_volume_average(cs::AbstractVector{Float64}, mesh::Mesh)
    all(isfinite, cs) || throw(ArgumentError("non-finite particle concentration"))
    c_gs = vec(sum(mesh.gs.Ni .* cs[mesh.element[mesh.gs.ele, :]], dims=2))
    q = vec(mesh.gs.x).^2 .* mesh.gs.weight .* mesh.gs.detJ
    den = sum(q)
    isfinite(den) && den > 0 || throw(ArgumentError("invalid particle volume measure"))
    c_bar = dot(c_gs, q) / den
    isfinite(c_bar) || throw(ArgumentError("non-finite particle volume average"))
    return c_bar
end

function solve_multispme_branches!(case, variables, yt, t, mech;
        charge_current_A=nothing, hold_voltage_V=nothing)
    mesh_th = case.mesh["thermal2D"]
    ne = size(mesh_th.element, 1)
    n_chem = case.index["SPMe chemical block length"]
    # 1) 解析状态向量
    # 提取热场
    T_nodes = get_thermal_dofs(yt, case)
    # 提取每个单元的电化学状态（使用 @views 消除拷贝）
    yt_chem = Vector{SubArray{Float64,1}}(undef, ne)
    for e in 1:ne
        offset = (e - 1) * n_chem
        yt_chem[e] = @view yt[(offset + 1):(offset + n_chem)]
    end
    
    # 2) 使用缓存的元素面积（网格不变量）
    areas = case.mesh["thermal2D element area"]
    
    T_e = ElementNodalMean(mesh_th, T_nodes)
    # 3) 分流求解（获取 I_e）
    scale = case.param.scale
    if hold_voltage_V === nothing
        I_app_A = charge_current_A === nothing ? case.opt.Current(t * scale.t0) : charge_current_A
        I_total = Float64(I_app_A / scale.I_typ)
        hold_voltage = nothing
    else
        I_total = nothing
        hold_voltage = Float64(hold_voltage_V / scale.phi)
    end

    variables["thermal2D temperature at nodes"] = T_nodes
    variables["thermal2D element area"] = areas

    t_branch_ns = time_ns()
    electrical = electrical_resistance_data(case, mech)
    variables, I_e, V_cell = solve_branch_currents(case, variables, t, I_total, areas, T_e, nothing;
        yt_chem, electrical, hold_voltage)
    t_branch_s = (time_ns() - t_branch_ns) * 1e-9
    if hold_voltage !== nothing
        I_total = sum(variables["thermal2D element branch current"])
        I_app_A = I_total * scale.I_typ
        isfinite(I_app_A) || error("non-finite fixed-voltage cell current")
    end
    # 结果使用 I1C 尺度；极耳热边界使用分流方程的 I_typ 尺度。
    variables["cell current"] = I_app_A / case.param_dim.cell.I1C
    variables["cell voltage"] = V_cell
    return (; T_nodes, yt_chem, T_e, areas, I_e, I_total, V_cell, electrical, t_branch_s)
end

function CallModel_MultiSPMe(case::Case, yt::Array{Float64}, t::Float64;
        jacobi::String, mech::Union{Nothing,MechState}, collect_output::Bool=true, output_fields=(),
        charge_current_A=nothing, hold_voltage_V=nothing)
    mesh_th = case.mesh["thermal2D"]
    ne = size(mesh_th.element, 1)
    variables = if collect_output
        StandardVariables(case, 1)
    else
        allocate_thermal_source_components!(Dict{String,Union{Array{Float64},Float64}}(), ne, 1)
    end
    (; T_nodes, yt_chem, T_e, areas, I_e, I_total, V_cell, electrical, t_branch_s) =
        solve_multispme_branches!(case, variables, yt, t, mech; charge_current_A, hold_voltage_V)

    # active_elements：电子连接且实际参与分流的支路索引。
    active_idx = findall(==(1.0), variables["thermal2D active_mask"])
    variables["active_elements"] = Float64.(active_idx)
    
    # 4) 并行求解每个单元的SPMe（使用线程本地精简工作区）
    M_elems = Vector{SparseMatrixCSC{Float64,Int64}}(undef, ne)
    K_elems = Vector{SparseMatrixCSC{Float64,Int64}}(undef, ne)
    F_elems = Vector{Vector{Float64}}(undef, ne)
    variables_elems = Vector{Dict{String,Union{Array{Float64},Float64}}}(undef, ne)

    # 预分配线程本地工作区
    nthreads_avail = Threads.nthreads()
    ws_pool = [create_element_workspace(case) for _ in 1:nthreads_avail]

    # 可选：并行化（如果Julia配置了多线程）
    t_spme_ns = time_ns()
    Threads.@threads for e in 1:ne
        tid = Threads.threadid()
        ws_e = ws_pool[tid]
        M_e, K_e, F_e, vars_e = SPMe(case, yt_chem[e], t; e=e, I_e=I_e[e], T_e=T_e[e],jacobi=jacobi, workspace=ws_e)
        M_elems[e] = M_e
        K_elems[e] = K_e
        F_elems[e] = vec(F_e)
        variables_elems[e] = copy_element_results(case, vars_e)
    end
    t_spme_s = (time_ns() - t_spme_ns) * 1e-9
    
    # 5) 装配电化学全局矩阵
    M_chem = blockdiag(M_elems...)
    K_chem = blockdiag(K_elems...)
    F_chem = vcat(F_elems...)
    
    # 6) 计算逐单元热源（调用 ThermalDistributed.jl 中的统一函数)
    t_thermal_ns = time_ns()
    t_czm_model_s = 0.0
    record_czm_summary = collect_output && case.opt.czm.enabled
    record_czm_summary && (t_czm_ns = time_ns())
    variables = compute_heat_sources(case, variables, variables_elems, I_e, T_e, areas; electrical,
        collect_output=collect_output || :heat_sources in output_fields)
    if record_czm_summary
        t_czm_model_s = (time_ns() - t_czm_ns) * 1e-9
        # 记录 CZM 摘要统计
        length(mech.damage_states)==length(case.mesh["czm"].cohesive_elements) || throw(DimensionMismatch("CZM summary damage count"))
        stats = get_damage_statistics(mech.damage_states)
        variables["czm D_max"] = [stats.max_D]
        if case.opt.czm.winding_prestress
            variables["winding prestress"] = [1.0]   # 浮点历史标记；最终结果再解释为功能开启
        end
        variables["czm D_mean"] = [stats.mean_D]
        δ_max_n_vals = [s.δ_max_n for s in mech.damage_states]
        δ_max_eff_vals = [s.δ_max_eff for s in mech.damage_states]
        all(isfinite,δ_max_n_vals) && all(isfinite,δ_max_eff_vals) || throw(ArgumentError("non-finite CZM separation history"))
        variables["czm δ_max_n"] = [maximum(δ_max_n_vals)]
        variables["czm δ_max_eff"] = [maximum(δ_max_eff_vals)]
        variables["czm δ_mean_n"] = [mean(δ_max_n_vals)]
        variables["czm n_fractured"] = [Float64(stats.n_fractured)]
    end

    if collect_output
        record_multispme_element_output!(case, variables, variables_elems)
    end

    # 7) 装配热学矩阵
    MT, KT, FT = ThermalDistributed2D(case, variables)
    # 统一时间尺度：电化学和热模型使用相同时间尺度 t0，时间比为 1
    KT, FT = ThermalDistributed2D_BC(KT, FT, case, t; I_total)
    t_thermal_s = (time_ns() - t_thermal_ns) * 1e-9

    # 8) 全局拼装
    M = blockdiag(M_chem, MT)
    K = blockdiag(K_chem, KT)
    F = [F_chem; FT]

    V_electrochemical = [variables_elems[e]["cell voltage"] for e in 1:ne]
    V_branch_terminal = check_multispme_local_voltages(variables, V_electrochemical, V_cell; collect_output)
    y_phi = Float64[]

    if !collect_output
        selected_variables = Dict{String,Union{Array{Float64},Float64}}(
            name => variables[name] for name in ("cell voltage", "cell current",
                "thermal2D terminal voltage valid", "thermal2D Vsolve status")
        )
        if case.opt.czm.contact_resistance_enabled
            for name in ("thermal2D active_mask", "thermal2D positive contact damage used",
                    "thermal2D negative contact damage used")
                selected_variables[name] = variables[name]
            end
        end
        # Export quantities from this exact operator when requested. Selected temperatures
        # come directly from the accepted state in Results.
        if :current_density in output_fields
            for electrode in ("negative", "positive")
                key = electrode * " electrode interfacial current density"
                selected_variables[key] = [only(vars_e[key]) for vars_e in variables_elems]
            end
        end
        if :electrochemistry in output_fields
            soc_parameters_n = electrode_soc_parameters(case.param.NE, :negative)
            soc_parameters_p = electrode_soc_parameters(case.param.PE, :positive)
            mesh_np = case.mesh["negative particle"]
            mesh_pp = case.mesh["positive particle"]
            theta_n_vol = [particle_volume_average(vec(vars_e["negative particle lithium concentration"]), mesh_np)
                for vars_e in variables_elems]
            theta_p_vol = [particle_volume_average(vec(vars_e["positive particle lithium concentration"]), mesh_pp)
                for vars_e in variables_elems]
            soc_n = electrode_soc.(theta_n_vol, soc_parameters_n...)
            soc_p = electrode_soc.(theta_p_vol, soc_parameters_p...)

            key = "thermal2D element branch current"
            selected_variables[key] = variables[key]
            for electrode in ("negative", "positive")
                surface = electrode * " particle surface lithium concentration"
                selected_variables[surface] = [only(vars_e[surface]) for vars_e in variables_elems]
            end
            selected_variables["thermal2D element theta_n_vol"] = theta_n_vol
            selected_variables["thermal2D element theta_p_vol"] = theta_p_vol
            selected_variables["thermal2D element soc_n"] = soc_n
            selected_variables["thermal2D element soc_p"] = soc_p
        end
        if :heat_sources in output_fields
            for (key, value) in variables
                startswith(key, "thermal2D q_") && (selected_variables[key] = value)
            end
        end
        if :tab_heat_current in output_fields && case.opt.foil_collection_enabled && case.opt.cool_method == "tab"
            for key in ("thermal2D positive tab currents", "thermal2D negative tab currents")
                selected_variables[key] = variables[key]
            end
        end
        return M, K, F, selected_variables, y_phi
    end

    variables["time"] = t
    variables["temperature"] = thermal2D_volume_average_temperature(mesh_th, T_nodes)
    variables["thermal2D temperature at nodes"] = T_nodes
    variables["thermal2D electrochemical voltage"] = V_electrochemical
    variables["thermal2D branch terminal voltage"] = V_branch_terminal
    variables["timing branch solver [s]"] = t_branch_s
    variables["timing spme solve [s]"] = t_spme_s
    variables["timing thermal distributed [s]"] = t_thermal_s
    variables["timing czm model [s]"] = t_czm_model_s
    return M, K, F, variables, y_phi
end

function check_multispme_local_voltages(variables, V_electrochemical, V_cell; collect_output)
    all(isfinite, V_electrochemical) || error("non-finite local electrochemical voltage")
    V_branch_terminal = collect_output ? fill(NaN, length(V_electrochemical)) : nothing
    active_mask = variables["thermal2D active_mask"]
    collector_drop = variables["thermal2D collector voltage drop"]
    contact_drop = variables["thermal2D contact voltage drop"]
    residual = 0.0
    for e in eachindex(V_electrochemical)
        active_mask[e] == 1.0 || continue
        # Transverse collector and contact drops apply at the branch terminal.
        V_branch_terminal_local = V_electrochemical[e] - collector_drop[e] - contact_drop[e]
        residual = max(residual, abs(V_branch_terminal_local - V_cell))
        collect_output && (V_branch_terminal[e] = V_branch_terminal_local)
    end
    residual <= 1e-8 || error("MultiSPMe local voltage mismatch: residual=$residual")
    return V_branch_terminal
end

function sample_multispme_endpoint(case, yt, t, mech)
    variables = Dict{String,Union{Array{Float64},Float64}}()
    (; yt_chem, T_e, I_e, V_cell) = solve_multispme_branches!(case, variables, yt, t, mech)
    # SPMe_variables and the optional particle mechanics produce the same
    # local voltage used in assembly, before either diffusion operator is built.
    local_variables = empty(variables)
    V_electrochemical = Vector{Float64}(undef, length(yt_chem))
    for e in eachindex(yt_chem)
        SPMe_variables(case, yt_chem[e], t; I_app=I_e[e], T_e=T_e[e], workspace=local_variables)
        if case.opt.mechanicalmodel == "full"
            Mechanical(case, local_variables)
        end
        V_electrochemical[e] = local_variables["cell voltage"]
    end
    check_multispme_local_voltages(variables, V_electrochemical, V_cell; collect_output=false)
    return variables
end

function sample_multispme_terminal_voltage(case, yt, t, mech)
    variables = sample_multispme_endpoint(case, yt, t, mech)
    return variables["cell voltage"], require_terminal_voltage(case, variables)
end

function record_multispme_element_output!(case, variables, variables_elems)
    param = case.param
    soc_parameters_n = electrode_soc_parameters(param.NE, :negative)
    soc_parameters_p = electrode_soc_parameters(param.PE, :positive)
    ne = length(variables_elems)
    # 体积平均使用 NE/PE 对应的 particle 径向网格。
    mesh_np = case.mesh["negative particle"]
    mesh_pp = case.mesh["positive particle"]
    element_output_keys = SPMe_element_output_keys(case)
    for e in 1:ne
        vars_e = variables_elems[e]
        for key in element_output_keys
            value = vars_e[key]
            if value isa Float64
                variables[key][e, 1] = value
            else
                n = size(variables[key], 1) ÷ ne
                variables[key][((e - 1) * n + 1):(e * n), 1] = vec(value)
            end
        end
        variables["thermal2D eta_n_e"][e] = vars_e["negative electrode overpotential"][1]
        variables["thermal2D eta_p_e"][e] = vars_e["positive electrode overpotential"][end]
        csn_surf = vars_e["negative particle surface lithium concentration"][1]
        csp_surf = vars_e["positive particle surface lithium concentration"][end]
        variables["thermal2D dUdT_n_e"][e] = param.NE.dUdT(csn_surf)[1]
        variables["thermal2D dUdT_p_e"][e] = param.PE.dUdT(csp_surf)[1]
        cs_n = vars_e["negative particle lithium concentration"]
        cs_p = vars_e["positive particle lithium concentration"]
        # M1（2026-10-12 用户裁决）：生产化学膨胀消费切换为 FE 球体积平均（1ᵀMc/1ᵀM1，
        # 与扩散质量装配同一积分；静置零通量时库存守恒、平均严格不变）。
        # 旧节点均值保留为有界诊断键（*_nodeavg）。
        theta_n_vol = particle_volume_average(vec(cs_n), mesh_np)
        theta_p_vol = particle_volume_average(vec(cs_p), mesh_pp)
        soc_n = electrode_soc(theta_n_vol, soc_parameters_n...)
        soc_p = electrode_soc(theta_p_vol, soc_parameters_p...)
        theta_n_nodeavg = mean(vec(cs_n))
        theta_p_nodeavg = mean(vec(cs_p))
        variables["thermal2D element theta_n_vol"][e] = theta_n_vol
        variables["thermal2D element theta_p_vol"][e] = theta_p_vol
        variables["thermal2D element soc_n"][e] = soc_n
        variables["thermal2D element soc_p"][e] = soc_p
        variables["thermal2D element theta_n_nodeavg"][e] = theta_n_nodeavg
        variables["thermal2D element theta_p_nodeavg"][e] = theta_p_nodeavg
    end
    return nothing
end

function CallModel(case::Case, yt::Array{Float64}, t::Float64;
        jacobi::String, mech::Union{Nothing,MechState}=nothing, collect_output::Bool=true, output_fields=(),
        charge_current_A::Union{Nothing,Real}=nothing, hold_voltage_V::Union{Nothing,Real}=nothing)
    charge_current_A !== nothing && hold_voltage_V !== nothing &&
        throw(ArgumentError("cannot prescribe both current and voltage"))
    charge_current_A === nothing || isfinite(charge_current_A) && charge_current_A < 0 ||
        throw(ArgumentError("prescribed charging current must be finite and negative"))
    hold_voltage_V === nothing || isfinite(hold_voltage_V) && hold_voltage_V > 0 ||
        throw(ArgumentError("held terminal voltage must be finite and positive"))
    if case.opt.per_element_spme
        return CallModel_MultiSPMe(case, yt, t; jacobi, mech, collect_output, output_fields,
            charge_current_A, hold_voltage_V)
    end

    # 单模型模式：与 main 分支逻辑一致
    if case.opt.model == "SPM"
        M, K, F, variables = SPM(case, yt, t; jacobi, charge_current_A, hold_voltage_V)
        y_phi = Float64[]
    elseif case.opt.model == "SPMe"
        M, K, F, variables = SPMe(case, yt, t; jacobi, charge_current_A, hold_voltage_V)
        y_phi = Float64[]
    elseif case.opt.model == "P2D"
        M, K, F, variables, y_phi = P2D(case, yt, t; jacobi, charge_current_A, hold_voltage_V)
    elseif case.opt.model == "sP2D"
        M, K, F, variables, y_phi = sP2D(case, yt, t, jacobi=jacobi)
    else
        error( "Error: $(case.opt.model) model has not been implemented!\n ")
    end
    if case.opt.thermalmodel == "lumped"
        MT, FT = ThermalLumped(case, variables)
        M = blockdiag(M, sparse(MT))
        K = blockdiag(K, sparse(zeros(1,1)))
        F = [F; FT]
    end
    return M, K, F, variables, y_phi
end

"""
    copy_element_results(case, vars_e)

从 workspace Dict 中保留逐单元输出及热源所需的结果。
这些键均由 SPMe_variables / Mechanical 替换赋值，后续 workspace
复用不会原位修改已保存数组；包括 full 模式真实颗粒应力结果。
"""
function copy_element_results(case::Case, vars_e)
    result = Dict{String, Union{Array{Float64},Float64}}(
        key => vars_e[key] for key in SPMe_element_output_keys(case)
    )
    result["cell voltage"] = vars_e["cell voltage"]
    result["temperature"] = vars_e["temperature"]
    return result
end
