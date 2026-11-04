"""
    map_czm_damage_to_thermal(czm_mesh, damage_states, ne_thermal, param)

沿 host_outer_elem → thermal_elem_map 一次归约两极无量纲无损接触电阻和损伤。
每极基准取两面电阻算术平均；每面D沿用既有GP加权平均，再取同极两面最大。
"""
function map_czm_damage_to_thermal(czm_mesh::CohesiveMesh, damage_states::AbstractVector{DamageState},
        ne_thermal::Int, param::Params)
    czm_mesh.czm_submesh !== nothing || error("map_czm_damage_to_thermal: czm_submesh mapping is missing")
    n_coh = length(czm_mesh.cohesive_elements)
    length(damage_states) == n_coh || error(
        "map_czm_damage_to_thermal: damage count $(length(damage_states)) != cohesive count $n_coh")
    ρp = param.PCC.rho_contact::Float64
    ρn = param.NCC.rho_contact::Float64
    # L²/A_cell：界面面积与 rho_contact 共用 A_cell 归一化。
    area_ratio = param.scale.L * param.scale.sig * param.scale.R_cell
    Rp0, Rn0 = zeros(ne_thermal), zeros(ne_thermal)
    # 归约哨兵只用于识别缺覆盖，不作为损伤状态返回。
    Dp, Dn = fill(-Inf, ne_thermal), fill(-Inf, ne_thermal)
    for i in 1:n_coh
        elem = czm_mesh.cohesive_elements[i]
        e = czm_mesh.czm_submesh.thermal_elem_map[elem.host_outer_elem]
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
        mech !== nothing || error("electrical contact requires accepted mechanical state")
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
function particle_volume_average(c::AbstractVector{Float64}, mesh::Mesh)
    all(isfinite, c) || throw(ArgumentError("non-finite particle concentration"))
    c_gs = vec(sum(mesh.gs.Ni .* c[mesh.element[mesh.gs.ele, :]], dims=2))
    q = vec(mesh.gs.x).^2 .* mesh.gs.weight .* mesh.gs.detJ
    den = sum(q)
    isfinite(den) && den > 0 || throw(ArgumentError("invalid particle volume measure"))
    c_bar = dot(c_gs, q) / den
    isfinite(c_bar) || throw(ArgumentError("non-finite particle volume average"))
    return c_bar
end

function CallModel_MultiSPMe(case::Case, yt::Array{Float64}, t::Float64; jacobi::String, mech::Union{Nothing,MechState})
    mesh_th = case.mesh["thermal2D"]
    ne = size(mesh_th.element, 1)
    n_chem = case.index["SPMe chemical block length"]
    nT = mesh_th.nlen
    param = case.param
    
    # 唯一完整输出容器；电化学量由各单元真实结果填入。
    variables = StandardVariables(case, 1)
    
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
    
    Te_prev = zeros(Float64, ne)
    @inbounds for e in 1:ne
        nds = mesh_th.element[e, :]
        Te_prev[e] = sum(T_nodes[nds]) / length(nds)
    end
    # 3) 分流求解（获取 I_e）
    # 使用与 SPMe 变量一致的电流无量纲尺度（param.scale.I_typ）
    I_applied = case.opt.Current(t * case.param.scale.t0)
    I_total = I_applied / case.param.scale.I_typ
    
    # 结果电流沿用 I1C 尺度；分流方程使用上面的 I_typ 尺度。
    variables["cell current"] = I_applied / case.param_dim.cell.I1C
    variables["thermal2D temperature at nodes"] = T_nodes
    variables["thermal2D element area"] = areas

    t_branch_ns = time_ns()
    electrical = electrical_resistance_data(case, mech)
    variables, I_e, Vc = solve_branch_currents(case, variables, t, I_total, areas, Te_prev, nothing;
        yt_chem=yt_chem, electrical=electrical)
    t_branch_s = (time_ns() - t_branch_ns) * 1e-9

    # active_elements：电子连接且实际参与分流的支路索引。
    variables["active_elements"] = Float64.(findall(==(1.0), variables["thermal2D active_mask"]))
    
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
        M_e, K_e, F_e, vars_e = SPMe(case, yt_chem[e], t; e=e, I_e=I_e[e], T_e=Te_prev[e],jacobi=jacobi, workspace=ws_e)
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
    if case.opt.czm.enabled == true && haskey(case.mesh, "czm")
        t_czm_ns = time_ns()
        variables = compute_heat_sources(case, variables, variables_elems, I_e, Te_prev, areas; electrical=electrical)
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
    else
        variables = compute_heat_sources(case, variables, variables_elems, I_e, Te_prev, areas; electrical=electrical)
    end

    # 保存辅助变量（用于调试）；M0：体积平均改用 NE/PE 对应 particle 径向网格
    mesh_np = case.mesh["negative particle"]
    mesh_pp = case.mesh["positive particle"]
    element_output_keys = spme_element_output_keys(case)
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
        cn_surf_e = vars_e["negative particle surface lithium concentration"][1]
        cp_surf_e = vars_e["positive particle surface lithium concentration"][end]
        variables["thermal2D dUdT_n_e"][e] = param.NE.dUdT(cn_surf_e)[1]
        variables["thermal2D dUdT_p_e"][e] = param.PE.dUdT(cp_surf_e)[1]
        csn_data = vars_e["negative particle lithium concentration"]
        csp_data = vars_e["positive particle lithium concentration"]
        # M1（2026-10-12 用户裁决）：生产化学膨胀消费切换为 FE 球体积平均（1ᵀMc/1ᵀM1，
        # 与扩散质量装配同一积分；静置零通量时库存守恒、平均严格不变）。
        # 旧节点均值保留为有界诊断键（*_nodeavg）。
        vol_n = particle_volume_average(vec(csn_data), mesh_np)
        vol_p = particle_volume_average(vec(csp_data), mesh_pp)
        variables["thermal2D element soc_n"][e] = vol_n
        variables["thermal2D element soc_p"][e] = vol_p
        variables["thermal2D element soc_n_vol"][e] = vol_n   # 同一正确值，不再各算一套
        variables["thermal2D element soc_p_vol"][e] = vol_p
        variables["thermal2D element soc_n_nodeavg"][e] = mean(vec(csn_data))
        variables["thermal2D element soc_p_nodeavg"][e] = mean(vec(csp_data))
    end
    variables["thermal2D branch current ratio"] = I_e
    
    # 7) 装配热学矩阵
    MT, KT, FT = ThermalDistributed2D(case, variables)
    # 统一时间尺度：电化学和热模型使用相同时间尺度 t0，时间比为 1
    KT, FT = ThermalDistributed2D_BC(KT, FT, case, t)
    t_thermal_s = (time_ns() - t_thermal_ns) * 1e-9
    
    # 8) 全局拼装
    M = blockdiag(M_chem, MT)
    K = blockdiag(K_chem, KT)
    F = [F_chem; FT]
    
    # 9) 合并 variables（保留关键全局信息）
    # 电压取公共电压 Vc
    variables["cell voltage"] = Vc
    variables["time"] = t
    variables["temperature"] = thermal2D_volume_average_temperature(case.mesh["thermal2D"], T_nodes)  # 体积平均温度
    variables["thermal2D temperature at nodes"] = T_nodes

    # 基础SPMe电压保留BV/体内项；独立金属与接触压降只在端口扣除。
    V0 = [variables_elems[e]["cell voltage"] for e in 1:ne]
    all(isfinite, V0) || error("non-finite local electrochemical voltage")
    variables["thermal2D electrochemical voltage"] = V0
    Vterminal = fill(NaN, ne)
    active_idx = findall(==(1.0), variables["thermal2D active_mask"])
    if !isempty(active_idx)
        for e in active_idx
            Vterminal[e] = V0[e] - variables["thermal2D collector voltage drop"][e] -
                variables["thermal2D contact voltage drop"][e]
        end
        residual = maximum(abs(Vterminal[e] - Vc) for e in active_idx)
        residual <= 1e-8 || error("MultiSPMe local voltage mismatch: residual=$residual")
    end
    variables["thermal2D branch terminal voltage"] = Vterminal
    variables["timing branch solver [s]"] = t_branch_s
    variables["timing spme solve [s]"] = t_spme_s
    variables["timing thermal distributed [s]"] = t_thermal_s
    variables["timing czm model [s]"] = t_czm_model_s
    
    y_phi = Float64[]
    
    return M, K, F, variables, y_phi
end
function CallModel(case::Case, yt::Array{Float64}, t::Float64; jacobi::String, mech::Union{Nothing,MechState}=nothing)
    # 多SPMe模式：由 per_element_spme 控制，直接委托给 CallModel_MultiSPMe
    if case.opt.per_element_spme
        return CallModel_MultiSPMe(case, yt, t; jacobi=jacobi,mech=mech)
    end

    # 单模型模式：与 main 分支逻辑一致
    if case.opt.model == "SPM"
        M, K, F, variables = SPM(case, yt, t, jacobi=jacobi)
        y_phi = Float64[]
    elseif case.opt.model == "SPMe"
        M, K, F, variables = SPMe(case, yt, t, jacobi=jacobi)
        y_phi = Float64[]
    elseif case.opt.model == "P2D"
        M, K, F, variables, y_phi = P2D(case, yt, t, jacobi=jacobi)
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
这些键均由 SPMe_variables / Mechanicaloutput 替换赋值，后续 workspace
复用不会原位修改已保存数组；包括 full 模式真实颗粒应力结果。
"""
function copy_element_results(case::Case, vars_e)
    result = Dict{String, Union{Array{Float64},Float64}}(
        key => vars_e[key] for key in spme_element_output_keys(case)
    )
    result["cell voltage"] = vars_e["cell voltage"]
    result["temperature"] = vars_e["temperature"]
    return result
end
