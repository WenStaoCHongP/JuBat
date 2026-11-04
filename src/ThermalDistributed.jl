function initialize_thermal_matrices!(case::Case)
    mesh = case.mesh["thermal2D"]
    param = case.param  # 只使用无量纲参数
    nnode = mesh.nlen
    ne = size(mesh.element, 1)

    # 高斯积分数据（网格已无量纲，detJ 和 wJ 已是无量纲值）
    Ni = mesh.gs.Ni
    dNdx, dNdy = mesh.gs.dNidx[:, 1:4], mesh.gs.dNidx[:, 5:8]
    wJ = mesh.gs.weight .* mesh.gs.detJ
    Vi, Vj = mesh.element[mesh.gs.ele, :], mesh.element[mesh.gs.ele, :]
    ele_of_gp = mesh.gs.ele

    # setup_thermal2D_mesh guarantees the precomputed geometry.
    fks = case.mesh["thermal2D layer weights"]

    # ========== 质量矩阵 ==========
    rho_c_weights = thermal_capacity_weights_2d(param, fks, ele_of_gp, wJ)
    MT = Assemble(Vi, Vj, Ni, Ni, rho_c_weights, nnode)

    # ========== 刚度矩阵（各向异性）==========
    # 在高斯点旋转得到 Kxx/Kxy/Kyy
    gx, gy = mesh.gs.x[:, 1], mesh.gs.x[:, 2]
    k_xx, k_xy, k_yy = thermal_anisotropic_conductivity_2d(param, fks, ele_of_gp, gx, gy)

    # 加负号与电化学约定统一
    # 网格已无量纲，直接使用 wJ
    cxx = -k_xx .* wJ
    cxy = -k_xy .* wJ
    cyy = -k_yy .* wJ

    KT_xx = Assemble(Vi, Vj, dNdx, dNdx, cxx, nnode)
    KT_xy = Assemble(Vi, Vj, dNdx, dNdy, cxy, nnode)
    KT_yx = Assemble(Vi, Vj, dNdy, dNdx, cxy, nnode)
    KT_yy = Assemble(Vi, Vj, dNdy, dNdy, cyy, nnode)

    KT = KT_xx + KT_xy + KT_yx + KT_yy
    # 参数和最终热网格冻结后缓存于 mesh 并只读；边界处理复制 KT 后再修改。
    case.mesh["thermal2D MT"] = MT
    case.mesh["thermal2D KT"] = KT
    return case
end

function ThermalDistributed2D(case::Case, variables::Dict{String,<:Any})
    mesh = case.mesh["thermal2D"]
    nnode = mesh.nlen
    Ni = mesh.gs.Ni
    wJ = mesh.gs.weight .* mesh.gs.detJ
    Vi = mesh.element[mesh.gs.ele, :]
    ele_of_gp = mesh.gs.ele
    MT = case.mesh["thermal2D MT"]
    KT = case.mesh["thermal2D KT"]
    # ========== 载荷向量 ==========
    FT = zeros(Float64, nnode)
    q_elem = variables["heat_source_fields"]
    q_gs = q_elem[ele_of_gp]
    coeff_f = q_gs .* wJ
    FT .+= Assemble1D(Vi, Ni, coeff_f, nnode)

    return MT, KT, FT
end

function apply_convection_bc(K, F, mesh, is_outer, case; edge_cache=nothing)
    Bi = case.param_dim.scale.h * case.param.cell.lambda_r
    if Bi == 0
        return K, F
    end

    param = case.param
    T_amb = param.cell.T_amb
    s_vals = (-0.577350269189626, 0.577350269189626)
    w_vals = (1.0, 1.0)

    if edge_cache === nothing
        if is_outer === nothing
            edge_cache = case.mesh["thermal2D boundary edges"]
        else
            edge_cache = compute_boundary_edge_cache(mesh, is_outer)
        end
    end

    for (idx, (a, b)) in enumerate(edge_cache.edges)
        J = edge_cache.L_edge[idx] / 2
        ke11, ke12, ke22 = 0.0, 0.0, 0.0
        fe1, fe2 = 0.0, 0.0

        for (s, w) in zip(s_vals, w_vals)
            N1, N2 = 0.5 * (1 - s), 0.5 * (1 + s)
            wt = Bi * w * J
            ke11 += -wt * N1 * N1
            ke12 += -wt * N1 * N2
            ke22 += -wt * N2 * N2
            fe1 += wt * T_amb * N1
            fe2 += wt * T_amb * N2
        end
        K[a, a] += ke11; K[a, b] += ke12
        K[b, a] += ke12; K[b, b] += ke22
        F[a] += fe1; F[b] += fe2
    end
    return K, F
end

# 节点组沿弧向的 Voronoi 弧长权重（首末半段；单节点权重 1）——tab 导热锚定与
# 极耳产热共用的分配权重（任务 50 提取，算法与原内联版逐字相同）
function nodal_arc_weights(mesh, nodes)
    n_nodes = length(nodes)
    arc_lengths = zeros(Float64, n_nodes)
    if n_nodes == 1
        arc_lengths[1] = 1.0
    else
        coords = [mesh.node[n, :] for n in nodes]
        for i in 1:n_nodes
            if i == 1
                arc_lengths[i] = norm(coords[2] - coords[1]) / 2.0
            elseif i == n_nodes
                arc_lengths[i] = norm(coords[i] - coords[i-1]) / 2.0
            else
                arc_lengths[i] = (norm(coords[i] - coords[i-1]) + norm(coords[i+1] - coords[i])) / 2.0
            end
        end
    end
    return arc_lengths
end

function apply_cool_method(K, F, mesh, case, t::Float64)
    cool_method = case.opt.cool_method
    if cool_method == "none"
        return K, F
    elseif cool_method == "surface"
        param = case.param
        Bi = case.param_dim.scale.h
        conv_factor = 2.0 * Bi * param.cell.lambda_r / param.cell.width

        ngs = length(mesh.gs.detJ)
        Ni = mesh.gs.Ni
        wJ = mesh.gs.weight .* mesh.gs.detJ
        ele = mesh.gs.ele
        nn_per_elem = size(mesh.element, 2)

        for g in 1:ngs
            nodes = mesh.element[ele[g], :]
            wt = conv_factor * wJ[g]
            for i in 1:nn_per_elem
                ni = nodes[i]
                Ni_g = Ni[g, i]
                for j in 1:nn_per_elem
                    nj = nodes[j]
                    Nj_g = Ni[g, j]
                    K[ni, nj] -= wt * Ni_g * Nj_g
                end
                F[ni] += wt * param.cell.T_amb * Ni_g
            end
        end
        return K, F
    elseif cool_method == "tab"
        pos_idx, neg_idx = jellyroll_tab_node_indices(mesh, case.param)
        tab_nodes = unique(vcat(pos_idx, neg_idx))
        if isempty(tab_nodes)
            return K, F
        end

        param = case.param
        arc_lengths = nodal_arc_weights(mesh, tab_nodes)

        total_arc_length = sum(arc_lengths)
        if total_arc_length < 1e-12
            return K, F
        end

        for (i, n) in enumerate(tab_nodes)
            weight = arc_lengths[i] / total_arc_length
            coeff = param.tab.h * param.cell.lambda_r * param.tab.area * weight / param.cell.width
            K[n, n] -= coeff
            F[n] += coeff * param.cell.T_amb
        end

        # —— 极耳电阻产热（任务 50）：P_ear = (I*/N)²·R*，逐耳注入自己的节点组 ——
        # 拓展锚点：几何→电阻在 R* 两行、电流均分在 n_ears、节点分组在 groups；
        # 异构几何/温度耦合不均分未来只改对应入口
        tstar = param.tab.thickness
        I_star = case.opt.Current(t * case.param.scale.t0) / case.param.scale.I_typ
        R_pos = param.tab.length / (param.tab.sig_pos * param.tab.width * tstar)
        R_neg = param.tab.length / (param.tab.sig_neg * param.tab.width * tstar)
        pos_groups, neg_groups = jellyroll_tab_node_groups(mesh, param)
        for (groups, R_tab) in ((pos_groups, R_pos), (neg_groups, R_neg))
            n_ears = length(groups)
            n_ears > 0 || continue
            p_ear = (I_star / n_ears)^2 * R_tab * param.tab.power_scale
            for group in groups
                isempty(group) && continue
                weights = nodal_arc_weights(mesh, group)
                wsum = sum(weights)
                wsum > 0.0 || continue
                for (i, n) in enumerate(group)
                    F[n] += p_ear * weights[i] / wsum
                end
            end
        end
        return K, F
    end

    return K, F
end

function ThermalDistributed2D_BC(KT, FT, case::Case, t::Float64)
    mesh = case.mesh["thermal2D"]
    # 只做一次 copy（消除三重 copy → 单次 copy）
    K = copy(KT)
    F = copy(FT)

    # ============== [v2 修订 2026-07-21] 界面热阻暂禁用（spec §2.4）==========================
    # 原代码：按 CZM 损伤状态 D 与分离 δ_n 调整界面传热系数 h_eff，修改 K 矩阵。
    # 禁用原因：CZM 损伤场与温度场双向耦合会让参数空间与收敛行为同时变化，
    #          难以独立验证 CZM 本构是否解决 δ_sim 过小问题。
    # 恢复前提：恢复未合并热网格拓扑，启用本块，并重新验证双向耦合与收敛行为。
    # =========================================================================================
    # if case.opt.czm.enabled
    #     czm_mesh = case.mesh["czm"]
    #     param = case.param
    #     for (elem_idx, czm_elem) in enumerate(czm_mesh.cohesive_elements)
    #         state = accepted.mech.damage_states[elem_idx]
    #         D = state.D
    #         δ_n = state.δ_max_n
    #         ip = collector_params(param, czm_elem.interface_type)
    #         h_eff_nd = compute_gap_conductance(D, δ_n, ip, param)
    #         coeff = h_eff_nd * czm_elem.length
    #         n_bot = czm_elem.nodes_bottom
    #         n_top = czm_elem.nodes_top
    #         for (nb, nt) in zip(n_bot, n_top)
    #             K[nb, nb] -= coeff
    #             K[nb, nt] += coeff
    #             K[nt, nb] += coeff
    #             K[nt, nt] -= coeff
    #         end
    #     end
    # end

    # 使用 setup_thermal2D_mesh 预计算的边界缓存。
    K, F = apply_convection_bc(K, F, mesh, nothing, case; edge_cache=case.mesh["thermal2D boundary edges"])
    K, F = apply_cool_method(K, F, mesh, case, t)
    return K, F
end

function ThermalDistributed2D_Ring(case::Case, variables::Dict{String,Any})
    mesh = case.mesh["thermal2D"]
    param = case.param  # 使用无量纲参数
    nnode = mesh.nlen
    ne = size(mesh.element, 1)

    Ni = mesh.gs.Ni
    dNdx, dNdy = mesh.gs.dNidx[:, 1:4], mesh.gs.dNidx[:, 5:8]
    wJ = mesh.gs.weight .* mesh.gs.detJ
    Vi, Vj = mesh.element[mesh.gs.ele, :], mesh.element[mesh.gs.ele, :]
    ele_of_gp = mesh.gs.ele

    # C* = param.cell.heat_Q, V* = param.cell.volume, (ρc)* = C* / V*
    rho_c_nd = param.cell.heat_Q / param.cell.volume

    # Mass matrix（网格已无量纲，直接使用 wJ）
    coeff_m = rho_c_nd .* wJ
    MT = Assemble(Vi, Vj, Ni, Ni, coeff_m, nnode)

    # Anisotropic conductivity in polar form
    gx, gy = mesh.gs.x[:, 1], mesh.gs.x[:, 2]
    ngs = size(Ni, 1)
    dNdr = zeros(Float64, ngs, 4)
    dNdtheta = zeros(Float64, ngs, 4)
    @inbounds for g in 1:ngs
        theta = atan(gy[g], gx[g])
        c, s = cos(theta), sin(theta)
        dNdx_g = dNdx[g, :]
        dNdy_g = dNdy[g, :]
        dNdr[g, :] = c .* dNdx_g .+ s .* dNdy_g
        dNdtheta[g, :] = -s .* dNdx_g .+ c .* dNdy_g
    end

    # Stiffness matrix（网格已无量纲）
    cr = -param.cell.lambda_r .* wJ
    ct = -param.cell.lambda_t .* wJ

    KT_r = Assemble(Vi, Vj, dNdr, dNdr, cr, nnode)
    KT_t = Assemble(Vi, Vj, dNdtheta, dNdtheta, ct, nnode)
    KT = KT_r + KT_t

    # Load vector（热源已无量纲）
    FT = zeros(Float64, nnode)
    q_elem = variables["heat_source_fields"]
    q_gs = q_elem[ele_of_gp]
    coeff_f = q_gs .* wJ
    FT .+= Assemble1D(Vi, Ni, coeff_f, nnode)

    return MT, KT, FT
end

function ThermalRing2D_BC(KT, FT, case::Case, outer_nodes, t::Float64)
    mesh = case.mesh["thermal2D"]
    is_outer = falses(mesh.nlen)
    for n in outer_nodes
        is_outer[n] = true
    end
    return apply_convection_bc(KT, FT, mesh, is_outer, case)
end

function compute_heat_sources(case::Case, variables::Dict,variables_elems::Vector{<:Dict},I_e::Vector{Float64}, T_e::Vector{Float64},areas::Vector{Float64}; electrical)
    mesh = case.mesh["thermal2D"]
    ne = size(mesh.element, 1)
    param = case.param

    fks = case.mesh["thermal2D layer weights"]
    area_sum = sum(areas)
    a = areas / area_sum
    # L²/A_cell：将电化学原始热源尺度转换为 FEM 的 P_ref/L³ 尺度。
    area_ratio = param.scale.L * param.scale.sig * param.scale.R_cell

    I_branch = variables["thermal2D element branch current"]
    collector_power_p = I_branch .* (I_branch .* electrical.Rcc_p)
    collector_power_n = I_branch .* (I_branch .* electrical.Rcc_n)
    contact_power = zeros(Float64, ne)
    if case.opt.czm.contact_resistance_enabled
        contact_drop = variables["thermal2D contact voltage drop"]
        connected_mask = variables["thermal2D electronic connected mask"]
        for e in 1:ne
            if connected_mask[e] == 1.0
                contact_power[e] = I_branch[e] * contact_drop[e]
            end
        end
    end
    all(x -> isfinite(x) && x >= 0.0, collector_power_p) &&
        all(x -> isfinite(x) && x >= 0.0, collector_power_n) &&
        all(x -> isfinite(x) && x >= 0.0, contact_power) || error("invalid collector or contact power result")

    # 从 variables 获取预分配的数组
    q_rxn_ne = variables["thermal2D q_rxn_ne"]
    q_rev_ne = variables["thermal2D q_rev_ne"]
    q_ohm_s_ne = variables["thermal2D q_ohm_s_ne"]
    q_ohm_e_ne = variables["thermal2D q_ohm_e_ne"]
    q_sp = variables["thermal2D q_sp"]
    q_rxn_pe = variables["thermal2D q_rxn_pe"]
    q_rev_pe = variables["thermal2D q_rev_pe"]
    q_ohm_s_pe = variables["thermal2D q_ohm_s_pe"]
    q_ohm_e_pe = variables["thermal2D q_ohm_e_pe"]
    q_pcc = variables["thermal2D q_pcc"]
    q_ncc = variables["thermal2D q_ncc"]
    q_contact = variables["thermal2D q_contact"]
    q_el = zeros(Float64, ne)
    q_mix_ne = variables["thermal2D q_mix_ne"]
    q_mix_pe = variables["thermal2D q_mix_pe"]
    fill!(q_mix_ne, 0.0)
    fill!(q_mix_pe, 0.0)

    # 材料参数（已无量纲）
    as_n, as_p = param.NE.as, param.PE.as
    sig_n_eff = param.NE.sig * param.NE.eps_s
    sig_p_eff = param.PE.sig * param.PE.eps_s

    q_total = zeros(Float64, ne)

    for e in 1:ne
        # 获取逐单元电化学变量
        vars_e = variables_elems[e]
        eta_n = vars_e["negative electrode overpotential"][1]
        eta_p = vars_e["positive electrode overpotential"][end]
        j_n = vars_e["negative electrode interfacial current density"]
        j_p = vars_e["positive electrode interfacial current density"]
        cn_surf = vars_e["negative particle surface lithium concentration"][1]
        cp_surf = vars_e["positive particle surface lithium concentration"][end]
        ce_n_gs = vars_e["electrolyte lithium concentration at negative electrode Gauss point"]
        ce_p_gs = vars_e["electrolyte lithium concentration at positive electrode Gauss point"]
        ce_sp_gs = vars_e["electrolyte lithium concentration at separator Gauss point"]
        mesh_ne = case.mesh["negative electrode"]
        mesh_pe = case.mesh["positive electrode"]
        mesh_sp = case.mesh["separator"]

        T = T_e[e]
        I_local = I_e[e]

        # 电导率（温度相关，无量纲）
        kappa_ne_gs = param.EL.kappa(ce_n_gs, T) * param.NE.eps ^ param.NE.brugg
        kappa_pe_gs = param.EL.kappa(ce_p_gs, T) * param.PE.eps ^ param.PE.brugg
        kappa_sp_gs = param.EL.kappa(ce_sp_gs, T) * param.SP.eps ^ param.SP.brugg
        kappa_ne_av = IntV(kappa_ne_gs, mesh_ne) / param.NE.thickness
        kappa_pe_av = IntV(kappa_pe_gs, mesh_pe) / param.PE.thickness
        kappa_sp_av = IntV(kappa_sp_gs, mesh_sp) / param.SP.thickness
        csn_av = IntV(ce_n_gs, mesh_ne) / param.NE.thickness
        csp_av = IntV(ce_p_gs, mesh_pe) / param.PE.thickness
        # 计算各层热源分量（无量纲）
        # 负极层
        Q_rxn_NE = as_n * abs(j_n) * abs(eta_n)
        Q_rev_NE = as_n * j_n * T * param.NE.dUdT(cn_surf)[1]
        Q_ohm_s_NE = I_local^2 / (3.0 * sig_n_eff)
        Q_ohm_e_NE = I_local^2 / (3.0 * kappa_ne_av)

        # 隔膜层
        Q_SP = I_local^2 / kappa_sp_av

        # 正极层
        Q_rxn_PE = as_p * abs(j_p) * abs(eta_p)
        Q_rev_PE = as_p * j_p * T * param.PE.dUdT(cp_surf)[1]
        Q_ohm_s_PE = I_local^2 / (3.0 * sig_p_eff)
        Q_ohm_e_PE = I_local^2 / (3.0 * kappa_pe_av)

        # 集流体对应完整箔层的无量纲体热源，直接使用 FEM 热源尺度。
        V_th = areas[e] * param.cell.width
        Q_pcc = collector_power_p[e] / (V_th * fks[e,4])
        Q_ncc = collector_power_n[e] / (V_th * fks[e,5])

        #电解液修正
        Q_EL = -I_local * 2.0 * T * (1 - param.EL.tplus) * (csp_av - csn_av) / param.EL.ce0

        # 按层权重分配并存储（无量纲）
        q_rxn_ne[e] = fks[e,1] * Q_rxn_NE
        q_rev_ne[e] = fks[e,1] * Q_rev_NE
        q_ohm_s_ne[e] = fks[e,1] * Q_ohm_s_NE
        q_ohm_e_ne[e] = fks[e,1] * Q_ohm_e_NE
        q_sp[e] = fks[e,2] * Q_SP
        q_rxn_pe[e] = fks[e,3] * Q_rxn_PE
        q_rev_pe[e] = fks[e,3] * Q_rev_PE
        q_ohm_s_pe[e] = fks[e,3] * Q_ohm_s_PE
        q_ohm_e_pe[e] = fks[e,3] * Q_ohm_e_PE
        if case.opt.mix
            q_mix_ne[e] = fks[e,1] * particle_mixing_heat_source(param.NE, case.mesh["negative particle"],
                vec(vars_e["negative particle lithium concentration"]), T, param.cell.T0)
            q_mix_pe[e] = fks[e,3] * particle_mixing_heat_source(param.PE, case.mesh["positive particle"],
                vec(vars_e["positive particle lithium concentration"]), T, param.cell.T0)
        end
        # I_e is a local density; a_e converts Q_EL to signed branch power.
        P_EL = a[e] * Q_EL
        q_pcc[e] = fks[e,4] * Q_pcc
        q_ncc[e] = fks[e,5] * Q_ncc
        q_contact[e] = contact_power[e] / V_th
        isfinite(P_EL) || throw(ArgumentError("invalid Q_EL power"))
        # Combined full NE/PE coating volume; this is not a surviving-material volume.
        f_nepe = fks[e,1] + fks[e,3]
        V_nepe = V_th * f_nepe
        q_el[e] = f_nepe * (P_EL / V_nepe) / area_ratio

        # 电化学热项沿用原始尺度；独立金属/接触功率已直接转换到FEM热源尺度。
        q_total[e] = q_rxn_ne[e] + q_rev_ne[e] + q_ohm_s_ne[e] + q_ohm_e_ne[e] + q_sp[e] + q_rxn_pe[e] + q_rev_pe[e] + q_ohm_s_pe[e] + q_ohm_e_pe[e] + q_el[e]
        if case.opt.mix
            q_total[e] += q_mix_ne[e] + q_mix_pe[e]
        end
    end

    all(isfinite, q_pcc) && all(isfinite, q_ncc) && all(isfinite, q_contact) ||
        error("non-finite collector/contact thermal source")
    # 写入 variables
    variables["thermal2D positive collector power"] = collector_power_p
    variables["thermal2D negative collector power"] = collector_power_n
    variables["thermal2D collector power"] = collector_power_p .+ collector_power_n
    variables["thermal2D contact power"] = contact_power
    # Normalize every component, including Q_EL, to the FEM scale P_ref/L^3.
    variables["thermal2D q_collector"] = q_pcc + q_ncc
    variables["heat_source_fields"] = q_total * area_ratio +
        variables["thermal2D q_collector"] + q_contact
    variables["thermal2D q_el"] = q_el * area_ratio
    variables["thermal2D q_rxn_ne"] = q_rxn_ne * area_ratio
    variables["thermal2D q_rev_ne"] = q_rev_ne * area_ratio
    variables["thermal2D q_ohm_s_ne"] = q_ohm_s_ne * area_ratio
    variables["thermal2D q_ohm_e_ne"] = q_ohm_e_ne * area_ratio
    variables["thermal2D q_sp"] = q_sp * area_ratio
    variables["thermal2D q_rxn_pe"] = q_rxn_pe * area_ratio
    variables["thermal2D q_rev_pe"] = q_rev_pe * area_ratio
    variables["thermal2D q_ohm_s_pe"] = q_ohm_s_pe * area_ratio
    variables["thermal2D q_ohm_e_pe"] = q_ohm_e_pe * area_ratio
    variables["thermal2D q_pcc"] = q_pcc
    variables["thermal2D q_ncc"] = q_ncc
    variables["thermal2D q_mix_ne"] = q_mix_ne * area_ratio
    variables["thermal2D q_mix_pe"] = q_mix_pe * area_ratio
    variables["total heat source"] = [dot(variables["heat_source_fields"], areas)]

    return variables
end

# Gibbs-form mixing term in the existing source stage. SetCase restricts ON to the none diffusion operator.
function particle_mixing_heat_source(electrode::Electrode, mesh::Mesh, c::AbstractVector{Float64}, T::Float64, T0::Float64)
    c_local = c[mesh.element[mesh.gs.ele,:]]
    c_gp = vec(sum(mesh.gs.Ni .* c_local; dims=2))
    gradient = vec(sum(mesh.gs.dNidx .* c_local; dims=2))
    # PyBaMM form uses the OCP derivative at the actual source temperature: U_ref'+(T-T0)*alpha'.
    dUdx_T = electrode.dUdx.(c_gp) .+ (T-T0) .* electrode.d2UdxdT.(c_gp)
    Ds = electrode.Ds * Arrhenius(electrode.Eac_D, 1.0) # Same frozen none cache as SPMe.
    integral = sum(dUdx_T .* gradient.^2 .* vec(mesh.gs.x).^2 .* mesh.gs.weight .* mesh.gs.detJ)
    # Raw electrochemical heat scale; fks and L^2/Acell are applied once by the caller.
    heat = -3electrode.eps_s * Ds / electrode.rs^3 * integral
    isfinite(heat) || error("non-finite particle mixing Gibbs heat source")
    return heat
end

