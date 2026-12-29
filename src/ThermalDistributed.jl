function initialize_thermal_matrices!(case::Case)
    mesh = case.mesh["thermal2D"]
    param = case.param  # 只使用无量纲参数
    nnode = mesh.nlen
    ne = size(mesh.element, 1)

    # 高斯积分数据（网格已无量纲，detJ 和 wJ 已是无量纲值）
    Ni = mesh.gs.Ni
    dNdx, dNdy = mesh.gs.dNidx[:, 1:4], mesh.gs.dNidx[:, 5:8]
    wJ = mesh.gs.weight .* mesh.gs.detJ
    Vi = mesh.element[mesh.gs.ele, :]
    ele_of_gp = mesh.gs.ele

    # setup_thermal2D_mesh guarantees the precomputed geometry.
    fks = case.mesh["thermal2D layer weights"]

    # ========== 质量矩阵 ==========
    rho_c_weights = thermal_capacity_weights_2d(param, fks, ele_of_gp, wJ)
    MT = Assemble(Vi, Vi, Ni, Ni, rho_c_weights, nnode)

    # ========== 刚度矩阵（各向异性）==========
    # 在高斯点旋转得到 Kxx/Kxy/Kyy
    gx, gy = mesh.gs.x[:, 1], mesh.gs.x[:, 2]
    k_xx, k_xy, k_yy = thermal_anisotropic_conductivity_2d(param, fks, ele_of_gp, gx, gy)

    # 加负号与电化学约定统一
    # 网格已无量纲，直接使用 wJ
    cxx = -k_xx .* wJ
    cxy = -k_xy .* wJ
    cyy = -k_yy .* wJ

    KT_xx = Assemble(Vi, Vi, dNdx, dNdx, cxx, nnode)
    KT_xy = Assemble(Vi, Vi, dNdx, dNdy, cxy, nnode)
    KT_yx = Assemble(Vi, Vi, dNdy, dNdx, cxy, nnode)
    KT_yy = Assemble(Vi, Vi, dNdy, dNdy, cyy, nnode)

    KT = KT_xx + KT_xy + KT_yx + KT_yy
    # 参数和最终热网格冻结后缓存于 mesh 并只读；边界处理复制 KT 后再修改。
    case.mesh["thermal2D MT"] = MT
    case.mesh["thermal2D KT"] = KT
    if case.opt.model == "SPMe" && case.opt.per_element_spme && case.opt.thermalmodel == "distributed2D"
        M_element = case.mesh["SPMe element mass"]
        case.mesh["MultiSPMe mass"] = blockdiag(fill(M_element, ne)..., MT)
    end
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
    q_elem = variables["heat_source_fields"]
    q_gs = q_elem[ele_of_gp]
    coeff_f = q_gs .* wJ
    FT = Assemble1D(Vi, Ni, coeff_f, nnode)

    if case.opt.foil_collection_enabled
        foil = foil_collection_heat_components(case, variables["thermal2D element branch current"])
        q_foil = foil.along_s .+ foil.along_z
        FT .+= Assemble1D(Vi, Ni, q_foil[ele_of_gp] .* wJ, nnode)
        variables["thermal2D q_foil_collection"] = q_foil
        if case.opt.cool_method == "tab"
            variables["thermal2D positive tab currents"] = foil.tab_currents.positive
            variables["thermal2D negative tab currents"] = foil.tab_currents.negative
            tab = case.param.tab
            sheets = case.mesh["thermal2D foil sheets"]
            all(x -> isfinite(x) && x > 0, (tab.length, tab.thickness)) ||
                throw(ArgumentError("tab heat requires positive finite tab length and thickness"))
            for (sheet, current, conductivity) in
                    ((sheets.positive, foil.tab_currents.positive, tab.sig_pos),
                     (sheets.negative, foil.tab_currents.negative, tab.sig_neg))
                sheet === nothing && continue
                isfinite(conductivity) && conductivity > 0 ||
                    throw(ArgumentError("tab heat requires positive finite conductivity"))
                sheet.tab_heat_weights === nothing && throw(ArgumentError(
                    "tab heat requires distinct weld windows on each foil; overlapping or touching windows found"))
                resistance = tab.length / (conductivity * tab.width * tab.thickness)
                # I*²R* is P/P_ref. Divide by H/L for a cross-section nodal load.
                power = (resistance * tab.power_scale) .* abs2.(current)
                all(x -> isfinite(x) && x >= 0, power) || error("invalid tab Joule heat")
                FT .+= sheet.tab_heat_weights * power
            end
        end
    end

    return MT, KT, FT
end

function foil_axis_matrices(lengths)
    stiffness = 1.0 ./ lengths
    mass = lengths ./ 6
    return sparse(SymTridiagonal(vcat(stiffness, 0.0) + vcat(0.0, stiffness), -stiffness)),
        sparse(SymTridiagonal(2 .* (vcat(mass, 0.0) + vcat(0.0, mass)), mass))
end

function build_foil_sheet(s_lengths, parent_elements, grounded_s, height, nz, conductivity, leading;
        weld_ranges=(1:length(grounded_s),))
    all(h -> isfinite(h) && h > 0, s_lengths) || throw(ArgumentError("foil collection: invalid foil segment length"))
    ns = length(s_lengths) + 1
    dz = height / nz
    ks, ms = foil_axis_matrices(s_lengths)
    kz, mz = foil_axis_matrices(fill(dz, nz))
    # Tensor-product Q1 on the developed foil. Insulated edges have natural zero flux.
    operator = conductivity .* (kron(mz, ks) + kron(kz, ms))
    grounded = leading ? grounded_s .+ ns * nz : grounded_s
    free = setdiff(1:(ns * (nz + 1)), grounded)
    factor = cholesky(Symmetric(operator[free, free]))

    ne = last(parent_elements)
    mother_lengths = zeros(ne)
    for k in eachindex(s_lengths)
        mother_lengths[parent_elements[k]] += s_lengths[k]
    end
    # Integrate a uniform source on each parent patch against the four Q1 functions.
    weights = s_lengths ./ (2 .* mother_lengths[parent_elements])
    injection_s = sparse(vcat(1:ns-1, 2:ns), vcat(parent_elements, parent_elements),
        vcat(weights, weights), ns, ne)
    z_fraction = vcat(0.5, ones(nz - 1), 0.5) ./ nz
    ground_operator = operator[grounded, free]
    return (; s_lengths, parent_elements, dz, conductivity, grounded, free, factor, injection_s, z_fraction,
        weld_ranges, ground_operator)
end

function foil_sheet_potential(sheet, I_branch)
    injection = (sheet.injection_s * I_branch) .* transpose(sheet.z_fraction)
    potential = zeros(size(injection))
    potential[sheet.free] = sheet.factor \ injection[sheet.free]
    return (; potential, injection)
end

function foil_sheet_power(sheet, I_branch)
    (; potential, injection) = foil_sheet_potential(sheet, I_branch)
    # Grounded potentials vanish. The negative Dirichlet reaction is current into the tab.
    outflow = injection[sheet.grounded] - sheet.ground_operator * potential[sheet.free]
    tab_currents = [sum(@view outflow[rows]) for rows in sheet.weld_ranges]
    all(isfinite, tab_currents) || error("non-finite foil weld current")
    along_s, along_z = zeros(length(I_branch)), zeros(length(I_branch))
    for k in eachindex(sheet.s_lengths)
        e = sheet.parent_elements[k]
        ds, dz = sheet.s_lengths[k], sheet.dz
        for j in 1:length(sheet.z_fraction)-1
            v00, v10 = potential[k, j], potential[k+1, j]
            v01, v11 = potential[k, j+1], potential[k+1, j+1]
            s0, s1 = v10 - v00, v11 - v01
            z0, z1 = v01 - v00, v11 - v10
            # Exact Q1 integration of each squared in-plane potential gradient.
            along_s[e] += (sheet.conductivity * dz / (3 * ds)) * (s0^2 + s0 * s1 + s1^2)
            along_z[e] += (sheet.conductivity * ds / (3 * dz)) * (z0^2 + z0 * z1 + z1^2)
        end
    end
    return (; along_s, along_z, tab_currents)
end

function foil_collection_heat_components(case::Case, I_branch)
    sheets = case.mesh["thermal2D foil sheets"]
    areas = case.mesh["thermal2D element area"]
    I_branch isa AbstractVector && length(I_branch) == length(areas) ||
        throw(DimensionMismatch("foil collection requires one current per thermal element"))
    all(isfinite, I_branch) || throw(ArgumentError("foil collection requires finite branch current"))

    positive = foil_sheet_power(sheets.positive, I_branch)
    volume = areas .* case.param.cell.width
    along_s, along_z = positive.along_s, positive.along_z
    negative_tab_currents = Float64[]
    if sheets.negative !== nothing
        negative = foil_sheet_power(sheets.negative, -I_branch)
        along_s .+= negative.along_s
        along_z .+= negative.along_z
        negative_tab_currents = negative.tab_currents
    end
    along_s ./= volume
    along_z ./= volume
    all(isfinite, along_s) && all(isfinite, along_z) || error("non-finite foil collection heat source")
    tab_currents = (positive=positive.tab_currents, negative=negative_tab_currents)
    return (; along_s, along_z, tab_currents)
end

function foil_collection_heat(case::Case, I_branch)
    q = foil_collection_heat_components(case, I_branch)
    return q.along_s .+ q.along_z
end

function apply_convection_bc(K, F, mesh, is_outer, case; edge_cache=nothing)
    param = case.param
    Bi = param.scale.h * param.cell.lambda_r
    if Bi == 0
        return K, F
    end

    T_amb_nd = param.cell.T_amb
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
            fe1 += wt * T_amb_nd * N1
            fe2 += wt * T_amb_nd * N2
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

# Each weld receives its own hA, distributed by the nodal arc lengths of that weld.
function tab_cooling_group_shares(mesh, groups)
    weights = [nodal_arc_weights(mesh, group) for group in groups]
    arc_sums = sum.(weights)
    for (group_weights, arc_sum) in zip(weights, arc_sums)
        arc_sum > 0.0 || continue
        group_weights ./= arc_sum
    end
    return weights
end

function apply_cool_method(K, F, mesh, case, t::Float64; I_total=nothing)
    cool_method = case.opt.cool_method
    if cool_method == "none"
        return K, F
    elseif cool_method == "surface"
        param = case.param
        Bi = param.scale.h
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
        seed_theta = case.mesh["thermal2D seed theta"]
        pos_groups, neg_groups = jellyroll_tab_node_groups(mesh, case.param, seed_theta)
        groups = [pos_groups; neg_groups]
        all(isempty, groups) && return K, F

        param = case.param
        isfinite(param.tab.h) && param.tab.h >= 0 ||
            throw(ArgumentError("tab cooling requires a nonnegative finite tab.h and tab Biot number"))
        shares = tab_cooling_group_shares(mesh, groups)
        ear_coeff = param.tab.h * param.cell.lambda_r * param.tab.area / param.cell.width

        for (group, weights) in zip(groups, shares)
            for (n, weight) in zip(group, weights)
                coeff = ear_coeff * weight
                K[n, n] -= coeff
                F[n] += coeff * param.cell.T_amb
            end
        end

        case.opt.foil_collection_enabled && return K, F

        # 未启用箔汇流时，沿用每极总电流按极耳数均分的热边界。
        tstar = param.tab.thickness
        # 独立热求解仍按自己的外加电流；耦合算子传入本次求得的总流。
        if I_total === nothing
            I_total = case.opt.Current(t * param.scale.t0) / param.scale.I_typ
        end
        R_pos = param.tab.length / (param.tab.sig_pos * param.tab.width * tstar)
        R_neg = param.tab.length / (param.tab.sig_neg * param.tab.width * tstar)
        for (groups, R_tab) in ((pos_groups, R_pos), (neg_groups, R_neg))
            n_ears = length(groups)
            n_ears > 0 || continue
            p_ear = (I_total / n_ears)^2 * R_tab * param.tab.power_scale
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

function ThermalDistributed2D_BC(KT, FT, case::Case, t::Float64; I_total=nothing)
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
    K, F = apply_cool_method(K, F, mesh, case, t; I_total)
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
    Vi = mesh.element[mesh.gs.ele, :]
    ele_of_gp = mesh.gs.ele

    # C* = param.cell.heat_Q, V* = param.cell.volume, (ρc)* = C* / V*
    rho_c_nd = param.cell.heat_Q / param.cell.volume

    # Mass matrix（网格已无量纲，直接使用 wJ）
    coeff_m = rho_c_nd .* wJ
    MT = Assemble(Vi, Vi, Ni, Ni, coeff_m, nnode)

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

    KT_r = Assemble(Vi, Vi, dNdr, dNdr, cr, nnode)
    KT_t = Assemble(Vi, Vi, dNdtheta, dNdtheta, ct, nnode)
    KT = KT_r + KT_t

    # Load vector（热源已无量纲）
    q_elem = variables["heat_source_fields"]
    q_gs = q_elem[ele_of_gp]
    coeff_f = q_gs .* wJ
    FT = Assemble1D(Vi, Ni, coeff_f, nnode)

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

function compute_heat_sources(case::Case, variables::Dict, variables_elems::Vector{<:Dict},
        I_e::Vector{Float64}, T_e::Vector{Float64}, areas::Vector{Float64}; electrical, collect_output::Bool=true)
    mesh = case.mesh["thermal2D"]
    ne = size(mesh.element, 1)
    param = case.param

    fks = case.mesh["thermal2D layer weights"]
    area_sum = sum(areas)
    area_fraction = areas / area_sum
    # L²/A_cell：将电化学原始热源尺度转换为 FEM 的 P_ref/L³ 尺度。
    area_ratio = param.scale.L * param.scale.sig * param.scale.R_cell

    I_branch = variables["thermal2D element branch current"]
    P_collector_p = I_branch .* (I_branch .* electrical.Rcc_p)
    P_collector_n = I_branch .* (I_branch .* electrical.Rcc_n)
    P_contact = zeros(Float64, ne)
    if case.opt.czm.contact_resistance_enabled
        contact_drop = variables["thermal2D contact voltage drop"]
        connected_mask = variables["thermal2D electronic connected mask"]
        for e in 1:ne
            if connected_mask[e] == 1.0
                P_contact[e] = I_branch[e] * contact_drop[e]
            end
        end
    end
    all(x -> isfinite(x) && x >= 0.0, P_collector_p) &&
        all(x -> isfinite(x) && x >= 0.0, P_collector_n) &&
        all(x -> isfinite(x) && x >= 0.0, P_contact) || error("invalid collector or contact power result")

    # 从 variables 获取预分配的数组
    q_rxn_ne = variables["thermal2D q_rxn_ne"]
    q_rev_ne = variables["thermal2D q_rev_ne"]
    q_ohm_s_ne = variables["thermal2D q_ohm_s_ne"]
    q_ohm_e_ne = variables["thermal2D q_ohm_e_ne"]
    q_ohm_e_sp = variables["thermal2D q_ohm_e_sp"]
    q_rxn_pe = variables["thermal2D q_rxn_pe"]
    q_rev_pe = variables["thermal2D q_rev_pe"]
    q_ohm_s_pe = variables["thermal2D q_ohm_s_pe"]
    q_ohm_e_pe = variables["thermal2D q_ohm_e_pe"]
    q_pcc = variables["thermal2D q_pcc"]
    q_ncc = variables["thermal2D q_ncc"]
    q_contact = variables["thermal2D q_contact"]
    q_conc_el = zeros(Float64, ne)
    q_mix_ne = variables["thermal2D q_mix_ne"]
    q_mix_pe = variables["thermal2D q_mix_pe"]
    fill!(q_mix_ne, 0.0)
    fill!(q_mix_pe, 0.0)

    # 材料参数（已无量纲）
    as_n, as_p = param.NE.as, param.PE.as


    q_electrochemical = zeros(Float64, ne)

    for e in 1:ne
        # 获取逐单元电化学变量
        vars_e = variables_elems[e]
        eta_n = vars_e["negative electrode overpotential"][1]
        eta_p = vars_e["positive electrode overpotential"][end]
        j_n = vars_e["negative electrode interfacial current density"]
        j_p = vars_e["positive electrode interfacial current density"]
        csn_surf = vars_e["negative particle surface lithium concentration"][1]
        csp_surf = vars_e["positive particle surface lithium concentration"][end]
        T = T_e[e]
        I_e_local = I_e[e]
        sig_n_eff = param.NE.sig(T) * param.NE.eps_s^param.NE.brugg_s
        sig_p_eff = param.PE.sig(T) * param.PE.eps_s^param.PE.brugg_s
        ce_n_gs = vars_e["electrolyte lithium concentration at negative electrode Gauss point"]
        ce_p_gs = vars_e["electrolyte lithium concentration at positive electrode Gauss point"]
        ce_sp_gs = vars_e["electrolyte lithium concentration at separator Gauss point"]
        mesh_ne = case.mesh["negative electrode"]
        mesh_pe = case.mesh["positive electrode"]
        mesh_sp = case.mesh["separator"]
        kappa_ne_gs = param.EL.kappa(ce_n_gs, T) * param.NE.eps^param.NE.brugg
        kappa_pe_gs = param.EL.kappa(ce_p_gs, T) * param.PE.eps^param.PE.brugg
        kappa_sp_gs = param.EL.kappa(ce_sp_gs, T) * param.SP.eps^param.SP.brugg
        kappa_ne_av = IntV(kappa_ne_gs, mesh_ne) / param.NE.thickness
        kappa_pe_av = IntV(kappa_pe_gs, mesh_pe) / param.PE.thickness
        kappa_sp_av = IntV(kappa_sp_gs, mesh_sp) / param.SP.thickness
        # 计算各层热源分量（无量纲）
        # 负极层
        Q_rxn_NE = as_n * abs(j_n) * abs(eta_n)
        Q_rev_NE = as_n * j_n * T * param.NE.dUdT(csn_surf)[1]
        Q_ohm_s_NE = I_e_local^2 / (3.0 * sig_n_eff)
        Q_ohm_e_NE = I_e_local^2 / (3.0 * kappa_ne_av)

        # 隔膜层
        Q_ohm_e_SP = I_e_local^2 / kappa_sp_av

        # 正极层
        Q_rxn_PE = as_p * abs(j_p) * abs(eta_p)
        Q_rev_PE = as_p * j_p * T * param.PE.dUdT(csp_surf)[1]
        Q_ohm_s_PE = I_e_local^2 / (3.0 * sig_p_eff)
        Q_ohm_e_PE = I_e_local^2 / (3.0 * kappa_pe_av)

        # 集流体对应完整箔层的无量纲体热源，直接使用 FEM 热源尺度。
        V_th = areas[e] * param.cell.width
        Q_pcc = P_collector_p[e] / (V_th * fks[e,4])
        Q_ncc = P_collector_n[e] / (V_th * fks[e,5])

        #电解液修正
        ce_n_av = IntV(ce_n_gs, mesh_ne) / param.NE.thickness
        ce_p_av = IntV(ce_p_gs, mesh_pe) / param.PE.thickness
        tplus = param.EL.tplus(param.EL.ce0, T)
        Vconc = 2.0 * T * (1 - tplus) * (ce_p_av - ce_n_av) / param.EL.ce0
        Q_conc_EL = -I_e_local * Vconc

        # 按层权重分配并存储（无量纲）
        q_rxn_ne[e] = fks[e,1] * Q_rxn_NE
        q_rev_ne[e] = fks[e,1] * Q_rev_NE
        q_ohm_s_ne[e] = fks[e,1] * Q_ohm_s_NE
        q_ohm_e_ne[e] = fks[e,1] * Q_ohm_e_NE
        q_ohm_e_sp[e] = fks[e,2] * Q_ohm_e_SP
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
        # area_fraction[e] converts Q_conc_EL to signed branch power.
        P_conc_el = area_fraction[e] * Q_conc_EL
        q_pcc[e] = fks[e,4] * Q_pcc
        q_ncc[e] = fks[e,5] * Q_ncc
        q_contact[e] = P_contact[e] / V_th
        isfinite(P_conc_el) || throw(ArgumentError("invalid Q_conc_EL power"))
        # Combined full NE/PE coating volume; this is not a surviving-material volume.
        f_nepe = fks[e,1] + fks[e,3]
        V_nepe = V_th * f_nepe
        q_conc_el[e] = f_nepe * (P_conc_el / V_nepe) / area_ratio

        # 电化学热项沿用原始尺度；独立金属/接触功率已直接转换到FEM热源尺度。
        q_electrochemical[e] = q_rxn_ne[e] + q_rev_ne[e] + q_ohm_s_ne[e] + q_ohm_e_ne[e] + q_ohm_e_sp[e] + q_rxn_pe[e] + q_rev_pe[e] + q_ohm_s_pe[e] + q_ohm_e_pe[e] + q_conc_el[e]
        if case.opt.mix
            q_electrochemical[e] += q_mix_ne[e] + q_mix_pe[e]
        end
    end

    all(isfinite, q_pcc) && all(isfinite, q_ncc) && all(isfinite, q_contact) ||
        error("non-finite collector/contact thermal source")
    q_collector = q_pcc + q_ncc
    variables["heat_source_fields"] = q_electrochemical * area_ratio + q_collector + q_contact
    collect_output || return variables

    # 写入 variables
    variables["thermal2D positive collector power"] = P_collector_p
    variables["thermal2D negative collector power"] = P_collector_n
    variables["thermal2D collector power"] = P_collector_p .+ P_collector_n
    variables["thermal2D contact power"] = P_contact
    # Normalize every component, including Q_conc_EL, to the FEM scale P_ref/L^3.
    variables["thermal2D q_collector"] = q_collector
    variables["thermal2D q_conc_el"] = q_conc_el * area_ratio
    variables["thermal2D q_rxn_ne"] = q_rxn_ne * area_ratio
    variables["thermal2D q_rev_ne"] = q_rev_ne * area_ratio
    variables["thermal2D q_ohm_s_ne"] = q_ohm_s_ne * area_ratio
    variables["thermal2D q_ohm_e_ne"] = q_ohm_e_ne * area_ratio
    variables["thermal2D q_ohm_e_sp"] = q_ohm_e_sp * area_ratio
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

# Gibbs-form particle mixing uses base diffusivity at the existing source stage.
function particle_mixing_heat_source(electrode::Electrode, mesh::Mesh, c::AbstractVector{Float64}, T::Float64, T0::Float64)
    c_local = c[mesh.element[mesh.gs.ele,:]]
    c_gp = vec(sum(mesh.gs.Ni .* c_local; dims=2))
    gradient = vec(sum(mesh.gs.dNidx .* c_local; dims=2))
    dUdx_T = electrode.dUdx.(c_gp) .+ (T - T0) .* electrode.d2UdxdT.(c_gp)
    Ds = electrode.Ds(c_gp, T) * Arrhenius(electrode.Eac_D, T)
    integral = sum(Ds .* dUdx_T .* gradient.^2 .* vec(mesh.gs.x).^2 .* mesh.gs.weight .* mesh.gs.detJ)
    # Raw electrochemical heat scale; fks and L^2/Acell are applied once by the caller.
    heat = -3 * electrode.eps_s / electrode.rs^3 * integral
    isfinite(heat) || error("non-finite particle mixing Gibbs heat source")
    return heat
end

