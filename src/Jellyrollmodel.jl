struct JellyrollMesh
    thermal2D::Mesh
    thermal2D_merged::Mesh
    merge_map::Vector{Int}
    interface_pairs::Vector{Tuple{Int,Int}}
    czm_element_map::Dict{Int,Vector{Int}}
    element_layer::Vector{Int}
    is_inner_layer::Vector{Bool}
    inner_nodes::Vector{Int}
    outer_nodes::Vector{Int}
    theta::Vector{Float64}
    pos_tab_nodes::Vector{Int}
    neg_tab_nodes::Vector{Int}
    ne::Int
    nnode::Int
    czm_submesh::Union{Nothing, CzmSubmesh}   # v3 新增
end

function jellyroll_collector_seed_mesh(param; nθ::Int=360, gsorder::Int=2, phase::Float64=0.0,
        tol::Float64=1e-8, czm_enabled::Bool=false, thin_subdiv::Int=1)
    nθ >= 3 || throw(ArgumentError("collector-seeded: nθ must be at least 3, got $nθ"))
    isfinite(phase) || throw(ArgumentError("collector-seeded: phase must be finite, got $phase"))
    isfinite(tol) && tol > 0.0 || throw(ArgumentError(
        "collector-seeded: tol must be finite and positive, got $tol"))

    # 参数已归一化，直接使用无量纲值
    a = param.cell.Rin
    b = param.cell.layer / (2 * pi)
    isfinite(a) || throw(ArgumentError("collector-seeded: Rin must be finite, got $a"))
    isfinite(param.cell.Rout) || throw(ArgumentError(
        "collector-seeded: Rout must be finite, got $(param.cell.Rout)"))
    isfinite(b) && b > 0.0 || throw(ArgumentError(
        "collector-seeded: cell layer thickness must be finite and positive, got $(param.cell.layer)"))

    # 两条螺旋偏移：完整层序 [0, param.cell.layer]
    s_in = 0.0
    s_out = param.cell.layer

    # theta 范围裁剪
    theta0 = max(0.0, (param.cell.Rin - a - s_in) / b)
    theta1 = min((param.cell.Rout - a - s_out) / b, (param.cell.Rout - a) / b)
    theta1 > theta0 || error("collector-seeded: no valid theta range [Rin, Rout]")

    # 等角度采样
    seg_per_turn = nθ
    dtheta = 2 * pi / seg_per_turn

    # 相位对齐
    k0 = ceil(Int, (theta0 - phase) / dtheta)
    k1 = floor(Int, (theta1 - phase) / dtheta)
    k1 > k0 || error(
        "collector-seeded: phase-aligned theta range contains no angular segment " *
        "(theta0=$theta0, theta1=$theta1, phase=$phase, nθ=$nθ)")

    theta = phase .+ (k0:k1) .* dtheta

    n_theta_actual = length(theta) - 1
    n_phi_nodes = n_theta_actual + 1 - seg_per_turn
    n_phi_nodes >= 2 || error(
        "collector-seeded: winding span must exceed one full turn to form a Φ interface, " *
        "got $n_theta_actual segments with $seg_per_turn segments per turn")

    # 生成节点
    r_in = a .+ b .* theta .+ s_in
    r_out = a .+ b .* theta .+ s_out
    x_in = r_in .* cos.(theta)
    y_in = r_in .* sin.(theta)
    x_out = r_out .* cos.(theta)
    y_out = r_out .* sin.(theta)

    # 组装节点数组
    nnode = 2 * (n_theta_actual + 1)
    node = zeros(Float64, nnode, 2)
    for i in 1:(n_theta_actual + 1)
        node[i, 1] = x_in[i]
        node[i, 2] = y_in[i]
        j = (n_theta_actual + 1) + i
        node[j, 1] = x_out[i]
        node[j, 2] = y_out[i]
    end

    # 生成单元
    ne = n_theta_actual
    element = zeros(Int64, ne, 4)
    for i in 1:n_theta_actual
        element[i, 1] = i
        element[i, 2] = (n_theta_actual + 1) + i
        element[i, 3] = (n_theta_actual + 1) + i + 1
        element[i, 4] = i + 1
    end

    # 高斯积分
    gs = GetGS(element, node, gsorder, "Q4")
    mesh_unmerged = Mesh("Q4", 2, node, nnode, element, gs)

    # Φ 配对由均匀角网格的一圈索引偏移直接生成：outer(θ) ↔ inner(θ+2π)
    inner_nodes = collect(1:(ne + 1))
    outer_nodes = collect((ne + 2):(2 * (ne + 1)))
    n_theta_nodes = ne + 1
    interface_pairs = Vector{Tuple{Int64, Int64}}(undef, n_phi_nodes)
    for outer_col in 1:n_phi_nodes
        n_out = n_theta_nodes + outer_col
        n_in = outer_col + seg_per_turn
        dx = mesh_unmerged.node[n_out, 1] - mesh_unmerged.node[n_in, 1]
        dy = mesh_unmerged.node[n_out, 2] - mesh_unmerged.node[n_in, 2]
        dist = hypot(dx, dy)
        dist <= tol || error(
            "collector-seeded: Φ topology pair ($n_out, $n_in) is not coincident; " *
            "distance=$dist exceeds tol=$tol")
        interface_pairs[outer_col] = (n_out, n_in)
    end

    # 计算热单元分层信息（使用未合并网格）
    element_layer = ones(Int64, ne)
    is_inner_layer = zeros(Bool, ne)
    for e in 1:ne
        nodes = mesh_unmerged.element[e, :]
        x_c = mean(mesh_unmerged.node[nodes, 1])
        y_c = mean(mesh_unmerged.node[nodes, 2])
        r_c = hypot(x_c, y_c)

        layer = Int(floor((r_c - param.cell.Rin) / param.cell.layer) + 1)
        layer >= 1 || error(
            "collector-seeded: element $e has invalid winding layer $layer at radius $r_c")
        element_layer[e] = layer

        n2, n3 = mesh_unmerged.element[e, 2], mesh_unmerged.element[e, 3]
        r_outer = 0.5 * (hypot(mesh_unmerged.node[n2, 1], mesh_unmerged.node[n2, 2])+hypot(mesh_unmerged.node[n3, 1], mesh_unmerged.node[n3, 2]))
        is_inner_layer[e] = r_outer < (param.cell.Rout - param.cell.layer * 0.1)
    end

    # 计算热单元到CZM单元的映射关系（使用未合并网格）
    czm_element_map = Dict{Int64, Vector{Int64}}()
    for e in 1:ne
        czm_element_map[e] = Int64[]
    end

    n_pairs = length(interface_pairs)
    node_to_elem = Dict{Int64, Vector{Int64}}(n => Int64[] for n in 1:mesh_unmerged.nlen)
    for e in 1:ne
        for n in mesh_unmerged.element[e, :]
            push!(node_to_elem[n], e)
        end
    end

    for czm_idx in 1:(n_pairs - 1)
        n_out_1, n_in_1 = interface_pairs[czm_idx]
        n_out_2, n_in_2 = interface_pairs[czm_idx + 1]
        related_elems = Int64[]
        for n in (n_out_1, n_out_2, n_in_1, n_in_2)
            append!(related_elems, node_to_elem[n])
        end
        related_elems = unique(related_elems)
        for e in related_elems
            if !(czm_idx in czm_element_map[e])
                push!(czm_element_map[e], czm_idx)
            end
        end
    end

    # 识别极耳节点（使用未合并网格）
    pos_tab_nodes, neg_tab_nodes = jellyroll_tab_node_indices(mesh_unmerged, param, theta)

    # 合并重合节点生成备选热网格
    node_orig = mesh_unmerged.node
    element_orig = mesh_unmerged.element
    nnode_orig = mesh_unmerged.nlen

    merge_map = collect(1:nnode_orig)
    for (n_out, n_in) in interface_pairs
        merge_map[n_out] = n_in
    end

    unique_nodes = findall(i -> merge_map[i] == i, 1:nnode_orig)
    nnode_new = length(unique_nodes)
    old_to_new = zeros(Int, nnode_orig)
    for (new_idx, old_idx) in enumerate(unique_nodes)
        old_to_new[old_idx] = new_idx
    end
    for i in 1:nnode_orig
        target = merge_map[i]
        merge_map[i] = old_to_new[target]
    end

    node_new = node_orig[unique_nodes, :]
    element_new = zeros(Int64, ne, 4)
    for e in 1:ne
        for k in 1:4
            old_node = element_orig[e, k]
            element_new[e, k] = merge_map[old_node]
        end
    end

    gs_new = GetGS(element_new, node_new, gsorder, "Q4")
    thermal2D_merged = Mesh("Q4", 2, node_new, nnode_new, element_new, gs_new)

    # 分层力学网格直接继承热网格的实际周向角节点和 Φ 配对
    czm_submesh = czm_enabled ?
        build_czm_submesh(param, mesh_unmerged, theta, interface_pairs; gsorder=gsorder, thin_subdiv=thin_subdiv) : nothing

    Jellyroll_Mesh = JellyrollMesh(mesh_unmerged, thermal2D_merged, merge_map, interface_pairs,czm_element_map, element_layer, is_inner_layer,inner_nodes, outer_nodes, theta, pos_tab_nodes, neg_tab_nodes,ne, nnode, czm_submesh)
    return Jellyroll_Mesh
end

# ========================================================================
# jellyroll_element_properties - 单元属性计算
# ========================================================================

"""
    jellyroll_element_properties(mesh, param) -> (areas, layer_weights)

计算各单元面积和各单元层面积权重。

# 层序（从内到外）
PE → PCC → PE → SP → NE → NCC → NE → SP

# 返回
- `areas`: Vector{Float64}(ne) - 各单元面积
- `layer_weights`: Matrix{Float64}(ne, 5) - 层权重 [NE, SP, PE, PCC, NCC]

# 说明
层权重基于网格几何计算（面积加权）。
对于螺旋结构，不同径向位置的单元各层面积比例略有不同：
- 靠近中心（小半径）：内层（PE/PCC）面积占比略大
- 靠近外侧（大半径）：外层（NE/NCC）面积占比略大
"""
function jellyroll_element_properties(mesh, param)
    ne = size(mesh.element, 1)
    
    # ============ 计算单元面积 ============
    areas = zeros(Float64, ne)
    ngs = length(mesh.gs.detJ)
    @inbounds for g in 1:ngs
        e = mesh.gs.ele[g]
        areas[e] += mesh.gs.weight[g] * mesh.gs.detJ[g]
    end
    
    # ============ 计算层面积权重 ============
    
    # 层序（从内到外）及其厚度
    # PE → PCC → PE → SP → NE → NCC → NE → SP
    layer_sequence = [
        (:PE,  param.PE.thickness),   # 层1
        (:PCC, param.PCC.thickness),  # 层2
        (:PE,  param.PE.thickness),   # 层3
        (:SP,  param.SP.thickness),   # 层4
        (:NE,  param.NE.thickness),   # 层5
        (:NCC, param.NCC.thickness),  # 层6
        (:NE,  param.NE.thickness),   # 层7
        (:SP,  param.SP.thickness),   # 层8
    ]
    
    # 输出权重矩阵：[NE, SP, PE, PCC, NCC]
    layer_weights = zeros(Float64, ne, 5)
    
    @inbounds for e in 1:ne
        # 获取单元4个节点的坐标
        # 节点顺序: 1-内侧起点, 2-外侧起点, 3-外侧终点, 4-内侧终点
        n1, n2, n3, n4 = mesh.element[e, :]
        x1, y1 = mesh.node[n1, 1], mesh.node[n1, 2]
        x2, y2 = mesh.node[n2, 1], mesh.node[n2, 2]
        x3, y3 = mesh.node[n3, 1], mesh.node[n3, 2]
        x4, y4 = mesh.node[n4, 1], mesh.node[n4, 2]
        
        # 计算各节点的极坐标
        r1, theta1 = hypot(x1, y1), atan(y1, x1)
        r2, theta2 = hypot(x2, y2), atan(y2, x2)
        r3, theta3 = hypot(x3, y3), atan(y3, x3)
        r4, theta4 = hypot(x4, y4), atan(y4, x4)
        
        # 单元内边半径（内螺旋边：节点1-4的平均）
        r_in = 0.5 * (r1 + r4)
        
        # 计算单元跨越的角度dtheta（处理角度周期性）
        dtheta_14 = theta4 - theta1
        while dtheta_14 > pi; dtheta_14 -= 2 * pi; end
        while dtheta_14 < -pi; dtheta_14 += 2 * pi; end
        
        dtheta_23 = theta3 - theta2
        while dtheta_23 > pi; dtheta_23 -= 2 * pi; end
        while dtheta_23 < -pi; dtheta_23 += 2 * pi; end
        
        dtheta = 0.5 * (abs(dtheta_14) + abs(dtheta_23))
        
        # 从内边开始，依次计算各层的面积
        r_current = r_in
        A_NE, A_SP, A_PE, A_PCC, A_NCC = 0.0, 0.0, 0.0, 0.0, 0.0
        
        for (mat_type, t_layer) in layer_sequence
            r_inner = r_current
            r_outer = r_current + t_layer
            
            # 扇形面积: A = 0.5 * (r_outer^2 - r_inner^2) * dtheta
            A_layer = 0.5 * (r_outer^2 - r_inner^2) * dtheta
            
            # 累加到对应材料
            if mat_type == :NE
                A_NE += A_layer
            elseif mat_type == :SP
                A_SP += A_layer
            elseif mat_type == :PE
                A_PE += A_layer
            elseif mat_type == :PCC
                A_PCC += A_layer
            elseif mat_type == :NCC
                A_NCC += A_layer
            end
            
            r_current = r_outer
        end
        
        # 总面积
        A_total = A_NE + A_SP + A_PE + A_PCC + A_NCC
        A_total > 0 || error("jellyroll_element_properties: element $e has zero total area")

        # 归一化得到权重
        layer_weights[e, 1] = A_NE / A_total   # NE
        layer_weights[e, 2] = A_SP / A_total   # SP
        layer_weights[e, 3] = A_PE / A_total   # PE
        layer_weights[e, 4] = A_PCC / A_total  # PCC
        layer_weights[e, 5] = A_NCC / A_total  # NCC
    end
    
    return areas, layer_weights
end

# ========================================================================
# jellyroll_element_centers - 单元中心计算
# ========================================================================

"""
    jellyroll_element_centers(mesh) -> Matrix{Float64}

计算每个 Q4 单元的几何中心 (ne×2)。
"""
function jellyroll_element_centers(mesh)
    ne = size(mesh.element, 1)
    return [mean(mesh.node[mesh.element[e, :], d]) for e in 1:ne, d in 1:2]
end

# ========================================================================
# jellyroll_tab_node_indices - 极耳边界识别
# ========================================================================

"""
    jellyroll_tab_node_groups(mesh, param, theta) -> (pos_groups, neg_groups)

逐极耳（逐 theta 角度）返回节点组：pos_groups[k] 为 theta_pos[k] 窗口内节点（升序），
neg_groups 同理。同极性窗口共享节点时，按输入顺序归入首个覆盖它的窗口。
`theta` 为原始 inner、outer 链共用的 seed 构网角。热节点按半径映射到各自极性的
累计角窗口，包含未合并网格中与该窗口重合的两侧热节点。
"""
function jellyroll_tab_node_groups(mesh, param, theta)
    @assert mesh.dimension == 2 "jellyroll_tab_node_groups 仅适用于 2D 网格"

    a = param.cell.Rin
    layer = param.cell.layer
    b = layer / (2pi)
    width = param.tab.width
    pos_windows = jellyroll_tab_windows(theta, param.tab.theta_pos, a, b, width, "positive")
    neg_windows = jellyroll_tab_windows(theta, param.tab.theta_neg, a + layer, b, width, "negative")
    radii = [hypot(mesh.node[i, 1], mesh.node[i, 2]) for i in axes(mesh.node, 1)]

    function collect_windows(windows, offset)
        groups = Vector{Vector{Int}}()
        seen = Set{Int}()
        for (theta_start, theta_end) in windows
            r_start = a + b * theta_start + offset
            r_end = a + b * theta_end + offset
            # Match closed endpoints in radius, including the roundoff of coincident Φ nodes.
            r_tol = 8eps(Float64) * max(abs(r_start), abs(r_end))
            group = Int[]
            for (i, r) in enumerate(radii)
                if (a - 1e-8 <= r <= param.cell.Rout + 1e-8) &&
                        (r_start - r_tol <= r <= r_end + r_tol)
                    i in seen || (push!(group, i); push!(seen, i))
                end
            end
            push!(groups, group)
        end
        return groups
    end

    return collect_windows(pos_windows, 0.0), collect_windows(neg_windows, layer)
end

# 锚点相对 seed 链角度中点的位置：1 在中点前，-1 在中点后，0 恰在中点（容许角坐标舍入）。
function tab_window_side(anchor, theta_first, theta_last)
    mid = theta_first + (theta_last - theta_first) / 2
    if abs(anchor - mid) <= 8eps(Float64) * max(1.0, abs(mid))
        return 0
    elseif anchor < mid
        return 1
    else
        return -1
    end
end

"""
    jellyroll_tab_node_indices(mesh, param, theta) -> (pos_indices, neg_indices)

汇总各极性所有窗口覆盖的热节点索引。
"""
function jellyroll_tab_node_indices(mesh, param, theta)
    pos_groups, neg_groups = jellyroll_tab_node_groups(mesh, param, theta)
    pos_idx = reduce(vcat, pos_groups; init=Int[])
    neg_idx = reduce(vcat, neg_groups; init=Int[])
    return unique(pos_idx), unique(neg_idx)
end



# ========================================================================
# setup_thermal2D_mesh - 设置热网格并保存界面信息
# ========================================================================

"""
    setup_thermal2D_mesh(case, mesh_data; use_merged=nothing)

设置热网格并保存层间界面信息到新的case中。

# 参数
- `case`: Case对象（包含无量纲参数 param 和选项 opt）
- `mesh_data`: 由 `jellyroll_collector_seed_mesh` 返回的网格数据
- `use_merged`: 热网格选择，独立于 CZM 开关
  - `nothing`（默认）或 `true` 使用合并网格，保持径向导热连续
  - 显式传入 `false` 使用未合并网格

# 说明
此函数返回新的case对象，保持原case不变。

# 示例
```julia
param_dim = JuBat.ChooseCell("Jellyroll")
param = JuBat.NormaliseParam(param_dim)
case = JuBat.SetCase(param_dim, opt)
mesh_data = JuBat.jellyroll_collector_seed_mesh(param; nθ=80, gsorder=2)
case = JuBat.setup_thermal2D_mesh(case, mesh_data)
```
"""
function setup_thermal2D_mesh(case, mesh_data; use_merged::Union{Bool,Nothing}=nothing)
    case_new = deepcopy(case)

    if isnothing(use_merged)
        use_merged = true
        @debug "Auto-selecting thermal mesh (v2: forced merged)" czm_enabled=case_new.opt.czm.enabled use_merged=use_merged
    end

    if use_merged
        mesh_th = mesh_data.thermal2D_merged
        interface_pairs = Tuple{Int64, Int64}[]
    else
        mesh_th = mesh_data.thermal2D
        interface_pairs = mesh_data.interface_pairs
    end

    case_new.mesh["thermal2D"] = mesh_th
    case_new.mesh["thermal2D seed theta"] = mesh_data.theta

    areas, layer_weights = jellyroll_element_properties(mesh_th, case_new.param)

    # 预计算边界边缓存（网格不变量）
    _, outer_nodes = jellyroll_boundary_node_chains(mesh_data; use_merged=use_merged)
    boundary_cache = jellyroll_boundary_edge_cache(mesh_th, outer_nodes)

    case_new.mesh["thermal2D element area"] = areas
    case_new.mesh["thermal2D layer weights"] = layer_weights
    case_new.mesh["thermal2D collector inverse area"] = collector_inverse_areas(mesh_th, case_new.param)
    if case_new.opt.foil_collection_enabled
        case_new.mesh["thermal2D foil sheets"] =
            jellyroll_foil_sheets(mesh_data, case_new.param, case_new.opt.foil_collection_nz, use_merged,
                case_new.opt.cool_method == "tab"; negative_return=case_new.opt.foil_collection_negative_return)
    end
    initialize_thermal_matrices!(case_new)
    case_new.mesh["thermal2D boundary edges"] = boundary_cache
    case_new.mesh["thermal2D interface pairs"] = interface_pairs
    if case_new.opt.model == "SPMe" && case_new.opt.per_element_spme
        n_chem = isempty(case_new.opt.y0) ?
            case_new.mesh["negative particle"].nlen + case_new.mesh["positive particle"].nlen +
            case_new.mesh["electrolyte"].nlen : length(case_new.opt.y0)
        case_new.index["SPMe chemical block length"] = n_chem
        case_new.index["thermal2D temperature"] = collect((size(mesh_th.element, 1) * n_chem + 1):
            (size(mesh_th.element, 1) * n_chem + mesh_th.nlen))
    end

    ne = size(mesh_th.element, 1)
    nnode = mesh_th.nlen
    n_pairs = length(interface_pairs)
    @debug "Thermal2D mesh setup" ne=ne nnode=nnode n_interface_pairs=n_pairs use_merged=use_merged

    return case_new
end

# 同一Q4角段的径向边插值复用真实层边界；CZM关闭时也供金属穿厚电阻使用。
function collector_inverse_areas(mesh::Mesh, param)
    # L²/A_cell：返回 A_cell/A，与电导率和接触电阻的面积尺度一致。
    area_ratio = param.scale.L * param.scale.sig * param.scale.R_cell
    s_p1 = param.PE.thickness
    s_p2 = s_p1 + param.PCC.thickness
    s_n1 = s_p2 + param.PE.thickness + param.SP.thickness + param.NE.thickness
    s_n2 = s_n1 + param.NCC.thickness
    offsets = (s_p1, s_p2, s_n1, s_n2)
    inverse_area = zeros(size(mesh.element, 1), 2)
    for e in axes(mesh.element, 1)
        n1, n2, n3, n4 = mesh.element[e, :]
        for (i, offset) in enumerate(offsets)
            α = offset / param.cell.layer
            x_start = mesh.node[n1, 1] + α * (mesh.node[n2, 1] - mesh.node[n1, 1])
            y_start = mesh.node[n1, 2] + α * (mesh.node[n2, 2] - mesh.node[n1, 2])
            x_end = mesh.node[n4, 1] + α * (mesh.node[n3, 1] - mesh.node[n4, 1])
            y_end = mesh.node[n4, 2] + α * (mesh.node[n3, 2] - mesh.node[n4, 2])
            area = hypot(x_end - x_start, y_end - y_start) * param.cell.width * area_ratio
            isfinite(area) && area > 0 || error("invalid computed collector interface area at thermal element $e")
            column = i <= 2 ? 1 : 2
            inverse_area[e, column] += 0.5 / area
        end
    end
    return (PCC=inverse_area[:, 1], NCC=inverse_area[:, 2])
end

# Difference of the Archimedean spiral arc primitive, evaluated without subtracting
# large arc coordinates when a tab edge falls close to an existing mesh point.
function spiral_arc_length(a, b, theta_lo, theta_hi)
    dtheta = theta_hi - theta_lo
    r0, r1 = a + b * theta_lo, a + b * theta_hi
    h0, h1 = hypot(r0, b), hypot(r1, b)
    return dtheta / 2 * (h0 + r1 * (r0 + r1) / (h0 + h1)) +
        b * atanh(b * dtheta / (h0 + h1))
end

function foil_tab_windows(theta, anchors, a, b, width, name)
    isempty(anchors) && throw(ArgumentError("foil collection requires a $name tab"))
    return jellyroll_tab_windows(theta, anchors, a, b, width, name)
end

# Each polarity uses the seed chain's cumulative angles and the radius of that chain.
function jellyroll_tab_windows(theta, anchors, a, b, width, name)
    windows = Tuple{Float64,Float64}[]
    isempty(anchors) && return windows
    isfinite(width) && width > 0 || throw(ArgumentError("$name tabs require positive finite width"))
    theta_first, theta_last = first(theta), last(theta)
    for (k, anchor) in enumerate(anchors)
        theta_tol = 8eps(Float64) * max(1.0, abs(anchor))
        isfinite(anchor) && theta_first - theta_tol <= anchor <= theta_last + theta_tol ||
            throw(ArgumentError("$name tab $k anchor $anchor is outside the seed chain"))
        # Snap only roundoff beyond a seed endpoint, e.g. 42π on the nθ=12 grid.
        anchor = clamp(anchor, theta_first, theta_last)
        side = tab_window_side(anchor, theta_first, theta_last)
        if side > 0
            push!(windows, (anchor, jellyroll_tab_tip(theta, anchor, a, b, width, true, name, k)))
        elseif side < 0
            push!(windows, (jellyroll_tab_tip(theta, anchor, a, b, width, false, name, k), anchor))
        else
            push!(windows, (jellyroll_tab_tip(theta, anchor, a, b, width / 2, false, name, k),
                jellyroll_tab_tip(theta, anchor, a, b, width / 2, true, name, k)))
        end
    end
    return windows
end

# 自 anchor 沿 seed 链铺设弧长 len 后的端点角；forward 为沿角度增加方向。
function jellyroll_tab_tip(theta, anchor, a, b, len, forward, name, k)
    edge = forward ? last(theta) : first(theta)
    lo, hi = minmax(anchor, edge)
    span = spiral_arc_length(a, b, lo, hi)
    isfinite(span) && len <= span || throw(ArgumentError(
        "$name tab $k window extends outside the seed chain"))
    len == span && return edge

    for _ in 1:60
        mid = lo + (hi - lo) / 2
        length_at_mid = forward ? spiral_arc_length(a, b, anchor, mid) :
            spiral_arc_length(a, b, mid, anchor)
        if (length_at_mid < len) == forward
            lo = mid
        else
            hi = mid
        end
    end
    tip = lo + (hi - lo) / 2
    tip != anchor || throw(ArgumentError("$name tab $k width is below angular resolution"))
    return tip
end

function foil_tab_heat_weights(theta, windows, chain, nnode, a, b)
    nodes, ears, weights = Int[], Int[], Float64[]
    for (ear, (lo, hi)) in enumerate(windows)
        width = spiral_arc_length(a, b, lo, hi)
        for k in searchsortedlast(theta, lo):(searchsortedfirst(theta, hi)-1)
            left, right = max(lo, theta[k]), min(hi, theta[k+1])
            overlap = spiral_arc_length(a, b, left, right)
            span = spiral_arc_length(a, b, theta[k], theta[k+1])
            # Mean of the Q4 edge functions over the intersected portion of this chain segment.
            right_weight = (spiral_arc_length(a, b, theta[k], left) + overlap / 2) / span
            push!(nodes, chain[k], chain[k+1])
            push!(ears, ear, ear)
            push!(weights, (1 - right_weight) * overlap / width, right_weight * overlap / width)
        end
    end
    return sparse(nodes, ears, weights, nnode, length(windows))
end

function jellyroll_foil_sheets(seed::JellyrollMesh, param, nz, use_merged, require_tab_heat;
        negative_return::Symbol=:tab)
    negative_return in (:tab, :equipotential) || throw(ArgumentError(
        "foil collection negative return must be :tab or :equipotential"))
    negative_return === :equipotential && !isempty(param.tab.theta_neg) && throw(ArgumentError(
        "equipotential negative foil requires an empty negative tab layout"))
    theta = seed.theta
    a, b = param.cell.Rin, param.cell.layer / (2pi)
    height, width = param.cell.width, param.tab.width
    isfinite(height) && height > 0 || throw(ArgumentError("foil collection requires positive finite foil height"))
    area_ratio = param.scale.L * param.scale.sig * param.scale.R_cell
    p, n = param.PCC, param.NCC
    p_offset = param.PE.thickness + p.thickness / 2
    n_offset = 2 * param.PE.thickness + p.thickness + param.SP.thickness +
        param.NE.thickness + n.thickness / 2

    function snap_to_seed(angle)
        i = min(searchsortedfirst(theta, angle), length(theta))
        j = max(1, i - 1)
        nearest = abs(theta[i] - angle) < abs(theta[j] - angle) ? theta[i] : theta[j]
        return abs(nearest - angle) <= 4eps(Float64) * max(1.0, abs(angle)) ? nearest : angle
    end

    function build_sheet(anchors, tab_offset, foil_offset, collector, leading, name, chain)
        conductivity = area_ratio * collector.sig * collector.thickness
        isfinite(conductivity) && conductivity > 0 || throw(ArgumentError(
            "foil collection: $name foil requires positive finite sheet conductivity"))
        windows = foil_tab_windows(theta, anchors, a + tab_offset, b, width, name)
        windows = [(snap_to_seed(lo), snap_to_seed(hi)) for (lo, hi) in windows]
        all(w -> w[1] < w[2], windows) ||
            throw(ArgumentError("foil collection: $name tab width is below seed angular resolution"))
        order = sortperm(windows)
        conflict = findfirst(i -> windows[order[i]][2] >= windows[order[i+1]][1], 1:length(order)-1)
        if conflict !== nothing
            first_ear, second_ear = order[conflict], order[conflict+1]
            require_tab_heat && throw(ArgumentError(
                "foil collection: $name tabs $first_ear and $second_ear have overlapping or touching weld windows"))
            welds = Tuple{Float64,Float64}[]
            for (lo, hi) in windows[order]
                if !isempty(welds) && lo <= last(welds)[2]
                    welds[end] = (last(welds)[1], max(last(welds)[2], hi))
                else
                    push!(welds, (lo, hi))
                end
            end
            windows = welds
            order = eachindex(windows)
        end
        points = copy(theta)
        for (lo, hi) in windows
            push!(points, lo, hi)
        end
        for i in 1:length(order)-1
            first_ear, second_ear = order[i], order[i+1]
            left, right = windows[first_ear][2], windows[second_ear][1]
            # A free trace node is needed inside an insulated gap between two welds.
            if theta[searchsortedlast(theta, left)+1] >= right
                midpoint = left + (right - left) / 2
                left < midpoint < right || throw(ArgumentError("foil collection: $name tab gap is below angular resolution"))
                push!(points, midpoint)
            end
        end
        sort!(unique!(points))
        weld_nodes = [searchsortedfirst(points, lo):searchsortedfirst(points, hi) for (lo, hi) in windows]
        grounded_s = reduce(vcat, weld_nodes[order])
        weld_ranges = [searchsortedfirst(grounded_s, first(nodes)):searchsortedlast(grounded_s, last(nodes))
            for nodes in weld_nodes]
        parent_elements = [searchsortedlast(theta, points[k]) for k in 1:length(points)-1]
        s_lengths = [spiral_arc_length(a + foil_offset, b, points[k], points[k+1])
            for k in eachindex(parent_elements)]
        sheet = build_foil_sheet(s_lengths, parent_elements, grounded_s, height, nz, conductivity, leading;
            weld_ranges)
        if conflict !== nothing
            return (; sheet..., tab_heat_weights=nothing)
        end
        nnode = use_merged ? seed.thermal2D_merged.nlen : seed.thermal2D.nlen
        if use_merged
            chain = seed.merge_map[chain]
        end
        tab_heat_weights = foil_tab_heat_weights(theta, windows, chain, nnode, a + tab_offset, b)
        return (; sheet..., tab_heat_weights)
    end

    positive = build_sheet(param.tab.theta_pos, 0.0, p_offset, p, true, "positive", seed.inner_nodes)
    # An equipotential return closes each branch locally at zero in-plane voltage drop.
    negative = if negative_return === :equipotential
        nothing
    else
        build_sheet(param.tab.theta_neg, param.cell.layer, n_offset, n, false, "negative", seed.outer_nodes)
    end
    return (; positive, negative)
end

# ========================================================================
# Φ pairs consume all but the exposed first/last turn of the seed's two node chains.
function jellyroll_boundary_node_chains(seed::JellyrollMesh; use_merged::Bool=true)
    n_turn = length(seed.inner_nodes) - length(seed.interface_pairs)
    inner = seed.inner_nodes[1:(n_turn + 1)]
    outer = seed.outer_nodes[(end - n_turn):end]
    if use_merged
        inner = seed.merge_map[inner]
        outer = seed.merge_map[outer]
    end
    return inner, outer
end

function jellyroll_boundary_edge_cache(mesh::Mesh, nodes::Vector{Int})
    edges = [minmax(nodes[i], nodes[i + 1]) for i in 1:(length(nodes) - 1)]
    lengths = [hypot(mesh.node[a, 1] - mesh.node[b, 1],
                     mesh.node[a, 2] - mesh.node[b, 2]) for (a, b) in edges]
    return BoundaryEdgeCache(edges, lengths)
end

function identify_boundary_nodes(mesh::Mesh, seed::JellyrollMesh; use_merged::Bool=true)
    inner, outer = jellyroll_boundary_node_chains(seed; use_merged=use_merged)
    is_inner, is_outer = falses(mesh.nlen), falses(mesh.nlen)
    is_inner[inner] .= true
    is_outer[outer] .= true
    return is_inner, is_outer
end

function mechanical_boundary_nodes(mesh, elements::Matrix{Int64}, submesh::CzmSubmesh, param)
    n_bulk = size(elements, 1)
    n_segments = maximum(submesh.thermal_elem_map)
    n_layers = n_bulk ÷ n_segments

    start_nodes = Set{Int64}()
    end_nodes = Set{Int64}()
    layer_materials = Vector{Symbol}(undef, n_layers)
    for layer in 1:n_layers
        first_elem = (layer - 1) * n_segments + 1
        last_elem = layer * n_segments
        material = submesh.material_type[first_elem]
        layer_materials[layer] = material
        union!(start_nodes, (elements[first_elem, 1], elements[first_elem, 2]))
        union!(end_nodes, (elements[last_elem, 4], elements[last_elem, 3]))
    end
    sp_layers = findall(==(:SP), layer_materials)
    pe_layer = findfirst(==(:PE), layer_materials)
    a = elements[(sp_layers[2] - 1) * n_segments + 1, 2]
    b = elements[pe_layer * n_segments, 4]
    n_turn = n_segments + 1 - length(submesh.phi_pairs)
    # Read the current connectivity so bonded Φ elimination and CZM copies keep their own IDs.
    geometric_inner = Set{Int64}(vec(elements[1:n_turn, [1, 4]]))
    geometric_outer = Set{Int64}(vec(elements[(n_bulk - n_turn + 1):n_bulk, [2, 3]]))
    inner = union(geometric_inner, (a,))
    outer = union(geometric_outer, (b,))
    return (; inner, outer, start_nodes, end_nodes, a, b)
end

"""
    create_czm_mesh(czm_submesh::CzmSubmesh, thermal_mesh::Mesh; separator_interface=:merged)

基于细化 CZM 子网格构造内聚力网格（spec §4.4）。
隔膜界面默认共享节点。`:frictional` 保留层内和跨匝隔膜接触的双侧自由度，
并按参考构形构造接触节点对。

# 核心算法
1. 建立 共边(2 节点) → 单元对 映射，识别每个周向分段的 4 个真实箔–涂层面；按材料组合归入 PE-PCC / NE-NCC 两种类型
2. 节点复制：对每个界面对的共边 2 节点生成副本（memoized），cohesive 单元 4 节点 = [n_a, n_b, n_b', n_a']
3. **重写外层 bulk 单元连接**：把外层单元共边位置的原节点替换为副本节点（关键：否则分离位移恒为 0）
4. cohesive 到热单元的映射直接由 thermal_elem_map[host_outer_elem] 派生，不另存映射

# 参数
- `czm_submesh`: 细化 CZM 子网格（含 material_type / thermal_elem_map）
- `thermal_mesh`: 粗热网格，摩擦模式用其实际边验证跨匝配对

# 返回
- `CohesiveMesh`: 含实体单元、箔–涂层内聚单元及独立隔膜接触对
"""
function create_czm_mesh(czm_submesh::CzmSubmesh, thermal_mesh::Mesh;
        separator_interface::Symbol=:merged)
    separator_interface in (:merged, :frictional) ||
        throw(ArgumentError("unknown separator interface: $separator_interface"))
    frictional = separator_interface === :frictional
    sub_mesh = frictional ? czm_submesh.mesh : czm_submesh.mesh_bonded
    ne_sub = size(sub_mesh.element, 1)
    nnode_sub = sub_mesh.nlen
    n_segments = size(thermal_mesh.element, 1)
    separator_layers = frictional ? separator_contact_layers(czm_submesh, n_segments) : Tuple{Int,Symbol}[]

    # Step 1: 建立 共边 → 单元对 映射
    edge_to_elems = Dict{Tuple{Int, Int}, Vector{Int}}()
    for e in 1:ne_sub
        n1, n2, n3, n4 = sub_mesh.element[e, :]
        for edge in ((n1, n2), (n2, n3), (n3, n4), (n4, n1))
            key = (min(edge[1], edge[2]), max(edge[1], edge[2]))
            push!(get!(edge_to_elems, key, Int[]), e)
        end
    end

    # Step 2: 遍历共边，识别 PE-PCC / NE-NCC 径向界面
    interface_pairs = Tuple{Int, Int, Symbol}[]   # (e_inner, e_outer, interface_type)
    for (edge, elems) in edge_to_elems
        length(elems) == 2 || continue   # 周向相邻同层（材料相同）自动过滤
        e1, e2 = elems[1], elems[2]
        m1, m2 = czm_submesh.material_type[e1], czm_submesh.material_type[e2]
        iface = if (m1 == :PE && m2 == :PCC) || (m1 == :PCC && m2 == :PE)
            :PE_PCC
        elseif (m1 == :NE && m2 == :NCC) || (m1 == :NCC && m2 == :NE)
            :NE_NCC
        else
            nothing
        end
        if iface !== nothing
            # 判断哪个是内层（径向更小）——用单元质心判断，鲁棒于节点排列变化
            cx1 = sum(sub_mesh.node[sub_mesh.element[e1, c], 1] for c in 1:4) / 4
            cy1 = sum(sub_mesh.node[sub_mesh.element[e1, c], 2] for c in 1:4) / 4
            cx2 = sum(sub_mesh.node[sub_mesh.element[e2, c], 1] for c in 1:4) / 4
            cy2 = sum(sub_mesh.node[sub_mesh.element[e2, c], 2] for c in 1:4) / 4
            r1 = hypot(cx1, cy1)
            r2 = hypot(cx2, cy2)
            if r1 < r2
                push!(interface_pairs, (e1, e2, iface))
            else
                push!(interface_pairs, (e2, e1, iface))
            end
        end
    end

    # Step 3: 节点复制 + 重写外层 bulk 连接
    # 排序保证 cohesive 单元 id 跨运行一致（不依赖 Dict 哈希顺序）
    sort!(interface_pairs, by = first)
    node_copy = Dict{Int, Int}()

    n_cohesive = length(interface_pairs)
    max_new_nodes = 2 * n_cohesive + length(separator_layers) * (n_segments + 1)
    extended_node = zeros(Float64, nnode_sub + max_new_nodes, 2)
    extended_node[1:nnode_sub, :] = sub_mesh.node
    new_node_count = nnode_sub

    bulk_element_new = Matrix{Int}(sub_mesh.element)

    cohesive_elements = CohesiveElement[]
    sizehint!(cohesive_elements, n_cohesive)

    for (i, (e_inner, e_outer, iface)) in enumerate(interface_pairs)
        inner_nodes = sub_mesh.element[e_inner, :]
        outer_nodes = sub_mesh.element[e_outer, :]
        common_set = intersect(Set(inner_nodes), Set(outer_nodes))
        common = collect(common_set)

        # build_czm_submesh 按 layer-outer / segment-inner 顺序赋 node id，
        # 同一螺旋上相邻 segment 的 node id 单调递增（差为 1），等价于 θ 单调递增。
        # 用 id 排序可避免 atan(y,x) 在 ±π 分支切割处的翻转 bug。
        sort!(common)
        n_lo = common[1]   # θ 较小（id 较小）
        n_hi = common[2]   # θ 较大（id 较大）

        for n in (n_lo, n_hi)
            if !haskey(node_copy, n)
                new_node_count += 1
                extended_node[new_node_count, :] = sub_mesh.node[n, :]
                node_copy[n] = new_node_count
            end
        end
        n_lo_copy = node_copy[n_lo]
        n_hi_copy = node_copy[n_hi]

        # 重写外层 bulk 单元连接
        for col in 1:4
            if bulk_element_new[e_outer, col] == n_lo
                bulk_element_new[e_outer, col] = n_lo_copy
            elseif bulk_element_new[e_outer, col] == n_hi
                bulk_element_new[e_outer, col] = n_hi_copy
            end
        end

        # cohesive 单元几何长度
        x_lo, y_lo = sub_mesh.node[n_lo, 1], sub_mesh.node[n_lo, 2]
        x_hi, y_hi = sub_mesh.node[n_hi, 1], sub_mesh.node[n_hi, 2]
        elem_length = hypot(x_hi - x_lo, y_hi - y_lo)

        coh = CohesiveElement(
            i,
            [n_lo, n_hi, n_hi_copy, n_lo_copy],   # 逆时针
            [n_lo, n_hi],                          # nodes_bottom
            [n_lo_copy, n_hi_copy],                # nodes_top
            elem_length,
            iface,
            e_outer,
            e_inner,
        )
        push!(cohesive_elements, coh)
    end

    contact_pairs = SeparatorContactPair[]
    if frictional
        n_cohesive == 4 * n_segments ||
            throw(ArgumentError("expected four foil–coating faces per segment, found $n_cohesive cohesive elements"))
        new_node_count = build_separator_contacts!(contact_pairs, extended_node,
            bulk_element_new, new_node_count, czm_submesh, thermal_mesh, separator_layers)
    end

    # Step 4: 组装 CohesiveMesh（损伤状态自 2026-08-30 重构起存于 MechState，不在网格上）
    return CohesiveMesh(extended_node[1:new_node_count, :], bulk_element_new, cohesive_elements,
        czm_submesh, separator_interface, contact_pairs)
end

"""
    create_czm_mesh(czm_submesh::CzmSubmesh, thermal_mesh::Mesh, options::CzmOptions)

按算例选项构造力学网格。关闭内聚力时直接复用共享节点的分层网格；启用内聚力时
按隔膜界面模式生成独立界面自由度。摩擦接触要求同时启用内聚力。
"""
function create_czm_mesh(czm_submesh::CzmSubmesh, thermal_mesh::Mesh, options::CzmOptions)
    if options.enabled
        return create_czm_mesh(czm_submesh, thermal_mesh; separator_interface=options.separator_interface)
    end
    options.separator_interface === :merged || throw(ArgumentError(
        "czm.enabled=false requires separator_interface=:merged"))
    bonded = czm_submesh.mesh_bonded
    return CohesiveMesh(bonded.node, bonded.element, CohesiveElement[], czm_submesh)
end

function separator_contact_layers(submesh::CzmSubmesh, n_segments::Int)
    ne = size(submesh.mesh.element, 1)
    n_segments > 0 && ne % n_segments == 0 ||
        throw(ArgumentError("invalid thermal segment count for the layered mechanical mesh"))
    all(submesh.thermal_elem_map[e] == mod1(e, n_segments) for e in 1:ne) ||
        throw(ArgumentError("mechanical layer segments do not match their thermal parents"))

    layers = submesh.material_type[1:n_segments:ne]
    interfaces = Tuple{Int,Symbol}[]
    for layer in 1:length(layers)-1
        m_inner, m_outer = layers[layer], layers[layer+1]
        if (m_inner, m_outer) in ((:PE, :SP), (:SP, :PE))
            push!(interfaces, (layer, :SP_PE))
        elseif (m_inner, m_outer) in ((:NE, :SP), (:SP, :NE))
            push!(interfaces, (layer, :SP_NE))
        end
    end
    length(interfaces) == 3 ||
        throw(ArgumentError("expected three separator–coating faces within each winding segment"))
    return interfaces
end

function build_separator_contacts!(pairs, node, bulk, last_node, submesh, thermal, separator_layers)
    raw = submesh.mesh.element
    n_segments = size(thermal.element, 1)
    n_angles = n_segments + 1
    for (layer, interface_type) in separator_layers
        inner_elems = (layer - 1) * n_segments .+ (1:n_segments)
        outer_elems = layer * n_segments .+ (1:n_segments)
        # Both mesh generators number each layer boundary as one continuous node chain.
        inner = layer * n_angles .+ (1:n_angles)
        outer = last_node .+ (1:n_angles)
        node[outer, :] = node[inner, :]
        for k in 1:n_segments, j in k:k+1
            e_inner, e_outer = inner_elems[k], outer_elems[k]
            inner[j] in view(bulk, e_inner, :) ||
                throw(ArgumentError("missing separator node $(inner[j]) on inner element $e_inner"))
            col = findfirst(==(inner[j]), view(bulk, e_outer, :))
            col === nothing &&
                throw(ArgumentError("missing separator node $(inner[j]) on outer element $e_outer"))
            bulk[e_outer, col] = outer[j]
        end
        append_separator_contact_chain!(pairs, node, raw, inner, outer,
            inner_elems, outer_elems, interface_type, false)
        last_node += n_angles
    end

    phi_inner_elems, phi_outer_elems = separator_phi_elements(submesh, thermal)
    if !isempty(submesh.phi_pairs)
        # The outer node of this turn's SP is the physically inner side of the interface.
        append_separator_contact_chain!(pairs, node, raw, first.(submesh.phi_pairs),
            last.(submesh.phi_pairs), phi_inner_elems, phi_outer_elems, :SP_PE, true)
    end
    used = falses(last_node)
    used[vec(bulk)] .= true
    all(used) || throw(ArgumentError("separator contact mesh contains unreferenced bulk nodes"))
    return last_node
end

function separator_phi_elements(submesh, thermal)
    n_segments = size(thermal.element, 1)
    phi = submesh.phi_pairs
    if n_segments == 1  # The flat unit strip has no interturn surface.
        isempty(phi) || throw(ArgumentError("the unit strip cannot have Φ contact pairs"))
        return 1:0, 1:0
    end

    # The parent segment of the first Q4 in turn two gives the shift, independently of Φ.
    turn2 = findfirst(==(2), view(submesh.winding_turn, 1:n_segments))
    turn2 === nothing && throw(ArgumentError("the spiral mesh has no second turn"))
    n_turn = turn2 - 1
    n_overlap = n_segments - n_turn
    length(phi) == n_overlap + 1 ||
        throw(ArgumentError("expected $(n_overlap + 1) Φ pairs, found $(length(phi))"))
    allunique(first.(phi)) && allunique(last.(phi)) ||
        throw(ArgumentError("Φ pairs must map each node to a unique node on the opposite winding edge"))

    raw = submesh.mesh
    first_sp = size(raw.element, 1) - n_segments
    sp_elems = first_sp .+ (1:n_overlap)
    pe_elems = n_turn .+ (1:n_overlap)
    for k in 1:n_overlap
        sp, pe = sp_elems[k], pe_elems[k]
        raw_sp = (raw.element[sp, 2], raw.element[sp, 3])
        raw_pe = (raw.element[pe, 1], raw.element[pe, 4])
        (phi[k], phi[k+1]) == ((raw_sp[1], raw_pe[1]), (raw_sp[2], raw_pe[2])) ||
            throw(ArgumentError("Φ pairs $k and $(k+1) do not match consecutive winding edges"))
    end

    thermal_sp = [thermal.element[1, 2]; thermal.element[1:n_overlap, 3]]
    thermal_pe = [thermal.element[turn2, 1]; thermal.element[pe_elems, 4]]
    for ((n_sp, n_pe), t_sp, t_pe) in zip(phi, thermal_sp, thermal_pe)
        coincident_mesh_nodes(raw.node, n_sp, raw.node, n_pe) &&
            coincident_mesh_nodes(raw.node, n_sp, thermal.node, t_sp) &&
            coincident_mesh_nodes(raw.node, n_pe, thermal.node, t_pe) ||
            throw(ArgumentError("Φ pair ($n_sp, $n_pe) must be coincident on the mechanical and thermal edges"))
    end
    return sp_elems, pe_elems
end

function coincident_mesh_nodes(node_a, a, node_b, b)
    return hypot(node_a[a, 1] - node_b[b, 1], node_a[a, 2] - node_b[b, 2]) <= 1e-9
end

function append_separator_contact_chain!(pairs, node, raw, inner, outer,
        inner_elems, outer_elems, interface_type, interturn)
    weights = zeros(length(inner))
    normals = zeros(length(inner), 2)
    tangents = zeros(length(inner), 2)
    for k in eachindex(inner_elems, outer_elems)
        a, b = inner[k], inner[k+1]
        dx, dy = node[b, 1] - node[a, 1], node[b, 2] - node[a, 2]
        edge_length = hypot(dx, dy)
        isfinite(edge_length) && edge_length > 0 ||
            throw(ArgumentError("degenerate separator contact edge ($a, $b)"))
        ei, eo = inner_elems[k], outer_elems[k]
        q_inner, q_outer = view(raw, ei, :), view(raw, eo, :)
        cx = sum(node[q_outer, 1]) - sum(node[q_inner, 1])
        cy = sum(node[q_outer, 2]) - sum(node[q_inner, 2])
        orientation = dy * cx - dx * cy
        isfinite(orientation) && !iszero(orientation) ||
            throw(ArgumentError("cannot orient separator contact edge ($a, $b) from element $ei toward element $eo"))
        # A rotated edge vector already includes the edge length used in the nodal quadrature.
        side = sign(orientation)
        for j in k:k+1
            weights[j] += edge_length / 2
            normals[j, 1] += side * dy / 2
            normals[j, 2] -= side * dx / 2
            tangents[j, 1] += dx / 2
            tangents[j, 2] += dy / 2
        end
    end
    for j in eachindex(inner, outer)
        nx, ny = normals[j, 1], normals[j, 2]
        normal_length = hypot(nx, ny)
        normal_length > 0 ||
            throw(ArgumentError("cannot orient separator contact pair ($(inner[j]), $(outer[j]))"))
        normal = (nx / normal_length, ny / normal_length)
        # The tangent follows the layer chain in both the spiral and the flat strip.
        side = sign(-ny * tangents[j, 1] + nx * tangents[j, 2])
        isfinite(side) && !iszero(side) ||
            throw(ArgumentError("cannot orient separator contact tangent at node $(inner[j])"))
        tangent = (-side * normal[2], side * normal[1])
        push!(pairs, SeparatorContactPair(inner[j], outer[j], normal, tangent, weights[j],
            interface_type, interturn))
    end
    return pairs
end

# build_czm_submesh - v3 内部辅助：构造径向 8 层分层 Q4 子网格
# ========================================================================

"""
    merge_phi_pairs(mesh, phi_pairs, gsorder) -> (mesh_bonded, phi_keep)

把未合并力学网格上的真实 Φ 配对消元为共享自由度拓扑。配对必须索引有效、
外/内节点不同且坐标重合；任何不满足均显式报错，不做就近吸附。
"""
function merge_phi_pairs(mesh::Mesh, phi_pairs::Vector{Tuple{Int,Int}}, gsorder::Int)
    nnode = mesh.nlen
    isempty(phi_pairs) && return mesh, collect(1:nnode)

    merge_map = Dict{Int,Int}()
    for (outer_n, inner_n) in phi_pairs
        dist = hypot(mesh.node[outer_n, 1] - mesh.node[inner_n, 1],
                     mesh.node[outer_n, 2] - mesh.node[inner_n, 2])
        dist <= 1e-9 || error(
            "merge_phi_pairs: Φ 配对 ($outer_n, $inner_n) 坐标不重合（distance=$dist），拒绝合并")
        merge_map[outer_n] = inner_n
    end

    element_b = copy(mesh.element)
    for e in axes(element_b, 1), c in axes(element_b, 2)
        element_b[e, c] = get(merge_map, element_b[e, c], element_b[e, c])
    end
    keep = trues(nnode)
    for outer_n in keys(merge_map)
        keep[outer_n] = false
    end
    old2new = cumsum(keep)
    for e in axes(element_b, 1), c in axes(element_b, 2)
        element_b[e, c] = old2new[element_b[e, c]]
    end
    node_b = mesh.node[keep, :]
    gs_b = GetGS(element_b, node_b, gsorder, "Q4")
    mesh_bonded = Mesh("Q4", 2, node_b, count(keep), element_b, gs_b)
    return mesh_bonded, findall(keep)
end

"""
    build_czm_submesh(param, thermal2D, theta, thermal_phi_pairs; gsorder) -> CzmSubmesh

构造径向 8 层分层 Q4 子网格。周向节点直接继承热网格，
`thermal_elem_map` 与力学 Φ 节点对均由热网格拓扑直接生成。Φ 只表示
跨匝 outer/inner 配对，不参与 cohesive 面计数；cohesive 总数由四个真实面
乘整条螺旋分段总数 `length(theta)-1` 决定。
不导出（仅由 jellyroll_collector_seed_mesh 调用）。

见 spec §4.1.1。
"""
function build_czm_submesh(param, thermal2D, theta::AbstractVector{<:Real},
        thermal_phi_pairs::Vector{Tuple{Int,Int}}; gsorder::Int, thin_subdiv::Int=1)
    thin_subdiv >= 1 || error("build_czm_submesh: thin_subdiv must be >= 1, got $thin_subdiv")
    # 螺旋几何参数（与粗热网格一致，使用归一化值）
    a = param.cell.Rin
    s_total = param.cell.layer
    b = s_total / (2 * pi)

    # 径向 8 层厚度（按层序 PE→PCC→PE→SP→NE→NCC→NE→SP）
    layer_thicknesses = [
        param.PE.thickness, param.PCC.thickness,
        param.PE.thickness, param.SP.thickness,
        param.NE.thickness, param.NCC.thickness,
        param.NE.thickness, param.SP.thickness,
    ]
    material_sequence = [:PE, :PCC, :PE, :SP, :NE, :NCC, :NE, :SP]
    if thin_subdiv > 1
        # Batch 2''（D-B2''-1）：厚涂层（PE/NE）径向等厚细分（用户语义：细分承载压缩/起皱的厚层），材料继承；同材内部边界豁免
        ts = Float64[]; ms = Symbol[]
        for (t, m) in zip(layer_thicknesses, material_sequence)
            k = m in (:PE, :NE) ? thin_subdiv : 1   # 细分厚涂层（PE/NE）：本征应变压缩载体、起皱物理所在
            for _ in 1:k
                push!(ts, t / k); push!(ms, m)
            end
        end
        layer_thicknesses = ts
        material_sequence = ms
    end
    n_layers = length(layer_thicknesses)
    @assert sum(layer_thicknesses) ≈ s_total rtol=1e-6

    n_segments = length(theta) - 1

    # 节点：(n_layers+1) 条螺旋 × (n_segments+1) 点
    n_spirals = n_layers + 1
    nnode = n_spirals * (n_segments + 1)
    node = zeros(Float64, nnode, 2)

    s_offsets = [0.0; cumsum(layer_thicknesses)]
    for layer_idx in 0:n_layers
        s_offset = s_offsets[layer_idx + 1]
        r = a .+ b .* theta .+ s_offset
        x = r .* cos.(theta)
        y = r .* sin.(theta)
        for k in 1:(n_segments + 1)
            node_idx = layer_idx * (n_segments + 1) + k
            node[node_idx, 1] = x[k]
            node[node_idx, 2] = y[k]
        end
    end

    # 单元
    ne = n_layers * n_segments
    element = zeros(Int64, ne, 4)
    material_type = Vector{Symbol}(undef, ne)
    winding_turn = Vector{Int}(undef, ne)
    thermal_elem_map = Vector{Int}(undef, ne)

    elem_idx = 0
    for layer_idx in 1:n_layers
        s_offset = s_offsets[layer_idx]
        for seg in 1:n_segments
            elem_idx += 1
            inner_base = (layer_idx - 1) * (n_segments + 1)
            outer_base = layer_idx * (n_segments + 1)
            element[elem_idx, 1] = inner_base + seg
            element[elem_idx, 2] = outer_base + seg
            element[elem_idx, 3] = outer_base + seg + 1
            element[elem_idx, 4] = inner_base + seg + 1

            material_type[elem_idx] = material_sequence[layer_idx]

            theta_center = 0.5 * (theta[seg] + theta[seg + 1])
            winding_turn[elem_idx] = floor(Int, (theta_center - theta[1]) / (2 * pi)) + 1
            thermal_elem_map[elem_idx] = seg
        end
    end

    n_theta_nodes = n_segments + 1
    phi_pairs = Tuple{Int,Int}[]
    sizehint!(phi_pairs, length(thermal_phi_pairs))
    for (thermal_outer, thermal_inner) in thermal_phi_pairs
        outer_col = thermal_outer - n_theta_nodes
        inner_col = thermal_inner
        mechanical_outer = n_layers * n_theta_nodes + outer_col
        mechanical_inner = inner_col
        push!(phi_pairs, (mechanical_outer, mechanical_inner))
    end

    # —— v1.5 §3.4：Φ 缝默认完美粘结（与层内 SP–涂层共享节点同构）——
    # .mesh 保留未合并布局（插值 mod 定位原封不动）；mesh_bonded 为合并后拓扑网格。
    gs = GetGS(element, node, gsorder, "Q4")
    mesh = Mesh("Q4", 2, node, nnode, element, gs)

    mesh_bonded, phi_keep = merge_phi_pairs(mesh, phi_pairs, gsorder)
    return CzmSubmesh(mesh, material_type, winding_turn, thermal_elem_map,
                      phi_pairs, mesh_bonded, phi_keep)
end
