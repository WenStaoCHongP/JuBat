# Cohesive-element geometry, kinematics, and assembly.

"""
    CohesiveElementGeom

预计算的单个 cohesive 单元几何信息。构建后不变。
"""
struct CohesiveElementGeom
    length::Float64                    # 单元长度
    n_vec::Vector{Float64}             # 法向量 [2]
    t_vec::Vector{Float64}             # 切向量 [2]
    R::Matrix{Float64}                 # 旋转矩阵 [2×2]
    dofs::Vector{Int64}                # 全局 DOF 编号 [8]: [2n1-1,2n1,2n2-1,2n2,2n3-1,2n3,2n4-1,2n4]
    nodes_bottom::Vector{Int64}        # 底面节点 [n1, n2]
    nodes_top::Vector{Int64}           # 顶面节点 [n4, n3]
    gauss_wts::Vector{Float64}         # Gauss 权重
    gauss_pts::Vector{Float64}         # Gauss 点坐标
end

"""
    CZMAssemblyWorkspace

CZM 每轮 Newton 迭代复用的工作区。避免单元级临时分配。
所有中间矩阵/向量运算使用 mul! 复用预分配数组。
"""
mutable struct CZMAssemblyWorkspace
    # 单元级工作区
    u_e::Vector{Float64}              # 单元位移 [8]
    K_e::Matrix{Float64}              # 单元刚度矩阵 [8×8]
    f_int_e::Vector{Float64}          # 单元内力 [8]
    B_global::Matrix{Float64}         # 全局 B 矩阵 [2×8]
    B_local::Matrix{Float64}          # 局部 B 矩阵 [2×8]（mul! 输出）
    δ_local::Vector{Float64}          # 局部分离 [2]（mul! 输出）
    BL_dT::Matrix{Float64}            # B_local' * dT_dδ [8×2]（mul! 输出）
    BL_dT_B::Matrix{Float64}          # BL_dT * B_local [8×8]（mul! 输出）
    T_vec::Vector{Float64}            # [T_n, T_t] 牵引力向量
    BLtT::Vector{Float64}             # B_local' * T_vec [8]（mul! 输出）
    # 全局级工作区
    f_int_coh::Vector{Float64}        # 全局 cohesive 内力
    separations::Vector{Tuple{Float64, Float64}}  # 单元分离
    tractions::Vector{Tuple{Float64, Float64}}     # 单元牵引
    # cohesive 刚度矩阵；实际 DOF 稀疏模式由首次装配建立
    K_coh::SparseMatrixCSC{Float64, Int64}
    K_coh_pmap::Array{Int64,3}
    separator_assembly::Union{Nothing,SeparatorContactAssembly}
    K_direction::Union{Nothing,SparseMatrixCSC{Float64,Int}}
    # 缓存未缩放的 BC 后矩阵及对应分解，摩擦接触分解同时保存双边尺度。
    K_bc_factor_matrix::Union{Nothing, SparseMatrixCSC{Float64, Int64}}
    K_bc_factorization::Any

    function CZMAssemblyWorkspace(ndof::Int, n_coh::Int)
        K_coh_sp = spzeros(Float64, max(ndof, 1), max(ndof, 1))

        new(zeros(8), zeros(8, 8), zeros(8), zeros(2, 8),
            zeros(2, 8), zeros(2), zeros(8, 2), zeros(8, 8),
            zeros(2), zeros(8),
            zeros(max(ndof, 1)),
            Vector{Tuple{Float64, Float64}}(undef, max(n_coh, 1)),
            Vector{Tuple{Float64, Float64}}(undef, max(n_coh, 1)),
            K_coh_sp, Array{Int64,3}(undef, 8, 8, 0),
            nothing,
            nothing,
            nothing,
            nothing)
    end
end

"""
    cohesive_local_frame(czm_mesh, elem) -> (L, n_vec, t_vec, R)

构造 cohesive 局部标架。正法向由 `host_inner_elem → host_outer_elem` 的质心方向
定向，不能只依赖界面边的节点顺序：Jellyroll 节点沿逆时针 θ 递增时，固定左法向
指向卷芯内侧，会把物理张开误判为受压。
"""
function cohesive_local_frame(czm_mesh::CohesiveMesh, elem::CohesiveElement)
    n1, n2 = elem.nodes_bottom
    x1, y1 = czm_mesh.node[n1, 1], czm_mesh.node[n1, 2]
    x2, y2 = czm_mesh.node[n2, 1], czm_mesh.node[n2, 2]
    dx, dy = x2 - x1, y2 - y1
    L = hypot(dx, dy)
    L >= 1e-15 || error(
        "degenerate cohesive element $(elem.id): tangential length is $L")

    t_vec = [dx / L, dy / L]
    n_vec = [-t_vec[2], t_vec[1]]

    inner_nodes = czm_mesh.bulk_element[elem.host_inner_elem, :]
    outer_nodes = czm_mesh.bulk_element[elem.host_outer_elem, :]
    cx_inner = sum(czm_mesh.node[n, 1] for n in inner_nodes) / length(inner_nodes)
    cy_inner = sum(czm_mesh.node[n, 2] for n in inner_nodes) / length(inner_nodes)
    cx_outer = sum(czm_mesh.node[n, 1] for n in outer_nodes) / length(outer_nodes)
    cy_outer = sum(czm_mesh.node[n, 2] for n in outer_nodes) / length(outer_nodes)
    orientation = n_vec[1] * (cx_outer - cx_inner) +
                  n_vec[2] * (cy_outer - cy_inner)
    abs(orientation) > 1e-15 || error(
        "cohesive element $(elem.id) cannot orient its normal from " *
        "host_inner_elem=$(elem.host_inner_elem) to " *
        "host_outer_elem=$(elem.host_outer_elem)")
    if orientation < 0.0
        n_vec .*= -1.0
    end

    R = [n_vec[1] n_vec[2]; t_vec[1] t_vec[2]]
    return L, n_vec, t_vec, R
end


"""
    assemble_czm_system(czm_mesh, u, param; czm)

组装内聚力单元的全局刚度矩阵和内力向量；真实逐GP历史为唯一损伤输入。
按 cohesive 单元 `interface_type` 直读界面参数宿主（:PE_PCC→`param.PCC`、
:NE_NCC→`param.NCC`，2026-08-30 重构）；Λ 使用点内联 `param.scale.L/δ_czm`。

# 返回
- `K_coh`: 内聚力刚度矩阵 (ndof × ndof)
- `f_int_coh`: 内聚力内力向量 (ndof,)
- `separations`: 每个单元的分离位移
- `tractions`: 每个单元的牵引力

K_coh/f_int_coh/separations/tractions 均借用同一会话装配缓冲；跨下一次装配保留时由调用者 copy。
"""
function assemble_czm_system(czm_mesh::CohesiveMesh, u, param::Params; czm)
    return evaluate_czm_response(czm_mesh, u, param; czm, assemble_equilibrium=true)
end

function evaluate_czm_response(czm_mesh::CohesiveMesh, u, param::Params; czm, assemble_equilibrium)
    gp_damage_states = czm.gp_damage_states
    gp_trial_states = czm.gp_trial_states
    gp_capture = czm.gp_capture
    gp_history_loading = czm.gp_history_loading
    visc_beta = czm.visc_beta
    czm_model = czm.options.model
    nnode = size(czm_mesh.node, 1)
    ndof = 2 * nnode
    n_coh = length(czm_mesh.cohesive_elements)
    ngp = length(NCweight(czm_mesh.czm_submesh.mesh_bonded.gs.order)[1])
    size(gp_damage_states) == (n_coh, ngp) || throw(DimensionMismatch("GP damage history size mismatch"))
    gp_trial_states === nothing || size(gp_trial_states) == size(gp_damage_states) ||
        throw(DimensionMismatch("GP trial history size mismatch"))
    if gp_capture !== nothing
        all(a -> size(a) == size(gp_damage_states),
            (gp_capture.separation_n, gp_capture.separation_t,
             gp_capture.traction_n, gp_capture.traction_t)) ||
            throw(DimensionMismatch("GP output and history sizes differ"))
    end

    geom_cache = cohesive_geometry(czm_mesh; czm_workspace=czm.workspace)
    ws = assembly_workspace(czm_mesh; czm_workspace=czm.workspace)

    K_coh = ws.K_coh
    if assemble_equilibrium
        # 每轮重置
        fill!(ws.f_int_coh, 0.0)
        # 首次调用时构建稀疏结构（基于 DOF 映射），后续只清零 nonzero 值
        if size(K_coh, 1) != ndof || nnz(K_coh) == 0
            # 构建 sparsity pattern：每个 cohesive 单元贡献 8×8 块
            I_pat = Int64[]
            J_pat = Int64[]
            sizehint!(I_pat, n_coh * 64)
            sizehint!(J_pat, n_coh * 64)
            for i in 1:n_coh
                dofs = geom_cache[i].dofs
                for a in 1:8
                    for b in 1:8
                        push!(I_pat, dofs[a])
                        push!(J_pat, dofs[b])
                    end
                end
            end
            V_pat = zeros(Float64, length(I_pat))
            K_coh = sparse(I_pat, J_pat, V_pat, ndof, ndof)
            pmap = Array{Int64,3}(undef, 8, 8, n_coh)
            for i in 1:n_coh
                dofs = geom_cache[i].dofs
                for a in 1:8, b in 1:8
                    row, col = dofs[a], dofs[b]
                    lo, hi = K_coh.colptr[col], K_coh.colptr[col+1]-1
                    pos = lo-1 + searchsortedfirst(view(K_coh.rowval, lo:hi), row)
                    lo <= pos <= hi && K_coh.rowval[pos] == row ||
                        error("Missing cohesive CSC entry for element $i, DOFs ($row, $col)")
                    pmap[a,b,i] = pos
                end
            end
            # The slot map belongs to this workspace's CSC pattern.
            ws.K_coh = K_coh
            ws.K_coh_pmap = pmap
        end

        # 清零 nonzero 值（O(nnz)，无分配）
        nzval = nonzeros(K_coh)
        pmap = ws.K_coh_pmap
        fill!(nzval, 0.0)
    end

    # Λ：位移空间（L 归一）→ 分离空间（δ_czm 归一）换算因子（重设计 v2 §5）。
    # 虚功一致性：δ̃ = Λ·B·ũ；内力 f = ∫BᵀT̃ dΓ 不乘 Λ；切线刚度乘一次 Λ。
    Λ = param.scale.L / param.scale.δ_czm

    @inbounds for i in 1:n_coh
        # 按 interface_type 直读界面参数宿主（:PE_PCC→PCC、:NE_NCC→NCC）
        iface = czm_mesh.cohesive_elements[i].interface_type
        ip = iface === :PE_PCC ? param.PCC : param.NCC
        law = BilinearCohesiveLaw(ip, czm_model)

        if assemble_equilibrium
            fill!(ws.K_e, 0.0)
            fill!(ws.f_int_e, 0.0)
        end

        T_n_avg = 0.0
        T_t_avg = 0.0
        δ_n_avg = 0.0
        δ_t_avg = 0.0
        w_sum = 0.0

        geom = geom_cache[i]
        L = geom.length
        R = geom.R
        dofs = geom.dofs
        wts = geom.gauss_wts
        pts = geom.gauss_pts

        # 提取单元位移
        ws.u_e[1] = u[dofs[1]]; ws.u_e[2] = u[dofs[2]]
        ws.u_e[3] = u[dofs[3]]; ws.u_e[4] = u[dofs[4]]
        ws.u_e[5] = u[dofs[5]]; ws.u_e[6] = u[dofs[6]]
        ws.u_e[7] = u[dofs[7]]; ws.u_e[8] = u[dofs[8]]

        for (g, (ξ, w)) in enumerate(zip(pts, wts))
            damage_state = gp_damage_states[i, g]
            N1 = 0.5 * (1.0 - ξ)
            N2 = 0.5 * (1.0 + ξ)

            fill!(ws.B_global, 0.0)
            ws.B_global[1, 1] = -N1; ws.B_global[2, 2] = -N1
            ws.B_global[1, 3] = -N2; ws.B_global[2, 4] = -N2
            ws.B_global[1, 5] = N2;  ws.B_global[2, 6] = N2
            ws.B_global[1, 7] = N1;  ws.B_global[2, 8] = N1

            # B_local = R * B_global  （mul! 无分配）
            mul!(ws.B_local, R, ws.B_global)

            # δ_local = B_local * u_e  （mul! 无分配）
            mul!(ws.δ_local, ws.B_local, ws.u_e)
            # 换算到分离空间（δ_czm 归一），与本构参数 δ_0*/δ_c*/K* 同参考
            δ_n = Λ * ws.δ_local[1]
            δ_t = Λ * ws.δ_local[2]

            step_data = CohesiveStepData(visc_beta,
                gp_history_loading !== nothing && gp_history_loading[i,g])
            if assemble_equilibrium
                traction, dT_dδ, new_state = cohesive_response(law, (δ_n, δ_t), damage_state, step_data)
            else
                traction, new_state = bilinear_trial_response(law, (δ_n, δ_t), damage_state, step_data)
            end
            T_n, T_t = traction
            if gp_capture !== nothing
                gp_capture.separation_n[i, g] = δ_n
                gp_capture.separation_t[i, g] = δ_t
                gp_capture.traction_n[i, g] = T_n
                gp_capture.traction_t[i, g] = T_t
            end
            if gp_trial_states !== nothing
                gp_trial_states[i, g] = new_state
            end

            if assemble_equilibrium
                J = L / 2.0
                wJ = w * J

                # BL_dT = B_local' * dT_dδ  （mul! 无分配）
                mul!(ws.BL_dT, transpose(ws.B_local), dT_dδ)

                # K_e += wJ * Λ * BL_dT * B_local  （mul! 无分配）
                # dT̃/dũ = (dT̃/dδ̃)·Λ·B —— 切线刚度含一次 Λ（重设计 v2 §5 式(3)）
                mul!(ws.BL_dT_B, ws.BL_dT, ws.B_local)
                wJΛ = wJ * Λ
                for a in 1:8
                    for b in 1:8
                        ws.K_e[a, b] += wJΛ * ws.BL_dT_B[a, b]
                    end
                end

                # f_int_e += wJ * B_local' * [T_n, T_t]  （mul! 无分配）
                ws.T_vec[1] = T_n
                ws.T_vec[2] = T_t
                mul!(ws.BLtT, transpose(ws.B_local), ws.T_vec)
                for a in 1:8
                    ws.f_int_e[a] += wJ * ws.BLtT[a]
                end
            end

            T_n_avg += w * T_n
            T_t_avg += w * T_t
            δ_n_avg += w * δ_n
            δ_t_avg += w * δ_t
            w_sum += w
        end

        if w_sum > 0.0
            T_n_avg /= w_sum
            T_t_avg /= w_sum
            δ_n_avg /= w_sum
            δ_t_avg /= w_sum
        end

        ws.separations[i] = (δ_n_avg, δ_t_avg)
        ws.tractions[i] = (T_n_avg, T_t_avg)

        if assemble_equilibrium
            # Preserve element and local accumulation order.
            for a in 1:8
                ws.f_int_coh[dofs[a]] += ws.f_int_e[a]
                for b in 1:8
                    nzval[pmap[a,b,i]] += ws.K_e[a,b]
                end
            end
        end
    end

    assemble_equilibrium && return K_coh, ws.f_int_coh, ws.separations, ws.tractions
    return ws.separations, ws.tractions
end

function cohesive_gp_gap_matrix!(B_local, B, geom, g)
    xi = geom.gauss_pts[g]
    N1, N2 = 0.5 * (1 - xi), 0.5 * (1 + xi)
    B[1,1] = B[2,2] = -N1
    B[1,3] = B[2,4] = -N2
    B[1,5] = B[2,6] = N2
    B[1,7] = B[2,8] = N1
    mul!(B_local, geom.R, B)
    return B_local
end

function cohesive_gp_gap!(delta, u_e, B_local, u, dofs, scale)
    for k in eachindex(u_e)
        u_e[k] = u[dofs[k]]
    end
    mul!(delta, B_local, u_e)
    return scale * delta[1], scale * delta[2]
end

"""Prepare a single-GP gap evaluator for repeated trial displacements."""
function cohesive_gp_gap_map(geom::CohesiveElementGeom, g::Int, scale)
    B_local = cohesive_gp_gap_matrix!(zeros(2,8), zeros(2,8), geom, g)
    u_e, delta = zeros(8), zeros(2)
    return u -> cohesive_gp_gap!(delta, u_e, B_local, u, geom.dofs, scale)
end

"""GP gaps from cached mesh kinematics; independent output/scratch, no assembly-buffer writes."""
function cohesive_gp_separations(czm_mesh::CohesiveMesh, u, param::Params;
        czm_workspace::CZMWorkspace)
    geometry = cohesive_geometry(czm_mesh; czm_workspace=czm_workspace)
    scale = param.scale.L / param.scale.δ_czm
    n, ng = length(geometry), length(geometry[1].gauss_pts)
    δ_n, δ_t = zeros(n, ng), zeros(n, ng)
    B, B_local, u_e, delta = zeros(2,8), zeros(2,8), zeros(8), zeros(2)
    for (i, geom) in enumerate(geometry), g in eachindex(geom.gauss_pts)
        cohesive_gp_gap_matrix!(B_local, B, geom, g)
        δ_n[i,g], δ_t[i,g] = cohesive_gp_gap!(delta, u_e, B_local, u, geom.dofs, scale)
    end
    return (separation_n=δ_n, separation_t=δ_t)
end

"""
    collector_params(param, iface) -> CurrentCollector

界面符号 → 参数宿主：`:PE_PCC → param.PCC`、`:NE_NCC → param.NCC`。
"""
function collector_params(param::Params, iface::Symbol)
    iface === :PE_PCC && return param.PCC
    iface === :NE_NCC && return param.NCC
    error("collector_params: unknown interface_type $iface")
end

"""
    build_cohesive_geometry(czm_mesh; czm_workspace) -> Vector{CohesiveElementGeom}

预计算全部 cohesive 单元的局部标架/DOF/积分表（纯几何派生，gs 同款）。
"""
function build_cohesive_geometry(czm_mesh::CohesiveMesh)
    n_coh = length(czm_mesh.cohesive_elements)
    geom = Vector{CohesiveElementGeom}(undef, n_coh)
    order = czm_mesh.czm_submesh.mesh_bonded.gs.order
    for (i, elem) in enumerate(czm_mesh.cohesive_elements)
        n1, n2 = elem.nodes_bottom
        n4, n3 = elem.nodes_top
        L, n_vec, t_vec, R = cohesive_local_frame(czm_mesh, elem)
        dofs = [2*n1-1, 2*n1, 2*n2-1, 2*n2, 2*n3-1, 2*n3, 2*n4-1, 2*n4]
        wts, pts = NCweight(order)
        geom[i] = CohesiveElementGeom(L, n_vec, t_vec, R, dofs,
                                      [n1, n2], [n4, n3], wts, pts)
    end
    return geom
end

"""
    cohesive_geometry(czm_mesh; czm_workspace) -> Vector{CohesiveElementGeom}

cohesive 标架惰性访问器：首次调用构建并挂到 `czm_workspace.cohesive_geom`。
"""
function cohesive_geometry(czm_mesh::CohesiveMesh; czm_workspace::CZMWorkspace)
    check_czm_workspace(czm_mesh, czm_workspace)
    czm_workspace.cohesive_geom === nothing && (czm_workspace.cohesive_geom = build_cohesive_geometry(czm_mesh))
    return czm_workspace.cohesive_geom::Vector{CohesiveElementGeom}
end

"""
    assembly_workspace(czm_mesh; czm_workspace) -> CZMAssemblyWorkspace

装配工作区惰性访问器：首次调用分配并挂到 `czm_workspace.ws`（预分配复用，值每轮重写）。
"""
function assembly_workspace(czm_mesh::CohesiveMesh; czm_workspace::CZMWorkspace)
    check_czm_workspace(czm_mesh, czm_workspace)
    czm_workspace.ws === nothing && (czm_workspace.ws = CZMAssemblyWorkspace(2 * size(czm_mesh.node, 1), length(czm_mesh.cohesive_elements)))
    return czm_workspace.ws::CZMAssemblyWorkspace
end
