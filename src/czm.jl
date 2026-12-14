# CZM damage state, material lookup, and system assembly.
# DamageState 定义已前移至 CouplingState.jl（2026-08-30：MechState 字段需要它在
# include 顺序中更早可用）。

# ========================================================================
# CZM Assembly Cache & Workspace
# ========================================================================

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
    # basic 非几何路径的 BC 后矩阵快照与原生 factorize 结果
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
            K_coh_sp,
            nothing,
            nothing)
    end
end

struct BulkElementGP
    w::Float64
    detJ::Float64
    dNdx::Vector{Float64}
    dNdy::Vector{Float64}
end

"""
每线程装配小矩阵复用缓冲（T1-d，任务 47 增补）：run_gp 体内逐 GP 的
B/G/Sh/BtS/DB/BtDB/GtSh/GtShG 与每元素 f_e/K_e 全部落在此结构，消除
每步 ~15 万次小分配及多线程下的 GC 争用。`Threads.@threads` 循环体内无
yield 点，task 不跨元素迁移，按 threadid 取用安全。
"""
struct BulkGPScratch
    f_e::Vector{Float64}
    K_e::Matrix{Float64}
    B::Matrix{Float64}
    G::Matrix{Float64}
    Sh::Matrix{Float64}
    Svec::Vector{Float64}
    BtS::Vector{Float64}
    DB::Matrix{Float64}
    BtDB::Matrix{Float64}
    GtSh::Matrix{Float64}
    GtShG::Matrix{Float64}
end

function BulkGPScratch()
    BulkGPScratch(zeros(Float64, 8), zeros(Float64, 8, 8),
        zeros(Float64, 3, 8), zeros(Float64, 4, 8), zeros(Float64, 4, 4),
        Vector{Float64}(undef, 3), Vector{Float64}(undef, 8),
        Matrix{Float64}(undef, 3, 8), Matrix{Float64}(undef, 8, 8),
        Matrix{Float64}(undef, 8, 4), Matrix{Float64}(undef, 8, 8))
end

"""
bulk 装配两阶段缓存（T1-c，任务 47）：ke/fe 逐单元缓冲、与现行三元组 sparse()
同 pattern 的预分配 CSC、以及每元素 8×8 块到 CSC 存储位的定位表 pmap。
pattern 由与旧路径完全相同的三元组顺序构建；散射阶段按元素序累加，
与 Base sparse! 的零初始化+顺序累加逐位一致。
"""
struct BulkAssemblyCache
    ke::Array{Float64, 3}
    fe::Matrix{Float64}
    colptr::Vector{Int64}
    rowval::Vector{Int64}
    nzval::Vector{Float64}
    pmap::Array{Int64, 3}
    scratch::Vector{BulkGPScratch}
end

# ========================================================================
# 2. 系统组装
# ========================================================================

"""
    moduli_of(param, mt::Symbol) -> (E, ν)

按材料类型从 param 读取体模量、泊松比，并**统一到 CZM 应力空间（σ_czm 参考）**。
供 assemble_bulk_stiffness / assemble_thermal_chemical_load 复用。

材料类型对应 CzmSubmesh.material_type 中的 Symbol：
- :PE  → 涂层模量 param.PE.E_coat / param.PE.nu_coat
- :NE  → 涂层模量 param.NE.E_coat / param.NE.nu_coat
- :SP  → param.SP.E / param.SP.nu
- :PCC → param.PCC.E / param.PCC.nu
- :NCC → param.NCC.E / param.NCC.nu

双重再缩放（重设计 v2 §3）：模量字段在 NormaliseParam 中以 scale.E_coat 归一，
而 CZM 牵引-分离律以 scale.σ_czm 归一。体刚度与内聚力刚度装配到同一残差，
必须共享应力参考，故此处乘 `scale.E_coat / scale.σ_czm` 转到 σ_czm 空间
（与逐层 bulk 本构和界面牵引共享应力参考的契约一致）。

注意：α 已从此函数移除（I2-a 修复）。两个调用者均不使用 α，且
Jellyroll 参数集已显式设置 SP/PCC/NCC.alphaT；不允许靠默认零隐藏缺参。
如未来热-化学载荷需要 α，应显式新建 ``alpha_of(param, mt)`` helper。
"""
function moduli_of(param, mt::Symbol)
    s = param.scale.E_coat / param.scale.σ_czm
    mt === :PE  && return (param.PE.E_coat * s,  param.PE.nu_coat)
    mt === :NE  && return (param.NE.E_coat * s,  param.NE.nu_coat)
    mt === :SP  && return (param.SP.E * s,       param.SP.nu)
    mt === :PCC && return (param.PCC.E * s,      param.PCC.nu)
    mt === :NCC && return (param.NCC.E * s,      param.NCC.nu)
    error("moduli_of: unknown material_type $mt")
end

"""
    eigenstrain_of(param, mt, dT, Δsn, Δsp) -> ε0

逐层热-化学本征应变（α/β 分层分辨率，2026-08-29）：
ε0 = alphaT(mt)·dT + Ω(mt)/3·Δsoc(mt)。电极膨胀只作用于本层
（NE→Ω_n/3·Δsn，PE→Ω_p/3·Δsp），集流体/隔膜只有热应变
（Jellyroll 参数集 2026-08-31 起按用户指定取物理值：PCC 23e-6、SP 30e-6、
NCC 17e-6 1/K；此前为显式置零）。与 moduli_of 平行查表，
取代旧的跨层均匀 α_eff/β_n/β_p 施加。
"""
function eigenstrain_of(param, mt::Symbol, dT::Real, Δsn::Real, Δsp::Real)
    if mt === :PE
        return param.PE.alphaT * dT + (param.PE.Omega / 3.0) * Δsp
    elseif mt === :NE
        return param.NE.alphaT * dT + (param.NE.Omega / 3.0) * Δsn
    elseif mt === :SP
        return param.SP.alphaT * dT
    elseif mt === :PCC
        return param.PCC.alphaT * dT
    elseif mt === :NCC
        return param.NCC.alphaT * dT
    end
    error("eigenstrain_of: unknown material_type $mt")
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

    # 每轮重置
    fill!(ws.f_int_coh, 0.0)

    K_coh = ws.K_coh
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
        ws.K_coh = K_coh
    end

    # 清零 nonzero 值（O(nnz)，无分配）
    fill!(nonzeros(K_coh), 0.0)

    # Λ：位移空间（L 归一）→ 分离空间（δ_czm 归一）换算因子（重设计 v2 §5）。
    # 虚功一致性：δ̃ = Λ·B·ũ；内力 f = ∫BᵀT̃ dΓ 不乘 Λ；切线刚度乘一次 Λ。
    Λ = param.scale.L / param.scale.δ_czm

    @inbounds for i in 1:n_coh
        # 按 interface_type 直读界面参数宿主（:PE_PCC→PCC、:NE_NCC→NCC）
        iface = czm_mesh.cohesive_elements[i].interface_type
        ip = iface === :PE_PCC ? param.PCC : param.NCC
        law = BilinearCohesiveLaw(ip, czm_model)

        fill!(ws.K_e, 0.0)
        fill!(ws.f_int_e, 0.0)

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
                traction, dT_dδ, new_state = cohesive_response(law, (δ_n, δ_t), damage_state, step_data)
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

        # 组装到预分配稀疏矩阵（直接索引，无 sparse() 重建）
        for a in 1:8
            ws.f_int_coh[dofs[a]] += ws.f_int_e[a]
            for b in 1:8
                K_coh[dofs[a], dofs[b]] += ws.K_e[a, b]
            end
        end
    end

    return K_coh, ws.f_int_coh, ws.separations, ws.tractions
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
    dn, dt = zeros(n, ng), zeros(n, ng)
    B, B_local, u_e, delta = zeros(2,8), zeros(2,8), zeros(8), zeros(2)
    for (i, geom) in enumerate(geometry), g in eachindex(geom.gauss_pts)
        cohesive_gp_gap_matrix!(B_local, B, geom, g)
        dn[i,g], dt[i,g] = cohesive_gp_gap!(delta, u_e, B_local, u, geom.dofs, scale)
    end
    return (separation_n=dn, separation_t=dt)
end

"""
    assemble_bulk_stiffness(czm_mesh, param)

组装固体单元（Q4）的刚度矩阵。按 `czm_submesh.material_type` 分组取
体模量（PE/NE 用 E_coat，SP/PCC/NCC 用连续层 E），不再使用全栈均一模量。

# 返回
- `K_bulk`: 固体刚度矩阵 (ndof × ndof)
"""
function assemble_bulk_stiffness(czm_mesh::CohesiveMesh, param::Params;
        plane_assumption::Symbol=:plane_stress)
    validate_bulk_plane_assumption(plane_assumption, param, czm_mesh.czm_submesh.material_type)
    return _assemble_bulk_stiffness(czm_mesh, param, plane_assumption)
end

function _assemble_bulk_stiffness(czm_mesh::CohesiveMesh, param::Params, plane_assumption::Symbol)
    nnode = size(czm_mesh.node, 1)
    ndof = 2 * nnode
    material_type = czm_mesh.czm_submesh.material_type

    # 需要重新计算高斯积分点，因为节点可能已经改变
    element = czm_mesh.bulk_element
    node = czm_mesh.node
    ne = size(element, 1)
    gsorder = 2

    # 稀疏矩阵组装
    I_idx = Int64[]
    J_idx = Int64[]
    K_vals = Float64[]

    for e in 1:ne
        # 按材料类型查表（PE/NE 用涂层模量，SP/PCC/NCC 用连续层模量）
        E_e, ν_e = moduli_of(param, material_type[e])

        D_mat = bulk_elastic_matrix(E_e, ν_e, plane_assumption)

        # 单元节点
        elem_nodes = element[e, :]
        x_e = node[elem_nodes, 1]
        y_e = node[elem_nodes, 2]

        # 单元刚度矩阵
        K_e = zeros(Float64, 8, 8)

        IntQ4(x_e, y_e; order=gsorder) do ξ, η, w, dNdx, dNdy, detJ
            # B矩阵
            B = zeros(Float64, 3, 8)
            for i in 1:4
                B[1, 2*i-1] = dNdx[i]
                B[2, 2*i] = dNdy[i]
                B[3, 2*i-1] = dNdy[i]
                B[3, 2*i] = dNdx[i]
            end

            # 积分
            K_e += w * detJ * (B' * D_mat * B)
        end

        # 组装到全局
        dofs = Int64[]
        for n in elem_nodes
            push!(dofs, 2*n - 1)
            push!(dofs, 2*n)
        end

        for a in 1:8
            for b in 1:8
                push!(I_idx, dofs[a])
                push!(J_idx, dofs[b])
                push!(K_vals, K_e[a, b])
            end
        end
    end

    K_bulk = sparse(I_idx, J_idx, K_vals, ndof, ndof)

    return K_bulk
end

"""
    bulk_gauss_geometry(czm_mesh; czm_workspace, gsorder=2) -> Vector{Vector{BulkElementGP}}

逐单元参考几何高斯数据（w/detJ/dNdx/dNdy，与 u 无关）的惰性缓存，挂
`CZMWorkspace.bulk_gp_geom`（参数冻结契约：对象身份即失效判据）。值由 IntQ4
原路径一次性填充，供实体残差和切线逐 GP 复用，省去每次装配
对 LagrangeBasis/Jacobian/inv 的重复计算。
"""
function bulk_gauss_geometry(czm_mesh::CohesiveMesh; czm_workspace::CZMWorkspace, gsorder::Int=2)
    check_czm_workspace(czm_mesh, czm_workspace)
    cache = czm_workspace.bulk_gp_geom
    if cache === nothing
        element = czm_mesh.bulk_element
        node = czm_mesh.node
        ne0 = size(element, 1)
        cache = Vector{Vector{BulkElementGP}}(undef, ne0)
        for e in 1:ne0
            elem_nodes = element[e, :]
            x_e = node[elem_nodes, 1]
            y_e = node[elem_nodes, 2]
            gps = Vector{BulkElementGP}(undef, 0)
            IntQ4(x_e, y_e; order=gsorder) do ξ, η, w, dNdx, dNdy, detJ
                push!(gps, BulkElementGP(w, detJ, copy(dNdx), copy(dNdy)))
            end
            cache[e] = gps
        end
        czm_workspace.bulk_gp_geom = cache
    end
    return cache::Vector{Vector{BulkElementGP}}
end

function bulk_assembly_cache(czm_mesh::CohesiveMesh; czm_workspace::CZMWorkspace)
    cache = czm_workspace.bulk_asm
    if cache === nothing
        element = czm_mesh.bulk_element
        ne0 = size(element, 1)
        ndof = 2 * size(czm_mesh.node, 1)
        I_idx = Int64[]
        J_idx = Int64[]
        sizehint!(I_idx, ne0 * 64)
        sizehint!(J_idx, ne0 * 64)
        dofs = Vector{Int64}(undef, 8)
        for e in 1:ne0
            elem_nodes = element[e, :]
            for (k, n) in enumerate(elem_nodes)
                dofs[2*k-1] = 2*n - 1
                dofs[2*k] = 2*n
            end
            for a in 1:8, b in 1:8
                push!(I_idx, dofs[a])
                push!(J_idx, dofs[b])
            end
        end
        K0 = sparse(I_idx, J_idx, zeros(Float64, length(I_idx)), ndof, ndof)
        pmap = Array{Int64, 3}(undef, 8, 8, ne0)
        for e in 1:ne0
            elem_nodes = element[e, :]
            for (k, n) in enumerate(elem_nodes)
                dofs[2*k-1] = 2*n - 1
                dofs[2*k] = 2*n
            end
            for a in 1:8, b in 1:8
                col = dofs[b]
                row = dofs[a]
                lo = K0.colptr[col]
                hi = K0.colptr[col + 1] - 1
                p = lo - 1 + searchsortedfirst(view(K0.rowval, lo:hi), row)
                pmap[a, b, e] = p
            end
        end
        cache = BulkAssemblyCache(zeros(Float64, 8, 8, ne0), zeros(Float64, 8, ne0),
            K0.colptr, K0.rowval, zeros(Float64, nnz(K0)), pmap,
            [BulkGPScratch() for _ in 1:Threads.nthreads()])
        czm_workspace.bulk_asm = cache
    end
    return cache::BulkAssemblyCache
end

"""
    bulk_element_kernel!(ke, fe, e, ...) -> nothing

两阶段装配的阶段一（可并行）：逐单元的材料准备与残差/切线计算，写入
ke[:, :, e] / fe[:, e] 与该单元的 trial 塑性槽位（元素间不相交，线程安全）。
"""
function bulk_element_kernel!(ke::Array{Float64, 3}, fe::Matrix{Float64}, e::Int,
                              element::Matrix{Int64}, node::Matrix{Float64},
                              u::Vector{Float64}, param::Params,
                              material_type::Vector{Symbol}, geo_nl::Bool, plasticity::Bool,
                              committed_plastic_states, trial_plastic_states,
                              prestress, dT_el, Δsn, Δsp,
                              gp_cache::Vector{Vector{BulkElementGP}},
                              scratch::BulkGPScratch, plane_assumption::Symbol)
    mt = material_type[e]
    local D_mat::Matrix{Float64}, plastic_params
    E_e, ν_e = moduli_of(param, mt)
    D_mat = bulk_elastic_matrix(E_e, ν_e, plane_assumption)
    plastic_params = nothing
    if plasticity && (mt === :PCC || mt === :NCC)
        σ_y, H = foil_params_of(param, mt)
        σ_y > 0.0 || error(
            "bulk_element_kernel!: czm_j2_plasticity=true 但 $mt 的 sigma_y ≤ 0（未设置）。")
        plastic_params = (σ_y, H)
    end
    ε0 = 0.0
    if dT_el !== nothing
        ε0 = eigenstrain_of(param, mt, dT_el[e], Δsn[e], Δsp[e])
    end
    elem_nodes = element[e, :]
    x_e = node[elem_nodes, 1]
    y_e = node[elem_nodes, 2]
    u_e = zeros(Float64, 8)
    for (k, n) in enumerate(elem_nodes)
        u_e[2*k-1] = u[2*n-1]
        u_e[2*k] = u[2*n]
    end
    f_e, K_e = bulk_q4_residual_tangent(x_e, y_e, u_e, D_mat, ε0, 2;
        geo_nl, plane_assumption,
        committed_gp_states=plasticity ? view(committed_plastic_states, e, :) : nothing,
        trial_gp_states=plasticity ? view(trial_plastic_states, e, :) : nothing,
        plastic_params=plastic_params,
        sigma0=prestress === nothing ? (0.0, 0.0, 0.0) : prestress[e],
        gp_geom=gp_cache[e],
        scratch=scratch)
    ke[:, :, e] .= K_e
    fe[:, e] .= f_e
    return nothing
end

@inline function bulk_displacement_gradient(u_e, dNdx, dNdy)
    uxx = 0.0; uxy = 0.0; uyx = 0.0; uyy = 0.0
    for i in 1:4
        uxx += dNdx[i] * u_e[2*i-1]
        uxy += dNdy[i] * u_e[2*i-1]
        uyx += dNdx[i] * u_e[2*i]
        uyy += dNdy[i] * u_e[2*i]
    end
    return uxx, uxy, uyx, uyy
end

"""Pure Q4 scalar kinematics from interleaved u_e and reference gradients; returns ∇u, F and E11/E22/2E12."""
@inline function bulk_gl_kinematics(u_e, dNdx, dNdy)
    uxx, uxy, uyx, uyy = bulk_displacement_gradient(u_e, dNdx, dNdy)
    E11 = uxx + 0.5 * (uxx * uxx + uyx * uyx)
    E22 = uyy + 0.5 * (uxy * uxy + uyy * uyy)
    g12 = (uxy + uyx) + (uxx * uxy + uyx * uyy)
    return (; uxx, uxy, uyx, uyy, F11=1.0 + uxx, F12=uxy,
            F21=uyx, F22=1.0 + uyy, E11, E22, g12)
end

"""
    gl_element_residual_tangent(x_e, y_e, u_e, D_mat, ε0, gsorder; plane_assumption=:plane_stress)
        -> (f_e, K_e)

单个 Q4 的完全 Green-Lagrange 残差/切线（Batch 2，spec §3.2，D9）。坐标与位移均在
L 归一系（生产 `czm_mesh.node` 已 x/L 归一，u 为 L 归一位移），F = I + ∇u 无量纲。

- 应变采用工程剪切约定 `[E11, E22, 2E12]`，由 E = ½(FᵀF−I) 计算。
- 逐层各向同性 SVK 弹性使用对应平面假设的 `D_mat`。平面应变由 E33=0 约束面外
  自由膨胀，平面应力由 S33=0 消去面外响应。启用 J2 时使用一致返回映射和算法切线。
- f = ∫ B_GLᵀ S dA；K = ∫ B_GLᵀ C B_GL dA + ∫ Gᵀ Ŝ G dA（标准初应力 K_G，
  无手工曲率项——曲率由物理坐标网格几何携带）。
"""
function gl_element_residual_tangent(x_e, y_e, u_e::Vector{Float64},
                                     D_mat::Matrix{Float64}, ε0::Float64, gsorder::Int; kwargs...)
    return bulk_q4_residual_tangent(x_e, y_e, u_e, D_mat, ε0, gsorder; kwargs..., geo_nl=true)
end

function bulk_q4_residual_tangent(x_e, y_e, u_e::Vector{Float64},
                                     D_mat::Matrix{Float64}, ε0::Float64, gsorder::Int;
                                     geo_nl::Bool,
                                     plane_assumption::Symbol=:plane_stress,
                                     committed_gp_states=nothing,
                                     trial_gp_states=nothing,
                                     plastic_params=nothing,
                                     sigma0::NTuple{3, Float64}=(0.0, 0.0, 0.0),
                                     split_KG::Bool=false,
                                     gp_geom=nothing,
                                     scratch=nothing)
    all(isfinite,sigma0) || throw(ArgumentError("non-finite reference prestress"))
    (committed_gp_states === nothing) == (trial_gp_states === nothing) ||
        error("bulk_q4_residual_tangent: committed/trial Gauss-point states must be supplied together")
    if committed_gp_states !== nothing
        length(committed_gp_states) == 4 && length(trial_gp_states) == 4 ||
            throw(DimensionMismatch(
                "bulk_q4_residual_tangent: committed/trial states must each contain four Gauss points"))
    elseif plastic_params !== nothing
        error("bulk_q4_residual_tangent: plastic_params requires committed/trial Gauss-point states")
    end
    own = scratch === nothing
    f_e = own ? zeros(Float64, 8) : scratch.f_e
    K_e = own ? zeros(Float64, 8, 8) : scratch.K_e
    K_mat_e = split_KG ? zeros(Float64, 8, 8) : nothing
    K_G_e = split_KG ? zeros(Float64, 8, 8) : nothing
    B = own ? zeros(Float64, 3, 8) : scratch.B
    Svec = own ? Vector{Float64}(undef, 3) : scratch.Svec
    BtS = own ? Vector{Float64}(undef, 8) : scratch.BtS
    DB = own ? Matrix{Float64}(undef, 3, 8) : scratch.DB
    BtDB = own ? Matrix{Float64}(undef, 8, 8) : scratch.BtDB
    if geo_nl
        G = own ? zeros(Float64, 4, 8) : scratch.G
        Sh = own ? zeros(Float64, 4, 4) : scratch.Sh
        GtSh = own ? Matrix{Float64}(undef, 8, 4) : scratch.GtSh
        GtShG = own ? Matrix{Float64}(undef, 8, 8) : scratch.GtShG
    end
    own || (fill!(f_e, 0.0); fill!(K_e, 0.0))
    ε_inplane = if plane_assumption === :plane_stress
        ε0
    elseif plane_assumption === :plane_strain
        plane_strain_inplane_eigenstrain(ε0, D_mat[1, 1], D_mat[1, 2])
    else
        throw(ArgumentError("unsupported plane assumption $plane_assumption"))
    end
    gp = 0
    run_gp = (w, dNdx, dNdy, detJ) -> begin
        gp += 1
        if geo_nl
            kin = bulk_gl_kinematics(u_e, dNdx, dNdy)
            uxx, uxy, uyx, uyy = kin.uxx, kin.uxy, kin.uyx, kin.uyy
            E11, E22, g12 = kin.E11, kin.E22, kin.g12
            # B_GL = ∂E_vec/∂u_e（u=0 时退化为线性 B）。
            for i in 1:4
                dx, dy = dNdx[i], dNdy[i]
                B[1, 2*i-1] = (1.0 + uxx) * dx
                B[1, 2*i]   = uyx * dx
                B[2, 2*i-1] = uxy * dy
                B[2, 2*i]   = (1.0 + uyy) * dy
                B[3, 2*i-1] = (1.0 + uxx) * dy + uxy * dx
                B[3, 2*i]   = (1.0 + uyy) * dx + uyx * dy
            end
        else
            uxx, uxy, uyx, uyy = bulk_displacement_gradient(u_e, dNdx, dNdy)
            E11, E22, g12 = uxx, uyy, uxy + uyx
            # 每线程的 B 可跨几何模式复用，逐项写入线性 B。
            for i in 1:4
                dx, dy = dNdx[i], dNdy[i]
                B[1, 2*i-1] = dx
                B[1, 2*i]   = 0.0
                B[2, 2*i-1] = 0.0
                B[2, 2*i]   = dy
                B[3, 2*i-1] = dy
                B[3, 2*i]   = dx
            end
        end
        # 应力与（塑性时的）算法一致切线
        local S1::Float64, S2::Float64, S3::Float64, D_tan::Matrix{Float64}
        if committed_gp_states === nothing
            S1 = D_mat[1, 1] * (E11 - ε_inplane) + D_mat[1, 2] * (E22 - ε_inplane)
            S2 = D_mat[1, 2] * (E11 - ε_inplane) + D_mat[2, 2] * (E22 - ε_inplane)
            S3 = D_mat[3, 3] * g12
            D_tan = D_mat
            if sigma0 != (0.0, 0.0, 0.0)
                S1 += sigma0[1]; S2 += sigma0[2]; S3 += sigma0[3]
            end
        elseif geo_nl
            S, D_tan, trial = material_point_response(
                (E11, E22, g12),
                (1.0 + uxx, uxy, uyx, 1.0 + uyy),
                D_mat, ε0, committed_gp_states[gp];
                plastic_params=plastic_params, prestress=sigma0, plane_assumption)
            trial_gp_states[gp] = trial
            S1, S2, S3 = S
        else
            sigma, D_tan, trial = small_strain_material_point_response(
                (E11, E22, g12), D_mat, ε0, committed_gp_states[gp];
                plastic_params, plane_assumption)
            trial_gp_states[gp] = trial
            S1, S2, S3 = sigma
        end
        # 残差是 Bᵀ 与当前运动学下的功共轭应力的积分。
        Svec[1] = S1; Svec[2] = S2; Svec[3] = S3
        mul!(BtS, B', Svec)
        axpy!(w * detJ, BtS, f_e)
        # 材料切线 ∫ Bᵀ C B dA（塑性时为算法一致切线 C_ep）
        mul!(DB, D_tan, B)
        wJ = w * detJ
        mul!(BtDB, B', DB)
        axpy!(wJ, BtDB, K_e)
        if split_KG
            axpy!(wJ, BtDB, K_mat_e)
        end
        if geo_nl
            # 标准初应力 K_G = ∫ Gᵀ Ŝ G dA。
            for i in 1:4
                G[1, 2*i-1] = dNdx[i]
                G[2, 2*i-1] = dNdy[i]
                G[3, 2*i] = dNdx[i]
                G[4, 2*i] = dNdy[i]
            end
            Sh[1, 1] = S1;  Sh[1, 2] = S3;  Sh[1, 3] = 0.0; Sh[1, 4] = 0.0
            Sh[2, 1] = S3;  Sh[2, 2] = S2;  Sh[2, 3] = 0.0; Sh[2, 4] = 0.0
            Sh[3, 1] = 0.0; Sh[3, 2] = 0.0; Sh[3, 3] = S1;  Sh[3, 4] = S3
            Sh[4, 1] = 0.0; Sh[4, 2] = 0.0; Sh[4, 3] = S3;  Sh[4, 4] = S2
            mul!(GtSh, G', Sh)
            mul!(GtShG, GtSh, G)
            axpy!(wJ, GtShG, K_e)
            if split_KG
                axpy!(wJ, GtShG, K_G_e)
            end
        end
    end
    if gp_geom === nothing
        IntQ4(x_e, y_e; order=gsorder) do ξ, η, w, dNdx, dNdy, detJ
            run_gp(w, dNdx, dNdy, detJ)
        end
    else
        for g in gp_geom
            run_gp(g.w, g.dNdx, g.dNdy, g.detJ)
        end
    end
    split_KG && return f_e, K_mat_e, K_G_e
    return f_e, K_e
end

"""
    assemble_bulk_residual_tangent(czm_mesh, u, param;
                                  czm_workspace,
                                  geo_nl=false, plasticity=false,
                                  committed_plastic_states=nothing,
                                  trial_plastic_states=nothing,
                                  eigenstrain=nothing)
        -> (f_int_bulk, K_tangent)

bulk 残差/切线的统一入口（spec 2026-08-20-core-collapse-mechanics-design.md §4.2）。

平面假设取 `czm_workspace.plane_assumption`。

1. **线弹性**（`geo_nl=false, plasticity=false`）：`f_int = K_bulk*u`，`K_tangent = K_bulk`，
   与既有 `assemble_bulk_stiffness` 路径逐位等价。
2. **几何非线性**（`geo_nl=true`，Batch 2）：`gl_element_residual_tangent` 在全 Lagrangian
   参考构形逐单元装配，以 Green-Lagrange 应变扣除各方向自由膨胀应变 ε₀（D-B2-1）。
   切线含标准初应力 K_G。切线依赖 u，
   逐迭代重组，不消费线性体刚度缓存。`eigenstrain` 为 NamedTuple `(dT, Δsn, Δsp)`，
   `nothing` 表示本次调用无本征应变（ε₀≡0，运动学场景合法状态）。
3. **J2 塑性**（`plasticity=true`）：PCC/NCC 按当前平面假设执行一致返回映射；committed/trial
   两份 `PlasticState[ne,4]` 显式传入，装配只写 trial。小变形塑性使用线性应变、Cauchy
   应力及材料切线，须显式传入 `eigenstrain`，纯外力时传入逐单元零载荷。

未实现的槽位传入非默认值一律 `error`——静默走线弹性会让上层误以为已生效
（AGENTS 9.7）。

"""
function assemble_bulk_residual_tangent(
    czm_mesh::CohesiveMesh,
    u::Vector{Float64},
    param::Params; czm_workspace::CZMWorkspace,
    geo_nl::Bool=false,
    plasticity::Bool=false,
    committed_plastic_states=nothing,
    trial_plastic_states=nothing,
    eigenstrain=nothing,
    prestress=nothing,
    split_KG::Bool=false
)
    ndof = 2 * size(czm_mesh.node, 1)
    length(u) == ndof || throw(DimensionMismatch(
        "assemble_bulk_residual_tangent: u 长度为 $(length(u))，应为 $ndof " *
        "(2 × nnode=$(size(czm_mesh.node, 1)))"))

    if !plasticity && (committed_plastic_states !== nothing || trial_plastic_states !== nothing)
        error("assemble_bulk_residual_tangent: committed/trial plastic states require plasticity=true")
    end

    if split_KG && !geo_nl
        error("assemble_bulk_residual_tangent: split_KG=true 仅在 geo_nl 路径支持（K_G 分离装配）。")
    end
    if prestress !== nothing
        geo_nl || error(
            "assemble_bulk_residual_tangent: prestress 需要 geo_nl=true（D-B2'-2：初应力由 GL 残差与 K_G 消费）。")
        length(prestress) == size(czm_mesh.bulk_element, 1) || throw(DimensionMismatch(
            "assemble_bulk_residual_tangent: prestress 长度 $(length(prestress)) 应为 bulk 单元数 $(size(czm_mesh.bulk_element, 1))"))
    end
    if geo_nl || plasticity
        czm_workspace.param === param || throw(ArgumentError("CZM workspace belongs to different frozen parameters"))
        plane_assumption = czm_workspace.plane_assumption
        if plasticity
            committed_plastic_states isa Matrix{PlasticState} || error(
                "assemble_bulk_residual_tangent: plasticity=true requires committed_plastic_states::Matrix{PlasticState}, " *
                "got $(typeof(committed_plastic_states))")
            trial_plastic_states isa Matrix{PlasticState} || error(
                "assemble_bulk_residual_tangent: plasticity=true requires trial_plastic_states::Matrix{PlasticState}, " *
                "got $(typeof(trial_plastic_states))")
            Base.mightalias(committed_plastic_states, trial_plastic_states) &&
                throw(ArgumentError("assemble_bulk_residual_tangent: committed and trial plastic states must have separate storage"))
        end
        dT_el = eigenstrain === nothing ? nothing : eigenstrain.dT
        Δsn   = eigenstrain === nothing ? nothing : eigenstrain.Δsn
        Δsp   = eigenstrain === nothing ? nothing : eigenstrain.Δsp
        !geo_nl && !all(field -> field isa AbstractVector, (dT_el, Δsn, Δsp)) && throw(ArgumentError(
            "assemble_bulk_residual_tangent: small-strain plasticity requires element vectors dT, Δsn and Δsp"))
        submesh = czm_mesh.czm_submesh
        element = czm_mesh.bulk_element
        node = czm_mesh.node
        ne0 = size(element, 1)
        if dT_el !== nothing
            (length(dT_el) == ne0 && length(Δsn) == ne0 && length(Δsp) == ne0) ||
                throw(DimensionMismatch(
                    "assemble_bulk_residual_tangent: eigenstrain 向量长度应为 bulk 单元数 $ne0"))
        end
        if plasticity
            size(committed_plastic_states) == (ne0, 4) || throw(DimensionMismatch(
                "assemble_bulk_residual_tangent: committed state size $(size(committed_plastic_states)) must equal ($ne0, 4)"))
            size(trial_plastic_states) == (ne0, 4) || throw(DimensionMismatch(
                "assemble_bulk_residual_tangent: trial state size $(size(trial_plastic_states)) must equal ($ne0, 4)"))
        end
        f_int_bulk = zeros(Float64, ndof)
        gp_cache = bulk_gauss_geometry(czm_mesh; czm_workspace=czm_workspace)
        if !split_KG
            cache = bulk_assembly_cache(czm_mesh; czm_workspace=czm_workspace)
            Threads.@threads for e in 1:ne0
                bulk_element_kernel!(cache.ke, cache.fe, e, element, node, u, param,
                    submesh.material_type, geo_nl, plasticity, committed_plastic_states,
                    trial_plastic_states, prestress, dT_el, Δsn, Δsp, gp_cache,
                    cache.scratch[Threads.threadid()], plane_assumption)
            end
            fill!(cache.nzval, 0.0)
            pmap = cache.pmap
            for e in 1:ne0
                elem_nodes = element[e, :]
                for a in 1:8
                    dof_a = isodd(a) ? 2 * elem_nodes[(a + 1) ÷ 2] - 1 : 2 * elem_nodes[a ÷ 2]
                    f_int_bulk[dof_a] += cache.fe[a, e]
                    for b in 1:8
                        cache.nzval[pmap[a, b, e]] += cache.ke[a, b, e]
                    end
                end
            end
            # nzval 返回副本：调用方可跨装配持有返回值（如有限差分测试），
            # 缓冲区本体仅阶段二内部使用
            return f_int_bulk, SparseMatrixCSC(ndof, ndof, cache.colptr, cache.rowval, copy(cache.nzval))
        end
        I_mat = Int64[]; J_mat = Int64[]; V_mat = Float64[]
        I_G = Int64[]; J_G = Int64[]; V_G = Float64[]
        for e in 1:ne0
            mt = submesh.material_type[e]
            local D_mat::Matrix{Float64}, plastic_params
            # 模量统一走 moduli_of（E 为 ÷E_coat 归一，×E_coat/σ_czm 链到 σ_czm 系；
            # 用户参数修正后 PCC.E/NCC.E 即物理箔模量，塑性与弹性路径共用）
            E_e, ν_e = moduli_of(param, mt)
            D_mat = bulk_elastic_matrix(E_e, ν_e, plane_assumption)
            plastic_params = nothing
            if plasticity && (mt === :PCC || mt === :NCC)
                σ_y, H = foil_params_of(param, mt)
                σ_y > 0.0 || error(
                    "assemble_bulk_residual_tangent: czm_j2_plasticity=true 但 $mt 的 sigma_y ≤ 0（未设置）。" *
                    "缺参即拦截，不默认、不置零（AGENTS 9.4/9.7）。")
                plastic_params = (σ_y, H)
            end
            ε0 = 0.0
            if dT_el !== nothing
                ε0 = eigenstrain_of(param, mt, dT_el[e], Δsn[e], Δsp[e])
            end
            elem_nodes = element[e, :]
            x_e = node[elem_nodes, 1]
            y_e = node[elem_nodes, 2]
            u_e = zeros(Float64, 8)
            for (k, n) in enumerate(elem_nodes)
                u_e[2*k-1] = u[2*n-1]
                u_e[2*k] = u[2*n]
            end
            f_e, K_mat_e, K_G_e = gl_element_residual_tangent(x_e, y_e, u_e, D_mat, ε0, 2;
                                                   plane_assumption,
                                                   committed_gp_states=plasticity ? view(committed_plastic_states, e, :) : nothing,
                                                   trial_gp_states=plasticity ? view(trial_plastic_states, e, :) : nothing,
                                                   plastic_params=plastic_params,
                                                   sigma0=prestress === nothing ? (0.0, 0.0, 0.0) : prestress[e],
                                                   split_KG=true,
                                                   gp_geom=gp_cache[e])
            dofs = Int64[]
            for n in elem_nodes
                push!(dofs, 2*n - 1)
                push!(dofs, 2*n)
            end
            for a in 1:8
                f_int_bulk[dofs[a]] += f_e[a]
                for b in 1:8
                    push!(I_mat, dofs[a]); push!(J_mat, dofs[b]); push!(V_mat, K_mat_e[a, b])
                    push!(I_G, dofs[a]); push!(J_G, dofs[b]); push!(V_G, K_G_e[a, b])
                end
            end
        end
        return f_int_bulk, sparse(I_mat, J_mat, V_mat, ndof, ndof), sparse(I_G, J_G, V_G, ndof, ndof)
    else
        K_tangent = bulk_stiffness(czm_mesh, param; czm_workspace=czm_workspace)
        f_int_bulk = K_tangent * u
        return f_int_bulk, K_tangent
    end
end

"""
    assemble_thermal_chemical_load(czm_mesh, param, dT_elem, Δsoc_n_elem, Δsoc_p_elem)

组装热-化学载荷向量。ε₀ 按 `czm_submesh.material_type` 逐层计算
（`eigenstrain_of`：alphaT(mt)·dT + Ω(mt)/3·Δsoc(mt)），模量按材料查表
（PE/NE 用涂层模量，SP/PCC/NCC 用连续层模量）。
"""
function assemble_thermal_chemical_load(
    czm_mesh::CohesiveMesh,
    param::Params,
    dT_elem::Vector{Float64}, Δsoc_n_elem::Vector{Float64}, Δsoc_p_elem::Vector{Float64};
    plane_assumption::Symbol=:plane_stress
)
    validate_bulk_plane_assumption(plane_assumption, param, czm_mesh.czm_submesh.material_type)
    return _assemble_thermal_chemical_load(czm_mesh, param, dT_elem, Δsoc_n_elem, Δsoc_p_elem,
        plane_assumption)
end

function _assemble_thermal_chemical_load(
    czm_mesh::CohesiveMesh,
    param::Params,
    dT_elem::Vector{Float64}, Δsoc_n_elem::Vector{Float64}, Δsoc_p_elem::Vector{Float64},
    plane_assumption::Symbol
)
    nnode = size(czm_mesh.node, 1)
    ndof = 2 * nnode
    material_type = czm_mesh.czm_submesh.material_type
    element = czm_mesh.bulk_element
    node = czm_mesh.node
    ne = size(element, 1)

    # 计算每个单元的初始应变（α/β 分层分辨率）
    epsilon_0_elem = zeros(Float64, ne)
    @inbounds for e in 1:ne
        epsilon_0_elem[e] = eigenstrain_of(
            param, material_type[e], dT_elem[e], Δsoc_n_elem[e], Δsoc_p_elem[e])
    end

    gsorder = 2

    # 载荷向量
    F_thermo_chem = zeros(Float64, ndof)

    for e in 1:ne
        # 按材料类型查表（PE/NE 用涂层模量，SP/PCC/NCC 用连续层模量）
        E_e, ν_e = moduli_of(param, material_type[e])

        elem_nodes = element[e, :]
        x_e = node[elem_nodes, 1]
        y_e = node[elem_nodes, 2]
        ε_0 = epsilon_0_elem[e]
        eigenstress = bulk_eigenstress(E_e, ν_e, ε_0, plane_assumption)

        # 单元载荷向量
        f_e = zeros(Float64, 8)

        IntQ4(x_e, y_e; order=gsorder) do ξ, η, w, dNdx, dNdy, detJ
            factor = eigenstress * w * detJ

            for i in 1:4
                f_e[2*i - 1] += dNdx[i] * factor
                f_e[2*i] += dNdy[i] * factor
            end
        end

        # 组装到全局
        for i in 1:4
            n = elem_nodes[i]
            F_thermo_chem[2*n - 1] += f_e[2*i - 1]
            F_thermo_chem[2*n] += f_e[2*i]
        end
    end

    return F_thermo_chem
end


"""
    assemble_coupled_system(czm_mesh, u, param; czm)

组装耦合系统（体刚度、内聚力及启用时的隔膜接触）。签名按 spec v2 §7.1 改为接受 `param`，
体内刚度按 `czm_submesh.material_type` 分组取模量。
逐GP历史必须显式提供，元素损伤汇总不参与装配。
返回 `(K_total, f_int_total, separations, tractions)`。载荷残差由调用者计算，
线弹性可使用 `assemble_coupled_system_full` 同时计算载荷残差。
K_total/f_int_total 为新数组；separations/tractions 借用会话缓冲，跨后续装配保留须 copy。
"""
function assemble_coupled_system(czm_mesh::CohesiveMesh, u, param::Params; czm, separator_contact=nothing)
    check_czm_plane_assumption(czm.options, czm.workspace)
    return _assemble_coupled_system(czm_mesh, u, param; czm, separator_contact)
end

function _assemble_coupled_system(czm_mesh::CohesiveMesh, u, param::Params;
        czm, separator_contact::Union{Nothing,SeparatorContactTrial}=nothing, separator_active=nothing)
    if czm_mesh.separator_interface === :frictional
        separator_contact === nothing && throw(ArgumentError(
            "frictional mesh assembly requires a separator contact trial from accepted history"))
    elseif separator_contact !== nothing
        throw(ArgumentError("merged mesh cannot assemble separator contact"))
    end
    # GL 和小变形塑性在实体应力中计入本征应变。小变形线弹性由调用方组装热化学载荷。
    f_int_bulk, K_bulk = assemble_bulk_residual_tangent(
        czm_mesh, u, param; czm_workspace=czm.workspace,
        geo_nl=czm.options.geo_nonlinear, eigenstrain=czm.eigenstrain,
        plasticity=czm.options.j2_plasticity,
        committed_plastic_states=czm.committed_plastic_states,
        trial_plastic_states=czm.trial_plastic_states,
        prestress=czm.prestress)

    # 内聚力刚度和内力（使用几何缓存和工作区，透传 param）
    K_coh, f_int_coh, separations, tractions =
        assemble_czm_system(czm_mesh, u, param; czm)

    # 总刚度矩阵
    K_total = K_bulk + K_coh

    # 总内力 = 固体内力 + 内聚力内力
    f_int_total = f_int_bulk + f_int_coh

    if separator_contact !== nothing
        K_total += assemble_separator_contact!(f_int_total, czm_mesh, u, separator_contact;
            active=separator_active)
    end
    return K_total, f_int_total, separations, tractions
end

"""
    assemble_coupled_system_full(czm_mesh, u, param, dT_elem, Δsoc_n_elem, Δsoc_p_elem; czm, F_ext=nothing)

线弹性系统组装 + 外部热-化学载荷 + 残差计算；本征应变只通过外部载荷计入。
仅消费实际 GP 参考历史，不请求试算历史或捕获输出。
"""
function assemble_coupled_system_full(
    czm_mesh::CohesiveMesh,
    u::Vector{Float64},
    param::Params,
    dT_elem::Vector{Float64}, Δsoc_n_elem::Vector{Float64}, Δsoc_p_elem::Vector{Float64};
    czm, F_ext::Union{Vector{Float64}, Nothing}=nothing
)
    check_czm_plane_assumption(czm.options, czm.workspace)
    hasproperty(czm.options, :j2_plasticity) && czm.options.j2_plasticity && throw(ArgumentError(
        "assemble_coupled_system_full only supports linear bulk response; use Solve(case) for J2 plasticity"))
    ndof = 2 * size(czm_mesh.node, 1)

    linear = linear_bulk_czm_context(czm;
        gp_trial_states=nothing, gp_capture=nothing, gp_history_loading=nothing)
    K_total, f_int_total, separations, tractions =
        _assemble_coupled_system(czm_mesh, u, param; czm=linear)

    # 热-化学载荷（透传 param）
    F_thermo_chem = _assemble_thermal_chemical_load(
        czm_mesh, param, dT_elem, Δsoc_n_elem, Δsoc_p_elem, czm.workspace.plane_assumption)

    # 外部载荷
    F_external = F_ext === nothing ? zeros(Float64, ndof) : F_ext

    # 残差 = 外力 + 热化学力 - 内力
    R = F_external + F_thermo_chem - f_int_total

    return K_total, R, F_thermo_chem, separations, tractions
end

# Linear bulk keeps thermal-chemical loading external; callers choose GP writeback/capture.
function linear_bulk_czm_context(czm; gp_trial_states, gp_capture, gp_history_loading)
    return (; workspace=czm.workspace, gp_damage_states=czm.gp_damage_states,
        gp_trial_states, gp_capture, gp_history_loading, visc_beta=czm.visc_beta,
        options=(; model=czm.options.model, geo_nonlinear=false, j2_plasticity=false),
        eigenstrain=nothing, committed_plastic_states=nothing,
        trial_plastic_states=nothing, prestress=nothing)
end

function check_czm_plane_assumption(options, workspace::CZMWorkspace)
    # Low-level assembly contexts may omit the assumption and use their workspace directly.
    if hasproperty(options, :plane_assumption) && options.plane_assumption !== workspace.plane_assumption
        throw(ArgumentError("CZM workspace plane assumption $(workspace.plane_assumption) " *
            "differs from configured $(options.plane_assumption)"))
    end
    return nothing
end

# ========================================================================
# 网格惰性装配缓存（2026-08-30 重构：缓存随网格生灭，对象身份即失效判据）
# ========================================================================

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
    bulk_stiffness(czm_mesh, param; czm_workspace) -> SparseMatrixCSC

体刚度惰性访问器：首次调用按工作区的平面假设装配，挂到 `czm_workspace.K_bulk` 后跨步只读。
仅线弹性路径消费（geo_nl/塑性路径切线依赖 u，不走此缓存）。
"""
function bulk_stiffness(czm_mesh::CohesiveMesh, param::Params; czm_workspace::CZMWorkspace)
    check_czm_workspace(czm_mesh, czm_workspace)
    czm_workspace.param === param || throw(ArgumentError("CZM workspace belongs to different frozen parameters"))
    if czm_workspace.K_bulk === nothing
        czm_workspace.K_bulk = _assemble_bulk_stiffness(czm_mesh, param, czm_workspace.plane_assumption)
    end
    return czm_workspace.K_bulk::SparseMatrixCSC{Float64, Int64}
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
