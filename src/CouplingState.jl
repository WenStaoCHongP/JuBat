"""
    DamageState - 内聚力单元的损伤状态

存储每个内聚力单元（或高斯点）的损伤历史。
（2026-08-30 重构自 czm.jl 前移至此：MechState 字段需要它在 include 顺序中
早于本文件可用。）

# 字段
- `D`: 不可逆包络损伤 D_eq [0, 1]，历次当前方向双线性损伤的最大值
- `D_visc`: 粘性有效损伤，用于牵引力和切线（粘性正则化关闭时 D_visc = D）
- `δ_max_n`: 历史最大正法向分离位移（几何统计，不控制损伤门）
- `δ_max_t`: 历史最大切向分离绝对值（几何统计）
- `δ_max_eff`: 历史最大等效分离位移（几何统计）
- `fractured`: 退化方向已饱和，规范状态须 D = D_visc = 1；model1 切向及压缩刚度保留
- `accumulated_damage`: 本构更新取历史最大值；外部循环接口另见73，不代表能量或独立疲劳模型
"""
mutable struct DamageState
    D::Float64                     # 等效损伤 D_eq
    D_visc::Float64                # 粘性有效损伤（用于牵引和切线）
    δ_max_n::Float64              # 历史最大法向分离
    δ_max_t::Float64              # 历史最大切向分离
    δ_max_eff::Float64            # 历史最大等效分离
    fractured::Bool               # 是否断裂
    accumulated_damage::Float64   # 累积损伤（循环）

    # 默认构造函数
    DamageState() = new(0.0, 0.0, 0.0, 0.0, 0.0, false, 0.0)
end

"""Accepted separator contact in mesh pair order. Gap/slip are scaled by L;
pressure and signed tangential traction are scaled by σ_czm."""
struct SeparatorContactState
    gap::Float64
    pressure::Float64
    tangential_traction::Float64
    tangential_displacement::Float64
    status::Symbol
end
SeparatorContactState() = SeparatorContactState(0.0, 0.0, 0.0, 0.0, :open)

"""
    MechState

CZM 求解的演化状态聚合（2026-08-30 重构：吸收 CzmLayout；损伤态从 czm_mesh 迁入）。
缓存归会话 CZMWorkspace，演化状态随求解（本结构）。
求解器在收敛后原位提交；失败/试探不触碰本结构。
"""
mutable struct MechState
    u_prev::Vector{Float64}               # 上一步收敛位移（跨时间步持有）
    damage_states::Vector{DamageState}    # 逐 cohesive 单元输出聚合；不得反推GP恢复历史
    gp_damage_states::Union{Nothing, Matrix{DamageState}} # 真实逐GP接受史；仅首次推进前可缺席
    plastic_states::Union{Nothing, Matrix{PlasticState}}  # PCC/NCC 高斯点塑性状态（Batch 3，[ne,4]；收敛才提交 D-B3-2）
    winding_prestress::Union{Nothing, Vector{NTuple{3, Float64}}}  # 卷绕预应力 σ₀（Batch 2'；几何固定一次计算持久持有）
    node_ref::Union{Nothing, Matrix{Float64}}   # 初始螺旋节点快照（Δ_core 基准，永不重置）
    mechanics_initialized::Bool            # true after an actual successful mechanical advance
    last_eigenstrain::Union{Nothing,NamedTuple{(:dT,:Δsn,:Δsp),Tuple{Vector{Float64},Vector{Float64},Vector{Float64}}}} # actual last successful bulk load
    plane_assumption::Union{Nothing, Symbol} # mode of the accepted mechanical state
    plastic_geo_nonlinear::Union{Nothing, Bool} # strain measure of the active accepted J2 history
    separator_contact::Union{Nothing, Vector{SeparatorContactState}}
end

"""便捷构造器：从 czm_mesh 初始化"""
function MechState(czm_mesh::CohesiveMesh)
    ndof = 2 * size(czm_mesh.node, 1)
    contact = czm_mesh.separator_interface === :frictional ?
        fill(SeparatorContactState(), length(czm_mesh.contact_pairs)) : nothing
    MechState(zeros(Float64, ndof),
              [DamageState() for _ in 1:length(czm_mesh.cohesive_elements)],
              nothing, nothing, nothing, nothing, false, nothing, nothing, nothing, contact)
end

"""
    MechanicalLoad(czm_mesh; dT, Δsoc_n, Δsoc_p, F_ext, dt_seconds, sample_time_seconds)

One sampled mechanical load. dT = ΔT/T_ref. Δsoc_n and Δsoc_p carry the increments
in particle volume-mean stoichiometry (c/c_max) from each electrode's initial
cs0. F_ext uses the solver's dimensionless nodal-force units. sample_time_seconds is the source
electrochemical/thermal state's global physical time; dt_seconds separately
accumulates elapsed mechanical time. Arrays are borrowed read-only; static
loads explicitly use dt_seconds=0.
"""
struct MechanicalLoad
    dT::Vector{Float64}
    Δsoc_n::Vector{Float64}
    Δsoc_p::Vector{Float64}
    F_ext::Vector{Float64}
    dt_seconds::Float64
    sample_time_seconds::Float64

    function MechanicalLoad(czm_mesh::CohesiveMesh;
            dT::Vector{Float64}, Δsoc_n::Vector{Float64}, Δsoc_p::Vector{Float64},
            F_ext::Vector{Float64}, dt_seconds::Real, sample_time_seconds::Real)
        ne = size(czm_mesh.bulk_element, 1)
        all(a -> length(a) == ne, (dT, Δsoc_n, Δsoc_p)) ||
            throw(DimensionMismatch("mechanical load fields must match $ne bulk elements"))
        length(F_ext) == 2 * size(czm_mesh.node, 1) ||
            throw(DimensionMismatch("mechanical external force must match the mesh DOFs"))
        all(isfinite, dT) || throw(ArgumentError("CZM temperature increment contains non-finite values"))
        all(isfinite, Δsoc_n) || throw(ArgumentError("CZM negative-electrode stoichiometry increment contains non-finite values"))
        all(isfinite, Δsoc_p) || throw(ArgumentError("CZM positive-electrode stoichiometry increment contains non-finite values"))
        all(isfinite, F_ext) || throw(ArgumentError("mechanical external force contains non-finite values"))
        dt = Float64(dt_seconds)
        sample_time = Float64(sample_time_seconds)
        isfinite(dt) && dt >= 0.0 ||
            throw(ArgumentError("mechanical elapsed time must be finite and nonnegative seconds"))
        isfinite(sample_time) ||
            throw(ArgumentError("mechanical sampling time must be finite global seconds"))
        return new(dT, Δsoc_n, Δsoc_p, F_ext, dt, sample_time)
    end
end

"""Session-owned CZM caches; never part of the accepted physical state."""
mutable struct CZMWorkspace
    mesh::CohesiveMesh
    param::Params
    const plane_assumption::Symbol
    K_bulk::Union{Nothing, SparseMatrixCSC}
    cohesive_geom::Union{Nothing, Vector}
    bulk_gp_geom::Union{Nothing, Vector}
    bulk_asm::Any
    ws::Any
end

function CZMWorkspace(mesh::CohesiveMesh, param::Params; plane_assumption::Symbol=:plane_stress)
    all(x -> isfinite(x) && x > 0,
        (param.PCC.σ_max, param.PCC.G_c)) ||
        throw(ArgumentError("CZM requires positive finite PE-PCC strength and fracture energy"))
    isfinite(param.scale.E_coat) && param.scale.E_coat > 0 ||
        throw(ArgumentError("CZM requires a finite positive coating modulus reference scale"))
    submesh = mesh.czm_submesh
    validate_bulk_plane_assumption(plane_assumption, param,
        submesh === nothing ? nothing : submesh.material_type)
    return CZMWorkspace(mesh, param, plane_assumption, nothing, nothing, nothing, nothing, nothing)
end

function check_czm_workspace(mesh::CohesiveMesh, workspace::CZMWorkspace)
    workspace.mesh === mesh || throw(ArgumentError("CZM workspace belongs to a different mesh; create a new session workspace"))
    return workspace
end

"""
    BoundaryEdgeCache

预计算的外边界边列表（网格不变量），用于对流边界条件装配。
"""
struct BoundaryEdgeCache
    edges::Vector{Tuple{Int,Int}}   # (node_a, node_b) 对，a < b
    L_edge::Vector{Float64}         # 边长（无量纲）
end

"""
    compute_boundary_edge_cache(mesh, is_outer)

从网格和外部节点标记中提取去重的外边界边列表。
返回 BoundaryEdgeCache（边对 + 边长），仅计算一次。
"""
function compute_boundary_edge_cache(mesh, is_outer)
    x, y = mesh.node[:, 1], mesh.node[:, 2]
    ne = size(mesh.element, 1)
    seen = Set{Tuple{Int,Int}}()
    edges = Tuple{Int,Int}[]
    L_edge = Float64[]

    for e in 1:ne
        nodes = mesh.element[e, :]
        for (a, b) in ((nodes[1],nodes[2]), (nodes[2],nodes[3]),
                       (nodes[3],nodes[4]), (nodes[4],nodes[1]))
            (is_outer[a] && is_outer[b]) || continue
            key = minmax(a, b)
            key in seen && continue
            push!(seen, key)
            push!(edges, key)
            push!(L_edge, hypot(x[b] - x[a], y[b] - y[a]))
        end
    end
    return BoundaryEdgeCache(edges, L_edge)
end

function require_mechanical_load_history(mech::MechState)
    mech.mechanics_initialized && mech.last_eigenstrain===nothing &&
        throw(ArgumentError("initialized mechanics lacks successful eigenstrain history"))
    return mech.last_eigenstrain
end

function check_mechanical_plane_history(mech::MechState, plane_assumption::Symbol)
    if mech.mechanics_initialized && mech.plane_assumption !== plane_assumption
        throw(ArgumentError("accepted mechanics has plane assumption $(mech.plane_assumption), " *
            "requested $plane_assumption; use a fresh mechanical state to change assumptions"))
    end
    return nothing
end

function check_mechanical_plastic_history(mech::MechState, options::CzmOptions)
    if options.j2_plasticity && mech.plastic_states !== nothing &&
       mech.plastic_geo_nonlinear !== options.geo_nonlinear
        throw(ArgumentError("accepted plastic history is inactive or uses a different strain measure; " *
            "use a fresh mechanical state to change the J2 kinematics"))
    end
    return nothing
end

"""
    ensure_node_ref!(case, mech) -> Matrix{Float64}

初始螺旋节点快照（惰性建立、永不重置）：Δ_core 始终相对初始完美螺旋计算（spec §3.5）。
"""
function ensure_node_ref!(case, mech::MechState)
    ref = mech.node_ref === nothing ? copy(case.mesh["czm"].node) : mech.node_ref
    size(ref)==size(case.mesh["czm"].node) || throw(DimensionMismatch("reference-node shape"))
    all(isfinite,ref) || throw(ArgumentError("non-finite reference nodes"))
    mech.node_ref=ref
    return ref
end

"""
    core_ovalization(czm_mesh, u, node_ref) -> (w_core, Δ_core)

spec §3.5（D8 冻结定义）位移基 Δ_core：Γ_in,free = 内螺旋第一匝窗口节点，
u_n = u·r̂（r̂ 取初始螺旋节点向径，始终相对初始螺旋）；窗口内离散 Fourier 去除
n=0（均值）与 n=1（刚体平移）后取 max|ũ_n|；Δ_core = w_core / cell.Rin。
"""
function core_ovalization(czm_mesh, u, node_ref::AbstractMatrix{<:Real})
    bonded = czm_mesh.czm_submesh.mesh_bonded
    # 单匝窗口 = 每匝角节点数（第 1 匝分段数，由 winding_turn 反推；element[1,2] 是整条
    # 螺旋角节点总数跨全部匝，不得使用）；节点 1..nθn 天然按角序（θ>π 处 atan 断跳，禁排序）
    wt = czm_mesh.czm_submesh.winding_turn
    nθn = count(==(1), wt[1:count(==(wt[1]), wt)])
    r_ref = hypot(node_ref[1, 1], node_ref[1, 2])
    u_n = zeros(nθn)
    for (i, k) in enumerate(1:nθn)        x, y = node_ref[k, 1], node_ref[k, 2]
        c, s = x / hypot(x, y), y / hypot(x, y)
        u_n[i] = c * u[2*k-1] + s * u[2*k]
    end
    u_n .-= sum(u_n) / nθn                    # 去 n=0
    # 去 n=1（最小二乘一阶谐波）
    a1 = 2 / nθn * sum(u_n[i] * cos(2π * (i - 1) / nθn) for i in 1:nθn)
    b1 = 2 / nθn * sum(u_n[i] * sin(2π * (i - 1) / nθn) for i in 1:nθn)
    u_n .-= [a1 * cos(2π * (i - 1) / nθn) + b1 * sin(2π * (i - 1) / nθn) for i in 1:nθn]
    w_core = maximum(abs.(u_n))
    return w_core, w_core / r_ref
end

# ========================================================================
# CZM Coupling Helpers
# ========================================================================
# 参数计算、应变输入、损伤更新入口。
# 从 CzmSolve.jl 迁移至此，保持 CouplingState.jl 作为"状态+耦合"的统一归属点。
# 函数调用 solve_czm_step 及 mesh 缓存访问器在运行时解析，无需调整 include 顺序。
# ========================================================================


"""
    compute_czm_strain_inputs(case, variables, T_nodes) -> NamedTuple

计算 CZM 体单元的温升和正负极体平均化学计量比增量。

# 数据流
- dT_czm：粗热单元 dT (= avg(T_nodes[thermal_elem[e]]) - T0)
          → thermal_elem_map 直接取值（element-to-element）
- Δtheta_p_czm、Δtheta_n_czm：由 thermal2D element theta_p_vol、thermal2D element theta_n_vol
  按 thermal_elem_map 对应粗热单元取体平均化学计量比，减去本极 cs0，再按材料分发。

# 单位契约
- T_nodes、param.cell.T0 为 T/T_ref；dT_czm 为 ΔT/T_ref，例如 12.3 K 输入 12.3/T_ref。
- 化学计量比、cs0 和化学计量比增量均以 c_max 归一；Omega 已乘 cs_max。
"""
function compute_czm_strain_inputs(case, variables, T_nodes)
    czm_mesh = case.mesh["czm"]
    submesh = czm_mesh.czm_submesh
    param = case.param
    ne_czm = size(submesh.mesh.element, 1)

    thermal_mesh = case.mesh["thermal2D"]
    thermal_elem = thermal_mesh.element
    n_thermal_node = thermal_mesh.nlen
    n_thermal_elem = size(thermal_elem, 1)

    # ---- 验证活动热场与化学计量比场的输入尺寸和有效性 ----
    # 固定 Q4 拓扑与父热单元映射由网格构建确定。
    length(T_nodes) == n_thermal_node || throw(DimensionMismatch(
        "compute_czm_strain_inputs: 热节点接口尺寸不一致：活动热网格节点数=$(n_thermal_node)，" *
        "T_nodes 长度=$(length(T_nodes))"))
    all(isfinite, T_nodes) || throw(ArgumentError(
        "compute_czm_strain_inputs: 活动热节点温度包含非有限值"))

    thermal_elem_map = submesh.thermal_elem_map

    function current_stoichiometry_field(key::String, label::String)
        field = variables[key]
        current = if field isa AbstractVector
            field
        elseif field isa AbstractMatrix
            size(field, 2) > 0 || throw(DimensionMismatch(
                "compute_czm_strain_inputs: $(label)体平均化学计量比历史矩阵没有当前列，size=$(size(field))"))
            @view field[:, end]
        else
            throw(ArgumentError(
                "compute_czm_strain_inputs: $(label)体平均化学计量比必须是向量或历史矩阵，实际类型=$(typeof(field))"))
        end
        length(current) == n_thermal_elem || throw(DimensionMismatch(
            "compute_czm_strain_inputs: $(label)体平均化学计量比当前场长度=$(length(current))，活动热单元数=$n_thermal_elem"))
        all(isfinite, current) || throw(ArgumentError(
            "compute_czm_strain_inputs: $(label)体平均化学计量比当前场包含非有限值"))
        return current
    end

    theta_p_vol = current_stoichiometry_field("thermal2D element theta_p_vol", "正极")
    theta_n_vol = current_stoichiometry_field("thermal2D element theta_n_vol", "负极")

    # ---- dT_czm 通过 thermal_elem_map（element direct lookup） ----
    dT_thermal = zeros(n_thermal_elem)
    for e_th in 1:n_thermal_elem
        ns = thermal_elem[e_th, :]
        dT_thermal[e_th] = sum(T_nodes[ns]) / 4 - param.cell.T0
    end

    dT_czm = zeros(ne_czm)
    Δtheta_p_czm = zeros(ne_czm)
    Δtheta_n_czm = zeros(ne_czm)

    for e in 1:ne_czm
        e_th = thermal_elem_map[e]
        dT_czm[e] = dT_thermal[e_th]
        mt = submesh.material_type[e]
        if mt == :PE
            Δtheta_p_czm[e] = theta_p_vol[e_th] - param.PE.cs0
        elseif mt == :NE
            Δtheta_n_czm[e] = theta_n_vol[e_th] - param.NE.cs0
        end
        # PCC/NCC/SP：保持 0
    end

    return (; dT_czm, Δtheta_p_czm, Δtheta_n_czm)
end

"""Map the candidate right-end temperature and particle volume averages onto the bulk mesh."""
function sample_mechanical_load(case, y; dt_seconds, sample_time_seconds)
    czm_mesh = case.mesh["czm"]
    T_nodes = get_thermal_dofs(y, case)
    ne = size(case.mesh["thermal2D"].element, 1)
    theta_n_vol = zeros(Float64, ne)
    theta_p_vol = zeros(Float64, ne)
    for e in 1:ne
        y_e = extract_element_state(y, e, case)
        theta_n_vol[e] = particle_volume_average(
            y_e[case.index["negative particle lithium concentration"]], case.mesh["negative particle"])
        theta_p_vol[e] = particle_volume_average(
            y_e[case.index["positive particle lithium concentration"]], case.mesh["positive particle"])
    end
    variables = Dict("thermal2D element theta_n_vol" => theta_n_vol, "thermal2D element theta_p_vol" => theta_p_vol)
    strain_in = compute_czm_strain_inputs(case, variables, T_nodes)

    return MechanicalLoad(czm_mesh; dT=strain_in.dT_czm, Δsoc_n=strain_in.Δtheta_n_czm,
        Δsoc_p=strain_in.Δtheta_p_czm, F_ext=zeros(2 * size(czm_mesh.node, 1)),
        dt_seconds, sample_time_seconds)
end

"""
    update_czm_damage!(case, mech, y; dt_seconds, sample_time_seconds, czm_workspace)

以本步候选右端的电热状态和实际机械时间推进 CZM。返回含位移、损伤、分离和
牵引力的 `CZMResult`。输入或结果非有限、或求解未收敛时抛出异常。
"""
function update_czm_damage!(case, mech::MechState, y; czm_workspace::CZMWorkspace,
        dt_seconds::Real, sample_time_seconds::Real, report_coupling::Bool=true)
    czm_mesh = case.mesh["czm"]
    param = case.param
    czm_opt = case.opt.czm
    load = sample_mechanical_load(case, y; dt_seconds, sample_time_seconds)

    # 初始化位移与配置由 mech/czm_opt 携带；粘性系数按实际经过的物理秒数计算。
    geo_nl = czm_opt.geo_nonlinear
    prestress = nothing
    if czm_opt.winding_prestress
        geo_nl || error("update_czm_damage!: winding_prestress=true 需要 geo_nonlinear=true（D-B2'-2）。")
        (param.cell.winding_T_ne > 0.0 || param.cell.winding_T_pe > 0.0) || error(
            "update_czm_damage!: winding_prestress=true 但 cell.winding_T_ne/pe 均为 0（未设置）。缺参即拦截（AGENTS 9.4/9.7）。")
        if mech.winding_prestress === nothing
            mech.mechanics_initialized && throw(ArgumentError("initialized mechanics lacks winding prestress"))
            mech.winding_prestress = winding_prestress_field(czm_mesh, param)
        end
        prestress = mech.winding_prestress
    end
    if czm_opt.j2_plasticity
        (param.PCC.sigma_y > 0.0 && param.NCC.sigma_y > 0.0) || error(
            "update_czm_damage!: j2_plasticity=true 但 PCC/NCC 的 sigma_y ≤ 0（未设置）。缺参即拦截，不默认、不置零（AGENTS 9.4/9.7）。")
    end

    node_sets = case.mesh["mechanical boundary nodes"].czm
    boundary = resolve_mechanical_bc(node_sets, czm_mesh.node, czm_opt)
    bc_dofs, bc_vals = mechanical_boundary_dofs(boundary)

    # 求解器收敛后在 mech 上原位提交损伤/位移（失败不触碰）
    result = solve_czm_step(
        czm_mesh, param, mech;
        czm=(;workspace=czm_workspace,options=czm_opt,load,prestress,boundary,bc_dofs,bc_vals)
    )

    all(isfinite, result.displacement) || error("CZM solve returned non-finite displacement")
    all(isfinite, result.damage) || error("CZM solve returned non-finite damage")
    all(isfinite, result.separation_n) || error("CZM solve returned non-finite normal separation")
    all(isfinite, result.separation_t) || error("CZM solve returned non-finite tangential separation")
    all(isfinite, result.traction_n) || error("CZM solve returned non-finite normal traction")
    all(isfinite, result.traction_t) || error("CZM solve returned non-finite tangential traction")
    result.converged || error("CZM solve did not converge after $(result.iterations) iterations (residual=$(result.residual_norm))")

    if report_coupling && case.opt.debug_coupling
        stats = get_damage_statistics(mech.damage_states)
        max_delta_n = isempty(result.separation_n) ? 0.0 : maximum(result.separation_n)
        max_delta_eff = 0.0
        for (δ_n, δ_t) in zip(result.separation_n, result.separation_t)
            if czm_opt.model == "model1"
                max_delta_eff = max(max_delta_eff, max(δ_n, 0.0))
            else
                max_delta_eff = max(max_delta_eff, sqrt(max(δ_n, 0.0)^2 + δ_t^2))
            end
        end
        D_visc_max = isempty(mech.damage_states) ? 0.0 : maximum(ds.D_visc for ds in mech.damage_states)
        println("[CZM-Debug] max(δ_n)=$(round(max_delta_n; digits=6)), max(δ_eff)=$(round(max_delta_eff; digits=6)), converged=$(result.converged), D_max(commit)=$(round(stats.max_D; digits=6)), D_visc_max=$(round(D_visc_max; digits=6))")
    end

    return result
end
