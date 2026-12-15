# PCC/NCC 平面应力与平面应变 J2 塑性
#
# 单位契约：e_mech、eps_p、κ/Δκ均无量纲；C、σ_y、H及返回应力/切线使用同一应力单位。
# 生产路径以scale.σ_czm归一，物理unit测试用Pa；本构函数不做单位转换。

"""
    PlasticState

实体高斯点已提交状态（spec §4.2）。
`eps_p` 为塑性应变（工程剪切约定，与 E_vec = [E11, E22, γ12] 同构）；`kappa` 为等效塑性应变；
`sigma` 和 `sigma_zz` 为与当前已提交构形一致的面内及轴向 Cauchy 应力。
J2 塑性不可压缩，轴向塑性应变由 `-eps_p[1] - eps_p[2]` 确定。
"""
mutable struct PlasticState
    eps_p::NTuple{3, Float64}
    kappa::Float64
    sigma::NTuple{3, Float64}
    sigma_zz::Float64
end
# 三参构造表示已知 σzz = 0 的平面应力状态。平面应变历史须给出实际轴向应力。
PlasticState(eps_p, kappa, sigma) = PlasticState(eps_p, kappa, sigma, 0.0)
PlasticState() = PlasticState(
    (0.0, 0.0, 0.0), 0.0, (NaN, NaN, NaN), NaN)

"""
    foil_params_of(param, mt) -> (sigma_y, H)

箔塑性屈服/硬化参数（Batch 3，`/σ_czm` 归一）。弹性模量/泊松比不在此取——
统一走 `moduli_of(param, mt)`：`param_dim.PCC.E/NCC.E`以Pa给定，
`param.PCC.E/NCC.E`已除以`scale.E_coat`；`moduli_of`乘`scale.E_coat/scale.σ_czm`，直接转换到σ_czm归一应力尺度。
其余材料类型返回 `nothing`。
"""
function foil_params_of(param, mt::Symbol)
    mt === :PCC && return (param.PCC.sigma_y, param.PCC.H)
    mt === :NCC && return (param.NCC.sigma_y, param.NCC.H)
    return nothing
end

"""
    plane_stress_C(E, ν) -> 3×3 平面应力弹性矩阵（[σ11,σ22,σ12] vs [E11,E22,γ12]）
"""
plane_stress_C(E::Float64, ν::Float64) =
    E / (1.0 - ν^2) * [1.0 ν 0.0; ν 1.0 0.0; 0.0 0.0 (1.0 - ν) / 2.0]

"""
    qbar(sigma) -> σ̄（σ33≡0 的 J2 等效应力：σ̄² = σ11²+σ22²−σ11σ22+3σ12²）
"""
qbar(sigma) =
    sqrt(sigma[1]^2 + sigma[2]^2 - sigma[1] * sigma[2] + 3 * sigma[3]^2)

"""von Mises 等效应力对静水应力平移不变，减去 σ_zz I 后复用平面公式。"""
qbar(sigma, sigma_zz) = qbar((sigma[1] - sigma_zz, sigma[2] - sigma_zz, sigma[3]))

const _A_PS = [1.0 -0.5 0.0; -0.5 1.0 0.0; 0.0 0.0 3.0]  # σ̄ = sqrt(σᵀAσ)
const _I4 = Matrix{Float64}(I, 4, 4)  # 一致切线 J⁻¹ 提取用，避免每 GP 构造

"""
    return_mapping_plane_stress(e_mech, C, sigma_y, H, eps_p, kappa) -> (σ, C_ep, Δeps_p, Δκ)

平面应力一致 J2 返回映射（关联流动、各向同性线性硬化 σ_y+Hκ）。

- 弹性步（f≤0）：`σ = C(e_mech − eps_p)`，`C_ep = C`。
- 塑性步：解 4×4 系统 `x=[σ11,σ22,σ12,Δγ]`：
  `R₁․₃ = σ − C(e_mech − eps_p − Δγ n(σ))`，`R₄ = σ̄(σ) − σ_y − H(κ+Δγ)`，
  `n = ∂σ̄/∂σ = Aσ/σ̄`；Newton（3D 径向返回初值，默认相对 tol 1e-12，≤50 步）。
- 一致切线：收敛系统线性化 `J[dσ;dΔγ] = −∂R/∂e·de`，`∂R₁․₃/∂e = −C` ⟹
  `C_ep = dσ/de = (J⁻¹)[1:3,1:3]·C`（算法一致性切线，有限差分可精确复现）。
"""
function return_mapping_plane_stress(e_mech, C::Matrix{Float64}, sigma_y::Float64,
                                     H::Float64, eps_p::NTuple{3, Float64}, kappa::Float64;
                                     max_iter::Int=50, tol::Float64=1e-12)
    max_iter > 0 || throw(ArgumentError("return_mapping_plane_stress: max_iter must be positive, got $max_iter"))
    isfinite(tol) && tol > 0.0 || throw(ArgumentError(
        "return_mapping_plane_stress: tol must be finite and positive, got $tol"))
    0.0 < sigma_y < Inf && 0.0 <= H < Inf || throw(ArgumentError(
        "return_mapping_plane_stress: requires finite σ_y > 0 and H ≥ 0, got σ_y=$sigma_y, H=$H"))
    e_trial = [e_mech[1] - eps_p[1], e_mech[2] - eps_p[2], e_mech[3] - eps_p[3]]
    sigma_trial = C * e_trial
    q_trial = qbar(sigma_trial)
    yield_level = sigma_y + H * kappa
    f = q_trial - yield_level
    yield_scale = max(q_trial, abs(yield_level))
    if yield_scale == 0.0 || f ≤ tol * yield_scale
        return sigma_trial, C, (0.0, 0.0, 0.0), 0.0
    end

    G = C[3, 3]
    Δγ0 = f / (3.0 * G + H)
    x = [sigma_trial[1], sigma_trial[2], sigma_trial[3], Δγ0]
    J = zeros(4, 4)
    converged = false
    final_residual = Inf
    iterations = 0
    for iter in 1:max_iter
        iterations = iter
        sigma_xx, sigma_yy, sigma_xy, Δγ = x
        q = qbar(@view x[1:3])
        q > 1e-300 || error("return_mapping_plane_stress: σ̄→0 in plastic step (invalid state)")
        n = (_A_PS * [sigma_xx, sigma_yy, sigma_xy]) / q
        σhat = C * (e_trial .- Δγ .* n)
        R = [sigma_xx - σhat[1], sigma_yy - σhat[2], sigma_xy - σhat[3],
             q - sigma_y - H * (kappa + Δγ)]
        Dn = (_A_PS - n * n') / q
        J[1:3, 1:3] .= (Δγ .* (C * Dn)) + I
        J[1:3, 4] .= C * n
        J[4, 1:3] .= n
        J[4, 4] = -H
        δ = -(J \ R)
        x .+= δ
        residual_scale = max(1.0, norm(x[1:3], Inf), abs(sigma_y + H * (kappa + x[4])))
        increment_scale = max(1.0, norm(x, Inf))
        if norm(R, Inf) <= tol * residual_scale && norm(δ, Inf) <= tol * increment_scale
            converged = true
            break
        end
    end
    σn = x[1:3]
    Δγ = x[4]
    Δγ ≥ 0.0 || error("return_mapping_plane_stress: negative plastic multiplier Δγ=$Δγ")
    q = qbar(@view x[1:3])
    n = (_A_PS * σn) / q
    σhat = C * (e_trial .- Δγ .* n)
    R_final = [σn[1] - σhat[1], σn[2] - σhat[2], σn[3] - σhat[3],
               q - sigma_y - H * (kappa + Δγ)]
    final_residual = norm(R_final, Inf)
    residual_scale = max(1.0, norm(σn, Inf), abs(sigma_y + H * (kappa + Δγ)))
    relative_residual = final_residual / residual_scale
    all(isfinite, R_final) || error(
        "return_mapping_plane_stress: non-finite residual after $iterations iterations")
    if relative_residual <= tol
        converged = true
    end
    converged || error(
        "return_mapping_plane_stress: local Newton did not converge after $iterations iterations " *
        "(residual=$final_residual, relative_residual=$relative_residual, tol=$tol)")
    Dn = (_A_PS - n * n') / q
    J[1:3, 1:3] .= (Δγ .* (C * Dn)) + I
    J[1:3, 4] .= C * n
    J[4, 1:3] .= n
    J[4, 4] = -H
    Δeps_p = (Δγ * n[1], Δγ * n[2], Δγ * n[3])
    # 一致切线：C_ep = (J⁻¹)[1:3,1:3]·C（J 为收敛点雅可比）
    X = J \ _I4
    C_ep = X[1:3, 1:3] * C
    return σn, C_ep, Δeps_p, Δγ
end

"""
    return_mapping_plane_strain(e_mech, eps0, C, sigma_y, H, eps_p, kappa)

三维 J2 径向返回，约束 `E33 = 0`，本征应变为每向 `eps0`。
返回面内应力、轴向应力、面内一致切线和塑性增量。应力度量取决于输入应变的运动学约定。
"""
function return_mapping_plane_strain(e_mech, eps0, C::Matrix{Float64},
                                     sigma_y::Float64, H::Float64,
                                     eps_p::NTuple{3, Float64}, kappa::Float64)
    0.0 < sigma_y < Inf && 0.0 <= H < Inf || throw(ArgumentError(
        "return_mapping_plane_strain: requires finite σ_y > 0 and H ≥ 0, got σ_y=$sigma_y, H=$H"))
    λ, G = C[1, 2], C[3, 3]
    K = λ + 2.0 * G / 3.0
    e11 = e_mech[1] - eps_p[1]
    e22 = e_mech[2] - eps_p[2]
    e33 = -eps0 + eps_p[1] + eps_p[2]
    γ12 = e_mech[3] - eps_p[3]
    trace_e = e11 + e22 + e33
    mean_e = trace_e / 3.0
    p = K * trace_e
    s11 = 2.0 * G * (e11 - mean_e)
    s22 = 2.0 * G * (e22 - mean_e)
    s33 = 2.0 * G * (e33 - mean_e)
    s12 = G * γ12
    q_trial = qbar((s11, s22, s12), s33)
    yield_level = sigma_y + H * kappa
    isfinite(q_trial) && 0.0 < yield_level < Inf ||
        error("return_mapping_plane_strain: invalid trial equivalent stress or yield stress")
    if q_trial <= yield_level
        return (p + s11, p + s22, s12), p + s33, C, (0.0, 0.0, 0.0), 0.0
    end

    plastic_modulus = 3.0 * G + H
    0.0 < plastic_modulus < Inf ||
        error("return_mapping_plane_strain: invalid plastic modulus")
    delta_kappa = (q_trial - yield_level) / plastic_modulus
    slope = (3.0 * G / plastic_modulus) * (yield_level / q_trial)
    β = H / plastic_modulus + slope
    direction = [s11 / q_trial, s22 / q_trial, s12 / q_trial]

    # S = pI + βs。径向返回保留体积应力，β 的导数给出工程剪切约定下的秩一修正。
    C_ep = β * C
    C_ep[1:2, 1:2] .+= (1.0 - β) * K
    C_ep .-= (3.0 * G * slope) .* (direction * direction')
    all(isfinite, C_ep) || error("return_mapping_plane_strain: non-finite tangent")
    Δeps_p = (1.5 * delta_kappa * direction[1], 1.5 * delta_kappa * direction[2], 3.0 * delta_kappa * direction[3])
    return (p + β * s11, p + β * s22, β * s12), p + β * s33, C_ep, Δeps_p, delta_kappa
end

"""
    clone_plastic_states(states::Matrix{PlasticState}) -> 深拷贝（试算/回滚用）
"""
clone_plastic_states(states::Matrix{PlasticState}) =
    map(s -> PlasticState(s.eps_p, s.kappa, s.sigma, s.sigma_zz), states)

"""
    cauchy_from_second_piola(S, F11, F12, F21, F22)
    cauchy_from_second_piola(S, F11, F12, F21, F22, S_zz)

将平面问题的第二 Piola 应力 `S=(S11,S22,S12)` 推前为 Cauchy 应力。
`F33=1`，轴向应力为 `S_zz/J`。传入轴向分量时返回 `(sigma, sigma_zz)`。
`F` 与 `S` 只在当前高斯点本构/装配调用中使用，不进入持久缓存。
"""
cauchy_from_second_piola(S, F11, F12, F21, F22) =
    first(cauchy_from_second_piola(S, F11, F12, F21, F22, 0.0))

function cauchy_from_second_piola(S, F11, F12, F21, F22, S_zz)
    J = F11 * F22 - F12 * F21
    isfinite(J) && J > 0.0 || error(
        "cauchy_from_second_piola: non-positive deformation Jacobian J=$J")
    A11 = F11 * S[1] + F12 * S[3]
    A12 = F11 * S[3] + F12 * S[2]
    A21 = F21 * S[1] + F22 * S[3]
    A22 = F21 * S[3] + F22 * S[2]
    sigma = ((A11 * F11 + A12 * F12) / J,
             (A21 * F21 + A22 * F22) / J,
             (A11 * F21 + A12 * F22) / J)
    sigma_zz = S_zz / J
    all(isfinite, sigma) && isfinite(sigma_zz) || error(
        "cauchy_from_second_piola: non-finite Cauchy stress for J=$J")
    return sigma, sigma_zz
end

"""
    material_point_response(E_vec, F_vec, D_mat, eps0, committed;
                            plastic_params=nothing, prestress=(0,0,0),
                            plane_assumption=:plane_stress)
        -> (S, C_ep, trial)

单次高斯点本构调用同时产生 TL/GL 装配使用的第二 Piola 应力 `S`、算法切线
`C_ep` 和含 Cauchy 应力的 trial `PlasticState`。函数不修改 committed 状态。
`D_mat` 对应选定的平面假设，`eps0` 为原始每向本征应变。
"""
function material_point_response(E_vec, F_vec, D_mat, eps0, committed::PlasticState;
                                 plastic_params=nothing,
                                 prestress=(0.0, 0.0, 0.0),
                                 plane_assumption::Symbol=:plane_stress)
    S_material, S_zz, C_ep, eps_p_new, kappa_new = material_point_update(
        E_vec, D_mat, eps0, committed, plastic_params, plane_assumption)
    S = ntuple(i -> S_material[i] + prestress[i], 3)
    sigma, sigma_zz = cauchy_from_second_piola(
        S, F_vec[1], F_vec[2], F_vec[3], F_vec[4], S_zz)
    trial = PlasticState(eps_p_new, kappa_new, sigma, sigma_zz)
    return S, C_ep, trial
end

"""小变形应变产生的面内和轴向应力直接作为 Cauchy 应力保存。"""
function small_strain_material_point_response(strain, D_mat, eps0, committed::PlasticState;
                                              plastic_params, plane_assumption::Symbol)
    sigma_inplane, sigma_zz, C_ep, eps_p_new, kappa_new = material_point_update(
        strain, D_mat, eps0, committed, plastic_params, plane_assumption)
    sigma = (sigma_inplane[1], sigma_inplane[2], sigma_inplane[3])
    all(isfinite, sigma) && isfinite(sigma_zz) ||
        error("small_strain_material_point_response: non-finite Cauchy stress")
    trial = PlasticState(eps_p_new, kappa_new, sigma, sigma_zz)
    return sigma, C_ep, trial
end

function material_point_update(strain, D_mat, eps0, committed::PlasticState,
                               plastic_params, plane_assumption::Symbol)
    plane_assumption in (:plane_stress, :plane_strain) ||
        throw(ArgumentError("unsupported plane assumption: $plane_assumption"))
    plane_strain = plane_assumption === :plane_strain
    eps_inplane = eps0
    S_zz = 0.0
    if plane_strain && plastic_params === nothing
        λ, G = D_mat[1, 2], D_mat[3, 3]
        eps_inplane = plane_strain_inplane_eigenstrain(eps0, D_mat[1, 1], λ)
        S_zz = plane_strain_axial_stress(λ, G, strain[1], strain[2], eps0)
    end
    e_mech = [strain[1] - eps_inplane, strain[2] - eps_inplane, strain[3]]
    if plastic_params === nothing
        S_material = D_mat * e_mech
        C_ep = D_mat
        eps_p_new = committed.eps_p
        kappa_new = committed.kappa
    else
        sigma_y, H = plastic_params
        if plane_strain
            S_material, S_zz, C_ep, delta_p, delta_kappa = return_mapping_plane_strain(
                e_mech, eps0, D_mat, sigma_y, H, committed.eps_p, committed.kappa)
        else
            S_material, C_ep, delta_p, delta_kappa = return_mapping_plane_stress(
                e_mech, D_mat, sigma_y, H, committed.eps_p, committed.kappa)
        end
        eps_p_new = ntuple(i -> committed.eps_p[i] + delta_p[i], 3)
        kappa_new = committed.kappa + delta_kappa
        all(isfinite, eps_p_new) && 0.0 <= kappa_new < Inf ||
            error("material_point_update: invalid updated plastic state")
    end
    return S_material, S_zz, C_ep, eps_p_new, kappa_new
end

"""
    winding_prestress_field(czm_mesh, param) -> Vector{NTuple{3,Float64}}

卷绕预应力初始应力场 σ₀（Batch 2'，spec §3.7，D-B2'-1；以scale.σ_czm归一，不含/L）。
逐单元（质心）全局系三分量 (σ_xx, σ_yy, σ_xy)：

1. **卷入张力（等应变/Voigt 分担）**：`ε_w,side = T_side/Ē_side`，
   `Ē_side = Σ(E_k·t_k)/Σt_k`（NE 侧 {NE,NCC}、PE 侧 {PE,PCC}，SP 取两侧均值），
   层 i 卷入环向张力 `σ_t,i = E_i·ε_w,side(i)`；
2. **对数累积压力**（外层缠绕压内层）：`p(r) = f·ln(R_end/r)`，
   `f = F_rev/t_repeat`，`F_rev = T_ne·t_ne_rev + T_pe·t_pe_rev`（每匝每轴长环向力）；
   `σ_θ0,i = σ_t,i − p(r̄_i)`，`σ_r0 = −p(r̄)`。

未设张力（T 全 0）或负张力 → `error`（AGENTS 9.4/9.7）。自平衡重分布由首个平衡求解完成（D-B2'-4）。
"""
function winding_prestress_field(czm_mesh::CohesiveMesh, param)
    T_ne = param.cell.winding_T_ne
    T_pe = param.cell.winding_T_pe
    (T_ne > 0.0 || T_pe > 0.0) || error(
        "winding_prestress_field: 卷绕张力未设置（cell.winding_T_ne/pe 均为 0）。" *
        "开启 czm_winding_prestress 前须给定参数，不默认、不置零（AGENTS 9.4/9.7）。")
    (T_ne >= 0.0 && T_pe >= 0.0) || error(
        "winding_prestress_field: 卷绕张力为负（T_ne=$T_ne, T_pe=$T_pe）物理非法。")

    Ew(mt) = moduli_of(param, mt)[1]
    t_ne = 2 * param.NE.thickness + param.NCC.thickness
    t_pe = 2 * param.PE.thickness + param.PCC.thickness
    E_ne = (2 * Ew(:NE) * param.NE.thickness + Ew(:NCC) * param.NCC.thickness) / t_ne
    E_pe = (2 * Ew(:PE) * param.PE.thickness + Ew(:PCC) * param.PCC.thickness) / t_pe
    ε_ne = T_ne / E_ne
    ε_pe = T_pe / E_pe
    ε_sp = 0.5 * (ε_ne + ε_pe)
    F_rev = T_ne * t_ne + T_pe * t_pe
    f = F_rev / param.cell.layer

    node = czm_mesh.node
    element = czm_mesh.bulk_element
    mt_all = czm_mesh.czm_submesh.material_type
    ne = size(element, 1)
    R_end = maximum(hypot.(node[:, 1], node[:, 2]))
    σ0 = Vector{NTuple{3, Float64}}(undef, ne)
    for e in 1:ne
        mt = mt_all[e]
        ε_w = mt in (:NE, :NCC) ? ε_ne : mt in (:PE, :PCC) ? ε_pe : ε_sp
        E_i = Ew(mt)
        xs = view(node, element[e, :], 1)
        ys = view(node, element[e, :], 2)
        xc = (xs[1] + xs[2] + xs[3] + xs[4]) / 4
        yc = (ys[1] + ys[2] + ys[3] + ys[4]) / 4
        r = hypot(xc, yc)
        pref = f * log(R_end / r)
        σ_θ = E_i * ε_w - pref
        σ_r = -pref
        c, s = xc / r, yc / r
        tx, ty, nx, ny = -s, c, c, s
        σ0[e] = (σ_θ * tx * tx + σ_r * nx * nx,
                 σ_θ * ty * ty + σ_r * ny * ny,
                 σ_θ * tx * ty + σ_r * nx * ny)
    end
    return σ0
end
