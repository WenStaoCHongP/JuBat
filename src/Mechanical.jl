function Mechanical(case::Case, variables::Dict{String, Union{Array{Float64},Float64}})
    param = case.param
    if case.opt.model == "SPM" || case.opt.model == "SPMe"
        mesh_n = case.mesh["negative particle"]
        mesh_p = case.mesh["positive particle"]
        cs_n = variables["negative particle lithium concentration"]
        cs_p = variables["positive particle lithium concentration"]
        eta_n = variables["negative electrode overpotential"]
        eta_p = variables["positive electrode overpotential"]
        V_cell = variables["cell voltage"]
        T = variables["temperature"]
        stress_rn_center,stress_theta_n_surf,disp_surf_n,theta_Mn,csn_gs = Calstressdisp(param.NE, mesh_n, cs_n, T)
        stress_rp_center,stress_theta_p_surf,disp_surf_p,theta_Mp,csp_gs = Calstressdisp(param.PE, mesh_p, cs_p, T)
        eta_p_new = eta_p - (2/3) * stress_theta_p_surf * param.PE.Omega
        eta_n_new = eta_n - (2/3) * stress_theta_n_surf * param.NE.Omega
        V_cell_new = V_cell  - (2/3) * stress_theta_p_surf * param.PE.Omega + (2/3) * stress_theta_n_surf * param.NE.Omega
        variables["negative particle center radial stress"] = stress_rn_center
        variables["positive particle center radial stress"] = stress_rp_center
        variables["negative particle surface tangential stress"] = stress_theta_n_surf
        variables["positive particle surface tangential stress"] = stress_theta_p_surf
        variables["negative particle surface displacement"] = disp_surf_n
        variables["positive particle surface displacement"] = disp_surf_p
        variables["negative particle concentration at gauss point"] = csn_gs
        variables["positive particle concentration at gauss point"] = csp_gs
        variables["negative particle stress coupling diffusion coefficient"] = theta_Mn
        variables["positive particle stress coupling diffusion coefficient"] = theta_Mp
        variables["negative electrode overpotential"] = eta_n_new
        variables["positive electrode overpotential"] = eta_p_new
        variables["cell voltage"] = V_cell_new[1]
    elseif case.opt.model == "P2D" || case.opt.model == "sP2D"
        mesh_n = case.mesh["negative particle"]
        mesh_p = case.mesh["positive particle"]
        mesh_ne = case.mesh["negative electrode"]
        mesh_pe = case.mesh["positive electrode"]
        gs_ne = case.mesh["negative electrode"].gs
        gs_pe = case.mesh["positive electrode"].gs
        element_ne = case.mesh["negative electrode"].element
        element_pe = case.mesh["positive electrode"].element
        T = variables["temperature"][1]
        cs_n = variables["negative particle lithium concentration"]
        cs_p = variables["positive particle lithium concentration"]
        eta_n = variables["negative electrode overpotential"]
        eta_p = variables["positive electrode overpotential"]
        eta_n_gs = variables["negative electrode overpotential at Gauss point"]
        eta_p_gs = variables["positive electrode overpotential at Gauss point"]
        j0_n = variables["negative electrode exchange current density"]
        j0_p = variables["positive electrode exchange current density"]
        j0_n_gs = variables["negative electrode exchange current density at Gauss point"]
        j0_p_gs = variables["positive electrode exchange current density at Gauss point"]
        stress_rn_center = variables["negative particle center radial stress"]
        stress_rp_center = variables["positive particle center radial stress"]
        stress_theta_n_surf = variables["negative particle surface tangential stress"]
        stress_theta_p_surf = variables["positive particle surface tangential stress"]
        stress_theta_n_surf_gs = variables["negative particle surface tangential stress at gauss point"]
        stress_theta_p_surf_gs = variables["positive particle surface tangential stress at gauss point"]
        disp_surf_n = variables["negative particle surface displacement"]
        disp_surf_p = variables["positive particle surface displacement"]
        csn_gs = variables["negative particle concentration at gauss point"]
        csp_gs = variables["positive particle concentration at gauss point"]
        theta_Mn = variables["negative particle stress coupling diffusion coefficient"]
        theta_Mp = variables["positive particle stress coupling diffusion coefficient"]

        meshnum_perparticle_n = (mesh_n.nlen/ mesh_ne.nlen)-1
        meshnum_perparticle_p = (mesh_p.nlen/ mesh_pe.nlen)-1
        n_n_gs = (mesh_ne.nlen-1) * mesh_ne.gs.order
        n_p_gs = (mesh_pe.nlen-1) * mesh_pe.gs.order
        for i = 1:mesh_ne.nlen
            mesh = PickElement(mesh_n, Int64.(collect((i-1)*meshnum_perparticle_n .+ (1:meshnum_perparticle_n))) )
            cs = cs_n[(i-1)* mesh.nlen .+ (1:mesh.nlen)]
            stress_rn_center[i],stress_theta_n_surf[i],disp_surf_n[i],theta_Mn[i],csn_gs[(i-1)*n_n_gs+1: i*n_n_gs]= Calstressdisp(param.NE, mesh, cs, T)
        end
        for i = 1:mesh_pe.nlen
            mesh = PickElement(mesh_p, Int64.(collect((i-1)*meshnum_perparticle_p .+ (1:meshnum_perparticle_p))))
            cs = cs_p[(i-1)* mesh.nlen .+ (1:mesh.nlen)]
            stress_rp_center[i],stress_theta_p_surf[i],disp_surf_p[i],theta_Mp[i],csp_gs[(i-1)*n_p_gs+1: i*n_p_gs] = Calstressdisp(param.PE, mesh, cs, T)
        end
        eta_p_new = eta_p .- (2/3) * stress_theta_p_surf * param.PE.Omega
        eta_n_new = eta_n .- (2/3) * stress_theta_n_surf * param.NE.Omega
        j_n = j0_n .* sinh.(0.5 .* eta_n_new ./ T) * 2.0
        j_p = j0_p .* sinh.(0.5 .* eta_p_new ./ T) * 2.0
        stress_theta_n_surf_gs =  sum(gs_ne.Ni .* stress_theta_n_surf[element_ne[gs_ne.ele,:]], dims=2)
        stress_theta_p_surf_gs =  sum(gs_pe.Ni .* stress_theta_p_surf[element_pe[gs_ne.ele,:]], dims=2)
        eta_p_gs_new = eta_p_gs .- (2/3) * stress_theta_p_surf_gs * param.PE.Omega
        eta_n_gs_new = eta_n_gs .- (2/3) * stress_theta_n_surf_gs * param.NE.Omega
        j_n_gs = j0_n_gs .* sinh.(0.5 * eta_n_gs_new ./ T) * 2.0
        j_p_gs = j0_p_gs .* sinh.(0.5 * eta_p_gs_new ./ T) * 2.0
        variables["negative electrode interfacial current density"] = j_n
        variables["positive electrode interfacial current density"] = j_p
        variables["negative electrode interfacial current at Gauss point"] = j_n_gs
        variables["positive electrode interfacial current at Gauss point"] = j_p_gs
        variables["negative electrode overpotential"] = eta_n_new
        variables["positive electrode overpotential"] = eta_p_new
        variables["negative electrode overpotential at Gauss point"] = eta_n_gs_new
        variables["positive electrode overpotential at Gauss point"] = eta_p_gs_new
        variables["negative particle center radial stress"] = stress_rn_center
        variables["positive particle center radial stress"] = stress_rp_center
        variables["negative particle surface tangential stress"] = stress_theta_n_surf
        variables["positive particle surface tangential stress"] = stress_theta_p_surf
        variables["negative particle surface tangential stress at gauss point"] = stress_theta_n_surf_gs
        variables["positive particle surface tangential stress at gauss point"] = stress_theta_p_surf_gs
        variables["negative particle surface displacement"] = disp_surf_n
        variables["positive particle surface displacement"] = disp_surf_p
        variables["negative particle concentration at gauss point"] = csn_gs
        variables["positive particle concentration at gauss point"] = csp_gs
        variables["negative particle stress coupling diffusion coefficient"] = theta_Mn
        variables["positive particle stress coupling diffusion coefficient"] = theta_Mp

    end
    return variables
end

function Calstressdisp(electrode::Electrode, mesh::Mesh, cs, T)
    """
        fuction of diffusion-induced stress and its effect on diffusivity (in a particle)
            Input: electrode::Electrode -- electrode type NE/PE
                   mesh::Mesh -- particle mesh
                   cs::Array{Float64} -- particle lithium concentration distribution
                   rs::Float64 -- particle radius
                   T::Union{Float64, Array{Float64} -- temperature
            Output: stress_r_center -- radial diffusion-induced stress at the particle center
                   stress_theta_surf -- diffusion-induced tangential stress on particle surface
                   disp_surf -- particle surface displacement
                   theta_M -- Coupled stress diffusion coefficient
                   cs_gs -- lithium concentration at gauss point
    """
        rs = electrode.rs
        nu = electrode.nu
        Omega = electrode.Omega
        E = electrode.E
        cs_surf = cs[end]
        cs_center = cs[1]
        cs_gs =  sum(mesh.gs.Ni .* cs[mesh.element[mesh.gs.ele,:]], dims=2)
        cs_av = (3 /(4 * π * (rs ^ 3))) * IntV((cs_gs.*( 4* π .*(mesh.gs.x).^2)) , mesh)
        stress_r_center = (2 * Omega * E  * (cs_av - cs_center)) ./ (9 * (1 - nu))
        stress_theta_surf = (Omega * E * (cs_av - cs_surf)) ./ (3 * (1 - nu))
        disp_surf = (Omega * rs * cs_av) / 3
        theta_M =  2 * E * (Omega^2) ./(T *(9 * (1 - nu)))
        return stress_r_center, stress_theta_surf, disp_surf, theta_M, cs_gs
    end
# ========================================================================
# 层分辨宏观应力（热 + 扩散）：共享恢复核 + 耦合在线收割 + 固体按需求解
# ========================================================================

"""
    recover_bulk_stress(node, element, material_type, u, ε0, param; plane_assumption=:plane_stress)

逐单元中心小应变恢复层分辨宏观应力（σ_czm 归一空间）；不支持有限转动或预应力。
`moduli_of(param, material_type[e])` 逐层给出材料模量。平面应变的 von Mises
含轴向应力；`u` 为 L 归一化位移
（按 [u1x,u1y,u2x,u2y,...] 排布），`ε0` 为逐单元特征应变。
"""
function recover_bulk_stress(node, element, material_type, u, ε0, param;
        plane_assumption::Symbol=:plane_stress)
    validate_bulk_plane_assumption(plane_assumption, param, material_type)
    return Tuple(_recover_bulk_stress(node, element, material_type, u, ε0, param, plane_assumption,
        axes(element, 1); include_mises=true))
end

# ε0 follows the requested elements' order.
function _recover_bulk_stress(node, element, material_type, u, ε0, param, plane_assumption::Symbol,
        elements; include_mises)
    length(u)==2size(node,1) || throw(DimensionMismatch("recover_bulk_stress: displacement length"))
    all(isfinite,u) || throw(ArgumentError("recover_bulk_stress: non-finite displacement"))
    n = length(elements)
    sigma_xx = zeros(Float64, n)
    sigma_yy = zeros(Float64, n)
    sigma_xy = zeros(Float64, n)
    sigma_vm = include_mises ? zeros(Float64, n) : nothing
    for (k, e) in enumerate(elements)
        nodes = element[e, :]
        dNdx, dNdy, _ = q4_center_gradients(node, nodes)
        eps_xx = sum(dNdx[i] * u[2 * nodes[i] - 1] for i in 1:4)
        eps_yy = sum(dNdy[i] * u[2 * nodes[i]] for i in 1:4)
        gam_xy = sum(dNdy[i] * u[2 * nodes[i] - 1] + dNdx[i] * u[2 * nodes[i]] for i in 1:4)
        E_e, nu_e = moduli_of(param, material_type[e])
        if plane_assumption === :plane_stress
            factor = E_e / (1.0 - nu_e^2)
            e_xx = eps_xx - ε0[k]
            e_yy = eps_yy - ε0[k]
            sigma_xx[k] = factor * (e_xx + nu_e * e_yy)
            sigma_yy[k] = factor * (e_yy + nu_e * e_xx)
            sigma_xy[k] = factor * (1.0 - nu_e) / 2.0 * gam_xy
            if sigma_vm !== nothing
                sigma_vm[k] = sqrt(sigma_xx[k]^2 + sigma_yy[k]^2 - sigma_xx[k] * sigma_yy[k] + 3.0 * sigma_xy[k]^2)
            end
        else
            d11, λ, μ = bulk_elastic_coefficients(E_e, nu_e, plane_assumption)
            ε_inplane = plane_strain_inplane_eigenstrain(ε0[k], d11, λ)
            e_xx, e_yy = eps_xx - ε_inplane, eps_yy - ε_inplane
            sigma_xx[k] = d11 * e_xx + λ * e_yy
            sigma_yy[k] = λ * e_xx + d11 * e_yy
            sigma_xy[k] = μ * gam_xy
            if sigma_vm !== nothing
                sigma_zz = plane_strain_axial_stress(λ, μ, eps_xx, eps_yy, ε0[k])
                sigma_vm[k] = qbar((sigma_xx[k], sigma_yy[k], sigma_xy[k]), sigma_zz)
            end
        end
    end
    return sigma_vm === nothing ? (; sigma_xx, sigma_yy, sigma_xy) : (; sigma_xx, sigma_yy, sigma_xy, sigma_vm)
end

"""
    recover_bulk_stress_geo(czm_mesh, u, param, ε0; czm_workspace, prestress=nothing)

显式载荷的只读弹性 GL/TL 恢复：坐标、位移均除 L，ε0 是本次机械输入的逐单元
特征应变；prestress 为同次输入的参考 PK2 S0（σ_czm 归一）。nothing 明确表示
本次无 S0；本函数没有 options，不能判断生产开启预应力但缺失其来源的情况。
四个参考 GP 的 Cauchy σ=F*S*F'/det(F₂D) 按参考 w*detJ 加权。sigma_vm 是逐 GP
von Mises 应力的加权平均，通常与平均应力的 von Mises 值不同。返回 (sigma_xx, sigma_yy, sigma_xy, sigma_vm)，单位
σ_czm；平面假设取工作区，平面应变的 von Mises 含轴向应力。仅可惰性填充参考
mesh 几何缓存，不调用返回映射，不创建或提交塑性/损伤状态。
"""
function recover_bulk_stress_geo(czm_mesh, u, param, ε0; czm_workspace::CZMWorkspace, prestress=nothing)
    czm_workspace.param === param || throw(ArgumentError("CZM workspace belongs to different frozen parameters"))
    node, element = czm_mesh.node, czm_mesh.bulk_element
    ne = size(element, 1)
    mt = czm_mesh.czm_submesh.material_type
    plane_assumption = czm_workspace.plane_assumption
    geom = bulk_gauss_geometry(czm_mesh; czm_workspace=czm_workspace, gsorder=2)
    sigma_xx = zeros(ne); sigma_yy = zeros(ne); sigma_xy = zeros(ne); sigma_vm = zeros(ne)
    for e in 1:ne
        nodes = element[e, :]
        ue = [u[d] for n in nodes for d in (2*n-1, 2*n)]
        E, ν = moduli_of(param, mt[e])
        C = bulk_elastic_matrix(E, ν, plane_assumption)
        ε_inplane = plane_assumption === :plane_strain ?
            plane_strain_inplane_eigenstrain(ε0[e], C[1,1], C[1,2]) : ε0[e]
        area = 0.0
        for g in geom[e]
            k = bulk_gl_kinematics(ue, g.dNdx, g.dNdy)
            S1 = C[1,1] * (k.E11 - ε_inplane) + C[1,2] * (k.E22 - ε_inplane)
            S2 = C[1,2] * (k.E11 - ε_inplane) + C[2,2] * (k.E22 - ε_inplane)
            S3 = C[3,3] * k.g12
            if prestress !== nothing
                S1 += prestress[e][1]; S2 += prestress[e][2]; S3 += prestress[e][3]
            end
            sigma_gp, sigma_vm_gp = if plane_assumption === :plane_stress
                sigma = cauchy_from_second_piola((S1,S2,S3), k.F11,k.F12,k.F21,k.F22)
                sigma, qbar(sigma)
            else
                S_zz = plane_strain_axial_stress(C[1,2], C[3,3], k.E11, k.E22, ε0[e])
                sigma, sigma_zz = cauchy_from_second_piola((S1,S2,S3), k.F11,k.F12,k.F21,k.F22, S_zz)
                sigma, qbar(sigma, sigma_zz)
            end
            wJ = g.w * g.detJ
            sigma_xx[e] += wJ * sigma_gp[1]; sigma_yy[e] += wJ * sigma_gp[2]; sigma_xy[e] += wJ * sigma_gp[3]
            sigma_vm[e] += wJ * sigma_vm_gp; area += wJ
        end
        sigma_xx[e] /= area; sigma_yy[e] /= area; sigma_xy[e] /= area; sigma_vm[e] /= area
        all(isfinite, (sigma_xx[e],sigma_yy[e],sigma_xy[e],sigma_vm[e])) || error("recover_bulk_stress_geo: non-finite average at element $e")
    end
    return (; sigma_xx, sigma_yy, sigma_xy, sigma_vm)
end

"""
    recover_bulk_strain(node, element, u; geo_nl=false) -> (eps_xx, eps_yy, gam_xy)

单元中心总机械应变（无量纲）：由 L 归一化位移在 Q4 中心梯度求值，与
`recover_bulk_stress` 同一几何离散。不含特征应变（热/化学自由膨胀）扣减；
geo_nl=false 保留小应变；geo_nl=true 返回 Green–Lagrange E11/E22/2E12。
平面应变下总轴向应变为零，轴向弹性应变仍包含自由膨胀的扣减。
"""
function recover_bulk_strain(node, element, u; geo_nl::Bool=false)
    ne = size(element, 1)
    eps_xx = zeros(Float64, ne)
    eps_yy = zeros(Float64, ne)
    gam_xy = zeros(Float64, ne)
    @inbounds for e in 1:ne
        nodes = element[e, :]
        dNdx, dNdy, _ = q4_center_gradients(node, nodes)
        if geo_nl
            ue = [u[d] for n in nodes for d in (2*n-1, 2*n)]
            k = bulk_gl_kinematics(ue, dNdx, dNdy)
            all(isfinite, (k.E11,k.E22,k.g12)) || error("recover_bulk_strain: non-finite Green-Lagrange strain at element $e")
            eps_xx[e] = k.E11; eps_yy[e] = k.E22; gam_xy[e] = k.g12
        else
            eps_xx[e] = sum(dNdx[i] * u[2 * nodes[i] - 1] for i in 1:4)
            eps_yy[e] = sum(dNdy[i] * u[2 * nodes[i]] for i in 1:4)
            gam_xy[e] = sum(dNdy[i] * u[2 * nodes[i] - 1] + dNdx[i] * u[2 * nodes[i]] for i in 1:4)
        end
    end
    return eps_xx, eps_yy, gam_xy
end

"""
    macro_eigenstrain(case, variables, T_nodes) -> Vector{Float64}

逐力学体单元特征应变，沿用 CZM 相同的场映射与特征应变公式（`eigenstrain_of`：
alphaT(mt)·dT + Ω(mt)/3·Δsoc(mt)，α/β 分层分辨率）；dT 按父热单元，
Δsoc 按材料分发（集流体/隔膜只有热应变，电极膨胀只作用于本层涂层）。
"""
function macro_eigenstrain(case, variables, T_nodes)
    param = case.param
    strain_in = compute_czm_strain_inputs(case, variables, T_nodes)
    mt = case.mesh["czm"].czm_submesh.material_type
    return bulk_eigenstrain(param, mt, strain_in.dT_czm, strain_in.Δtheta_n_czm, strain_in.Δtheta_p_czm)
end

function bulk_eigenstrain(param, material_type, dT, Δtheta_n, Δtheta_p, elements=eachindex(material_type))
    return [eigenstrain_of(param, material_type[e], dT[e], Δtheta_n[e], Δtheta_p[e])
            for e in elements]
end

"""
    project_bulk_stress(czm_mesh, plastic_states; collector_elements=nothing)

从已提交的实体高斯点 `PlasticState` 只读归约层分辨 Cauchy 应力。分量和逐点
von Mises 按参考构形 `weight*detJ` 在每个 Q4 内加权；同时返回全局高斯点最大
von Mises 与最大等效塑性应变。给出集流箔单元时按请求顺序仅归约 sigma_xx、sigma_yy、sigma_xy。
函数不调用本构更新。
"""
function project_bulk_stress(czm_mesh, plastic_states; collector_elements=nothing)
    ne = size(czm_mesh.bulk_element, 1)
    size(plastic_states) == (ne, 4) || throw(DimensionMismatch(
        "plastic state size $(size(plastic_states)) must equal ($ne, 4)"))
    gs = czm_mesh.czm_submesh.mesh_bonded.gs
    if collector_elements !== nothing
        # GetGS orders the bonded Q4 quadrature as four consecutive points per element.
        length(gs.weight) == 4ne || error(
            "project_bulk_stress: every bulk element must have four Gauss points")
        n = length(collector_elements)
        sigma_xx = zeros(Float64, n)
        sigma_yy = zeros(Float64, n)
        sigma_xy = zeros(Float64, n)
        for (k, e) in enumerate(collector_elements)
            area = 0.0
            for g in 1:4
                q = 4(e - 1) + g
                gs.ele[q] == e || error(
                    "project_bulk_stress: unexpected quadrature order at element $e Gauss point $g")
                state, wJ = bulk_stress_gp(plastic_states, gs, e, g, q)
                sigma_xx[k] += wJ * state.sigma[1]
                sigma_yy[k] += wJ * state.sigma[2]
                sigma_xy[k] += wJ * state.sigma[3]
                area += wJ
            end
            sigma_xx[k] /= area
            sigma_yy[k] /= area
            sigma_xy[k] /= area
        end
        return (; sigma_xx, sigma_yy, sigma_xy)
    end

    sigma_xx = zeros(Float64, ne)
    sigma_yy = zeros(Float64, ne)
    sigma_xy = zeros(Float64, ne)
    sigma_vm = zeros(Float64, ne)
    area = zeros(Float64, ne)
    gp_count = zeros(Int, ne)
    sigma_vm_max_gp = -Inf
    kappa_max_gp = -Inf
    for q in eachindex(gs.weight)
        e = gs.ele[q]
        gp_count[e] += 1
        g = gp_count[e]
        g <= 4 || error(
            "project_bulk_stress: bulk element $e has more than four Gauss points")
        state, wJ = bulk_stress_gp(plastic_states, gs, e, g, q)
        sigma_vm_gp = qbar(state.sigma, state.sigma_zz)
        sigma_xx[e] += wJ * state.sigma[1]
        sigma_yy[e] += wJ * state.sigma[2]
        sigma_xy[e] += wJ * state.sigma[3]
        sigma_vm[e] += wJ * sigma_vm_gp
        area[e] += wJ
        sigma_vm_max_gp = max(sigma_vm_max_gp, sigma_vm_gp)
        kappa_max_gp = max(kappa_max_gp, state.kappa)
    end
    all(==(4), gp_count) || error(
        "project_bulk_stress: every bulk element must have four Gauss points")
    sigma_xx ./= area
    sigma_yy ./= area
    sigma_xy ./= area
    sigma_vm ./= area
    return (; sigma_xx, sigma_yy, sigma_xy, sigma_vm, sigma_vm_max_gp, kappa_max_gp)
end

function bulk_stress_gp(plastic_states, gs, e, g, q)
    state = plastic_states[e, g]
    all(isfinite, state.sigma) && isfinite(state.sigma_zz) && 0.0 <= state.kappa < Inf || error(
        "project_bulk_stress: invalid committed state at element $e Gauss point $g")
    wJ = gs.weight[q] * gs.detJ[q]
    isfinite(wJ) && wJ > 0.0 || error(
        "project_bulk_stress: non-positive Gauss weight at element $e Gauss point $g")
    return state, wJ
end

"""
    compute_macro_stress(mesh, param, mech; plasticity, collector_elements=nothing)

以当前已收敛的位移和对应载荷恢复归一化到 scale.σ_czm 的宏观应力。
给出集流箔单元时按请求顺序仅返回 sigma_xx、sigma_yy、sigma_xy。
"""
function compute_macro_stress(mesh, param, mech::MechState; plasticity, collector_elements=nothing)
    load=require_mechanical_load_history(mech)
    plane_assumption = mech.plane_assumption
    plane_assumption in (:plane_stress, :plane_strain) || throw(ArgumentError(
        "compute_macro_stress: invalid accepted plane assumption $plane_assumption"))
    if plasticity
        mech.plastic_states === nothing && error(
            "compute_macro_stress: J2 state is unavailable before the first converged mechanical solve")
        return project_bulk_stress(mesh, mech.plastic_states; collector_elements)
    end
    mt=mesh.czm_submesh.material_type
    ne=length(mt)
    all(a->length(a)==ne,(load.dT,load.Δsn,load.Δsp)) || throw(DimensionMismatch("mechanical eigenstrain history shape"))
    all(a->all(isfinite,a),(load.dT,load.Δsn,load.Δsp)) || throw(ArgumentError("non-finite mechanical eigenstrain history"))
    include_mises = collector_elements === nothing
    elements = include_mises ? axes(mesh.bulk_element, 1) : collector_elements
    ε0 = bulk_eigenstrain(param, mt, load.dT, load.Δsn, load.Δsp, elements)
    return _recover_bulk_stress(mesh.node, mesh.bulk_element, mt,
        mech.u_prev, ε0, param, plane_assumption, elements; include_mises)
end

function write_macro_stress!(variables_hist, v, stress)
    variables_hist["diffusion stress xx"][:, v] = stress.sigma_xx
    variables_hist["diffusion stress yy"][:, v] = stress.sigma_yy
    variables_hist["diffusion stress xy"][:, v] = stress.sigma_xy
    variables_hist["diffusion stress vonMises"][:, v] = stress.sigma_vm
    haskey(variables_hist, "diffusion stress max vonMises") &&
        (variables_hist["diffusion stress max vonMises"][1, v] = stress.sigma_vm_max_gp)
    haskey(variables_hist, "equivalent plastic strain max") &&
        (variables_hist["equivalent plastic strain max"][1, v] = stress.kappa_max_gp)
    return variables_hist
end

"""
    export_macro_stress(case, mech, variables_hist, v)

恢复当前已收敛层分辨应力并写入第 `v` 个历史列。Solve 主循环另行保存最近一次
实际 CZM 更新的恢复结果，使非更新步保持该有效状态而不是保留预分配零。
J2 路径读取 committed 高斯点状态；无 J2 状态的其他非线性路径不分配历史键，
此处按既有门控原样返回。
"""
function export_macro_stress(case, mech::MechState, variables_hist, v)
    (case.opt.czm.enabled && haskey(case.mesh, "czm")) || return variables_hist
    haskey(variables_hist, "diffusion stress xx") || return variables_hist
    stress = compute_macro_stress(case.mesh["czm"], case.param, mech;
        plasticity=case.opt.czm.j2_plasticity)
    write_macro_stress!(variables_hist, v, stress)
    return variables_hist
end


# assemble_bonded_elastic(submesh, param, eigenstrain) -> (K_mech, F_mech)
# thermal_diffusion_stress_2D 的罚前装配（任务59 P2-R1 返工拆分：暴露罚前 K0/F0
# 供自由 DOF 平衡残差独立验收；边界施加由 CzmBC.jl 处理）。
function assemble_bonded_elastic(submesh::CzmSubmesh, param, eigenstrain;
        plane_assumption::Symbol=:plane_stress)
    validate_bulk_plane_assumption(plane_assumption, param, submesh.material_type)
    mesh = submesh.mesh_bonded

    ne = size(mesh.element, 1)
    nnode = mesh.nlen
    ndof = 2 * nnode
    # Recompute mechanical gradients with the same Jacobian convention as
    # IntQ4/recover_bulk_stress. Historical mesh.gs Q4 row-gradients used J^-1
    # instead of J^-T and therefore gave a rigid rotation artificial strain.
    # Keep this correction local to bonded mechanics; do not mutate shared GS
    # data or silently change thermal/electrochemical assembly in this batch.
    gradients = Matrix{Float64}(undef,length(mesh.gs.ele),8)
    for g in eachindex(mesh.gs.ele)
        e = mesh.gs.ele[g]
        reference = last(LagrangeBasis("Q4",2,vec(mesh.gs.xi[g,:])))
        coordinates = mesh.node[mesh.element[e,:],:]
        J = reference*coordinates
        spatial = transpose(J\reference)
        gradients[g,1:4] = spatial[:,1]
        gradients[g,5:8] = spatial[:,2]
    end
    dNdx = gradients[:,1:4]
    dNdy = gradients[:,5:8]
    wJ = mesh.gs.weight .* mesh.gs.detJ
    ele_of_gp = mesh.gs.ele
    ngs = length(wJ)

    # 逐高斯点弹性矩阵系数（材料按 material_type 逐层）
    D11 = Vector{Float64}(undef, ngs)
    D12 = Vector{Float64}(undef, ngs)
    D33 = Vector{Float64}(undef, ngs)
    @inbounds for g in 1:ngs
        E_e, ν_e = moduli_of(param, submesh.material_type[ele_of_gp[g]])
        D11[g], D12[g], D33[g] = bulk_elastic_coefficients(E_e, ν_e, plane_assumption)
    end

    Vi_u = zeros(Int64, ngs, 4)
    Vi_v = zeros(Int64, ngs, 4)
    @inbounds for g in 1:ngs
        for i in 1:4
            node = mesh.element[ele_of_gp[g], i]
            Vi_u[g, i] = 2 * node - 1
            Vi_v[g, i] = 2 * node
        end
    end

    wJ_D11 = wJ .* D11
    wJ_D33 = wJ .* D33
    K_uu = Assemble(Vi_u, Vi_u, dNdx, dNdx, wJ_D11, ndof) + Assemble(Vi_u, Vi_u, dNdy, dNdy, wJ_D33, ndof)
    K_vv = Assemble(Vi_v, Vi_v, dNdy, dNdy, wJ_D11, ndof) + Assemble(Vi_v, Vi_v, dNdx, dNdx, wJ_D33, ndof)
    wJ_D12 = wJ .* D12
    K_uv = Assemble(Vi_u, Vi_v, dNdx, dNdy, wJ_D12, ndof) + Assemble(Vi_u, Vi_v, dNdy, dNdx, wJ_D33, ndof)
    K_vu = Assemble(Vi_v, Vi_u, dNdy, dNdx, wJ_D12, ndof) + Assemble(Vi_v, Vi_u, dNdx, dNdy, wJ_D33, ndof)
    K_mech = K_uu + K_vv + K_uv + K_vu

    coeff = Vector{Float64}(undef, ngs)
    @inbounds for g in 1:ngs
        e = ele_of_gp[g]
        E_e, ν_e = moduli_of(param, submesh.material_type[e])
        coeff[g] = bulk_eigenstress(E_e, ν_e, eigenstrain[e], plane_assumption) * wJ[g]
    end
    F_mech = Assemble1D(Vi_u, dNdx, coeff, ndof) + Assemble1D(Vi_v, dNdy, coeff, ndof)
    return K_mech, F_mech
end

function solve_bonded_stress(submesh::CzmSubmesh, param, eigenstrain, boundary;
        plane_assumption::Symbol=:plane_stress, collector_elements=nothing)
    mesh = submesh.mesh_bonded
    K_mech, F_mech = assemble_bonded_elastic(submesh, param, eigenstrain; plane_assumption)

    K_bc,F_bc = apply_bc_czm(K_mech,F_mech;bc_dofs=boundary.bc_dofs,bc_vals=boundary.bc_vals)
    u = czm_linear_solve(K_bc,F_bc,boundary.bc_dofs)
    diagnostic = mechanical_boundary_diagnostics(u,F_mech-K_mech*u,boundary.bc_dofs)
    residual_norm = diagnostic.free_residual
    residual_norm <= 1e-7*max(1.0,norm(F_mech)) || error(
        "bonded directional solve has nonzero free equilibrium residual")

    include_mises = collector_elements === nothing
    elements = include_mises ? axes(mesh.element, 1) : collector_elements
    output_eigenstrain = include_mises ? eigenstrain : view(eigenstrain, elements)
    stress = _recover_bulk_stress(mesh.node, mesh.element, submesh.material_type,
        u, output_eigenstrain, param, plane_assumption, elements; include_mises)
    return (; u, stress..., residual_norm)
end

# Solve validates the topology before either the solver or output histories use it.
uses_bonded_mechanics(case) = !case.opt.czm.enabled && haskey(case.mesh, "czm")

function has_macro_stress_output(case)
    options = case.opt.czm
    return uses_bonded_mechanics(case) || (options.enabled && haskey(case.mesh, "czm") &&
        (options.j2_plasticity || !(options.geo_nonlinear || options.winding_prestress)))
end

function bonded_mechanical_boundary(case)
    mesh = case.mesh["czm"].czm_submesh.mesh_bonded
    node_sets = case.mesh["mechanical boundary nodes"].bonded
    conditions = resolve_mechanical_bc(node_sets, mesh.node, case.opt.czm)
    bc_dofs, bc_vals = mechanical_boundary_dofs(conditions)
    return (; conditions, bc_dofs, bc_vals)
end

function solve_bonded_step(case, y, boundary; dt_seconds, sample_time_seconds, collector_elements=nothing)
    mesh = case.mesh["czm"]
    submesh = mesh.czm_submesh
    load = sample_mechanical_load(case, y; dt_seconds, sample_time_seconds)
    history = mechanical_eigenstrain(load)
    eigenstrain = bulk_eigenstrain(case.param, submesh.material_type,
        history.dT, history.Δsn, history.Δsp)
    plane_assumption = case.opt.czm.plane_assumption
    stress = solve_bonded_stress(submesh, case.param, eigenstrain, boundary;
        plane_assumption, collector_elements)
    mech = MechState(mesh)
    mech.u_prev = stress.u
    mech.last_eigenstrain = history
    mech.plane_assumption = plane_assumption
    mech.mechanics_initialized = true
    return mech, stress
end

function check_bonded_seed(case, mech::MechState)
    length(mech.u_prev) == 2size(case.mesh["czm"].node, 1) ||
        throw(DimensionMismatch("bonded mechanical seed displacement differs from the shared-node mesh"))
    all(isfinite, mech.u_prev) || throw(ArgumentError("bonded mechanical seed has non-finite displacement"))
    isempty(mech.damage_states) && mech.gp_damage_states === nothing &&
        mech.plastic_states === nothing && mech.winding_prestress === nothing &&
        mech.plastic_geo_nonlinear === nothing && mech.separator_contact === nothing ||
        throw(ArgumentError("bonded mechanical seed contains cohesive, contact, plastic, or prestress history"))
    check_mechanical_plane_history(mech, case.opt.czm.plane_assumption)
    require_mechanical_load_history(mech)
    return nothing
end

function write_bonded_displacement!(variables, mech)
    variables["displacement x"][:, 1] = mech.u_prev[1:2:end]
    variables["displacement y"][:, 1] = mech.u_prev[2:2:end]
    return nothing
end

"""
    thermal_diffusion_stress_2D(case, variables)

仅固体力学流程（opt.czm.enabled=false）的层分辨宏观应力工具函数：在
`czm_submesh.mesh_bonded`（Φ 合并、无内聚力单元）上按逐层刚度（`moduli_of`）
与逐层特征应变求解线性弹性静力平衡，返回有量纲结果。

# 输入
- `case.mesh["czm"]`：需由 `jellyroll_collector_seed_mesh(czm_enabled=true)` +
  `create_czm_mesh` 构建（`opt.czm.enabled` 可保持 false，在线 CZM 路径不受影响）
- `variables["T_nodes"]`：归一化节点温度（T/T_ref；向量或历史矩阵取末列）
- `variables["thermal2D element theta_n_vol"]`、`variables["thermal2D element theta_p_vol"]`：颗粒体平均化学计量比
- 边界：读取 bonded 网格的静态节点属性，按同一 `opt.czm` 配置解析圈与端面约束。
- 平面假设：`opt.czm.plane_assumption` 选平面应力或平面应变。

# 输出（返回 copy(variables) 增键，均为有量纲）
- `"diffusion stress xx/yy/xy/vonMises [Pa]"`（σ_czm 空间恢复后 ×scale.σ_czm）
- `"displacement x/y [m]"`（L 归一化位移 ×scale.L）
"""
function thermal_diffusion_stress_2D(case::Case, variables::Dict{String, Union{Array{Float64},Float64}})
    case.opt.czm.separator_interface === :merged || throw(ArgumentError(
        "thermal_diffusion_stress_2D requires merged separator interfaces"))
    case.opt.czm.j2_plasticity && !case.opt.czm.geo_nonlinear && throw(ArgumentError(
        "thermal_diffusion_stress_2D only solves bonded linear elasticity; use Solve(case) with CZM enabled for small-strain J2"))
    # === 入口断言：参数集必须定义 E_coat 才能启用宏观力学 ===
    @assert case.param_dim.PE.E_coat > 0 && case.param_dim.NE.E_coat > 0 "bonded 宏观力学需要 PE/NE.E_coat > 0；请在参数文件中定义两侧涂层模量。"

    param = case.param
    all(x -> isfinite(x) && x > 0, (param.scale.E_coat, param.scale.σ_czm)) ||
        throw(ArgumentError("bonded stress requires finite positive coating and stress reference scales"))
    czm_mesh = case.mesh["czm"]
    check_separator_mesh(czm_mesh, case.opt.czm)
    submesh = czm_mesh.czm_submesh
    T_nodes = variables["T_nodes"]
    T_nodes = isa(T_nodes, AbstractVector) ? T_nodes : T_nodes[:, end]
    ε0 = macro_eigenstrain(case, variables, T_nodes)

    boundary = bonded_mechanical_boundary(case)
    stress = solve_bonded_stress(submesh, param, ε0, boundary;
        plane_assumption=case.opt.czm.plane_assumption)

    L_ref = param.scale.L
    σ_czm = param.scale.σ_czm
    new_variables = copy(variables)
    new_variables["diffusion stress xx [Pa]"] = stress.sigma_xx .* σ_czm
    new_variables["diffusion stress yy [Pa]"] = stress.sigma_yy .* σ_czm
    new_variables["diffusion stress xy [Pa]"] = stress.sigma_xy .* σ_czm
    new_variables["diffusion stress vonMises [Pa]"] = stress.sigma_vm .* σ_czm
    new_variables["displacement x [m]"] = stress.u[1:2:end] .* L_ref
    new_variables["displacement y [m]"] = stress.u[2:2:end] .* L_ref
    return new_variables
end
