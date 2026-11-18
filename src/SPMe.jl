function SPMe(case::Case, yt, t::Float64; jacobi::String="update", e::Union{Nothing,Int}=nothing, I_e::Union{Nothing,Float64}=nothing, T_e::Union{Nothing,Float64}=nothing, workspace::Union{Nothing,Dict{String,Union{Array{Float64},Float64}}}=nothing)
    thermal_distributed = case.opt.thermalmodel == "distributed2D"
    if thermal_distributed
        variables = SPMe_variables(case, vec(yt), t; I_app=I_e, T_e=T_e, workspace=workspace)
    else
        variables = SPMe_variables(case, yt, t)
    end
    if case.opt.mechanicalmodel == "full"
        variables = Mechanicaloutput(case,variables)
        theta_Mn = variables["negative particle stress coupling diffusion coefficient"][1]
        theta_Mp = variables["positive particle stress coupling diffusion coefficient"][1]
    else
        theta_Mn = 0.0
        theta_Mp = 0.0
    end
    param = case.param
    T = variables["temperature"]
    mesh_np = case.mesh["negative particle"]
    mesh_pp = case.mesh["positive particle"]
    if thermal_distributed
        M_np = case.mesh["SPMe M_np"]
        M_pp = case.mesh["SPMe M_pp"]
        if case.opt.mechanicalmodel == "none"
            K_np = case.mesh["SPMe K_np none"]
            K_pp = case.mesh["SPMe K_pp none"]
        else
            csn_gs = sum(mesh_np.gs.Ni .* variables["negative particle lithium concentration"][mesh_np.element[mesh_np.gs.ele,:]], dims=2)
            csp_gs = sum(mesh_pp.gs.Ni .* variables["positive particle lithium concentration"][mesh_pp.element[mesh_pp.gs.ele,:]], dims=2)
            K_np = electrode_diffusion_stiffness(param.NE, mesh_np, mesh_np.nlen, csn_gs, theta_Mn, T)
            K_pp = electrode_diffusion_stiffness(param.PE, mesh_pp, mesh_pp.nlen, csp_gs, theta_Mp, T)
        end
    # 单 SPMe 缓存已归一化，直接复用。
    elseif jacobi == "constant" && case.opt.mechanicalmodel != "full" && param.NE.M_d != []
        M_np = param.NE.M_d
        K_np = param.NE.K_d
        M_pp = param.PE.M_d
        K_pp = param.PE.K_d
    else
        csn_gs = sum(mesh_np.gs.Ni .* variables["negative particle lithium concentration"][mesh_np.element[mesh_np.gs.ele,:]], dims=2)
        csp_gs = sum(mesh_pp.gs.Ni .* variables["positive particle lithium concentration"][mesh_pp.element[mesh_pp.gs.ele,:]], dims=2)
        if case.opt.mechanicalmodel == "full"
            M_np, K_np = ElectrodeDiffusion(param.NE, mesh_np, mesh_np.nlen, csn_gs, theta_Mn, T)
            M_pp, K_pp = ElectrodeDiffusion(param.PE, mesh_pp, mesh_pp.nlen, csp_gs, theta_Mp, T)
        else
            M_np, K_np = ElectrodeDiffusion(param.NE, mesh_np, mesh_np.nlen, csn_gs, theta_Mn)
            M_pp, K_pp = ElectrodeDiffusion(param.PE, mesh_pp, mesh_pp.nlen, csp_gs, theta_Mp)
        end
        M_np = M_np .* param.scale.ts_n / case.param_dim.scale.t0
        M_pp = M_pp .* param.scale.ts_p / case.param_dim.scale.t0
    end
    mesh_el = case.mesh["electrolyte"]
    if thermal_distributed
        M_el = case.mesh["SPMe M_el"]
        K_el = electrolyte_diffusion_stiffness(param, mesh_el, mesh_el.nlen, variables)
    else
        M_el, K_el = ElectrolyteDiffusion(param, mesh_el, mesh_el.nlen, variables)
        M_el = M_el .* param.scale.te / case.param_dim.scale.t0
    end
    F = SPMe_BC(case, variables)
    M = blockdiag(M_np, M_pp, M_el)
    K = blockdiag(K_np, K_pp, K_el)
    if thermal_distributed
        variables["element index"] = Float64(e)
    end
    return M, K, F, variables
end

function initialize_spme_matrices!(case::Case)
    # 冻结参数/网格下的只读装配缓存保存在 mesh；消费者不得原位修改。
    param = case.param
    mesh_np = case.mesh["negative particle"]
    mesh_pp = case.mesh["positive particle"]
    mesh_el = case.mesh["electrolyte"]
    case.mesh["SPMe M_np"] = electrode_diffusion_mass(mesh_np, mesh_np.nlen) .* param.scale.ts_n / case.param_dim.scale.t0
    case.mesh["SPMe M_pp"] = electrode_diffusion_mass(mesh_pp, mesh_pp.nlen) .* param.scale.ts_p / case.param_dim.scale.t0
    shape_ne = (length(case.mesh["negative electrode"].gs.ele), 1)
    shape_sp = (length(case.mesh["separator"].gs.ele), 1)
    shape_pe = (length(case.mesh["positive electrode"].gs.ele), 1)
    case.mesh["SPMe M_el"] = electrolyte_diffusion_mass(param, mesh_el, mesh_el.nlen, shape_ne, shape_sp, shape_pe) .* param.scale.te / case.param_dim.scale.t0
    # 旧 none 固定扩散矩阵以参数 cs0 为参考，供旧材料的 full→none 对照。
    # full 路径按当前状态装配，不读取这两项。
    Ds_n = param.NE.Ds(param.NE.cs0, 1.0) * Arrhenius(param.NE.Eac_D, 1.0)
    Ds_p = param.PE.Ds(param.PE.cs0, 1.0) * Arrhenius(param.PE.Eac_D, 1.0)
    case.mesh["SPMe K_np none"] = electrode_diffusion_stiffness(mesh_np, mesh_np.nlen, Ds_n)
    case.mesh["SPMe K_pp none"] = electrode_diffusion_stiffness(mesh_pp, mesh_pp.nlen, Ds_p)
    return case
end

function SPMe_BC(case::Case, variables::Dict{String, Union{Array{Float64},Float64}})
    param = case.param
    j_n = variables["negative electrode interfacial current density"]
    j_p = variables["positive electrode interfacial current density"]
    flux_np = zeros(Float64, case.mesh["negative particle"].nlen)
    flux_np[end] = - j_n * param.NE.rs^2
    flux_pp = zeros(Float64, case.mesh["positive particle"].nlen)
    flux_pp[end] = - j_p * param.PE.rs^2

    mesh_el = case.mesh["electrolyte"]
    coeff = mesh_el.gs.weight .* mesh_el.gs.detJ
    v_ne = collect(1:case.opt.Nn * mesh_el.gs.order)
    v_sp = case.opt.Nn * mesh_el.gs.order .+ collect(1:case.opt.Ns * mesh_el.gs.order)
    v_pe = (case.opt.Nn + case.opt.Ns) * mesh_el.gs.order .+ collect(1:case.opt.Np * mesh_el.gs.order)
    Vi = mesh_el.element[mesh_el.gs.ele, :]
    tplus = param.EL.tplus
    flux_el = if tplus isa Returns
        tplus = tplus()
        coeff[v_ne] .*= (1 - tplus) * param.NE.as .* j_n
        coeff[v_sp] .*= 0
        coeff[v_pe] .*= (1 - tplus) * param.PE.as .* j_p
        Assemble1D(Vi, mesh_el.gs.Ni, coeff, mesh_el.nlen)
    else
        ce = vec(vcat(variables["electrolyte lithium concentration at negative electrode Gauss point"],
            variables["electrolyte lithium concentration at separator Gauss point"],
            variables["electrolyte lithium concentration at positive electrode Gauss point"]))
        tplus = tplus(ce, variables["temperature"])
        i_e = similar(coeff)
        # Integrate each electrode reaction from its collector, where i_e = 0.
        i_e[v_ne] .= param.NE.as * j_n .* mesh_el.gs.x[v_ne, 1]
        i_e[v_sp] .= param.NE.as * j_n * param.NE.thickness
        i_e[v_pe] .= param.PE.as * j_p .* (mesh_el.gs.x[v_pe, 1] .- mesh_el.node[end, 1])
        Assemble1D(Vi, mesh_el.gs.dNidx, -coeff .* (1 .- tplus) .* i_e, mesh_el.nlen)
    end
    flux = vcat(flux_np, flux_pp, flux_el)
    return flux
end

"""
    SPMe_variables(case, yt, t; I_app=nothing, T_e=nothing, workspace=nothing)

计算 SPMe 变量；distributed2D 模式必须提供 workspace，直接覆写并返回该字典；其他热模式创建完整 StandardVariables 字典。
I_app 和 T_e 分别注入无量纲电流与单元温度；未注入温度时，关闭热模型取初温，否则读取唯一温度状态。
"""
function SPMe_variables(case::Case, yt::AbstractVector{Float64}, t::Float64; I_app::Union{Nothing,Float64}=nothing, T_e::Union{Nothing,Float64}=nothing, workspace::Union{Nothing,Dict{String,Union{Array{Float64},Float64}}}=nothing)
    param = case.param
    thermal_distributed = case.opt.thermalmodel == "distributed2D"
    if thermal_distributed
        variables = workspace
    else
        variables = StandardVariables(case, 1)
    end
    # 允许外部覆盖无量纲电流与温度
    if isnothing(I_app)
        I_app = case.opt.Current(t * case.param.scale.t0) / param.scale.I_typ
    end

    j_n = I_app / param.NE.as / param.NE.thickness
    j_p = - I_app / param.PE.as / param.PE.thickness

    for i in ("negative particle lithium concentration",
        "positive particle lithium concentration",
        "negative particle surface lithium concentration",
        "positive particle surface lithium concentration",
        "electrolyte lithium concentration",
        "electrolyte lithium concentration in negative electrode",
        "electrolyte lithium concentration in positive electrode",
        "electrolyte lithium concentration in separator")
        variables[i] = yt[case.index[i]]
    end
    # 温度：单元温度注入优先；未注入时热模型关闭取环境初温、启用取唯一温度状态
    if T_e !== nothing
        T = T_e
    elseif case.opt.thermalmodel == "none"
        T = case.param.cell.T0
    else
        T = only(yt[case.index["temperature"]])
    end
    cn_surf = variables["negative particle surface lithium concentration"]
    cp_surf = variables["positive particle surface lithium concentration"]
    isfinite(T) && T > 0.0 || throw(DomainError(T, "invalid SPMe absolute temperature"))
    ne, pe = param.NE, param.PE
    mesh_ne = case.mesh["negative electrode"]
    mesh_sp = case.mesh["separator"]
    mesh_pe = case.mesh["positive electrode"]
    meshes = (mesh_ne, mesh_sp, mesh_pe)
    cn = yt[case.index["negative particle surface lithium concentration"]]
    cp = yt[case.index["positive particle surface lithium concentration"]]
    ce = (yt[case.index["electrolyte lithium concentration in negative electrode"]],
        yt[case.index["electrolyte lithium concentration in separator"]],
        yt[case.index["electrolyte lithium concentration in positive electrode"]])
    ce_gs = map((mesh, c) -> sum(mesh.gs.Ni .* c[mesh.element[mesh.gs.ele, :]], dims=2), meshes, ce)
    ce_n_gs = ce_gs[1]
    all(x -> isfinite(x) && x > 0.0, ce_n_gs) ||
        throw(DomainError(ce_n_gs, "exchange current requires positive electrolyte concentration"))
    all(x -> 0.0 < x < 1.0, cn) ||
        throw(DomainError(cn, "inverse Butler–Volmer requires interior surface stoichiometry"))
    j0_n_gs = if ne.i0 === nothing
        ne.k * Arrhenius(ne.Eac_k, T, param.cell.T0) .* sqrt.(cn .* (1 .- cn) .* ce_n_gs)
    else
        ne.i0(ce_n_gs, cn, T)
    end
    j0_n = IntV(j0_n_gs, meshes[1]) / ne.thickness

    ce_p_gs = ce_gs[3]
    all(x -> isfinite(x) && x > 0.0, ce_p_gs) ||
        throw(DomainError(ce_p_gs, "exchange current requires positive electrolyte concentration"))
    all(x -> 0.0 < x < 1.0, cp) ||
        throw(DomainError(cp, "inverse Butler–Volmer requires interior surface stoichiometry"))
    j0_p_gs = if pe.i0 === nothing
        pe.k * Arrhenius(pe.Eac_k, T, param.cell.T0) .* sqrt.(cp .* (1 .- cp) .* ce_p_gs)
    else
        pe.i0(ce_p_gs, cp, T)
    end
    j0_p = IntV(j0_p_gs, meshes[3]) / pe.thickness
    all(x -> isfinite(x) && x > 0.0, (j0_n, j0_p)) ||
        throw(DomainError((j0_n, j0_p), "invalid electrode-average exchange current density"))
    u_n = ne.U(cn) + (T - param.cell.T0) * ne.dUdT(cn)
    u_p = pe.U(cp) + (T - param.cell.T0) * pe.dUdT(cp)
    layers = (ne, param.SP, pe)
    kappa_ne_av, kappa_sp_av, kappa_pe_av = map(layers, meshes, ce_gs) do layer, mesh, c
        kappa_gs = param.EL.kappa(c, T) * layer.eps^layer.brugg
        IntV(kappa_gs, mesh) / layer.thickness
    end
    R_EL = ne.thickness / (3.0 * kappa_ne_av) + param.SP.thickness / kappa_sp_av +
        pe.thickness / (3.0 * kappa_pe_av)
    ce_n_av = IntV(ce_n_gs, mesh_ne) / ne.thickness
    ce_p_av = IntV(ce_p_gs, mesh_pe) / pe.thickness
    tplus = param.EL.tplus(param.EL.ce0, T)
    dphi_S = I_app / 3 * (ne.thickness / (ne.sig(T) * ne.eps_s^ne.brugg_s) +
        pe.thickness / (pe.sig(T) * pe.eps_s^pe.brugg_s))
    eta_n = 2.0 * T * asinh.(j_n / 2.0 / j0_n)
    eta_p = 2.0 * T * asinh.(j_p / 2.0 / j0_p)

    dphi_e = 2.0 * T * (1 - tplus) * (ce_p_av - ce_n_av) / param.EL.ce0 - I_app * R_EL - dphi_S
    V_cell = u_p - u_n + eta_p - eta_n + dphi_e
    variables["negative particle surface lithium concentration"] = cn_surf
    variables["positive particle surface lithium concentration"] = cp_surf
    variables["cell voltage"] = V_cell[1]
    variables["negative electrode exchange current density"] = j0_n
    variables["positive electrode exchange current density"] = j0_p
    variables["negative electrode interfacial current density"] = j_n
    variables["positive electrode interfacial current density"] = j_p
    variables["negative electrode overpotential"] = eta_n
    variables["positive electrode overpotential"] = eta_p
    variables["negative electrode open circuit potential"] = u_n
    variables["positive electrode open circuit potential"] = u_p
    variables["electrolyte lithium concentration at negative electrode Gauss point"] = ce_gs[1]
    variables["electrolyte lithium concentration at separator Gauss point"] = ce_gs[2]
    variables["electrolyte lithium concentration at positive electrode Gauss point"] = ce_gs[3]
    variables["time"] = t
    variables["temperature"] = T
    variables["cell current"] = case.opt.Current(t * case.param.scale.t0) / case.param_dim.cell.I1C
    return variables
end
