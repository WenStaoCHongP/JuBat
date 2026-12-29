function SPMe(case::Case, yt, t::Float64; jacobi::String="update", e::Union{Nothing,Int}=nothing, I_e::Union{Nothing,Float64}=nothing, T_e::Union{Nothing,Float64}=nothing, workspace::Union{Nothing,Dict{String,Union{Array{Float64},Float64}}}=nothing,
        charge_current_A::Union{Nothing,Real}=nothing, hold_voltage_V::Union{Nothing,Real}=nothing)
    thermal_distributed = case.opt.thermalmodel == "distributed2D"
    if thermal_distributed
        variables = SPMe_variables(case, vec(yt), t; I_app=I_e, T_e=T_e, workspace=workspace)
    else
        I_app = charge_current_A === nothing ? nothing : Float64(charge_current_A) / case.param.scale.I_typ
        variables = SPMe_variables(case, yt, t; I_app, hold_voltage_V)
    end
    M, K, F = assemble_spme_operators!(case, variables, jacobi, e, hold_voltage_V)
    # Direct callers own their mass matrix, even when the assembly borrows a cached block.
    return (thermal_distributed ? copy(M) : M), K, F, variables
end

function assemble_spme_operators!(case, variables, jacobi, e, hold_voltage_V)
    thermal_distributed = case.opt.thermalmodel == "distributed2D"
    mesh_np = case.mesh["negative particle"]
    mesh_pp = case.mesh["positive particle"]
    if case.opt.mechanicalmodel == "full"
        hold_voltage_V === nothing && Mechanical(case, variables)
        theta_Mn = variables["negative particle stress coupling diffusion coefficient"][1]
        theta_Mp = variables["positive particle stress coupling diffusion coefficient"][1]
    else
        theta_Mn = 0.0
        theta_Mp = 0.0
        variables["negative particle concentration at gauss point"] =
            particle_gauss_concentration(mesh_np, variables["negative particle lithium concentration"])
        variables["positive particle concentration at gauss point"] =
            particle_gauss_concentration(mesh_pp, variables["positive particle lithium concentration"])
    end
    param = case.param
    T = variables["temperature"]
    csn_gs = variables["negative particle concentration at gauss point"]
    csp_gs = variables["positive particle concentration at gauss point"]
    if thermal_distributed
        K_np = ElectrodeDiffusion_stiffness(param.NE, mesh_np, mesh_np.nlen, csn_gs, theta_Mn, T)
        K_pp = ElectrodeDiffusion_stiffness(param.PE, mesh_pp, mesh_pp.nlen, csp_gs, theta_Mp, T)
    elseif jacobi == "constant" && case.opt.mechanicalmodel != "full" &&
        haskey(case.mesh, "particle diffusion matrices")
        M_np, K_np, M_pp, K_pp = case.mesh["particle diffusion matrices"]
    else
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
        M = case.mesh["SPMe element mass"]
        K_el = ElectrolyteDiffusion_stiffness(param, mesh_el, mesh_el.nlen, variables)
    else
        M_el, K_el = ElectrolyteDiffusion(param, mesh_el, mesh_el.nlen, variables)
        M_el = M_el .* param.scale.te / case.param_dim.scale.t0
        M = blockdiag(M_np, M_pp, M_el)
    end
    F = SPMe_BC(case, variables)
    K = blockdiag(K_np, K_pp, K_el)
    if thermal_distributed
        variables["element index"] = Float64(e)
    end
    return M, K, F
end

function initialize_spme_matrices!(case::Case)
    # 冻结参数/网格下的只读装配缓存保存在 mesh；消费者不得原位修改。
    param = case.param
    mesh_np = case.mesh["negative particle"]
    mesh_pp = case.mesh["positive particle"]
    mesh_el = case.mesh["electrolyte"]
    M_np = ElectrodeDiffusion_mass(mesh_np, mesh_np.nlen) .* param.scale.ts_n / case.param_dim.scale.t0
    M_pp = ElectrodeDiffusion_mass(mesh_pp, mesh_pp.nlen) .* param.scale.ts_p / case.param_dim.scale.t0
    shape_ne = (length(case.mesh["negative electrode"].gs.ele), 1)
    shape_sp = (length(case.mesh["separator"].gs.ele), 1)
    shape_pe = (length(case.mesh["positive electrode"].gs.ele), 1)
    M_el = ElectrolyteDiffusion_mass(param, mesh_el, mesh_el.nlen, shape_ne, shape_sp, shape_pe) .* param.scale.te / case.param_dim.scale.t0
    case.mesh["SPMe element mass"] = blockdiag(M_np, M_pp, M_el)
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
    SPMe_variables(case, yt, t; I_app=nothing, T_e=nothing, workspace=nothing, hold_voltage_V=nothing)

计算 SPMe 变量；distributed2D 模式必须提供 workspace，直接覆写并返回该字典；其他热模式创建完整 StandardVariables 字典。
I_app 和 T_e 分别注入无量纲电流与单元温度；未注入温度时，关闭热模型取初温，否则读取唯一温度状态。
"""
function SPMe_variables(case::Case, yt::AbstractVector{Float64}, t::Float64; I_app::Union{Nothing,Float64}=nothing, T_e::Union{Nothing,Float64}=nothing, workspace::Union{Nothing,Dict{String,Union{Array{Float64},Float64}}}=nothing,
        hold_voltage_V::Union{Nothing,Real}=nothing)
    thermal_distributed = case.opt.thermalmodel == "distributed2D"
    if thermal_distributed
        variables = workspace
    else
        variables = StandardVariables(case, 1)
    end
    set_spme_concentrations!(case, variables, yt)
    # 温度：单元温度注入优先；未注入时热模型关闭取环境初温、启用取唯一温度状态
    if T_e !== nothing
        T = T_e
    elseif case.opt.thermalmodel == "none"
        T = case.param.cell.T0
    else
        T = only(yt[case.index["temperature"]])
    end
    ce = (variables["electrolyte lithium concentration in negative electrode"],
        variables["electrolyte lithium concentration in separator"],
        variables["electrolyte lithium concentration in positive electrode"])
    data = spme_voltage_data(case, T, variables["negative particle surface lithium concentration"],
        variables["positive particle surface lithium concentration"], ce)
    return update_spme_voltage!(case, variables, t, data, I_app, hold_voltage_V)
end

function set_spme_concentrations!(case, variables, yt)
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
    return variables
end

function multispme_variables!(case, variables, yt, t, I_e, data)
    set_spme_concentrations!(case, variables, yt)
    return update_spme_voltage!(case, variables, t, data, I_e, nothing)
end

# Terms shared by the branch law and the local SPMe voltage at the solved current.
function spme_voltage_data(case, T, csn_surf, csp_surf, ce)
    param = case.param
    isfinite(T) && T > 0.0 || throw(DomainError(T, "invalid SPMe absolute temperature"))
    ne, pe = param.NE, param.PE
    mesh_ne = case.mesh["negative electrode"]
    mesh_sp = case.mesh["separator"]
    mesh_pe = case.mesh["positive electrode"]
    meshes = (mesh_ne, mesh_sp, mesh_pe)
    ce_gs = map((mesh, c) -> sum(mesh.gs.Ni .* c[mesh.element[mesh.gs.ele, :]], dims=2), meshes, ce)
    ce_n_gs = ce_gs[1]
    all(x -> isfinite(x) && x > 0.0, ce_n_gs) ||
        throw(DomainError(ce_n_gs, "exchange current requires positive electrolyte concentration"))
    all(x -> 0.0 < x < 1.0, csn_surf) ||
        throw(DomainError(csn_surf, "inverse Butler–Volmer requires interior surface stoichiometry"))
    j0_n_gs = if ne.i0 === nothing
        ne.k * Arrhenius(ne.Eac_k, T, param.cell.T0) .* sqrt.(csn_surf .* (1 .- csn_surf) .* ce_n_gs)
    else
        ne.i0(ce_n_gs, csn_surf, T)
    end
    j0_n_av = IntV(j0_n_gs, meshes[1]) / ne.thickness

    ce_p_gs = ce_gs[3]
    all(x -> isfinite(x) && x > 0.0, ce_p_gs) ||
        throw(DomainError(ce_p_gs, "exchange current requires positive electrolyte concentration"))
    all(x -> 0.0 < x < 1.0, csp_surf) ||
        throw(DomainError(csp_surf, "inverse Butler–Volmer requires interior surface stoichiometry"))
    j0_p_gs = if pe.i0 === nothing
        pe.k * Arrhenius(pe.Eac_k, T, param.cell.T0) .* sqrt.(csp_surf .* (1 .- csp_surf) .* ce_p_gs)
    else
        pe.i0(ce_p_gs, csp_surf, T)
    end
    j0_p_av = IntV(j0_p_gs, meshes[3]) / pe.thickness
    all(x -> isfinite(x) && x > 0.0, (j0_n_av, j0_p_av)) ||
        throw(DomainError((j0_n_av, j0_p_av), "invalid electrode-average exchange current density"))
    u_n = ne.U(csn_surf) + (T - param.cell.T0) * ne.dUdT(csn_surf)
    u_p = pe.U(csp_surf) + (T - param.cell.T0) * pe.dUdT(csp_surf)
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
    solid_ohmic = ne.thickness / (ne.sig(T) * ne.eps_s^ne.brugg_s) +
        pe.thickness / (pe.sig(T) * pe.eps_s^pe.brugg_s)
    electrolyte_offset = 2.0 * T * (1 - tplus) * (ce_p_av - ce_n_av) / param.EL.ce0
    return (; T, ce_gs, j0_n_av, j0_p_av, u_n, u_p, R_EL, solid_ohmic, electrolyte_offset)
end

function update_spme_voltage!(case, variables, t, data, I_app, hold_voltage_V)
    (; T, ce_gs, j0_n_av, j0_p_av, u_n, u_p, R_EL, solid_ohmic, electrolyte_offset) = data
    param = case.param
    ne, pe = param.NE, param.PE
    thermal_distributed = case.opt.thermalmodel == "distributed2D"
    variables["temperature"] = T
    shift_n, shift_p = if hold_voltage_V !== nothing && case.opt.mechanicalmodel == "full"
        single_particle_stress!(case, variables)
    else
        0.0, 0.0
    end
    function voltage_terms(current)
        j_n = current / ne.as / ne.thickness
        j_p = -current / pe.as / pe.thickness
        dphi_S = current / 3 * solid_ohmic
        eta_n = 2.0 * T * asinh.(j_n / 2.0 / j0_n_av)
        eta_p = 2.0 * T * asinh.(j_p / 2.0 / j0_p_av)
        dphi_e = electrolyte_offset - current * R_EL - dphi_S
        voltage = u_p - u_n + eta_p - eta_n + dphi_e
        if hold_voltage_V !== nothing && case.opt.mechanicalmodel == "full"
            return (; voltage=(voltage - shift_p + shift_n)[1], j_n, j_p,
                eta_n=eta_n - shift_n, eta_p=eta_p - shift_p)
        end
        return (; voltage=voltage[1], j_n, j_p, eta_n, eta_p)
    end
    if hold_voltage_V !== nothing
        resistance = R_EL + solid_ohmic / 3
        isfinite(resistance) && resistance > 0.0 ||
            throw(DomainError(resistance, "SPMe voltage control requires positive finite ohmic resistance"))
        all(x -> isfinite(x) && x > 0.0, (ne.as, pe.as, ne.thickness, pe.thickness)) ||
            throw(DomainError((ne.as, pe.as, ne.thickness, pe.thickness), "invalid SPMe reaction geometry for voltage control"))
        # The reaction overpotentials help the ohmic drop bracket the current.
        I_app, terms = particle_current_at_voltage(voltage_terms, hold_voltage_V / param.scale.phi,
            residual -> residual / resistance)
        current_1C = I_app * (param.scale.I_typ / case.param_dim.cell.I1C)
    elseif I_app === nothing
        thermal_distributed && throw(ArgumentError("distributed SPMe requires a branch current"))
        current_A = case.opt.Current(t * param.scale.t0)
        terms = voltage_terms(current_A / param.scale.I_typ)
        current_1C = current_A / case.param_dim.cell.I1C
    else
        terms = voltage_terms(I_app)
        current_1C = I_app * (param.scale.I_typ / case.param_dim.cell.I1C)
    end
    variables["cell voltage"] = terms.voltage
    variables["negative electrode exchange current density"] = j0_n_av
    variables["positive electrode exchange current density"] = j0_p_av
    variables["negative electrode interfacial current density"] = terms.j_n
    variables["positive electrode interfacial current density"] = terms.j_p
    variables["negative electrode overpotential"] = terms.eta_n
    variables["positive electrode overpotential"] = terms.eta_p
    variables["negative electrode open circuit potential"] = u_n
    variables["positive electrode open circuit potential"] = u_p
    variables["electrolyte lithium concentration at negative electrode Gauss point"] = ce_gs[1]
    variables["electrolyte lithium concentration at separator Gauss point"] = ce_gs[2]
    variables["electrolyte lithium concentration at positive electrode Gauss point"] = ce_gs[3]
    variables["time"] = t
    variables["cell current"] = current_1C
    return variables
end
