function P2D(case::Case, yt::Array{Float64}, t::Float64; jacobi::String,
        charge_current_A::Union{Nothing,Real}=nothing, hold_voltage_V::Union{Nothing,Real}=nothing)
    param = case.param
    if hold_voltage_V === nothing
        current_A = charge_current_A === nothing ? case.opt.Current(t * param.scale.t0) : charge_current_A
    else
        current_A = 0.0
    end
    variables = P2D_variables(case, yt, t, current_A)
    if case.opt.mechanicalmodel == "full"
        variables = Mechanical(case,variables)
        theta_Mn = variables["negative particle stress coupling diffusion coefficient"][1]
        theta_Mp = variables["positive particle stress coupling diffusion coefficient"][1]
    else
        theta_Mn = 0.0
        theta_Mp = 0.0
        variables["negative particle concentration at gauss point"] =
            particle_gauss_concentration(case.mesh["negative particle"], variables["negative particle lithium concentration"])
        variables["positive particle concentration at gauss point"] =
            particle_gauss_concentration(case.mesh["positive particle"], variables["positive particle lithium concentration"])
    end
    csn_gs = variables["negative particle concentration at gauss point"]
    csp_gs = variables["positive particle concentration at gauss point"]
    mesh_np = case.mesh["negative particle"]
    mesh_pp = case.mesh["positive particle"]
    mesh_el = case.mesh["electrolyte"]
    mesh_ne = case.mesh["negative electrode"]
    mesh_pe = case.mesh["positive electrode"]
    if jacobi == "constant" && case.opt.mechanicalmodel != "full" &&
        haskey(case.mesh, "particle diffusion matrices")
        M_ne_d, K_ne_d, M_pe_d, K_pe_d = case.mesh["particle diffusion matrices"]
    else
        M_ne_d, K_ne_d = ElectrodeDiffusion(param.NE, mesh_np, mesh_np.nlen, csn_gs, theta_Mn)
        M_pe_d, K_pe_d = ElectrodeDiffusion(param.PE, mesh_pp, mesh_pp.nlen, csp_gs, theta_Mp)
        M_ne_d = M_ne_d .* param.scale.ts_n / param.scale.t0
        M_pe_d = M_pe_d .* param.scale.ts_p / param.scale.t0
    end
    T = variables["temperature"]
    _, K_ne_p = ElectrodePotential(param.NE, mesh_ne, mesh_ne.nlen, T)
    _, K_pe_p = ElectrodePotential(param.PE, mesh_pe, mesh_pe.nlen, T)
    M_el_d, K_el_d = ElectrolyteDiffusion(param, mesh_el, mesh_el.nlen, variables)   
    _, K_el_p = ElectrolytePotential(param, mesh_el, mesh_el.nlen, variables)
    M_el_d = M_el_d .* param.scale.te / param.scale.t0

    K_pot = blockdiag(K_ne_p, K_pe_p, K_el_p)
    relative = copy(K_pot)
    n_solid = mesh_ne.nlen + mesh_pe.nlen
    for row in (1, n_solid, n_solid + 1)
        relative[row, :] .= 0.0
        relative[row, row] = -1.0
    end
    relative_factor = lu(relative)
    if hold_voltage_V === nothing
        phi_new, variables = P2D_potentials(case, yt, t, K_pot, relative_factor, variables, current_A)
    else
        phi_new, variables = P2D_at_voltage(case, yt, t, K_pot, relative_factor, variables, hold_voltage_V)
    end
    # The potential iteration leaves the particle concentration unchanged.
    variables["negative particle concentration at gauss point"] = csn_gs
    variables["positive particle concentration at gauss point"] = csp_gs
    F = P2D_mass_BC(case, variables)
    M = blockdiag(M_ne_d, M_pe_d, M_el_d)
    K = blockdiag(K_ne_d, K_pe_d, K_el_d)
    return M, K, F, variables, phi_new
end

function P2D_mass_BC(case::Case, variables::Dict{String, Union{Array{Float64},Float64}})
    param = case.param

    # electrode particle diffusion source term
    j_n = variables["negative electrode interfacial current density"]
    j_p = variables["positive electrode interfacial current density"]
    flux_np = zeros(Float64, case.mesh["negative particle"].nlen)
    v_np_surf = case.index["negative particle surface lithium concentration"]
    flux_np[v_np_surf] = - j_n * param.NE.rs^2
    flux_pp = zeros(Float64, case.mesh["positive particle"].nlen)
    v_pp_surf = case.index["positive particle surface lithium concentration"] .- case.mesh["negative particle"].nlen
    flux_pp[v_pp_surf] = - j_p * param.PE.rs^2

    # electrolyte diffusion source term
    mesh_el = case.mesh["electrolyte"]
    n_sp_gs = case.opt.Ns * mesh_el.gs.order
    j_n_gs = variables["negative electrode interfacial current at Gauss point"]
    j_p_gs = variables["positive electrode interfacial current at Gauss point"]
    aj_el_gs = [j_n_gs * param.NE.as ; zeros(n_sp_gs, 1); j_p_gs * param.PE.as] 
    tplus = param.EL.tplus
    if tplus isa Returns
        tplus = tplus()
    else
        ce_gs = vcat(variables["electrolyte lithium concentration at negative electrode Gauss point"],
            variables["electrolyte lithium concentration at separator Gauss point"],
            variables["electrolyte lithium concentration at positive electrode Gauss point"])
        tplus = tplus(ce_gs, variables["temperature"])
    end
    coeff_el = mesh_el.gs.weight .* mesh_el.gs.detJ .* aj_el_gs .* (1 .- tplus)
    Vi_el = mesh_el.element[mesh_el.gs.ele,:]
    flux_el = Assemble1D(Vi_el, mesh_el.gs.Ni, coeff_el, mesh_el.nlen)

    # assemble all fluxes
    return [flux_np; flux_pp; flux_el]
end

function P2D_charge_BC(case::Case, variables::Dict{String, Union{Array{Float64},Float64}}, I_app)
    param = case.param
    mesh_el = case.mesh["electrolyte"]
    Vi_el = mesh_el.element[mesh_el.gs.ele,:]
    n_sp_gs = case.opt.Ns * mesh_el.gs.order
    j_n_gs = variables["negative electrode interfacial current at Gauss point"]
    j_p_gs = variables["positive electrode interfacial current at Gauss point"]
    aj_el_gs = [j_n_gs * param.NE.as ; zeros(n_sp_gs, 1); j_p_gs * param.PE.as] 

    # negative electrode charge source term
    mesh_ne = case.mesh["negative electrode"]
    coeff_ne = mesh_ne.gs.weight .* mesh_ne.gs.detJ * param.NE.as .* j_n_gs
    Vi_ne = mesh_ne.element[mesh_ne.gs.ele,:]
    flux_ne = Assemble1D(Vi_ne, mesh_ne.gs.Ni, coeff_ne, mesh_ne.nlen)
    flux_ne[1] -= I_app

    # positive electrode charge source term
    mesh_pe = case.mesh["positive electrode"]
    coeff_pe = mesh_pe.gs.weight .* mesh_pe.gs.detJ * param.PE.as .* j_p_gs
    Vi_pe = mesh_pe.element[mesh_pe.gs.ele,:]
    flux_pe = Assemble1D(Vi_pe, mesh_pe.gs.Ni, coeff_pe, mesh_pe.nlen)
    flux_pe[end] += I_app

    # electrolyte charge source term
    coeff_elc = mesh_el.gs.weight .* mesh_el.gs.detJ .* aj_el_gs
    flux_elc = Assemble1D(Vi_el, mesh_el.gs.Ni, coeff_elc, mesh_el.nlen)

    ce = variables["electrolyte lithium concentration"]
    ce_gs = sum(mesh_el.gs.Ni .* ce[mesh_el.element[mesh_el.gs.ele,:]], dims=2)
    dcedx_gs = sum(mesh_el.gs.dNidx .* ce[mesh_el.element[mesh_el.gs.ele,:]], dims=2)
    T = variables["temperature"]
    kappa_D_eff = param.EL.kappa(ce_gs, T) .* mesh_el.gs.weight .* mesh_el.gs.detJ
    tau_ne = param.NE.eps ^ param.NE.brugg * ones(size(j_n_gs))
    tau_pe = param.PE.eps ^ param.PE.brugg * ones(size(j_p_gs))
    tau_sp = param.SP.eps ^ param.SP.brugg * ones(n_sp_gs, 1)
    tau_el = [tau_ne; tau_sp; tau_pe]
    tplus = param.EL.tplus(ce_gs, T)
    kappa_D_eff .*= 2 * T * (1 .- tplus) .* param.EL.dlnf_dlnc(ce_gs, T) .* tau_el ./ ce_gs .* dcedx_gs
    flux_elc += Assemble1D(Vi_el, mesh_el.gs.dNidx, kappa_D_eff, mesh_el.nlen)
    # assemble all fluxes
    return flux_ne, flux_pe, flux_elc
end

function P2D_at_voltage(case, yt, t, K_pot, relative_factor, initial, voltage_V)
    param = case.param
    target = voltage_V / param.scale.phi
    phi_zero, zero = P2D_potentials(case, yt, t, K_pot, relative_factor, initial, 0.0)
    at_zero = zero["cell voltage"] - target
    abs(at_zero) <= 1e-8 && return phi_zero, zero

    function evaluate(I_app)
        solved = P2D_potentials(case, yt, t, K_pot, relative_factor, zero, I_app * param.scale.I_typ)
        value = solved[2]["cell voltage"] - target
        isfinite(value) || error("non-finite P2D CV voltage residual at normalized current $I_app")
        return value, solved
    end
    outer = copysign(0.25, at_zero)
    for _ in 1:64
        at_outer, solved = evaluate(outer)
        abs(at_outer) <= 1e-8 && return solved
        if signbit(at_outer) != signbit(at_zero)
            return bisect_charge_current(evaluate, at_zero, outer, at_outer)[2]
        end
        outer *= 2
    end
    error("could not bracket a P2D CV current at $voltage_V V")
end

function P2D_potentials(case::Case, yt, t, K_pot, relative_factor, variables, current_A)
    iter_max = 100
    rel_tol = 1e-9
    param = case.param
    I_app = current_A / param.scale.I_typ
    mesh_ne = case.mesh["negative electrode"]
    mesh_pe = case.mesh["positive electrode"]
    gs_ne = mesh_ne.gs
    gs_pe = mesh_pe.gs
    en = mesh_ne.element[gs_ne.ele, :]
    ep = mesh_pe.element[gs_pe.ele, :]
    n_ne = mesh_ne.nlen
    n_pe = mesh_pe.nlen
    n_solid = n_ne + n_pe
    j0_n_gs = variables["negative electrode exchange current density at Gauss point"]
    j0_p_gs = variables["positive electrode exchange current density at Gauss point"]
    u_n_gs = variables["negative electrode open circuit potential at Gauss point"]
    u_p_gs = variables["positive electrode open circuit potential at Gauss point"]
    T = variables["temperature"]
    Vp0 = u_p_gs[end]
    stress_n = (2/3) * param.NE.Omega .* variables["negative particle surface tangential stress at gauss point"]
    stress_p = (2/3) * param.PE.Omega .* variables["positive particle surface tangential stress at gauss point"]
    yt_new = copy(yt)
    phi_indices = first(case.index["negative electrode potential"]):last(case.index["electrolyte potential"])
    F_pot = vec(vcat(P2D_charge_BC(case, variables, I_app)...))
    equation_error, balance_n, balance_p = Inf, Inf, Inf
    abs_K = abs.(K_pot)
    for _ in 1:iter_max
        F_rel = copy(F_pot)
        F_rel[1] = 0.0
        F_rel[n_solid] = Vp0
        F_rel[n_solid + 1] = 0.0
        phi_rel = -(relative_factor \ F_rel)
        phis_n = phi_rel[1:n_ne]
        phis_p = phi_rel[n_ne + 1:n_solid]
        phie = phi_rel[n_solid + 1:end]
        eta_n = sum(gs_ne.Ni .* (phis_n - phie[1:n_ne])[en], dims=2) - u_n_gs - stress_n
        eta_p = sum(gs_pe.Ni .* (phis_p - phie[end - n_pe + 1:end])[ep], dims=2) - u_p_gs - stress_p
        Ve = -p2d_kinetic_shift(mesh_ne, param.NE.as, j0_n_gs, eta_n, T, I_app)
        Vp = p2d_kinetic_shift(mesh_pe, param.PE.as, j0_p_gs, eta_p, T, -I_app) + Ve

        phi = vcat(phis_n, phis_p .+ Vp, phie .+ Ve)
        yt_new[phi_indices] = phi
        variables = P2D_variables(case, yt_new, t, current_A)
        if case.opt.mechanicalmodel == "full"
            Mechanical(case, variables)
        end
        fluxes = P2D_charge_BC(case, variables, I_app)
        F_pot = vec(vcat(fluxes...))
        residual = K_pot * phi + F_pot
        all(isfinite, residual) || error("non-finite P2D potential equation residual at $current_A A")
        equation_error = norm(residual, Inf)
        balance_n, balance_p = sum(fluxes[1]), sum(fluxes[2])
        if p2d_potential_converged(case, variables, phi, abs_K, F_pot, residual,
                (balance_n, balance_p), I_app, rel_tol)
            return phi, variables
        end
    end
    error("P2D potential equations did not converge in $iter_max iterations at $current_A A " *
        "(equation residual $equation_error, electrode balance residuals $balance_n and $balance_p)")
end

function p2d_potential_converged(case, variables, phi, abs_K, flux, residual, balances, I_app, rel_tol)
    # Test all original rows, including the three reference rows eliminated from
    # the relative solve. Track stiffness roundoff per row and propagate the
    # potential cancellation in each Butler–Volmer source through its shape functions.
    kinetic_roundoff = map((("negative", case.param.NE), ("positive", case.param.PE))) do (side, layer)
        phi_s = variables["$side electrode potential"]
        phi_e = variables["electrolyte potential in $side electrode"]
        u = variables["$side electrode open circuit potential at Gauss point"]
        stress = (2/3) * layer.Omega .* variables["$side particle surface tangential stress at gauss point"]
        scale = norm(phi_s, Inf) + norm(phi_e, Inf) + norm(u, Inf) + norm(stress, Inf)
        j = variables["$side electrode interfacial current at Gauss point"]
        j0 = variables["$side electrode exchange current density at Gauss point"]
        T = variables["temperature"]
        return (16eps(Float64) * scale * layer.as / (2 * T)) .* hypot.(j, 2 .* j0)
    end
    mesh_ne = case.mesh["negative electrode"]
    mesh_pe = case.mesh["positive electrode"]
    mesh_el = case.mesh["electrolyte"]
    net_tol = rel_tol * abs(I_app)
    for (balance, uncertainty, mesh) in zip(balances, kinetic_roundoff, (mesh_ne, mesh_pe))
        abs(balance) <= net_tol + IntV(uncertainty, mesh) || return false
    end
    separator = zeros(length(case.mesh["separator"].gs.ele), 1)
    roundoff_el = vcat(kinetic_roundoff[1], separator, kinetic_roundoff[2])
    row_sources = map((mesh_ne, mesh_pe, mesh_el), (kinetic_roundoff..., roundoff_el)) do mesh, uncertainty
        gs = mesh.gs
        Assemble1D(mesh.element[gs.ele, :], abs.(gs.Ni), gs.weight .* gs.detJ .* uncertainty, mesh.nlen)
    end
    row_roundoff = 64eps(Float64) .* (abs_K * abs.(phi)) .+ vec(vcat(row_sources...))
    equation_tol = rel_tol .* max.(abs.(flux), abs(I_app)) .+ row_roundoff
    return all(abs.(residual) .<= equation_tol)
end

function p2d_kinetic_shift(mesh, area, j0, eta, T, current)
    positive = IntV(area .* j0 .* exp.(eta ./ (2 * T)), mesh)
    negative = IntV(area .* j0 .* exp.(-eta ./ (2 * T)), mesh)
    all(x -> isfinite(x) && x > 0.0, (positive, negative)) ||
        throw(DomainError((positive, negative), "invalid P2D integrated Butler–Volmer coefficients"))
    # Algebraic inverse of A exp(z) - B exp(-z) = I, without subtracting
    # nearly equal quantities when current is small or of opposite sign.
    return 2 * T * (asinh(current / (2 * sqrt(positive) * sqrt(negative))) +
        (log(negative) - log(positive)) / 2)
end

function P2D_variables(case::Case, yt::Array{Float64}, t::Float64,
        current_A::Real=case.opt.Current(t * case.param.scale.t0))
    param = case.param
    variables = StandardVariables(case, 1)
    var_list = collect(keys(case.index))
    for i in var_list
        variables[i] = yt[case.index[i]] # hcat converts vector to matrix
    end
    # 温度：热模型关闭时取环境初温，启用时取状态中的平均温度
    if case.opt.thermalmodel == "none"
        T = case.param.cell.T0
    else
        T = only(yt[case.index["temperature"]])
    end
    gs_ne = case.mesh["negative electrode"].gs
    gs_pe = case.mesh["positive electrode"].gs
    gs_sp = case.mesh["separator"].gs
    element_ne = case.mesh["negative electrode"].element
    element_pe = case.mesh["positive electrode"].element
    element_sp = case.mesh["separator"].element
    csn_surf = variables["negative particle surface lithium concentration"]
    csp_surf = variables["positive particle surface lithium concentration"]
    phis_n = variables["negative electrode potential"]
    phis_p = variables["positive electrode potential"]
    phie_n = variables["electrolyte potential in negative electrode"]
    phie_p = variables["electrolyte potential in positive electrode"]
    ce_n = variables["electrolyte lithium concentration in negative electrode"]
    ce_p = variables["electrolyte lithium concentration in positive electrode"]
    ce_sp = variables["electrolyte lithium concentration in separator"]
    u_n = param.NE.U(csn_surf) .+ (T .- param.cell.T0) .* param.NE.dUdT(csn_surf)
    u_p = param.PE.U(csp_surf) .+ (T .- param.cell.T0) .* param.PE.dUdT(csp_surf)
    csn_surf_gs = sum(gs_ne.Ni .* csn_surf[element_ne[gs_ne.ele,:]], dims=2)
    csp_surf_gs = sum(gs_pe.Ni .* csp_surf[element_pe[gs_pe.ele,:]], dims=2)
    phis_n_gs = sum(gs_ne.Ni .* phis_n[element_ne[gs_ne.ele,:]], dims=2)
    phis_p_gs = sum(gs_pe.Ni .* phis_p[element_pe[gs_pe.ele,:]], dims=2)
    phie_n_gs = sum(gs_ne.Ni .* phie_n[element_ne[gs_ne.ele,:]], dims=2)
    phie_p_gs = sum(gs_pe.Ni .* phie_p[element_pe[gs_pe.ele,:]], dims=2)
    ce_n_gs = sum(gs_ne.Ni .* ce_n[element_ne[gs_ne.ele,:]], dims=2)
    ce_p_gs = sum(gs_pe.Ni .* ce_p[element_pe[gs_pe.ele,:]], dims=2)
    ce_sp_gs = sum(gs_sp.Ni .* ce_sp[element_sp[gs_sp.ele, :]], dims = 2)
    u_n_gs = param.NE.U(csn_surf_gs) + (T .- param.cell.T0) .* param.NE.dUdT(csn_surf_gs)
    u_p_gs = param.PE.U(csp_surf_gs) + (T .- param.cell.T0) .* param.PE.dUdT(csp_surf_gs)
    eta_p = phis_p - phie_p - u_p 
    eta_n = phis_n - phie_n - u_n  
    j0_n =  param.NE.k * Arrhenius(param.NE.Eac_k, T, param.cell.T0) .* (csn_surf .* abs.(1.0 .- csn_surf) .* ce_n) .^ 0.5
    j0_p =  param.PE.k * Arrhenius(param.PE.Eac_k, T, param.cell.T0) .* (csp_surf .* abs.(1.0 .- csp_surf) .* ce_p) .^ 0.5
    j_n = j0_n .* sinh.(0.5 .* eta_n ./ T) * 2.0
    j_p = j0_p .* sinh.(0.5 .* eta_p ./ T) * 2.0
    j0_n_gs =  param.NE.k * Arrhenius(param.NE.Eac_k, T, param.cell.T0) .* abs.(csn_surf_gs .* (1.0 .- csn_surf_gs) .* ce_n_gs) .^ 0.5
    j0_p_gs =  param.PE.k * Arrhenius(param.PE.Eac_k, T, param.cell.T0) .* abs.(csp_surf_gs .* (1.0 .- csp_surf_gs) .* ce_p_gs) .^ 0.5
    eta_p_gs = phis_p_gs - phie_p_gs - u_p_gs 
    eta_n_gs = phis_n_gs - phie_n_gs - u_n_gs
    j_n_gs = j0_n_gs .* sinh.(0.5 * eta_n_gs ./ T) * 2.0
    j_p_gs = j0_p_gs .* sinh.(0.5 * eta_p_gs ./ T) * 2.0
    variables["negative electrode interfacial current density"] = j_n
    variables["positive electrode interfacial current density"] = j_p
    variables["negative electrode exchange current density"] = j0_n
    variables["positive electrode exchange current density"] = j0_p
    variables["negative electrode open circuit potential"] = u_n
    variables["positive electrode open circuit potential"] = u_p
    variables["negative electrode overpotential"] = eta_n
    variables["positive electrode overpotential"] = eta_p    
    variables["negative electrode interfacial current at Gauss point"] = j_n_gs
    variables["positive electrode interfacial current at Gauss point"] = j_p_gs
    variables["negative electrode exchange current density at Gauss point"] = j0_n_gs
    variables["positive electrode exchange current density at Gauss point"] = j0_p_gs
    variables["negative electrode open circuit potential at Gauss point"] = u_n_gs
    variables["positive electrode open circuit potential at Gauss point"] = u_p_gs
    variables["negative electrode overpotential at Gauss point"] = eta_n_gs
    variables["positive electrode overpotential at Gauss point"] = eta_p_gs
    variables["electrolyte lithium concentration at negative electrode Gauss point"] = ce_n_gs
    variables["electrolyte lithium concentration at positive electrode Gauss point"] = ce_p_gs
    variables["negative particle surface lithium concentration at Gauss point"] = csn_surf_gs
    variables["positive particle surface lithium concentration at Gauss point"] = csp_surf_gs
    variables["electrolyte lithium concentration at separator Gauss point"] = ce_sp_gs
    variables["time"] = t
    variables["temperature"] = T
    variables["cell voltage"] = phis_p[end] - phis_n[1]
    variables["cell current"] = current_A / case.param_dim.cell.I1C
    return variables
end
