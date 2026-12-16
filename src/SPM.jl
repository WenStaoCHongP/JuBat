function SPM(case::Case, yt::Array{Float64}, t::Float64; jacobi::String,
        charge_current_A::Union{Nothing,Real}=nothing, hold_voltage_V::Union{Nothing,Real}=nothing)
    variables = SPM_variables(case, yt, t; charge_current_A, hold_voltage_V)
    if case.opt.mechanicalmodel == "full"
        hold_voltage_V === nothing && Mechanical(case, variables)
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
    if jacobi == "constant" && case.opt.mechanicalmodel != "full" &&
        haskey(case.mesh, "particle diffusion matrices")
        M_np, K_np, M_pp, K_pp = case.mesh["particle diffusion matrices"]
    else
        param = case.param
        mesh_np = case.mesh["negative particle"]
        mesh_pp = case.mesh["positive particle"]
        M_np, K_np = ElectrodeDiffusion(param.NE, mesh_np, mesh_np.nlen, csn_gs, theta_Mn)
        M_pp, K_pp = ElectrodeDiffusion(param.PE, mesh_pp, mesh_pp.nlen, csp_gs, theta_Mp)  
        M_np .*= param.scale.ts_n / param.scale.t0
        M_pp .*= param.scale.ts_p / param.scale.t0
    end
    K = blockdiag(K_np, K_pp)
    M = blockdiag(M_np, M_pp)
    F = SPM_BC(case, variables)
    return M, K, F, variables
end


function SPM_BC(case::Case, variables::Dict{String, Union{Array{Float64},Float64}})
    param = case.param
    j_n = variables["negative electrode interfacial current density"]
    j_p = variables["positive electrode interfacial current density"] 

    flux_np = zeros(Float64, case.mesh["negative particle"].nlen)
    flux_np[end] = - j_n * param.NE.rs^2

    flux_pp = zeros(Float64, case.mesh["positive particle"].nlen)
    flux_pp[end] = - j_p * param.PE.rs^2

    F = [flux_np; flux_pp]
    return F
end

function SPM_variables(case::Case, yt::Array{Float64}, t::Float64;
        charge_current_A=nothing, hold_voltage_V=nothing)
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
    csn_surf = variables["negative particle surface lithium concentration"]
    csp_surf = variables["positive particle surface lithium concentration"]
    u_n = param.NE.U(csn_surf) .+ (T .- param.cell.T0) * param.NE.dUdT(csn_surf)
    u_p = param.PE.U(csp_surf) .+ (T .- param.cell.T0) * param.PE.dUdT(csp_surf)
    j0_n =  param.NE.k * Arrhenius(param.NE.Eac_k, T, param.cell.T0) * sqrt.(csn_surf .* param.EL.ce0 .* abs.(1.0 .- csn_surf))
    j0_p =  param.PE.k * Arrhenius(param.PE.Eac_k, T, param.cell.T0) * sqrt.(csp_surf .* param.EL.ce0 .* abs.(1.0 .- csp_surf))
    variables["temperature"] = T
    shift_n, shift_p = if hold_voltage_V !== nothing && case.opt.mechanicalmodel == "full"
        single_particle_stress!(case, variables)
    else
        0.0, 0.0
    end
    function voltage_terms(I_app)
        j_n = I_app / param.NE.as / param.NE.thickness
        j_p = -I_app / param.PE.as / param.PE.thickness
        eta_n = 2 * T .* asinh.(j_n / 2.0 ./ j0_n)
        eta_p = 2 * T .* asinh.(j_p / 2.0 ./ j0_p)
        voltage = u_p - u_n + eta_p - eta_n
        if hold_voltage_V !== nothing && case.opt.mechanicalmodel == "full"
            return (; voltage=(voltage - shift_p + shift_n)[1], j_n, j_p,
                eta_n=eta_n - shift_n, eta_p=eta_p - shift_p)
        end
        return (; voltage=voltage[1], j_n, j_p, eta_n, eta_p)
    end
    if hold_voltage_V === nothing
        current_A = charge_current_A === nothing ? case.opt.Current(t * param.scale.t0) : charge_current_A
        terms = voltage_terms(current_A / param.scale.I_typ)
        current_1C = current_A / case.param_dim.cell.I1C
    else
        n_scale = 2 * param.NE.as * param.NE.thickness * only(j0_n)
        p_scale = 2 * param.PE.as * param.PE.thickness * only(j0_p)
        all(x -> isfinite(x) && x > 0.0, (n_scale, p_scale, T)) ||
            throw(DomainError((n_scale, p_scale, T), "invalid SPM inverse Butler–Volmer coefficients"))
        # Each reaction term alone can supply the requested voltage departure.
        bound(residual) = min(n_scale, p_scale) * sinh(residual / (2 * T))
        I_app, terms = particle_current_at_voltage(voltage_terms, hold_voltage_V / param.scale.phi, bound)
        current_1C = I_app * (param.scale.I_typ / case.param_dim.cell.I1C)
    end
    variables["cell voltage"] = terms.voltage
    variables["negative electrode exchange current density"] = j0_n
    variables["positive electrode exchange current density"] = j0_p
    variables["negative electrode interfacial current density"] = terms.j_n
    variables["positive electrode interfacial current density"] = terms.j_p
    variables["negative electrode overpotential"] = terms.eta_n
    variables["positive electrode overpotential"] = terms.eta_p
    variables["negative electrode open circuit potential"] = u_n
    variables["positive electrode open circuit potential"] = u_p
    variables["time"] = t
    variables["cell current"] = current_1C
    return variables
end

function particle_current_at_voltage(voltage_terms, target, current_bound)
    function evaluate(I_app)
        terms = voltage_terms(I_app)
        residual = terms.voltage - target
        isfinite(residual) || error("non-finite CV voltage residual at normalized current $I_app")
        return residual, terms
    end

    at_zero, terms = evaluate(0.0)
    abs(at_zero) <= 1e-8 && return (0.0, terms)
    bound = current_bound(at_zero)
    isfinite(bound) || error("unrepresentable CV current bracket")
    at_bound, terms = evaluate(bound)
    abs(at_bound) <= 1e-8 && return (bound, terms)
    return bisect_charge_current(evaluate, at_zero, bound, at_bound)
end

function bisect_charge_current(evaluate, at_zero, bound, at_bound)
    signbit(at_zero) != signbit(at_bound) || error("CV current is not bracketed")
    lo, hi = minmax(0.0, bound)
    for _ in 1:64
        current = lo + (hi - lo) / 2
        residual, result = evaluate(current)
        abs(residual) <= 1e-8 && return (current, result)
        if residual > 0.0
            lo = current
        else
            hi = current
        end
    end
    error("CV current root did not converge")
end
