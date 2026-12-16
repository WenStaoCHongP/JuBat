"""
    solve_thermal(case; thermal_variables, thermal_update_fn=nothing,
                  thermal_record=false, polar_mesh_data=nothing)

Advance a pure thermal case. The optional callback receives normalized time and
the supplied variables before each assembly, including the initial assembly.
The solver updates the nodal temperature in `thermal_variables` and returns
`(time, T_nodes, T_hist)`, with a 0 × 0 history when recording is disabled.
Only the polar ring model uses `polar_mesh_data`.
"""
function solve_thermal(case::Case;
    thermal_variables::Dict{String,Any},
    thermal_update_fn::Union{Function,Nothing}=nothing,
    thermal_record::Bool=false,
    polar_mesh_data=nothing,
)
    case.opt.model == "thermal" || throw(ArgumentError("solve_thermal requires case.opt.model == \"thermal\""))
    has_charge_control(case.opt) &&
        throw(ArgumentError("solve_thermal has no electrochemical charge port"))
    validate_case_separator_options(case.opt)

    t0_s = case.opt.time[1]
    end_s = case.opt.time[end]
    dt_s = case.opt.dt[1]
    t_scale = case.param.scale.t0
    dt = dt_s / t_scale
    vars = thermal_variables

    if case.opt.solveType == "Crank-Nicolson"
        theta = 0.5
    elseif case.opt.solveType == "forward"
        theta = 0.0
    elseif case.opt.solveType == "backward"
        theta = 1.0
    else
        error("Error: $(case.opt.solveType) difference scheme has not been implemented!\n")
    end

    mesh = case.mesh["thermal2D"]
    T_nodes = vars["thermal2D temperature at nodes"]
    # Build full steps in seconds before normalizing to avoid rounding an aligned end up.
    times_s = collect(t0_s:dt_s:end_s)
    has_tail = times_s[end] < end_s
    has_tail && push!(times_s, end_s)
    times_s[end] = end_s
    times = times_s ./ t_scale
    t0 = times[1]
    T_hist = if thermal_record
        zeros(Float64, mesh.nlen, length(times))
    else
        zeros(Float64, 0, 0)
    end
    thermal_record && (T_hist[:, 1] .= T_nodes)

    thermal_update_fn !== nothing && thermal_update_fn(t0, vars)
    _, KT_old, FT_old = assemble_pure_thermal(case, vars, t0, polar_mesh_data)

    for step in 1:(length(times) - 1)
        t = times[step + 1]
        step_dt = has_tail && step == length(times) - 1 ? (end_s - times_s[step]) / t_scale : dt
        thermal_update_fn !== nothing && thermal_update_fn(t, vars)
        MT_new, KT_new, FT_new = assemble_pure_thermal(case, vars, t, polar_mesh_data)

        A = MT_new - theta * step_dt * KT_new
        rhs = (MT_new + (1.0 - theta) * step_dt * KT_old) * T_nodes +
              step_dt * (theta * FT_new + (1.0 - theta) * FT_old)
        T_nodes = A \ rhs
        vars["thermal2D temperature at nodes"] = T_nodes
        thermal_record && (T_hist[:, step + 1] .= T_nodes)

        KT_old = KT_new
        FT_old = FT_new
    end

    return (time = times, T_nodes = T_nodes, T_hist = T_hist)
end

function assemble_pure_thermal(case, vars, t, polar_mesh_data)
    if case.opt.thermalmodel == "ring2D_polar"
        return ThermalPolar2D_Ring(case, vars, polar_mesh_data)
    elseif case.opt.thermalmodel == "ring2D"
        MT, KT, FT = ThermalDistributed2D_Ring(case, vars)
        KT, FT = ThermalRing2D_BC(KT, FT, case, vars["thermal2D outer_nodes"], t)
    elseif case.opt.thermalmodel == "distributed2D"
        MT, KT, FT = ThermalDistributed2D(case, vars)
        KT, FT = ThermalDistributed2D_BC(KT, FT, case, t)
    else
        throw(ArgumentError("Unsupported pure thermal model: $(case.opt.thermalmodel)"))
    end
    return MT, KT, FT
end

function ThermalLumped(case::Case, variables::Dict{String, Union{Array{Float64},Float64}})
    param = case.param
    t = variables["time"]
    T = variables["temperature"][1]
    MT = param.cell.mass * param.cell.heat_Q * ones(1,1)    
    if case.opt.model == "SPM" 
        I_app_1C = variables["cell current"]
        eta_n = variables["negative electrode overpotential"][1]
        eta_p = variables["positive electrode overpotential"][end]
        csn_surf = variables["negative particle surface lithium concentration"][1]
        csp_surf = variables["positive particle surface lithium concentration"][end]
        Q_ohm = 0
        Q_rxn = abs(I_app_1C * (eta_p - eta_n) ) # reaction heat is always positive
        Q_rev = -I_app_1C * T * (param.PE.dUdT(csp_surf) - param.NE.dUdT(csn_surf))
    elseif case.opt.model == "SPMe"
        I_app_1C = variables["cell current"]
        eta_n = variables["negative electrode overpotential"][1]
        eta_p = variables["positive electrode overpotential"][end]
        csn_surf = variables["negative particle surface lithium concentration"][1]
        csp_surf = variables["positive particle surface lithium concentration"][end]
        ce_n_gs = variables["electrolyte lithium concentration at negative electrode Gauss point"]
        ce_p_gs = variables["electrolyte lithium concentration at positive electrode Gauss point"]
        ce_sp_gs = variables["electrolyte lithium concentration at separator Gauss point"]
        mesh_ne = case.mesh["negative electrode"]
        mesh_pe = case.mesh["positive electrode"]
        mesh_sp = case.mesh["separator"]
        sig_n_eff = param.NE.sig(T) * param.NE.eps_s^param.NE.brugg_s
        sig_p_eff = param.PE.sig(T) * param.PE.eps_s^param.PE.brugg_s
        kappa_ne_gs = param.EL.kappa(ce_n_gs, T) * param.NE.eps ^ param.NE.brugg
        kappa_pe_gs = param.EL.kappa(ce_p_gs, T) * param.PE.eps ^ param.PE.brugg
        kappa_sp_gs = param.EL.kappa(ce_sp_gs, T) * param.SP.eps ^ param.SP.brugg
        kappa_ne_av = IntV(kappa_ne_gs, mesh_ne) / param.NE.thickness
        kappa_pe_av = IntV(kappa_pe_gs, mesh_pe) / param.PE.thickness
        kappa_sp_av = IntV(kappa_sp_gs, mesh_sp) / param.SP.thickness
        dphi_S = I_app_1C / 3 * (param.NE.thickness / sig_n_eff + param.PE.thickness / sig_p_eff)
        R_EL = param.NE.thickness / (3.0 * kappa_ne_av) + param.SP.thickness / kappa_sp_av + param.PE.thickness / (3.0 * kappa_pe_av)
        ce_n_av = IntV(ce_n_gs, mesh_ne) / param.NE.thickness
        ce_p_av = IntV(ce_p_gs, mesh_pe) / param.PE.thickness
        # Evaluate the transference number at the concentration used for linearization.
        tplus = param.EL.tplus(param.EL.ce0, T)
        dphi_e = 2.0 * T * (1 - tplus) * (ce_p_av - ce_n_av) / param.EL.ce0 - I_app_1C * R_EL - dphi_S
        Q_ohm = -I_app_1C * dphi_e
        Q_rxn = abs(I_app_1C * (eta_p - eta_n) ) # reaction heat is always positive
        Q_rev = -I_app_1C * T * (param.PE.dUdT(csp_surf) - param.NE.dUdT(csn_surf))
    else
        eta_n_gs = variables["negative electrode overpotential at Gauss point"]
        eta_p_gs = variables["positive electrode overpotential at Gauss point"]
        j_p_gs = variables["positive electrode interfacial current at Gauss point"]
        j_n_gs = variables["negative electrode interfacial current at Gauss point"]
        csn_surf_gs = variables["negative particle surface lithium concentration at Gauss point"]
        csp_surf_gs = variables["positive particle surface lithium concentration at Gauss point"]
        mesh_ne = case.mesh["negative electrode"]
        mesh_pe = case.mesh["positive electrode"]
        mesh_el = case.mesh["electrolyte"]
        Q_rxn = (IntV(j_p_gs * param.PE.as .* eta_p_gs, mesh_pe)  + IntV(j_n_gs .* eta_n_gs * param.NE.as, mesh_ne))
        Q_rev = (IntV(j_p_gs * param.PE.as .* param.PE.dUdT(csp_surf_gs) * T, mesh_pe) + IntV(j_n_gs * param.NE.as .* param.NE.dUdT(csn_surf_gs) * T, mesh_ne))
        phis_n = variables["negative electrode potential"]
        phis_p = variables["positive electrode potential"]
        phie = variables["electrolyte potential"]
        dphis_n_dx_gs = sum(mesh_ne.gs.dNidx .* phis_n[mesh_ne.element[mesh_ne.gs.ele,:]], dims=2)
        dphis_p_dx_gs = sum(mesh_pe.gs.dNidx .* phis_p[mesh_pe.element[mesh_pe.gs.ele,:]], dims=2)
        dphie_dx_gs = sum(mesh_el.gs.dNidx .* phie[mesh_el.element[mesh_el.gs.ele,:]], dims=2)
        sig_n_eff = param.NE.sig(T) * param.NE.eps_s^param.NE.brugg_s
        sig_p_eff = param.PE.sig(T) * param.PE.eps_s^param.PE.brugg_s
        Q_ohm_n = IntV(sig_n_eff * dphis_n_dx_gs .^ 2, mesh_ne) 
        Q_ohm_p = IntV(sig_p_eff * dphis_p_dx_gs .^ 2, mesh_pe)
        ce = variables["electrolyte lithium concentration"]
        ce_gs = sum(mesh_el.gs.Ni .* ce[mesh_el.element[mesh_el.gs.ele,:]], dims=2)
        dcedx_gs = sum(mesh_el.gs.dNidx .* ce[mesh_el.element[mesh_el.gs.ele,:]], dims=2)
        tau_ne = param.NE.eps ^ param.NE.brugg * ones(size(j_n_gs))
        tau_pe = param.PE.eps ^ param.PE.brugg * ones(size(j_p_gs))
        tau_sp = param.SP.eps ^ param.SP.brugg * ones(case.opt.Ns * mesh_el.gs.order, 1)
        tau_el = [tau_ne; tau_sp; tau_pe]
        kappa_e_eff = param.EL.kappa(ce_gs,T) .* tau_el
        tplus = param.EL.tplus(ce_gs, T)
        Q_ohm_e = IntV(kappa_e_eff .* dphie_dx_gs .^ 2 - 2 * kappa_e_eff * T .* (1 .- tplus) .* param.EL.dlnf_dlnc(ce_gs, T) ./ ce_gs .* dcedx_gs .* dphie_dx_gs, mesh_el)
        Q_ohm = Q_ohm_n + Q_ohm_p + Q_ohm_e
    end
    Q_in = Q_rxn + Q_ohm + Q_rev
    variables["thermal lumped internal heat"] = [Q_in]
    q = param.cell.h * param.cell.cooling_surface .* (T -  param.cell.T_amb)
    return MT, Q_in - q
end
