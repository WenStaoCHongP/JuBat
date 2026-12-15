function PostProcessing(case::Case, variables::Dict{String, Union{Array{Float64},Float64}}, v::Int64)
    result = Dict()
    multi_spme = case.opt.model == "SPMe" && case.opt.per_element_spme && case.opt.thermalmodel == "distributed2D"
    result["time [s]"]= variables["time"][1:v] * case.param.scale.t0
    result["cell voltage [V]"]= variables["cell voltage"][1:v] * case.param.scale.phi
    result["cell voltage valid"] = if multi_spme
        vec(variables["thermal2D terminal voltage valid"][1, 1:v]) .== 1.0
    else
        trues(v)
    end
    result["cell current [A]"]= variables["cell current"][1:v] * case.param_dim.cell.I1C
    result["temperature [K]"] = variables["temperature"][1:v] * case.param_dim.scale.T_ref
    if !multi_spme || case.opt.mechanicalmodel == "full"
        result["negative particle center radial stress[Pa]"] = variables["negative particle center radial stress"][:,1:v] * case.param.scale.E_n
        result["positive particle center radial stress[Pa]"] = variables["positive particle center radial stress"][:,1:v] * case.param.scale.E_p
        result["negative particle surface tangential stress[Pa]"] = variables["negative particle surface tangential stress"][:,1:v] * case.param.scale.E_n
        result["positive particle surface tangential stress[Pa]"] = variables["positive particle surface tangential stress"][:,1:v] * case.param.scale.E_p
        result["negative particle surface displacement[m]"] = variables["negative particle surface displacement"][:,1:v] * case.param.scale.r0
        result["positive particle surface displacement[m]"] = variables["positive particle surface displacement"][:,1:v] * case.param.scale.r0
    end
    if case.opt.model == "SPM"
        result["negative particle lithium concentration [mol/m^3]"] = variables["negative particle lithium concentration"][:,1:v] * case.param.scale.cn_max
        result["positive particle lithium concentration [mol/m^3]"] = variables["positive particle lithium concentration"][:,1:v] * case.param.scale.cp_max
        result["negative particle surface lithium concentration [mol/m^3]"] = variables["negative particle surface lithium concentration"][1:v] * case.param.scale.cn_max
        result["positive particle surface lithium concentration [mol/m^3]"] = variables["positive particle surface lithium concentration"][1:v] * case.param.scale.cp_max
    elseif multi_spme
        ne = size(case.mesh["thermal2D"].element, 1)
        # 历史行按单元连续存储，公开场量显式恢复内部自由度与单元两个维度。
        for (key, ndof, scale) in (
            ("negative particle lithium concentration", case.mesh["negative particle"].nlen, case.param.scale.cn_max),
            ("positive particle lithium concentration", case.mesh["positive particle"].nlen, case.param.scale.cp_max),
            ("electrolyte lithium concentration", case.mesh["electrolyte"].nlen, case.param.scale.ce),
        )
            result[key * " [mol/m^3]"] = reshape(variables[key][:, 1:v], ndof, ne, v) .* scale
        end
        for (electrode, c_scale) in (("negative", case.param.scale.cn_max), ("positive", case.param.scale.cp_max))
            key = electrode * " particle surface lithium concentration"
            result[key * " [mol/m^3]"] = variables[key][:, 1:v] * c_scale
            for quantity in ("exchange current density", "interfacial current density")
                key = electrode * " electrode " * quantity
                result[key * " [A/m^2]"] = variables[key][:, 1:v] * case.param.scale.j
            end
            for quantity in ("overpotential", "open circuit potential")
                key = electrode * " electrode " * quantity
                result[key * " [V]"] = variables[key][:, 1:v] * case.param.scale.phi
            end
        end
    elseif case.opt.model == "SPMe"
        result["negative particle lithium concentration [mol/m^3]"] = variables["negative particle lithium concentration"][:,1:v] * case.param.scale.cn_max
        result["positive particle lithium concentration [mol/m^3]"] = variables["positive particle lithium concentration"][:,1:v] * case.param.scale.cp_max
        result["negative particle surface lithium concentration [mol/m^3]"] = variables["negative particle surface lithium concentration"][1:v] * case.param.scale.cn_max
        result["positive particle surface lithium concentration [mol/m^3]"] = variables["positive particle surface lithium concentration"][1:v] * case.param.scale.cp_max
        result["negative electrode exchange current density [A/m^2]"] = variables["negative electrode exchange current density"][1:v] * case.param.scale.j
        result["positive electrode exchange current density [A/m^2]"] = variables["positive electrode exchange current density"][1:v] * case.param.scale.j
        result["negative electrode overpotential [V]"]= variables["negative electrode overpotential"][1:v] * case.param.scale.phi
        result["positive electrode overpotential [V]"]= variables["positive electrode overpotential"][1:v] * case.param.scale.phi
        result["electrolyte lithium concentration [mol/m^3]"] = variables["electrolyte lithium concentration"][:,1:v] * case.param.scale.ce
    elseif case.opt.model == "P2D" || case.opt.model == "sP2D"
        result["negative particle lithium concentration [mol/m^3]"] = variables["negative particle lithium concentration"][:,1:v] * case.param.scale.cn_max
        result["positive particle lithium concentration [mol/m^3]"] = variables["positive particle lithium concentration"][:,1:v] * case.param.scale.cp_max
        result["negative particle surface lithium concentration [mol/m^3]"] = variables["negative particle surface lithium concentration"][:,1:v] * case.param.scale.cn_max
        result["positive particle surface lithium concentration [mol/m^3]"] = variables["positive particle surface lithium concentration"][:,1:v] * case.param.scale.cp_max
        result["negative electrode exchange current density [A/m^2]"] = variables["negative electrode exchange current density"][:,1:v] * case.param.scale.j
        result["positive electrode exchange current density [A/m^2]"] = variables["positive electrode exchange current density"][:,1:v] * case.param.scale.j
        result["negative electrode overpotential [V]"]= variables["negative electrode overpotential"][:,1:v] * case.param.scale.phi
        result["positive electrode overpotential [V]"]= variables["positive electrode overpotential"][:,1:v] * case.param.scale.phi
        result["electrolyte lithium concentration [mol/m^3]"] = variables["electrolyte lithium concentration"][:,1:v] * case.param.scale.ce
        result["negative electrode potential [V]"] = variables["negative electrode potential"][:,1:v] * case.param.scale.phi
        result["positive electrode potential [V]"] = variables["positive electrode potential"][:,1:v] * case.param.scale.phi
        result["electrolyte potential in negative electrode [V]"] = variables["electrolyte potential in negative electrode"][:,1:v] * case.param.scale.phi
        result["electrolyte potential in positive electrode [V]"] = variables["electrolyte potential in positive electrode"][:,1:v] * case.param.scale.phi
        result["electrolyte potential [V]"] = variables["electrolyte potential"][:,1:v] * case.param.scale.phi
        result["negative electrode open circuit potential [V]"] = variables["negative electrode open circuit potential"] * case.param.scale.phi
        result["positive electrode open circuit potential [V]"] = variables["positive electrode open circuit potential"] * case.param.scale.phi
        result["negative electrode interfacial current density [A/m^2]"]  = variables["negative electrode interfacial current density"] * case.param.scale.j
        result["positive electrode interfacial current density [A/m^2]"]  = variables["positive electrode interfacial current density"] * case.param.scale.j
    end

    if case.opt.thermalmodel == "lumped"
        power=vec(variables["thermal lumped internal heat"][1,1:v])*case.param.scale.P_ref
        result["thermal lumped internal heat [W]"]=power
        result["thermal lumped internal heat [W/m^3]"]=power/case.param_dim.cell.volume
    elseif case.opt.thermalmodel == "distributed2D"
        # ── 热源物理单位还原 ──
        result["thermal2D Q_rxn_NE [W/m3]"] = variables["thermal2D q_rxn_ne"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_rev_NE [W/m3]"] = variables["thermal2D q_rev_ne"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_ohm_s_NE [W/m3]"] = variables["thermal2D q_ohm_s_ne"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_ohm_e_NE [W/m3]"] = variables["thermal2D q_ohm_e_ne"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_ohm_e_SP [W/m3]"] = variables["thermal2D q_ohm_e_sp"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_rxn_PE [W/m3]"] = variables["thermal2D q_rxn_pe"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_rev_PE [W/m3]"] = variables["thermal2D q_rev_pe"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_ohm_s_PE [W/m3]"] = variables["thermal2D q_ohm_s_pe"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_ohm_e_PE [W/m3]"] = variables["thermal2D q_ohm_e_pe"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_PCC [W/m3]"] = variables["thermal2D q_pcc"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_NCC [W/m3]"] = variables["thermal2D q_ncc"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_collector [W/m3]"] = variables["thermal2D q_collector"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_contact [W/m3]"] = variables["thermal2D q_contact"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_conc_EL [W/m3]"] = variables["thermal2D q_conc_el"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_mix_NE [W/m3]"] = variables["thermal2D q_mix_ne"][:, 1:v] * case.param.scale.q
        result["thermal2D Q_mix_PE [W/m3]"] = variables["thermal2D q_mix_pe"][:, 1:v] * case.param.scale.q

        # ── 温度还原 ──
        result["thermal2D temperature at nodes [K]"] = variables["thermal2D temperature at nodes"][:, 1:v] * case.param_dim.scale.T_ref

        # ── 单元温度（从节点平均计算）──
        mesh_th = case.mesh["thermal2D"]
        ne = size(mesh_th.element, 1)
        n_t = v
        T_ref = case.param_dim.scale.T_ref
        T_elem_hist = zeros(Float64, ne, n_t)
        for ti in 1:n_t
            T_nodes_t = variables["thermal2D temperature at nodes"][:, ti]
            T_elem_hist[:, ti] = ElementNodalMean(mesh_th, T_nodes_t)
        end
        result["thermal2D temperature [K]"] = T_elem_hist .* T_ref

        # ── 热源场与总热源 ──
        result["heat_source_fields"] = variables["heat_source_fields"][:, 1:v]
        total_heat = variables["total heat source"][1, 1:v]
        if case.opt.foil_collection_enabled
            q_foil = variables["thermal2D q_foil_collection"][:, 1:v]
            result["thermal2D Q_foil_collection [W/m3]"] = q_foil * case.param.scale.q
            result["heat_source_fields"] .+= q_foil
            areas = case.mesh["thermal2D element area"]
            total_heat .+= transpose(q_foil) * areas
        end
        result["total heat source [W]"] = total_heat * (case.param.scale.P_ref*case.param_dim.cell.width/case.param.scale.L)

        # ── 单元级变量（无量纲直传）──
        for key in ["thermal2D eta_n_e", "thermal2D eta_p_e", "thermal2D dUdT_n_e", "thermal2D dUdT_p_e"]
            result[key] = variables[key][:, 1:v]
        end

        if case.opt.per_element_spme
            for key in ("thermal2D element normalized full-material current",
                    "thermal2D element theta_n_vol", "thermal2D element theta_p_vol",
                    "thermal2D element soc_n", "thermal2D element soc_p",
                    "thermal2D element theta_n_nodeavg", "thermal2D element theta_p_nodeavg")
                result[key] = variables[key][:, 1:v]
            end
            result["thermal2D element zero-current voltage [V]"] =
                variables["thermal2D element zero-current voltage"][:, 1:v] * case.param.scale.phi
            result["thermal2D branch material fraction"] = variables["thermal2D branch material fraction"][:, 1:v]
            result["thermal2D element branch current [A]"] =
                variables["thermal2D element branch current"][:, 1:v] * case.param.scale.I_typ
            result["thermal2D electrochemical voltage [V]"] =
                variables["thermal2D electrochemical voltage"][:, 1:v] * case.param.scale.phi
            result["thermal2D collector voltage drop [V]"] =
                variables["thermal2D collector voltage drop"][:, 1:v] * case.param.scale.phi
            result["thermal2D positive collector power [W]"] =
                variables["thermal2D positive collector power"][:, 1:v] * case.param.scale.P_ref
            result["thermal2D negative collector power [W]"] =
                variables["thermal2D negative collector power"][:, 1:v] * case.param.scale.P_ref
            result["thermal2D collector power [W]"] =
                variables["thermal2D collector power"][:, 1:v] * case.param.scale.P_ref
            result["thermal2D contact voltage drop [V]"] =
                variables["thermal2D contact voltage drop"][:, 1:v] * case.param.scale.phi
            result["thermal2D contact power [W]"] =
                variables["thermal2D contact power"][:, 1:v] * case.param.scale.P_ref
            result["thermal2D transferred charge [C]"] =
                variables["thermal2D transferred charge"][:, 1:v] * (case.param.scale.I_typ * case.param.scale.t0)
            result["thermal2D collector dissipated energy [J]"] =
                variables["thermal2D collector dissipated energy"][:, 1:v] * (case.param.scale.P_ref * case.param.scale.t0)
            result["thermal2D contact dissipated energy [J]"] =
                variables["thermal2D contact dissipated energy"][:, 1:v] * (case.param.scale.P_ref * case.param.scale.t0)
            result["thermal2D branch terminal voltage [V]"] =
                variables["thermal2D branch terminal voltage"][:, 1:v] * case.param.scale.phi
            for key in ("contact voltage drop valid", "branch terminal voltage valid", "electronic connected mask")
                result["thermal2D " * key] = variables["thermal2D " * key][:, 1:v]
            end
            for key in ("electrical contact enabled", "terminal voltage valid")
                result["thermal2D " * key] = vec(variables["thermal2D " * key][1, 1:v])
            end
            result["thermal2D diagnostic zero-current voltage [V]"] =
                vec(variables["thermal2D diagnostic zero-current voltage"][1, 1:v]) * case.param.scale.phi
            if case.opt.czm.contact_resistance_enabled
                for key in ("positive contact damage used", "negative contact damage used")
                    result["thermal2D " * key] = variables["thermal2D " * key][:, 1:v]
                end
                result["thermal2D contact conductance [S]"] = variables["thermal2D contact conductance"][:, 1:v] / case.param.scale.R_cell
            end
        end

        # ── 电子连接活动集与分流求解信息 ──
        result["thermal2D active_mask"] = variables["thermal2D active_mask"][:, 1:v]
        result["thermal2D n_active_elements"] = vec(variables["thermal2D n_active_elements"][1, 1:v])
        result["thermal2D Vsolve status"] = vec(variables["thermal2D Vsolve status"][1, 1:v])
        result["thermal2D Vsolve iters"] = vec(variables["thermal2D Vsolve iters"][1, 1:v])
        result["thermal2D Vsolve converged"] = vec(variables["thermal2D Vsolve converged"][1, 1:v])
    end
    if case.opt.czm.enabled == true
        result["collapse_approx"] = "phi_perfect_bond"
        if case.opt.czm.winding_prestress
            result["winding prestress"] = vec(variables["winding prestress"][1, 1:v])
        end
        result["czm D_max"] = vec(variables["czm D_max"][1, 1:v])
        result["czm D_mean"] = vec(variables["czm D_mean"][1, 1:v])
        # δ_max_n 存储于分离空间（scale.δ_czm 归一，重设计 v2；修正原误用 scale.L）
        result["czm δ_max_n [m]"] = vec(variables["czm δ_max_n"][1, 1:v]) * case.param.scale.δ_czm
        result["czm δ_max_eff [m]"] = vec(variables["czm δ_max_eff"][1, 1:v]) * case.param.scale.δ_czm
        result["czm δ_mean_n [m]"] = vec(variables["czm δ_mean_n"][1, 1:v]) * case.param.scale.δ_czm
        result["czm n_fractured"] = vec(variables["czm n_fractured"][1, 1:v])
        result["czm damage [0-1]"] = variables["czm damage"][:, 1:v]
        result["czm displacement x [m]"] = variables["czm displacement x"][:, 1:v] * case.param.scale.L
        result["czm displacement y [m]"] = variables["czm displacement y"][:, 1:v] * case.param.scale.L
        # 牵引力以 scale.σ_czm 归一（重设计 v2；修正原误用颗粒化学压尺度 E_n/E_p）
        result["czm traction normal [Pa]"] = variables["czm traction normal"][:, 1:v] * case.param.scale.σ_czm
        result["czm traction tangent [Pa]"] = variables["czm traction tangent"][:, 1:v] * case.param.scale.σ_czm
        # 分离位移以 scale.δ_czm 归一（重设计 v2；修正原误用 scale.r0 颗粒半径尺度）
        result["czm separation normal [m]"] = variables["czm separation normal"][:, 1:v] * case.param.scale.δ_czm
        result["czm separation tangent [m]"] = variables["czm separation tangent"][:, 1:v] * case.param.scale.δ_czm
        result["czm separation effective [m]"] = variables["czm separation effective"][:, 1:v] * case.param.scale.δ_czm
    end
    if uses_bonded_mechanics(case)
        result["displacement x [m]"] = variables["displacement x"][:, 1:v] * case.param.scale.L
        result["displacement y [m]"] = variables["displacement y"][:, 1:v] * case.param.scale.L
    end
    if has_macro_stress_output(case)
        result["diffusion stress xx [Pa]"] = variables["diffusion stress xx"][:, 1:v] * case.param.scale.σ_czm
        result["diffusion stress yy [Pa]"] = variables["diffusion stress yy"][:, 1:v] * case.param.scale.σ_czm
        result["diffusion stress xy [Pa]"] = variables["diffusion stress xy"][:, 1:v] * case.param.scale.σ_czm
        result["diffusion stress vonMises [Pa]"] = variables["diffusion stress vonMises"][:, 1:v] * case.param.scale.σ_czm
        if case.opt.czm.enabled && case.opt.czm.j2_plasticity
            result["diffusion stress max vonMises [Pa]"] =
                variables["diffusion stress max vonMises"][:, 1:v] * case.param.scale.σ_czm
            result["equivalent plastic strain max [-]"] =
                variables["equivalent plastic strain max"][:, 1:v]
        end
    end
    return result
end

function PostProcessing(case::Case, variables, v, timing_totals, timing_call_count)
    solve_result = PostProcessing(case, variables, v)
    # 汇总耗时统计（用于识别主要瓶颈）
    timing_total = timing_totals["spme"] + timing_totals["branch"] + timing_totals["thermal"] + timing_totals["czm"]

    stages = (("spme", "SPMe solve", "SPMe solve"),
        ("branch", "branch solver", "Branch solver"),
        ("thermal", "thermal distributed", "Thermal distributed"),
        ("czm", "CZM model", "CZM model"))
    for (key, label, _) in stages
        solve_result["timing $label total [s]"] = timing_totals[key]
    end
    for (key, label, _) in stages
        solve_result["timing $label avg [ms]"] = 1000.0 * timing_totals[key] / timing_call_count
    end
    solve_result["timing CallModel calls"] = Float64(timing_call_count)
    for (key, label, _) in stages
        solve_result["timing $label ratio [%]"] = timing_total > 0 ? 100.0 * timing_totals[key] / timing_total : 0.0
    end

    if case.opt.debug_coupling
        println("\n[Solve-Timing] CallModel 阶段累计耗时（用于优化定位）")
        println("  calls = $(timing_call_count)")
        for (key, label, caption) in stages
            @printf("  %-21s: %.3f s (%.2f%%), avg %.3f ms/call\n", caption,
                timing_totals[key], solve_result["timing $label ratio [%]"], solve_result["timing $label avg [ms]"])
        end
    end
    return solve_result
end
