# Each field table is keyed by step. The scalar history is flushed last and acts
# as the list of complete steps if the writer itself is interrupted.
function write_result_csv(run, case::JuBat.Case, directory::AbstractString; charge=false)
    thermal = case.mesh["thermal2D"]
    czm = case.mesh["czm"]
    submesh = czm.czm_submesh
    scale = case.param.scale
    ne, pe = case.param_dim.NE, case.param_dim.PE
    for (name, header, rows) in (
        ("soc_mapping", "electrode,theta_at_SOC_0,theta_at_SOC_1",
            (("negative", ne.theta_0, ne.theta_100), ("positive", pe.theta_0, pe.theta_100))),
        ("thermal_nodes", "node,x_m,y_m",
            ((i, x * scale.L, y * scale.L) for (i, (x, y)) in enumerate(eachrow(thermal.node)))),
        ("thermal_elements", "element,n1,n2,n3,n4",
            ((i, conn...) for (i, conn) in enumerate(eachrow(thermal.element)))),
        ("mechanical_nodes", "node,x_m,y_m",
            ((i, x * scale.L, y * scale.L) for (i, (x, y)) in enumerate(eachrow(czm.node)))),
        ("bulk_elements", "element,thermal_element,turn,material,n1,n2,n3,n4",
            ((i, submesh.thermal_elem_map[i], submesh.winding_turn[i],
              submesh.material_type[i], conn...) for (i, conn) in enumerate(eachrow(czm.bulk_element)))),
        ("cohesive_elements", "element,interface,inner_bulk,outer_bulk,bottom_n1,bottom_n2,top_n1,top_n2,length_m",
            ((i, e.interface_type, e.host_inner_elem, e.host_outer_elem, e.nodes_bottom...,
              e.nodes_top..., e.length * scale.L) for (i, e) in enumerate(czm.cohesive_elements))))
        open(joinpath(directory, name * ".csv"), "w") do io
            println(io, header)
            write_result_csv(io, rows)
        end
    end
    history_name = charge ? "charge_history" : "discharge_history"
    capacity_name = charge ? "charge_Ah" : "capacity_Ah"
    surface_columns = charge ? ",theta_n_surface_min,theta_n_surface_max,theta_p_surface_min,theta_p_surface_max" : ""
    headers = (
        history=(history_name, "step,time_s,dt_s,current_A,voltage_V,$capacity_name,T_mean_K,T_std_K,T_node_max_K,hotspot_node,foil_heat_W,tab_heat_W,tab_cooling_W,mechanics_initialized,D_max,D_max_GP,D_visc_GP_max,damaged_PCC_elements,damaged_NCC_elements,fractured_elements,branch_current_min_A,branch_current_max_A,SOC_n_min,SOC_n_max,SOC_p_min,SOC_p_max,bulk_max_von_Mises_Pa$surface_columns"),
        temperature=("temperature", "step,time_s,node,T_K"),
        elements=("electrochemistry", "step,time_s,thermal_element,T_mean_K,branch_current_A,negative_reference_current_A,theta_n_surface,theta_p_surface,theta_n_volume_mean,theta_p_volume_mean,SOC_n,SOC_p,foil_heat_W_m3,mix_heat_n_W_m3,mix_heat_p_W_m3,contact_heat_W_m3"),
        tabs=("tab_heat_current", "step,time_s,polarity,tab,weld_current_A,joule_heat_W,cooling_W"),
        bulk=("bulk_stress", "step,time_s,element,sigma_xx_Pa,sigma_yy_Pa,sigma_xy_Pa,von_Mises_Pa"),
        displacement=("displacement", "step,time_s,node,ux_m,uy_m"),
        damage=("cohesive_damage", "step,time_s,element,D,D_visc,fractured"),
        gp=("cohesive_gp_history", "step,time_s,element,gp,D,D_visc,fractured,separation_n_m,separation_t_m,traction_n_Pa,traction_t_Pa"),
    )
    streams = map(_ -> IOBuffer(), headers)
    files = IOStream[]
    try
        for (name, header) in headers
            io = open(joinpath(directory, name * ".csv"), "w")
            push!(files, io)
            println(io, header)
        end
        gp_nodes = thermal.element[thermal.gs.ele, :]
        weights = thermal.gs.weight .* thermal.gs.detJ
        areas = case.mesh["thermal2D element area"]
        volumes = areas .* (scale.L^2 * case.param_dim.cell.width)
        workspace = JuBat.CZMWorkspace(czm, case.param)
        pcc = findall(e -> e.interface_type === :PE_PCC, czm.cohesive_elements)
        ncc = findall(e -> e.interface_type === :NE_NCC, czm.cohesive_elements)
        laws = [JuBat.BilinearCohesiveLaw(JuBat.collector_params(case.param, e.interface_type),
            case.opt.czm.model) for e in czm.cohesive_elements]
        seed = case.mesh["thermal2D seed theta"]
        groups_pos, groups_neg = JuBat.jellyroll_tab_node_groups(thermal, case.param, seed)
        tab_nodes = unique(vcat(groups_pos..., groups_neg...))
        arc_weights = JuBat.nodal_arc_weights(thermal, tab_nodes)
        ptab = case.param_dim.tab
        hA = ptab.h * ptab.area
        hA_at_node = Dict(zip(tab_nodes, hA .* arc_weights ./ sum(arc_weights)))
        count_nodes = sum(length.(groups_pos)) + sum(length.(groups_neg))
        count_nodes == length(tab_nodes) || error("overlapping thermal weld nodes")
        equipotential_return = case.opt.foil_collection_negative_return === :equipotential
        group_cooling(groups, temperatures) =
            [sum(n -> hA_at_node[n] * (temperatures[n] - case.param_dim.cell.T_amb), g) for g in groups]
        step = 0
        previous_t = 0.0
        amp_hours = 0.0
        function observe(active_case, state, assembly; initial=false)
            active_case === case || error("CSV observer received a different case")
            t = state.t_global
            dt = initial ? 0.0 : t - previous_t
            initial || dt > 0 || error("CSV observer received a non-increasing time")
            current = assembly["cell current"] * case.param_dim.cell.I1C
            amp_hours += (charge ? -current : current) * dt / 3600
            temperatures = vec(assembly["thermal2D temperature at nodes"]) .* scale.T_ref
            gauss_T = vec(sum(thermal.gs.Ni .* temperatures[gp_nodes]; dims=2))
            mean_T = sum(weights .* gauss_T) / sum(weights)
            std_T = sqrt(sum(weights .* abs2.(gauss_T .- mean_T)) / sum(weights))
            max_T, hotspot = findmax(temperatures)
            element_T = zeros(length(areas))
            for q in eachindex(weights)
                element_T[thermal.gs.ele[q]] += weights[q] * gauss_T[q]
            end
            element_T ./= areas
            branch = vec(assembly["thermal2D element branch current"]) .* scale.I_typ
            isapprox(sum(branch), current; atol=1e-7, rtol=1e-7) || error("branch currents do not close")
            chemical_block = case.index["SPMe chemical block length"]
            surface_n = case.index["negative particle surface lithium concentration"]
            surface_p = case.index["positive particle surface lithium concentration"]
            theta_n = @view state.y[surface_n:chemical_block:(length(areas)-1)*chemical_block+surface_n]
            theta_p = @view state.y[surface_p:chemical_block:(length(areas)-1)*chemical_block+surface_p]
            avg_n = assembly["thermal2D element soc_n"]
            avg_p = assembly["thermal2D element soc_p"]
            # Invert the same electrode-specific calibration used for the initial state.
            soc_n = (avg_n .- ne.theta_0) ./ (ne.theta_100 - ne.theta_0)
            soc_p = (avg_p .- pe.theta_0) ./ (pe.theta_100 - pe.theta_0)
            foil = vec(assembly["thermal2D q_foil_collection"]) .* scale.q
            mix_n = vec(assembly["thermal2D q_mix_ne"]) .* scale.q
            mix_p = vec(assembly["thermal2D q_mix_pe"]) .* scale.q
            contact = vec(assembly["thermal2D q_contact"]) .* scale.q
            all(isfinite, foil) && all(isfinite, temperatures) || error("invalid thermal output")
            write_result_csv(streams.temperature, ((step, t, i, T) for (i, T) in enumerate(temperatures)))
            write_result_csv(streams.elements, ((step, t, i, element_T[i], branch[i],
                equipotential_return ? -branch[i] : missing, theta_n[i], theta_p[i],
                avg_n[i], avg_p[i], soc_n[i], soc_p[i], foil[i], mix_n[i], mix_p[i], contact[i]) for i in eachindex(areas)))
            tab_heat = 0.0
            tab_cooling = 0.0
            for (polarity, conductivity, expected_sign, groups) in
                (("positive", ptab.sig_pos, 1, groups_pos), ("negative", ptab.sig_neg, -1, groups_neg))
                weld = assembly["thermal2D " * polarity * " tab currents"] .* scale.I_typ
                length(weld) == length(groups) || error("weld and thermal group counts differ")
                isempty(groups) && continue
                isapprox(sum(weld), expected_sign * current; atol=1e-7, rtol=1e-7) ||
                    error("weld current does not close on the $polarity foil")
                resistance = ptab.length / (conductivity * ptab.width * ptab.thickness)
                power = resistance .* abs2.(weld)
                cooling = group_cooling(groups, temperatures)
                tab_heat += sum(power)
                tab_cooling += sum(cooling)
                write_result_csv(streams.tabs, ((step, t, polarity, i, weld[i], power[i], cooling[i]) for i in eachindex(weld)))
            end
            mech = state.mech
            states = mech.damage_states
            write_result_csv(streams.damage, ((step, t, i, d.D, d.D_visc, d.fractured) for (i, d) in enumerate(states)))
            D_gp_max = D_visc_gp_max = max_vm = missing
            if mech.mechanics_initialized
                stress = JuBat.compute_macro_stress(czm, case.param, mech; plasticity=case.opt.czm.j2_plasticity)
                σ = scale.σ_czm
                max_vm = maximum(stress.vonMises) * σ
                write_result_csv(streams.bulk, ((step, t, i, stress.xx[i]*σ, stress.yy[i]*σ,
                    stress.xy[i]*σ, stress.vonMises[i]*σ) for i in eachindex(stress.xx)))
                u = mech.u_prev
                write_result_csv(streams.displacement,
                    ((step, t, i, u[2i-1]*scale.L, u[2i]*scale.L) for i in axes(czm.node, 1)))
                gaps = JuBat.cohesive_gp_separations(czm, u, case.param; czm_workspace=workspace)
                D_gp_max = maximum(d -> d.D, mech.gp_damage_states)
                D_visc_gp_max = maximum(d -> d.D_visc, mech.gp_damage_states)
                frozen = JuBat.CohesiveStepData(0.0, false)
                for g in axes(mech.gp_damage_states, 2), i in axes(mech.gp_damage_states, 1)
                    d = mech.gp_damage_states[i, g]
                    dn, dtan = gaps.separation_n[i, g], gaps.separation_t[i, g]
                    traction, _, _ = JuBat.cohesive_response(laws[i], (dn, dtan), d, frozen)
                    write_result_csv(streams.gp, ((step, t, i, g, d.D, d.D_visc, d.fractured,
                        dn * scale.δ_czm, dtan * scale.δ_czm, traction[1] * σ, traction[2] * σ),))
                end
            end
            surface = charge ? (extrema(theta_n)..., extrema(theta_p)...) : ()
            write_result_csv(streams.history, ((step, t, dt, current, assembly["cell voltage"] * scale.phi,
                amp_hours, mean_T, std_T, max_T, hotspot, sum(foil .* volumes), tab_heat, tab_cooling,
                mech.mechanics_initialized, maximum(d -> d.D, states), D_gp_max, D_visc_gp_max,
                count(i -> states[i].D > 0, pcc), count(i -> states[i].D > 0, ncc),
                count(d -> d.fractured, states), extrema(branch)..., extrema(soc_n)..., extrema(soc_p)..., max_vm, surface...),))
            for i in vcat(2:length(files), 1)
                write(files[i], take!(streams[i]))
                flush(files[i])
            end
            step += 1
            previous_t = t
            return nothing
        end
        return run(observe)
    finally
        foreach(close, files)
    end
end

function write_result_csv(io::IO, rows)
    for row in rows
        join(io, (ismissing(x) ? "" : x for x in row), ',')
        println(io)
    end
end
