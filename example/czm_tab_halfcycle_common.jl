# Shared setup and output for the charge and discharge half-cycle examples.
include(joinpath(@__DIR__, "czm_tab_study_n20.jl"))
include(joinpath(@__DIR__, "czm_tab_discharge_csv.jl"))
using SHA

function scale_tab_interfaces!(param, interface_scale)
    for interface in (param.PCC, param.NCC)
        interface.σ_max *= interface_scale
        interface.τ_max *= interface_scale
        interface.K_n *= interface_scale
        interface.K_t *= interface_scale
        interface.G_c *= interface_scale
        interface.G_c_t *= interface_scale
        interface.δ_0 = interface.σ_max / interface.K_n
        interface.δ_0_t = interface.τ_max / interface.K_t
        interface.δ_c = 2.0 * interface.G_c / interface.σ_max
        interface.δ_c_t = 2.0 * interface.G_c_t / interface.τ_max
    end
end

function build_tab_halfcycle_case(id, layout, param, seed, outdir;
        n_theta, phase_times, initial_soc, dt_range, mixing_heat, contact_resistance=true,
        parameter_set="Jellyroll_pyecn")
    if hasproperty(layout, :arc_fractions)
        width = TAB_COUNT_WIDTH / length(layout.arc_fractions)
        positive_angles = tab_count_welds(layout.arc_fractions, seed.theta, param, width).anchors
    else
        width = layout.split_width ? 4e-3 / length(layout.pos_pi) : 4e-3
        span = last(seed.theta) - first(seed.theta)
        positive_angles = [first(seed.theta) + (angle / 42) * span for angle in layout.pos_pi]
    end
    area = length(positive_angles) * width * L_BASE
    h_tab = param.cell.h * param.cell.cooling_surface / area
    tc = TabCase(id, "极耳研究", length(positive_angles), width, L_BASE, :t50, nothing, layout.name)
    return build_tab_case(tc, positive_angles, h_tab, outdir, seed;
        n_theta, n_cycles=1, iter_method="gp_basic", tau_seconds="5",
        cell_type=parameter_set, mixing_heat, pcc_interface=nothing, ncc_interface=nothing,
        param_dim=deepcopy(param),
        negative_angles=Float64[], contact_resistance, foil_collection=true,
        foil_negative_return=:equipotential,
        phase_times, dt_cycle=dt_range, initial_soc)
end

function write_result_csv(case::JuBat.Case, theta::AbstractVector, casedir::AbstractString)
    p = case.param_dim
    mesh = case.mesh["thermal2D"]
    groups, negative_groups = JuBat.jellyroll_tab_node_groups(mesh, case.param, theta)
    isempty(negative_groups) || error("本算例不应产生负极耳冷却节点")
    node_ids = reduce(vcat, groups)
    all(group -> !isempty(group), groups) ||
        error("至少一个极耳焊窗没有冷却节点")
    allunique(node_ids) || error("正负极耳焊窗的冷却节点重叠")
    weights = JuBat.nodal_arc_weights(mesh, node_ids)
    weights ./= sum(weights)
    pitch = p.cell.layer / (2π)
    hA = p.tab.h * p.tab.area
    open(joinpath(casedir, "tab_windows.csv"), "w") do windows_io
        open(joinpath(casedir, "tab_nodes.csv"), "w") do nodes_io
            println(windows_io, "polarity,tab,anchor_over_pi,window_start_over_pi,window_end_over_pi,start_s_over_L,end_s_over_L,width_m,length_m,cooling_nodes,hA_W_K")
            println(nodes_io, "polarity,tab,node,hA_W_K")
            offset = 0
            welds = JuBat.foil_tab_windows(theta, p.tab.theta_pos, p.cell.Rin, pitch, p.tab.width, "positive")
            total_length = JuBat.spiral_arc_length(p.cell.Rin, pitch, first(theta), last(theta))
            for (ear, nodes) in enumerate(groups)
                left, right = welds[ear]
                left_fraction = JuBat.spiral_arc_length(p.cell.Rin, pitch, first(theta), left) / total_length
                right_fraction = JuBat.spiral_arc_length(p.cell.Rin, pitch, first(theta), right) / total_length
                ear_weights = @view weights[offset+1:offset+length(nodes)]
                println(windows_io, join(("positive", ear, p.tab.theta_pos[ear] / π, left / π, right / π,
                    left_fraction, right_fraction, p.tab.width, p.tab.length, length(nodes),
                    sum(ear_weights) * hA), ','))
                for (node, weight) in zip(nodes, ear_weights)
                    println(nodes_io, join(("positive", ear, node, weight * hA), ','))
                end
                offset += length(nodes)
            end
        end
    end
end

function write_tab_case_source_records(outdir, param, parameter_set, entry_script)
    open(joinpath(outdir, "interface_parameters.csv"), "w") do io
        println(io, "interface,sigma_max_Pa,tau_max_Pa,K_n_Pa_m,K_t_Pa_m,G_c_J_m2,G_c_t_J_m2,rho_contact_ohm_m2")
        for (name, interface) in (("PE_PCC", param.PCC), ("NE_NCC", param.NCC))
            println(io, join((name, interface.σ_max, interface.τ_max, interface.K_n, interface.K_t,
                interface.G_c, interface.G_c_t, interface.rho_contact), ','))
        end
    end
    root = dirname(@__DIR__)
    open(joinpath(outdir, "source_identity.txt"), "w") do io
        println(io, "Julia ", VERSION)
        example_paths = ("example/$(basename(entry_script))", "example/$(basename(@__FILE__))",
            "example/czm_tab_discharge_csv.jl", "example/czm_tab_study_n20.jl",
            "example/czm_cycling_n20.jl", "example/cycling_csv_time.jl", "example/tab_count_layouts.jl")
        for path in (example_paths..., "src/JuBat.jl", "src/Solve.jl", "src/MechanicalCSV.jl", "src/CzmPostProcess.jl",
                "src/parameters/$(parameter_set).jl",
                "src/Option.jl", "src/SetCase.jl", "src/CallModel.jl",
                "src/Jellyrollmodel.jl", "src/Parallelsolution.jl", "src/ThermalDistributed.jl",
                "src/CouplingState.jl", "src/CzmSolveBasic.jl")
            println(io, bytes2hex(open(sha256, joinpath(root, path))), " ", path)
        end
    end
end
