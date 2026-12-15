# Fixed-state voltage regression for the current Jellyroll material model.
using Test, LinearAlgebra, Statistics, TOML
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))

const VOLTAGE_REGRESSION_METRICS = normpath(joinpath(@__DIR__, "..", "output",
    "test_review_p1_voltage_consistency", "regression_metrics.toml"))

onevalue(x::Number) = Float64(x)
onevalue(x::AbstractArray) = Float64(only(x))

function voltage_example_case()
    p = JuBat.ChooseCell("Jellyroll")
    p.NE.cs0, p.PE.cs0 = JuBat.compute_cs0_from_soc(p, 0.65)
    p.cell.v_l = 2.5; p.cell.v_h = 4.2
    o = JuBat.Option()
    o.model = "SPMe"; o.Nn = 10; o.Ns = 5; o.Np = 10
    o.Nrn = 10; o.Nrp = 10; o.gsorder = 2; o.dimension = 1
    o.mechanicalmodel = "full"; o.dtType = "auto"; o.jacobi = "update"
    o.solveType = "Crank-Nicolson"; o.thermal_enabled = true
    o.thermalmodel = "distributed2D"; o.thermal_dim = "2D"
    o.cool_method = "tab"; o.czm.enabled = false; o.per_element_spme = true
    o.Current = _ -> 5.0
    c = JuBat.SetCase(p, o)
    seed = JuBat.jellyroll_collector_seed_mesh(c.param; nθ=40, gsorder=2)
    JuBat.setup_thermal2D_mesh(c, seed)
end

function gradient_state(c, initial)
    y = copy(initial)
    ne = size(c.mesh["thermal2D"].element, 1)
    nchem = c.index["SPMe chemical block length"]
    electrolyte = c.index["electrolyte lithium concentration"]
    ξ = vec(c.mesh["electrolyte"].node)
    ξ = (ξ .- first(ξ)) ./ (last(ξ) - first(ξ))
    for e in 1:ne
        offset = (e - 1) * nchem
        y[offset .+ electrolyte] .= c.param.EL.ce0 .* (1.08 .- 0.16 .* ξ)
        for (electrode, amplitude) in (("negative", 4e-4), ("positive", -3e-4))
            particle = c.index["$electrode particle lithium concentration"]
            r = vec(c.mesh["$electrode particle"].node)
            y[offset .+ particle] .+= amplitude .* (1 .- (r ./ last(r)).^2)
        end
    end
    # Prescribe a warm, nonuniform thermal field without advancing chemistry.
    x = c.mesh["thermal2D"].node[:, 1]
    warming_K = 3.0 .+ 4.0 .* (x .- minimum(x)) ./ (maximum(x) - minimum(x))
    y[ne*nchem+1:end] .+= warming_K ./ c.param.scale.T_ref
    return y
end

function instant_voltage_check(c, y, label)
    mesh = c.mesh["thermal2D"]
    ne = size(mesh.element, 1)
    local_y = [JuBat.extract_element_state(y, e, c) for e in 1:ne]
    temperatures = JuBat.get_thermal_dofs(y, c)
    te = [mean(temperatures[mesh.element[e, :]]) for e in 1:ne]
    areas = c.mesh["thermal2D element area"]
    total = c.opt.Current(0.0) / c.param.scale.I_typ
    vars, currents, V_cell = JuBat.solve_branch_currents(c, JuBat.StandardVariables(c, 1),
        0.0, total, areas, te, nothing; yt_chem=local_y,
        electrical=JuBat.electrical_resistance_data(c, nothing))
    V_branch_terminal = zeros(ne)
    V_zero_current = zeros(ne)
    delta = zeros(ne)
    derivative = zeros(ne)
    stress_types = Set{String}()
    for e in 1:ne
        _, _, _, element_variables = JuBat.SPMe(c, local_y[e], 0.0; e,
            I_e=currents[e], T_e=te[e], jacobi="update",
            workspace=JuBat.create_element_workspace(c))
        V_branch_terminal[e] = element_variables["cell voltage"] -
            vars["thermal2D collector voltage drop"][e] - vars["thermal2D contact voltage drop"][e]
        coeff = JuBat.compute_element_coefficients(c, local_y[e], te[e])
        derivative[e] = JuBat.branch_dVdI(coeff, currents[e])
        _, _, _, zero_current_variables = JuBat.SPMe(c, local_y[e], 0.0; e,
            I_e=0.0, T_e=te[e], jacobi="update",
            workspace=JuBat.create_element_workspace(c))
        V_zero_current[e] = zero_current_variables["cell voltage"]
        if c.opt.mechanicalmodel == "full"
            stress_theta_n_surf = element_variables["negative particle surface tangential stress"]
            stress_theta_p_surf = element_variables["positive particle surface tangential stress"]
            push!(stress_types, string(typeof(stress_theta_n_surf)))
            push!(stress_types, string(typeof(stress_theta_p_surf)))
            delta[e] = (2/3) * (onevalue(stress_theta_n_surf)*c.param.NE.Omega -
                onevalue(stress_theta_p_surf)*c.param.PE.Omega)
        end
    end
    active = vars["thermal2D active_mask"] .== 1.0
    area_fraction = areas ./ sum(areas)
    branch_current_A = vars["thermal2D element branch current"] .* c.param.scale.I_typ
    expected_branch_current_A = area_fraction .* currents .* c.param.scale.I_typ
    metrics = Dict{String,Any}(
        "mode" => c.opt.mechanicalmodel,
        "active_elements" => count(active),
        "max_local_residual" => maximum(abs.(V_branch_terminal[active] .- V_cell)),
        "current_residual" => dot(area_fraction, currents) - total,
        "max_branch_current_error_A" => maximum(abs.(branch_current_A .- expected_branch_current_A)),
        "total_branch_current_A" => sum(branch_current_A),
        "max_zero_current_C1_error" => maximum(abs.(V_zero_current .- vars["thermal2D element zero-current voltage"])),
        "stress_delta_range" => maximum(delta) - minimum(delta),
        "first_stress_delta" => first(delta),
        "other_stress_delta_max" => maximum(@view delta[2:end]),
        "max_dVdI" => maximum(derivative),
        "max_stress_delta" => maximum(abs, delta),
        "stress_types" => sort!(collect(stress_types)),
        "current_density_range" => maximum(currents) - minimum(currents),
        "max_series_drop" => maximum(abs, vars["thermal2D collector voltage drop"] .+
            vars["thermal2D contact voltage drop"]),
        "status" => vars["thermal2D Vsolve status"],
        "converged" => vars["thermal2D Vsolve converged"],
        "iterations" => vars["thermal2D Vsolve iters"], "Vc" => V_cell)
    println("VOLTAGE_SCENARIO ", label, " ", metrics)
    return (; metrics, currents, vc=V_cell, state=first(local_y), temperature=first(te))
end

# Integrate the cell's linear finite-element field with the prescribed two-point
# quadrature, using element endpoints directly and returning a thickness average.
function layer_average(f, mesh, values)
    length_scale = last(mesh.node) - first(mesh.node)
    left_weight = (1 - inv(sqrt(3))) / 2
    right_weight = 1 - left_weight
    return sum(axes(mesh.element, 1)) do e
        l, r = mesh.element[e, :]
        width = mesh.node[r] - mesh.node[l]
        width / (2 * length_scale) * (
            f(right_weight*values[l] + left_weight*values[r]) +
            f(left_weight*values[l] + right_weight*values[r]))
    end
end

function dimensional_surface_stress(electrode, mesh, θ)
    # Exact shell integrals for the piecewise-linear radial stoichiometry.
    ρ = vec(mesh.node) ./ last(mesh.node)
    θ_volume = 3 * sum(axes(mesh.element, 1)) do e
        l, r = mesh.element[e, :]
        a, b = ρ[l], ρ[r]
        shell = (b^3 - a^3) / 3
        slope = (θ[r] - θ[l]) / (b - a)
        θ[l]*shell + slope*((b^4 - a^4)/4 - a*shell)
    end
    return electrode.Omega * electrode.E * electrode.cs_max *
        (θ_volume - last(θ)) / (3 * (1 - electrode.nu))
end

function dimensional_electrode(c, state, label, electrode, current_density, T_K)
    p = c.param_dim
    θ = state[c.index["$label particle lithium concentration"]]
    mesh = c.mesh["$label electrode"]
    ce = state[c.index["electrolyte lithium concentration in $label electrode"]] .* p.EL.ce0
    θ_surf = last(θ)
    # The kinetic reference belongs to the Jellyroll material. Scale.T_ref
    # belongs to the units conversion and is deliberately absent here.
    k_T = electrode.k * exp(electrode.Eac_k / p.scale.R * (inv(p.cell.T0) - inv(T_K)))
    j0 = k_T * electrode.cs_max * sqrt(θ_surf * (1 - θ_surf)) * layer_average(sqrt, mesh, ce)
    a_s = 3 * (1 - electrode.eps - electrode.eps_fi) / electrode.rs
    eta = 2 * p.scale.R * T_K / p.scale.F * asinh(current_density / (2 * a_s * electrode.thickness * j0))
    U = electrode.U(θ_surf) + (T_K - p.cell.T0) * electrode.dUdT(θ_surf)
    σ_surf = dimensional_surface_stress(electrode, c.mesh["$label particle"], θ)
    return (; eta, U, j0, σ_surf)
end

function dimensional_voltage(c, state, T_K, full_material_current_A)
    p = c.param_dim
    i_A_m2 = full_material_current_A / p.cell.area
    negative = dimensional_electrode(c, state, "negative", p.NE, i_A_m2, T_K)
    positive = dimensional_electrode(c, state, "positive", p.PE, -i_A_m2, T_K)
    regions = ("negative electrode", "separator", "positive electrode")
    layers = (p.NE, p.SP, p.PE)
    meshes = map(region -> c.mesh[region], regions)
    ce = map(region -> state[c.index["electrolyte lithium concentration in $region"]] .* p.EL.ce0, regions)
    κ = map((m, x, layer) -> layer_average(v -> p.EL.kappa(v, T_K), m, x) *
        layer.eps^layer.brugg, meshes, ce, layers)
    ce_n = layer_average(identity, meshes[1], ce[1])
    ce_p = layer_average(identity, meshes[3], ce[3])
    concentration = 2*p.scale.R*T_K/p.scale.F * (1 - p.EL.tplus(p.EL.ce0,T_K)) * (ce_p-ce_n)/p.EL.ce0
    # Jellyroll coating conductivity is specified as effective in S/m.
    coating_n = -i_A_m2 * p.NE.thickness / (3 * p.NE.sig(T_K))
    coating_p = -i_A_m2 * p.PE.thickness / (3 * p.PE.sig(T_K))
    stress = (2/3) * (negative.σ_surf*p.NE.Omega - positive.σ_surf*p.PE.Omega) / p.scale.F
    terms = (ocp_p=positive.U, negative_ocp_n=-negative.U,
        eta_p=positive.eta, negative_eta_n=-negative.eta,
        coating_n=coating_n, coating_p=coating_p,
        electrolyte_n=-i_A_m2*p.NE.thickness/(3*κ[1]),
        electrolyte_sp=-i_A_m2*p.SP.thickness/κ[2],
        electrolyte_p=-i_A_m2*p.PE.thickness/(3*κ[3]),
        concentration=concentration, particle_stress=stress)
    return (; terms, j0_n=negative.j0, j0_p=positive.j0)
end

function check_dimensional_voltage(c, scenario, label)
    state, temperature = scenario.state, scenario.temperature
    I_e = first(scenario.currents)
    scale = c.param.scale
    T_K = temperature * scale.T_ref
    full_material_current_A = I_e * scale.I_typ
    reference = dimensional_voltage(c, state, T_K, full_material_current_A)
    terms = reference.terms
    coeff = JuBat.compute_element_coefficients(c, state, temperature)
    base = JuBat.SPMe_variables(c, state, 0.0; I_app=I_e, T_e=temperature,
        workspace=JuBat.create_element_workspace(c))
    base_zero = JuBat.SPMe_variables(c, state, 0.0; I_app=0.0, T_e=temperature,
        workspace=JuBat.create_element_workspace(c))
    _, _, _, local_case = JuBat.SPMe(c, state, 0.0; e=1, I_e=I_e,
        T_e=temperature, jacobi="update", workspace=JuBat.create_element_workspace(c))
    ohmic = terms.coating_n + terms.coating_p + terms.electrolyte_n +
        terms.electrolyte_sp + terms.electrolyte_p
    V_without_stress = sum(terms) - terms.particle_stress
    near_voltage(a, b) = isapprox(a,b; atol=2e-12*scale.phi, rtol=0.0)
    @testset "$label dimensional voltage in V" begin
        @test near_voltage(onevalue(base["positive electrode open circuit potential"])*scale.phi,terms.ocp_p)
        @test near_voltage(-onevalue(base["negative electrode open circuit potential"])*scale.phi,terms.negative_ocp_n)
        @test base["negative electrode exchange current density"]*scale.j ≈ reference.j0_n rtol=2e-12
        @test base["positive electrode exchange current density"]*scale.j ≈ reference.j0_p rtol=2e-12
        @test near_voltage(onevalue(base["positive electrode overpotential"])*scale.phi,terms.eta_p)
        @test near_voltage(-onevalue(base["negative electrode overpotential"])*scale.phi,terms.negative_eta_n)
        @test near_voltage(base_zero["cell voltage"]*scale.phi - terms.ocp_p - terms.negative_ocp_n,terms.concentration)
        @test near_voltage(-coeff.C5*I_e*scale.phi,ohmic)
        @test near_voltage(coeff.C1*scale.phi,terms.ocp_p + terms.negative_ocp_n + terms.concentration)
        @test near_voltage(base["cell voltage"]*scale.phi - base_zero["cell voltage"]*scale.phi -
            terms.eta_p - terms.negative_eta_n,ohmic)
        @test near_voltage(JuBat.branch_voltage(coeff,I_e)*scale.phi,V_without_stress)
        @test near_voltage(base["cell voltage"]*scale.phi,V_without_stress)
        @test near_voltage((local_case["cell voltage"] - base["cell voltage"])*scale.phi,terms.particle_stress)
        @test near_voltage(local_case["cell voltage"]*scale.phi,sum(terms))
        @test abs(scenario.vc*scale.phi - sum(terms)) <= 1e-8*scale.phi
        @test all(<(0.0),(terms.coating_n,terms.coating_p,terms.electrolyte_n,
            terms.electrolyte_sp,terms.electrolyte_p,terms.eta_p,terms.negative_eta_n))
    end
    details = Dict(string(k) => v for (k,v) in pairs(terms))
    details["temperature_K"] = T_K
    details["complete_material_current_A"] = full_material_current_A
    details["independent_voltage_V"] = sum(terms)
    details["terminal_voltage_V"] = scenario.vc*scale.phi
    println("VOLTAGE_COMPONENTS_V ",label," ",details)
    return details
end

function voltage_regressions(full)
    none = deepcopy(full); none.opt.mechanicalmodel = "none"
    initial = JuBat.ModelInitialisation_MultiSPMe(full)
    heterogeneous = copy(initial)
    indices = full.index["negative particle lithium concentration"]
    radial = vec(full.mesh["negative particle"].node)
    # Keep surface concentration, electrolyte, and temperature unchanged.
    heterogeneous[indices] .+= 1e-6 .* (1 .- (radial ./ last(radial)).^2)
    gradient = gradient_state(full, initial)
    cases = (
        uniform_full=instant_voltage_check(full, initial, "uniform_full"),
        uniform_none=instant_voltage_check(none, initial, "uniform_none"),
        heterogeneous_full=instant_voltage_check(full, heterogeneous, "heterogeneous_full"),
        heterogeneous_none=instant_voltage_check(none, heterogeneous, "heterogeneous_none"),
        gradient_full=instant_voltage_check(full, gradient, "gradient_full"),
        gradient_none=instant_voltage_check(none, gradient, "gradient_none"),
    )
    mesh = full.mesh["thermal2D"]
    @testset "current Jellyroll particle stress and parallel voltage" begin
        @test size(mesh.element,1) == 841 && mesh.nlen == 882
        @test length(initial) == size(mesh.element,1)*full.index["SPMe chemical block length"] + mesh.nlen
        @test full.param.NE.brugg_s == full.param.PE.brugg_s == 0.0
        @test full.param_dim.NE.i0 === full.param_dim.PE.i0 === nothing
        @test full.param_dim.cell.T0 == 298.15
        @test full.param_dim.NE.sig(full.param_dim.cell.T0) == 215.0
        @test full.param_dim.PE.sig(full.param_dim.cell.T0) == 0.18
        @test full.param.scale.T_ref == 298.0
        @test full.opt.Current(0.0) == 5.0
        @test heterogeneous[indices[end]] == initial[indices[end]]
        @test all(x -> isfinite(x) && 0 < x < 1, heterogeneous[indices])
        for (name, result) in pairs(cases)
            @test result.metrics["max_local_residual"] <= 1e-8
            @test abs(result.metrics["current_residual"]) <= 1e-10
            current_tolerance_A = 1e-10 * full.param.scale.I_typ
            @test result.metrics["max_branch_current_error_A"] <= current_tolerance_A
            @test abs(result.metrics["total_branch_current_A"] - 5.0) <= current_tolerance_A
            @test result.metrics["max_zero_current_C1_error"] <= 2e-12
            @test result.metrics["status"] == 3.0 && result.metrics["converged"] == 1.0
            @test result.metrics["active_elements"] == size(mesh.element,1)
            @test result.metrics["max_series_drop"] == 0.0
            if endswith(string(name), "full")
                @test result.metrics["stress_types"] == ["Float64"]
            end
        end
        @test cases.uniform_full.metrics["max_stress_delta"] <= 2e-12
        @test abs(cases.uniform_full.vc - cases.uniform_none.vc) <= 2e-12
        @test all(==(1.0), cases.uniform_none.currents)
        @test cases.heterogeneous_full.metrics["stress_delta_range"] > 1e-8
        @test cases.heterogeneous_full.metrics["first_stress_delta"] >
            cases.heterogeneous_full.metrics["other_stress_delta_max"]
        @test cases.heterogeneous_full.metrics["max_dVdI"] < 0
        @test cases.heterogeneous_full.metrics["current_density_range"] > 1e-10
        @test first(cases.heterogeneous_full.currents) > maximum(@view cases.heterogeneous_full.currents[2:end])
        @test all(==(1.0), cases.heterogeneous_none.currents)
        @test cases.gradient_none.metrics["current_density_range"] > 1e-10
        @test cases.gradient_full.vc > cases.gradient_none.vc
    end
    dimensional = Dict{String,Any}()
    @testset "independent dimensional material reference" begin
        uniform = check_dimensional_voltage(full, cases.uniform_full,"uniform_full")
        warm = check_dimensional_voltage(full, cases.gradient_full,"gradient_full")
        @test uniform["complete_material_current_A"] == 5.0
        @test abs(uniform["concentration"]) <= 2e-12*full.param.scale.phi
        @test warm["concentration"] < -1e-4
        @test warm["temperature_K"] > full.param_dim.cell.T0
        @test warm["particle_stress"] > 1e-7
        dimensional["uniform_full"] = uniform
        dimensional["gradient_full"] = warm
    end
    metrics = Dict(string(k) => v.metrics for (k,v) in pairs(cases))
    metrics["dimensional_V"] = dimensional
    mkpath(dirname(VOLTAGE_REGRESSION_METRICS))
    open(VOLTAGE_REGRESSION_METRICS, "w") do io
        TOML.print(io, metrics; sorted=true)
    end
end

isempty(ARGS) || ARGS == ["regression"] || error("expected regression or no argument")
case_for_voltage_regression = voltage_example_case()
voltage_regressions(case_for_voltage_regression)
