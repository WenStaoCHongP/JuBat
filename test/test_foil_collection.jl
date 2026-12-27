using Test
using LinearAlgebra: diag, dot, norm
using SparseArrays: spdiagm, spzeros
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

function foil_fixture(param; enabled, negative_angle=nothing, positive_angles=nothing, cool_method="tab",
        negative_return=:tab, nθ=20)
    p = deepcopy(param)
    if negative_angle !== nothing
        p.tab.theta_neg = [negative_angle]
    end
    if positive_angles !== nothing
        p.tab.theta_pos = positive_angles
    end
    o = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=4,
        thermalmodel="distributed2D", thermal_enabled=true, per_element_spme=true,
        foil_collection_enabled=enabled, foil_collection_negative_return=negative_return,
        mechanicalmodel="none", cool_method=cool_method)
    o.Current = _ -> 0.5
    o.time = [0.0, 0.01]
    o.dt = [0.01, 0.01]
    o.dtType = "constant"
    c = JuBat.SetCase(p, o)
    seed = JuBat.jellyroll_collector_seed_mesh(c.param; nθ, gsorder=2)
    return JuBat.setup_thermal2D_mesh(c, seed), seed
end

@testset "Uniform injection and full-edge collection" begin
    L, H, conductivity, I = 3.0, 2.0, 4.0, 6.0
    ns = 12
    # J_z(z) grows linearly towards the weld, giving an integral of J_z² of 1/3.
    exact = I^2 * H / (3 * conductivity * L)
    errors = Float64[]
    for nz in (4, 8, 16)
        sheet = JuBat.build_foil_sheet(fill(L / ns, ns), collect(1:ns),
            collect(1:ns+1), H, nz, conductivity, true)
        power = JuBat.foil_sheet_power(sheet, fill(I / ns, ns))
        @test sum(power.along_s) ≤ 1e-20 * exact
        push!(errors, abs(sum(power.along_z) - exact))
    end
    @test errors[3] < errors[2] < errors[1]
    @test errors[3] < 0.002 * exact
    println("Full-edge strip relative power errors (nz = 4, 8, 16): ", errors ./ exact)
end

@testset "Narrow weld produces sheet gradients and conserves electrical power" begin
    ns, nz = 12, 8
    branch = fill(0.5, ns)
    for leading in (true, false)
        sheet = JuBat.build_foil_sheet(fill(0.25, ns), collect(1:ns), [6, 7],
            2.0, nz, 4.0, leading)
        signed_current = leading ? branch : -branch
        solution = JuBat.foil_sheet_potential(sheet, signed_current)
        power = JuBat.foil_sheet_power(sheet, signed_current)
        weld_z = leading ? nz + 1 : 1
        opposite_z = leading ? 1 : nz + 1
        @test iszero(solution.potential[6:7, weld_z])
        @test all(!iszero, solution.potential[6:7, opposite_z])
        @test !iszero(solution.potential[5, weld_z])
        @test sum(solution.injection) ≈ sum(signed_current)
        @test sum(power.along_s) > 0
        @test sum(power.along_z) > 0
        @test dot(solution.potential, solution.injection) ≈ sum(power.along_s) + sum(power.along_z)
    end
end

# Integrate the elementwise source directly with the mesh's Q4 shape functions.
function reference_foil_load(c, q)
    mesh = c.mesh["thermal2D"]
    gs = mesh.gs
    load = zeros(mesh.nlen)
    for (e, nodes) in enumerate(eachrow(mesh.element))
        gp = findall(==(e), gs.ele)
        wJ = gs.weight[gp] .* gs.detJ[gp]
        load[nodes] .+= q[e] .* vec(sum(gs.Ni[gp, :] .* wJ; dims=1))
    end
    return load
end

# Compute the weld reactions by integrating grad(N)⋅grad(V) on the boundary row.
function reference_weld_currents(sheet, branch, leading)
    potential, injection = JuBat.foil_sheet_potential(sheet, branch)
    ns, nz_nodes = size(potential)
    edge = leading ? nz_nodes : 1
    j = leading ? nz_nodes - 1 : 1
    edge_corners = leading ? (3:4) : (1:2)
    reaction = copy(injection[:, edge])
    dz = sheet.dz
    gauss_points = ((1 - inv(sqrt(3))) / 2, (1 + inv(sqrt(3))) / 2)
    for (i, ds) in enumerate(sheet.s_lengths)
        V = vec(potential[i:i+1, j:j+1])
        for u in gauss_points, v in gauss_points
            grad_s = [-(1-v), 1-v, -v, v] / ds
            grad_z = [-(1-u), -u, 1-u, u] / dz
            local_flux = (sheet.conductivity * ds * dz / 4) .*
                (grad_s .* dot(grad_s, V) .+ grad_z .* dot(grad_z, V))
            reaction[i:i+1] .-= local_flux[edge_corners]
        end
    end
    grounded = sort(mod1.(sheet.grounded, ns))
    splits = vcat(0, findall(>(1), diff(grounded)), length(grounded))
    return [sum(reaction[grounded[lo+1:hi]]) for (lo, hi) in zip(splits[1:end-1], splits[2:end])]
end

param = JuBat.ChooseCell("Jellyroll")

@testset "Actual nθ=20 seed and legacy tab configuration" begin
    legacy, _ = foil_fixture(param; enabled=false)
    @test !haskey(legacy.mesh, "thermal2D foil sheets")
    y_legacy = JuBat.ModelInitialisation_MultiSPMe(legacy)
    _, _, F_legacy, _, _ = JuBat.CallModel(legacy, y_legacy, 0.0; jacobi="update")
    @test all(isfinite, F_legacy)
    for enabled in (false, true)
        @test_throws r"negative tab 1 anchor .* is outside the seed chain" foil_fixture(param;
            enabled, negative_angle=44π)
    end
    @test_throws r"positive tab 1 anchor .* is outside the seed chain" foil_fixture(param;
        enabled=false, positive_angles=[-2π])
end

@testset "Physical tab windows on the inner and outer nθ=12 chains" begin
    p = deepcopy(param)
    empty!(p.tab.theta_pos)
    empty!(p.tab.theta_neg)
    p.tab.width = 0.0
    _, reference = foil_fixture(p; enabled=false, nθ=12)
    @test isempty(reference.pos_tab_nodes) && isempty(reference.neg_tab_nodes)
    theta = reference.theta
    midpoint = (first(theta) + last(theta)) / 2
    b = p.cell.layer / (2π)
    # Set the width to exactly span the first positive chain segment in metres.
    p.tab.width = JuBat.spiral_arc_length(p.cell.Rin, b, theta[1], theta[2])
    p.tab.theta_pos = [first(theta), midpoint]
    p.tab.theta_neg = [first(theta), midpoint, 42π]
    c, seed = foil_fixture(p; enabled=true, nθ=12)
    @test 42π == nextfloat(last(seed.theta))
    mesh = c.mesh["thermal2D"]
    pos, neg = JuBat.jellyroll_tab_node_groups(mesh, c.param, seed.theta)
    mid_node = searchsortedfirst(seed.theta, midpoint)
    inner, outer = seed.merge_map[seed.inner_nodes], seed.merge_map[seed.outer_nodes]
    @test pos == [sort(inner[1:2]), [inner[mid_node]]]
    @test neg == [[outer[1]], [outer[mid_node]], [outer[end]]]

    for (anchors, radius, name) in ((p.tab.theta_pos, p.cell.Rin, "positive"),
            (p.tab.theta_neg, p.cell.Rin + p.cell.layer, "negative"))
        windows = JuBat.foil_tab_windows(theta, anchors, radius, b, p.tab.width, name)
        lo, hi = windows[2]
        @test JuBat.spiral_arc_length(radius, b, lo, midpoint) ≈ p.tab.width / 2
        @test JuBat.spiral_arc_length(radius, b, midpoint, hi) ≈ p.tab.width / 2
    end

    p.tab.width = 1.01 * JuBat.spiral_arc_length(p.cell.Rin, b, first(theta), last(theta))
    @test_throws r"positive tab 1 window extends outside the seed chain" foil_fixture(p; enabled=false, nθ=12)
end

@testset "Insulated gap between two narrow welds in one seed segment" begin
    narrow = deepcopy(param)
    narrow.tab.width = 1e-5
    # Both welds and the gap lie strictly inside the same nθ=20 seed segment.
    c, seed = foil_fixture(narrow; enabled=true, negative_angle=42π, positive_angles=[15π + 0.03, 15π + 0.06])
    sheet = c.mesh["thermal2D foil sheets"].positive
    grounded = sheet.grounded
    @test length(grounded) == 4
    @test grounded[2] + 1 < grounded[3]
    n_elements = size(c.mesh["thermal2D"].element, 1)
    v = JuBat.foil_sheet_potential(sheet, fill(1 / n_elements, n_elements)).potential
    @test any(!iszero, v[grounded[2]+1:grounded[3]-1])
    @test vec(sum(sheet.tab_heat_weights; dims=1)) ≈ [1.0, 1.0]
    k = searchsortedlast(seed.theta, c.param.tab.theta_pos[1])
    support = sort(seed.merge_map[seed.inner_nodes[k:k+1]])
    @test findall(!iszero, sheet.tab_heat_weights[:, 1]) == support
    @test findall(!iszero, sheet.tab_heat_weights[:, 2]) == support
    @test sheet.tab_heat_weights[:, 1] != sheet.tab_heat_weights[:, 2]

    overlapping = [15π + 0.03, 15π + 0.03]
    @test_throws ArgumentError foil_fixture(narrow; enabled=true, negative_angle=42π,
        positive_angles=overlapping)
    c_surface, _ = foil_fixture(narrow; enabled=true, negative_angle=42π,
        positive_angles=overlapping, cool_method="surface")
    variables = Dict{String,Any}("heat_source_fields" => zeros(n_elements),
        "thermal2D element branch current" => fill(1 / n_elements, n_elements))
    @test all(isfinite, JuBat.ThermalDistributed2D(c_surface, variables)[3])
    c_surface.opt.cool_method = "tab"
    @test_throws ArgumentError JuBat.ThermalDistributed2D(c_surface, variables)
end

@testset "MultiSPMe foil heat through tab boundary to global F" begin
    c, seed = foil_fixture(param; enabled=true, negative_angle=42π)

    y = JuBat.ModelInitialisation_MultiSPMe(c)
    thermal = c.index["thermal2D temperature"]
    chemical = 1:(first(thermal) - 1)
    M_on, K_on, F_on, vars_on, _ = JuBat.CallModel(c, y, 0.0; jacobi="update")
    @test JuBat.CallModel(c, y, 0.0; jacobi="update")[3] == F_on
    result_on = JuBat.Solve(c)
    c.opt.cool_method = "none"
    _, _, FT_on = JuBat.ThermalDistributed2D(c, vars_on)
    c.opt.foil_collection_enabled = false
    _, _, FT_off = JuBat.ThermalDistributed2D(c, vars_on)
    c.opt.cool_method = "tab"
    M_off, K_off, F_off, vars_off, _ = JuBat.CallModel(c, y, 0.0; jacobi="update")
    result_off = JuBat.Solve(c)

    branch = vars_off["thermal2D element branch current"]
    @test vars_on["thermal2D element branch current"] == branch
    @test vars_on["thermal2D positive tab currents"] ≈ [sum(branch)]
    @test vars_on["thermal2D negative tab currents"] ≈ [-sum(branch)]
    @test vars_on["cell voltage"] == vars_off["cell voltage"]
    @test M_on == M_off
    @test K_on == K_off
    @test F_on[chemical] == F_off[chemical]
    @test maximum(abs, F_off[thermal] - FT_off) > 0

    q = vars_on["thermal2D q_foil_collection"]
    @test length(q) == length(seed.theta) - 1
    @test all(>=(0), q)
    expected = reference_foil_load(c, q)
    @test sum(expected) > 0
    @test FT_on - FT_off ≈ expected rtol=1e-10
    sheets = c.mesh["thermal2D foil sheets"]
    pos = JuBat.foil_sheet_potential(sheets.positive, branch)
    neg = JuBat.foil_sheet_potential(sheets.negative, -branch)
    input_power = dot(pos.potential, pos.injection) + dot(neg.potential, neg.injection)
    @test c.param.cell.width * sum(FT_on - FT_off) ≈ input_power rtol=1e-10
    power_W = c.param.scale.P_ref * input_power
    pos_power = JuBat.foil_sheet_power(sheets.positive, branch)
    neg_power = JuBat.foil_sheet_power(sheets.negative, -branch)
    scale_W = c.param.scale.P_ref
    println("Jellyroll narrow welds at 0.5 A, nθ=20, nz=", c.opt.foil_collection_nz,
        ": P_s [W] = ", scale_W * (sum(pos_power.along_s) + sum(neg_power.along_s)),
        ", P_z [W] = ", scale_W * (sum(pos_power.along_z) + sum(neg_power.along_z)))
    @test result_on["thermal2D Q_foil_collection [W/m3]"][:, 1] ≈ q * c.param.scale.q
    @test result_on["heat_source_fields"][:, 1] - result_off["heat_source_fields"][:, 1] ≈ q
    @test result_on["total heat source [W]"][1] - result_off["total heat source [W]"][1] ≈ power_W rtol=1e-10

end

@testset "Each tab receives the full single-tab cooling conductance" begin
    p = deepcopy(param)
    p.tab.h = 137.0
    empty!(p.tab.theta_neg)
    for enabled in (false, true), single_tab in (false, true)
        c, seed = foil_fixture(p; enabled, nθ=80, positive_angles=single_tab ? [8π] : [8π, 30π],
            negative_angle=single_tab ? nothing : 42π, negative_return=single_tab ? :equipotential : :tab)
        mesh = c.mesh["thermal2D"]
        pos, neg = JuBat.jellyroll_tab_node_groups(mesh, c.param, seed.theta)
        groups = [pos; neg]
        @test length(pos) == (single_tab ? 1 : 2)
        @test length(neg) == (single_tab ? 0 : 1)
        @test all(g -> length(g) > 1, groups)
        @test single_tab || length(unique(length.(groups))) > 1
        ear_coeff = c.param.tab.h * c.param.cell.lambda_r * c.param.tab.area / c.param.cell.width
        expected = zeros(mesh.nlen)
        for g in groups
            # Each within-weld segment contributes half its length to each incident node.
            segment_lengths = [norm(mesh.node[g[i+1], :] - mesh.node[g[i], :]) for i in 1:length(g)-1]
            node_lengths = [segment_lengths; 0.0] + [0.0; segment_lengths]
            expected[g] .+= ear_coeff .* node_lengths ./ (2 * sum(segment_lengths))
        end
        c.opt.Current = _ -> 0.0
        K, F = JuBat.apply_cool_method(spzeros(mesh.nlen, mesh.nlen), zeros(mesh.nlen), mesh, c, 0.0)
        @test sum(-diag(K)) ≈ length(groups) * ear_coeff
        @test K ≈ spdiagm(-expected)
        @test F ≈ c.param.cell.T_amb .* expected
        @test K * fill(c.param.cell.T_amb, mesh.nlen) + F ≈ zeros(mesh.nlen) atol=1e-14
        power_scale = c.param.scale.P_ref * c.param.cell.width
        rise_K = 10.0
        uniform_T = fill(c.param.cell.T_amb + rise_K / c.param.scale.T_ref, mesh.nlen)
        cooling = -(K * uniform_T + F) * power_scale
        @test sum(cooling) ≈ length(groups) * p.tab.h * p.tab.area * rise_K
    end
end

@testset "Asymmetric tabs use signed weld currents in the thermal boundary" begin
    # Place the second anchor earlier along the foil to exercise anchor input order.
    c, seed = foil_fixture(param; enabled=true, negative_angle=42π, positive_angles=[23π, 15π])
    mesh = c.mesh["thermal2D"]
    sheets = c.mesh["thermal2D foil sheets"]
    thermal = c.index["thermal2D temperature"]
    y = JuBat.ModelInitialisation_MultiSPMe(c)
    _, K_on, F_on, vars_on, _ = JuBat.CallModel(c, y, 0.0; jacobi="update")
    surface_seed, _ = foil_fixture(param; enabled=true, negative_angle=42π,
        positive_angles=[23π, 15π], cool_method="surface")
    surface_seed.opt.cool_method = "tab"
    _, K_switched, F_switched, vars_switched, _ =
        JuBat.CallModel(surface_seed, y, 0.0; jacobi="update")
    @test K_switched == K_on
    @test F_switched == F_on
    @test vars_switched["cell voltage"] == vars_on["cell voltage"]
    branch = vars_on["thermal2D element branch current"]
    positive = reverse(reference_weld_currents(sheets.positive, branch, true))
    negative = reference_weld_currents(sheets.negative, -branch, false)
    @test vars_on["thermal2D positive tab currents"] ≈ positive rtol=1e-9
    @test vars_on["thermal2D negative tab currents"] ≈ negative rtol=1e-9
    @test sum(positive) ≈ sum(branch) rtol=1e-9
    @test sum(negative) ≈ -sum(branch) rtol=1e-9
    @test !isapprox(positive[1], positive[2]; rtol=0.01)
    for (ear, anchor) in enumerate(c.param.tab.theta_pos)
        k = argmin(abs.(seed.theta .- anchor))
        n = seed.merge_map[seed.inner_nodes[k]]
        @test sheets.positive.tab_heat_weights[n, ear] > 0
        @test iszero(sheets.positive.tab_heat_weights[n, 3-ear])
    end

    dim = c.param_dim
    power_to_load = inv(c.param.scale.P_ref * c.param.cell.width)
    tab_R = dim.tab.length ./ ([dim.tab.sig_pos, dim.tab.sig_neg] .* dim.tab.width .* dim.tab.thickness)
    current_scale = c.param.scale.I_typ
    pos_W = tab_R[1] .* (current_scale .* positive).^2
    neg_W = tab_R[2] .* (current_scale .* negative).^2
    expected_tab = power_to_load .* (sheets.positive.tab_heat_weights * pos_W +
                                     sheets.negative.tab_heat_weights * neg_W)
    legacy_tab = zeros(mesh.nlen)
    pos_groups, neg_groups = JuBat.jellyroll_tab_node_groups(mesh, c.param, seed.theta)
    for (groups, R) in zip((pos_groups, neg_groups), tab_R), group in groups
        weights = JuBat.nodal_arc_weights(mesh, group)
        legacy_tab[group] .+= (power_to_load * R * (current_scale * sum(branch) / length(groups))^2) .*
                             (weights ./ sum(weights))
    end
    c.opt.foil_collection_enabled = false
    _, K_off, F_off, vars_off, _ = JuBat.CallModel(c, y, 0.0; jacobi="update")
    @test vars_off["cell voltage"] == vars_on["cell voltage"]
    @test vars_off["thermal2D element branch current"] == branch
    @test K_off == K_on
    q = vars_on["thermal2D q_foil_collection"]
    @test F_on[thermal] - F_off[thermal] ≈ reference_foil_load(c, q) + expected_tab - legacy_tab rtol=1e-8
    println("0.5 A asymmetric welds, currents [A] = ", current_scale .* vcat(positive, negative),
        ", ear powers [W] = ", vcat(pos_W, neg_W))
    for method in ("surface", "none")
        c.opt.cool_method = method
        c.opt.foil_collection_enabled = true
        _, K_cooled_on, F_cooled_on, vars_cooled_on, _ = JuBat.CallModel(c, y, 0.0; jacobi="update")
        c.opt.foil_collection_enabled = false
        _, K_cooled_off, F_cooled_off, vars_cooled_off, _ = JuBat.CallModel(c, y, 0.0; jacobi="update")
        @test K_cooled_on == K_cooled_off
        @test vars_cooled_on["cell voltage"] == vars_cooled_off["cell voltage"]
        @test F_cooled_on[thermal] - F_cooled_off[thermal] ≈ reference_foil_load(c, q) rtol=1e-8
    end

    # Local branches can circulate at zero external current.
    c.opt.foil_collection_enabled = true
    c.opt.cool_method = "tab"
    c.opt.Current = _ -> 0.0
    circulation = zeros(length(branch))
    circulation[1], circulation[end] = 1e-3, -1e-3
    vars_on["thermal2D element branch current"] = circulation
    _, _, F_circulation = JuBat.ThermalDistributed2D(c, vars_on)
    c.opt.cool_method = "none"
    _, _, F_no_tab_heat = JuBat.ThermalDistributed2D(c, vars_on)
    circulating_ears = reverse(reference_weld_currents(sheets.positive, circulation, true))
    @test isapprox(sum(circulating_ears), 0.0; atol=1e-10)
    @test all(ear -> abs(ear) > 1e-5, circulating_ears)
    expected_circulation = power_to_load * tab_R[1] .*
        (sheets.positive.tab_heat_weights * (current_scale .* circulating_ears).^2)
    @test F_circulation - F_no_tab_heat ≈ expected_circulation rtol=1e-7
end

@testset "Equipotential negative foil returns branch current locally" begin
    p = deepcopy(param)
    p.tab.theta_neg = Float64[]
    @test_throws ArgumentError foil_fixture(p; enabled=true)
    @test_throws ArgumentError foil_fixture(p; enabled=true, negative_return=:equipotential, negative_angle=42π)
    c, _ = foil_fixture(p; enabled=true, negative_return=:equipotential, positive_angles=[23π, 15π])
    sheets = c.mesh["thermal2D foil sheets"]
    @test sheets.negative === nothing
    y = JuBat.ModelInitialisation_MultiSPMe(c)
    _, _, _, vars, _ = JuBat.CallModel(c, y, 0.0; jacobi="update")
    branch = vars["thermal2D element branch current"]
    tab_currents = vars["thermal2D positive tab currents"]
    @test isempty(vars["thermal2D negative tab currents"])
    @test length(tab_currents) == 2
    @test sum(tab_currents) ≈ 0.5 / c.param.scale.I_typ rtol=1e-9
    @test tab_currents ≈ reverse(reference_weld_currents(sheets.positive, branch, true)) rtol=1e-9
    solution = JuBat.foil_sheet_potential(sheets.positive, branch)
    q = vars["thermal2D q_foil_collection"]
    volume = c.mesh["thermal2D element area"] .* c.param.cell.width
    @test dot(q, volume) ≈ dot(solution.potential, solution.injection) rtol=1e-9

    # Changing the thermal boundary isolates the positive ears' Joule load.
    _, _, F_tab = JuBat.ThermalDistributed2D(c, vars)
    c.opt.cool_method = "none"
    _, _, F_no_tab = JuBat.ThermalDistributed2D(c, vars)
    dim = c.param_dim
    positive_R = dim.tab.length / (dim.tab.sig_pos * dim.tab.width * dim.tab.thickness)
    watts = positive_R .* (c.param.scale.I_typ .* tab_currents).^2
    expected = sheets.positive.tab_heat_weights * watts / (c.param.scale.P_ref * c.param.cell.width)
    @test F_tab - F_no_tab ≈ expected rtol=1e-8
end
