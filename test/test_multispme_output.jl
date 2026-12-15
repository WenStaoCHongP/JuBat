using Test, LinearAlgebra, Statistics, Serialization

# Historical parent-equality gate: exact physical equality belongs to its original batch.
# The new collector/contact physics invalidates that old equality reference; do not regenerate
# it to hide differences. Independent output assertions below remain useful for the F10 driver.
# The runner supplies an immutable source snapshot for the reference run.
mode, source_root, reference_file = ARGS
mode in ("reference", "candidate", "checks") || error("expected reference, candidate or checks")
include(joinpath(source_root, "src", "JuBat.jl"))
using .JuBat

function output_case(; multi, mechanics, parameter_set="Jellyroll")
    opt = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=5,
        thermalmodel=multi ? "distributed2D" : "lumped",
        thermal_enabled=true, per_element_spme=multi, mechanicalmodel=mechanics)
    opt.Current = t -> 0.5
    opt.time = [0.0, 0.03]; opt.dt = [0.01, 0.01]; opt.dtType = "constant"
    opt.jacobi = "update"; opt.cool_method = "surface"
    opt.czm.enabled = false
    c = JuBat.SetCase(JuBat.ChooseCell(parameter_set), opt)
    if multi
        md = JuBat.jellyroll_collector_seed_mesh(c.param; nθ=8, gsorder=2)
        c = JuBat.setup_thermal2D_mesh(c, md)
    end
    return c
end

function heterogeneous_state(c, shift)
    y = JuBat.ModelInitialisation_MultiSPMe(c)
    ne = size(c.mesh["thermal2D"].element, 1)
    nc = c.index["SPMe chemical block length"]
    for e in 1:ne
        for key in ("negative particle lithium concentration", "positive particle lithium concentration", "electrolyte lithium concentration")
            ids = c.index[key]
            for (i, local_id) in enumerate(ids)
                y[(e-1)*nc+local_id] *= 1 + 0.002 * (e/ne + i/length(ids) + shift)
            end
        end
    end
    ids = c.index["thermal2D temperature"]
    y[ids] .+= 0.002 .* (collect(1:length(ids)) ./ length(ids) .+ shift)
    return y
end

function scientific_result(result)
    Dict(k => v for (k,v) in result if !startswith(k, "timing ") || k == "timing CallModel calls")
end

const ELECTRODE_STATE_KEYS = (
    "thermal2D element theta_n_vol", "thermal2D element theta_p_vol",
    "thermal2D element soc_n", "thermal2D element soc_p",
    "thermal2D element theta_n_nodeavg", "thermal2D element theta_p_nodeavg")
const RETIRED_ELECTRODE_STATE_KEYS = (
    "thermal2D element soc_n_vol", "thermal2D element soc_p_vol",
    "thermal2D element soc_n_nodeavg", "thermal2D element soc_p_nodeavg")
const GLOBAL_KEYS = ("cell voltage", "cell current", "temperature", "thermal2D element normalized full-material current",
    "thermal2D element branch current", "thermal2D electrochemical voltage", "thermal2D element zero-current voltage",
    "thermal2D temperature at nodes", "heat_source_fields", "total heat source",
    ELECTRODE_STATE_KEYS...)

function expected_particle_average(mesh, cs)
    gs = mesh.gs
    numerator, volume = 0.0, 0.0
    for g in eachindex(gs.ele)
        weight = gs.weight[g] * gs.detJ[g] * gs.x[g]^2
        value = dot(gs.Ni[g, :], cs[mesh.element[gs.ele[g], :]])
        numerator += weight * value
        volume += weight
    end
    return numerator / volume
end

function check_element_outputs(c, y, vars, hist, column)
    ne = size(c.mesh["thermal2D"].element, 1)
    temperatures = JuBat.ElementNodalMean(c.mesh["thermal2D"], JuBat.get_thermal_dofs(y,c))
    @test vars["cell current"] == c.opt.Current(0.0) / c.param_dim.cell.I1C
    @test vars["temperature"] == JuBat.thermal2D_volume_average_temperature(c.mesh["thermal2D"], JuBat.get_thermal_dofs(y,c))
    for e in 1:ne
        local_y = JuBat.extract_element_state(y,e,c)
        _,_,_,local_vars = JuBat.SPMe(c, local_y, 0.0; e=e,
            I_e=vars["thermal2D element normalized full-material current"][e], T_e=temperatures[e],
            workspace=JuBat.create_element_workspace(c))
        # Compare actual per-branch results, including full-mode stress correction.
        for (electrode, label, material) in (("negative", "n", c.param.NE), ("positive", "p", c.param.PE))
            cs = local_y[c.index[electrode * " particle lithium concentration"]]
            theta_vol = expected_particle_average(c.mesh[electrode * " particle"], cs)
            soc = (theta_vol - material.theta_0) / (material.theta_100 - material.theta_0)
            @test vars["thermal2D element theta_" * label * "_vol"][e] ≈ theta_vol rtol=32eps(Float64)
            @test vars["thermal2D element soc_" * label][e] ≈ soc atol=32eps(Float64)
            @test vars["thermal2D element theta_" * label * "_nodeavg"][e] == mean(cs)
            for suffix in ("particle surface lithium concentration", "electrode overpotential",
                           "electrode exchange current density", "electrode interfacial current density",
                           "electrode open circuit potential")
                key = electrode * " " * suffix
                @test vars[key][e] == only(local_vars[key])
                @test hist[key][e,column] == only(local_vars[key])
            end
            if c.opt.mechanicalmodel == "full"
                for suffix in ("particle center radial stress", "particle surface tangential stress", "particle surface displacement")
                    key = electrode * " " * suffix
                    @test vars[key][e] == only(local_vars[key])
                end
            end
        end
    end
    output = JuBat.PostProcessing(c,hist,column)
    for key in (ELECTRODE_STATE_KEYS..., "thermal2D element normalized full-material current")
        @test hist[key][:,column] == vec(vars[key])
        @test output[key][:,column] == vec(vars[key])
    end
    key = "thermal2D element zero-current voltage"
    @test hist[key][:,column] == vec(vars[key])
    @test output[key * " [V]"][:,column] == vec(vars[key]) .* c.param.scale.phi
    for dictionary in (vars, hist, output)
        @test all(key -> !haskey(dictionary, key), RETIRED_ELECTRODE_STATE_KEYS)
    end
    for (key, mesh_key, scale) in (
        ("negative particle lithium concentration", "negative particle", c.param.scale.cn_max),
        ("positive particle lithium concentration", "positive particle", c.param.scale.cp_max),
        ("electrolyte lithium concentration", "electrolyte", c.param.scale.ce),
    )
        profile = output[key * " [mol/m^3]"]
        @test size(profile) == (c.mesh[mesh_key].nlen, ne, column)
        for e in 1:ne
            local_y = JuBat.extract_element_state(y,e,c)
            @test profile[:,e,column] == local_y[c.index[key]] .* scale
        end
    end
    for electrode in ("negative", "positive")
        for (quantity,unit,scale) in (("overpotential"," [V]",c.param.scale.phi),
                ("open circuit potential"," [V]",c.param.scale.phi),
                ("exchange current density"," [A/m^2]",c.param.scale.j),
                ("interfacial current density"," [A/m^2]",c.param.scale.j))
            key = electrode * " electrode " * quantity
            @test size(output[key*unit]) == (ne,column)
            @test output[key*unit][:,column] == hist[key][:,column] .* scale
        end
    end
    if c.opt.mechanicalmodel == "none"
        @test !haskey(output,"negative particle center radial stress[Pa]")
    else
        @test size(output["negative particle center radial stress[Pa]"]) == (ne,column)
        @test output["negative particle center radial stress[Pa]"][:,column] == hist["negative particle center radial stress"][:,column] .* c.param.scale.E_n
    end
    return output
end

observed = Dict{String,Any}()
reference = mode == "candidate" ? deserialize(reference_file) : Dict{String,Any}()

@testset "MultiSPMe outputs and unchanged physical assembly" begin
    for mechanics in ("none", "full")
        c = output_case(; multi=true, mechanics)
        hist = JuBat.StandardVariables(c,1) # Second record exercises the real growth path.
        first_column = nothing
        for step in 1:2
            y = heterogeneous_state(c, step-1)
            M,K,F,vars,phi = JuBat.CallModel(c,y,0.0; jacobi="update",mech=nothing)
            tag = mechanics * string(step)
            observed[tag] = (M=M,K=K,F=F,phi=phi,globals=Dict(k=>vars[k] for k in GLOBAL_KEYS))
            if mode != "reference"
                mode == "candidate" && @test isequal(observed[tag],reference[tag])
                JuBat.Variable_update!(hist,vars,step;debug_coupling=true)
                output = check_element_outputs(c,y,vars,hist,step)
                if step == 1
                    _, _, _, selected, _ = JuBat.CallModel(c, y, 0.0; jacobi="update",
                        mech=nothing, collect_output=false, output_fields=(:electrochemistry,))
                    _, _, _, minimal, _ = JuBat.CallModel(c, y, 0.0; jacobi="update",
                        mech=nothing, collect_output=false)
                    for key in ELECTRODE_STATE_KEYS[1:4]
                        @test vec(selected[key]) == vec(vars[key])
                    end
                    @test all(key -> !haskey(selected, key), ELECTRODE_STATE_KEYS[5:6])
                    @test all(key -> !haskey(selected, key), RETIRED_ELECTRODE_STATE_KEYS)
                    @test all(key -> !haskey(minimal, key), ELECTRODE_STATE_KEYS)
                    first_column = copy(output["negative particle lithium concentration [mol/m^3]"][:,:,1])
                else
                    @test output["negative particle lithium concentration [mol/m^3]"][:,:,1] == first_column
                    @test output["negative particle lithium concentration [mol/m^3]"][:,:,2] != first_column
                end
            end
        end
        # Heterogeneous fields are exercised above at the real assembly boundary.
        # The coupled run starts from the case's configured initial state.
        y0 = JuBat.ModelInitialisation_MultiSPMe(c)
        result = JuBat.Solve(c;return_final_state=true)
        key = "multi_solve_" * mechanics
        stable = Dict(k=>v for (k,v) in scientific_result(result) if startswith(k,"thermal2D ") ||
            k in ("final_state","time [s]","cell current [A]","cell voltage [V]","temperature [K]","termination_reason"))
        observed[key] = stable
        observed[key*"_profile_size"] = size(result["negative particle lithium concentration [mol/m^3]"])
        if mode != "reference"
            mode == "candidate" && @test isequal(stable,reference[key])
            profile = result["negative particle lithium concentration [mol/m^3]"]
            ne = size(c.mesh["thermal2D"].element,1)
            nt = length(result["time [s]"])
            @test size(profile) == (c.mesh["negative particle"].nlen,ne,nt)
            mode == "candidate" && @test reference[key*"_profile_size"] != size(profile) # Old representative output is rejected.
            for e in 1:ne
                @test profile[:,e,1] == JuBat.extract_element_state(y0,e,c)[c.index["negative particle lithium concentration"]] .* c.param.scale.cn_max
            end
            accepted=NamedTuple[]
            function record(_case,state,_assembly;initial)
                push!(accepted,(time=state.t_global, y=copy(state.y), initial=initial))
            end
            sampled=JuBat.Solve(c;return_final_state=true,accepted_step_callback=record)
            @test first(accepted).initial && all(!row.initial for row in accepted[2:end])
            @test [row.time for row in accepted]==vec(sampled["time [s]"])
            @test sampled["time [s]"]==result["time [s]"]
            @test last(accepted).y==sampled["final_state"].y==result["final_state"].y
            sampled_profile=sampled["negative particle lithium concentration [mol/m^3]"]
            for (i,row) in enumerate(accepted), e in 1:ne
                expected=JuBat.extract_element_state(row.y,e,c)[c.index["negative particle lithium concentration"]]
                @test sampled_profile[:,e,i]==expected .* c.param.scale.cn_max
                # Each ordinary output after startup uses the preceding accepted concentration.
                if i<length(accepted)
                    @test profile[:,e,i+1]==expected .* c.param.scale.cn_max
                end
            end
        end
    end
end

if mode != "reference"
    @testset "Electrode SOC endpoints and initialization" begin
        c = output_case(; multi=true, mechanics="none", parameter_set="Jellyroll_pyecn")
        ne = size(c.mesh["thermal2D"].element, 1)
        nelem_dofs = c.index["SPMe chemical block length"]
        init_temperature = c.param.cell.T0
        cs0 = (c.param.NE.cs0, c.param.PE.cs0)
        ne_key = "negative particle lithium concentration"
        pe_key = "positive particle lithium concentration"
        el_key = "electrolyte lithium concentration"
        t_key = "thermal2D temperature"
        y0 = JuBat.ModelInitialisation_MultiSPMe(c)
        first_chem = vcat(fill(cs0[1], length(c.index[ne_key])),
                         fill(cs0[2], length(c.index[pe_key])),
                         fill(c.param.EL.ce0, length(c.index[el_key])))
        @test y0[1:(ne * nelem_dofs)] == repeat(first_chem, ne)
        @test all(==(init_temperature), y0[c.index[t_key]])
        custom_chem = copy(first_chem)
        custom_chem[1] *= 0.99
        c.opt.y0 = custom_chem
        @test JuBat.ModelInitialisation_MultiSPMe(c)[1:(ne * nelem_dofs)] == repeat(custom_chem, ne)
        c.opt.y0 = Float64[]

        targets = fill(0.65, ne)
        targets[1:3] = [0.0, 0.65, 1.0]
        y = JuBat.ModelInitialisation_MultiSPMe(c; initial_soc_distribution=targets)
        for (e, target) in enumerate(targets[1:3])
            theta_n_expected = c.param.NE.theta_0 + target * (c.param.NE.theta_100 - c.param.NE.theta_0)
            theta_p_expected = c.param.PE.theta_0 - target * (c.param.PE.theta_0 - c.param.PE.theta_100)
            local_y = JuBat.extract_element_state(y, e, c)
            @test all(==(theta_n_expected), local_y[c.index[ne_key]])
            @test all(==(theta_p_expected), local_y[c.index[pe_key]])
            @test JuBat.compute_cs0_from_soc(c.param_dim, target) ==
                (theta_n_expected * c.param_dim.NE.cs_max, theta_p_expected * c.param_dim.PE.cs_max)
        end
        @test all(==(init_temperature), y[c.index[t_key]])
        @test (c.param.NE.cs0, c.param.PE.cs0) == cs0

        targets[1:3] = [0.55, 0.65, 0.60]
        interior = JuBat.ModelInitialisation_MultiSPMe(c; initial_soc_distribution=targets)
        # The endpoint states above are checked only in y. This case uses interior states in BV.
        _, _, _, selected, _ = JuBat.CallModel(c, interior, 0.0; jacobi="update", mech=nothing,
            collect_output=false, output_fields=(:electrochemistry,))
        @test selected["thermal2D element soc_n"] ≈ targets atol=32eps(Float64)
        @test selected["thermal2D element soc_p"] ≈ targets atol=32eps(Float64)
        @test selected["thermal2D element theta_n_vol"][2] > selected["thermal2D element theta_n_vol"][1]
        @test selected["thermal2D element theta_p_vol"][2] < selected["thermal2D element theta_p_vol"][1]
        @test_throws DimensionMismatch JuBat.ModelInitialisation_MultiSPMe(c; initial_soc_distribution=targets[2:end])
        targets[1] = NaN
        @test_throws ArgumentError JuBat.ModelInitialisation_MultiSPMe(c; initial_soc_distribution=targets)
        @test_throws ArgumentError JuBat.electrode_soc_parameters(JuBat.Electrode(), :negative)
        @test_throws ArgumentError JuBat.electrode_soc_parameters(JuBat.Electrode(theta_0=NaN, theta_100=0.4), :positive)
        @test_throws ArgumentError JuBat.electrode_soc_parameters(JuBat.Electrode(theta_0=-floatmax(), theta_100=floatmax()), :negative)
    end
end

@testset "Single SPMe plus lumped thermal exact parent comparison" begin
    for mechanics in ("none", "full")
        c = output_case(;multi=false, mechanics)
        y = JuBat.ModelInitialisation(c)
        y[c.index["temperature"]] .+= 0.01
        M,K,F,vars,phi = JuBat.CallModel(c,y,0.0;jacobi="update",mech=nothing)
        c.opt.y0=copy(y)
        result = JuBat.Solve(c;return_final_state=true)
        tag = "single_" * mechanics
        observed[tag] = (M=M,K=K,F=F,vars=vars,phi=phi,result=scientific_result(result))
        if mode != "reference"
            mode == "candidate" && @test isequal(observed[tag],reference[tag])
            @test ndims(result["negative particle lithium concentration [mol/m^3]"]) == 2
            @test ndims(result["negative electrode overpotential [V]"]) == 1
            @test length(result["thermal lumped internal heat [W]"]) == length(result["time [s]"])
        end
    end
end

if mode == "reference"
    serialize(reference_file,observed)
    println("REFERENCE_WRITTEN=",reference_file)
end
