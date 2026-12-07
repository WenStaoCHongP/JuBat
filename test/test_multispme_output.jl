using Test, LinearAlgebra, Statistics, Serialization

# Historical parent-equality gate: exact physical equality belongs to its original batch.
# The new collector/contact physics invalidates that old equality reference; do not regenerate
# it to hide differences. Independent output assertions below remain useful for the F10 driver.
# The runner supplies an immutable source snapshot for the reference run.
mode, source_root, reference_file = ARGS
mode in ("reference", "candidate", "checks") || error("expected reference, candidate or checks")
include(joinpath(source_root, "src", "JuBat.jl"))
using .JuBat

function output_case(; multi, mechanics)
    opt = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=5,
        thermalmodel=multi ? "distributed2D" : "lumped",
        thermal_enabled=true, per_element_spme=multi, mechanicalmodel=mechanics)
    opt.Current = t -> 0.5
    opt.time = [0.0, 0.03]; opt.dt = [0.01, 0.01]; opt.dtType = "constant"
    opt.jacobi = "update"; opt.cool_method = "surface"
    opt.czm.enabled = false
    c = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), opt)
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

const GLOBAL_KEYS = ("cell voltage", "cell current", "temperature", "thermal2D branch current ratio",
    "thermal2D element branch current", "thermal2D electrochemical voltage",
    "thermal2D temperature at nodes", "heat_source_fields", "total heat source",
    "thermal2D element soc_n", "thermal2D element soc_p")

function check_element_outputs(c, y, vars, hist, column)
    ne = size(c.mesh["thermal2D"].element, 1)
    temperatures = JuBat.ElementNodalMean(c.mesh["thermal2D"], JuBat.get_thermal_dofs(y,c))
    @test vars["cell current"] == c.opt.Current(0.0) / c.param_dim.cell.I1C
    @test vars["temperature"] == JuBat.thermal2D_volume_average_temperature(c.mesh["thermal2D"], JuBat.get_thermal_dofs(y,c))
    for e in 1:ne
        local_y = JuBat.extract_element_state(y,e,c)
        _,_,_,local_vars = JuBat.SPMe(c, local_y, 0.0; e=e,
            I_e=vars["thermal2D branch current ratio"][e], T_e=temperatures[e],
            workspace=JuBat.create_element_workspace(c))
        # Compare actual per-branch results, including full-mode stress correction.
        for electrode in ("negative", "positive")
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
