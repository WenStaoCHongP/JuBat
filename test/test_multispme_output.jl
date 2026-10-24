using Test, LinearAlgebra, Statistics, Serialization

# The runner supplies an immutable HEAD source snapshot for the reference run.
mode, source_root, reference_file = ARGS
mode in ("reference", "candidate") || error("expected reference or candidate")
include(joinpath(source_root, "src", "JuBat.jl"))
using .JuBat

function output_case(; multi, mechanics)
    opt = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=5,
        thermalmodel=multi ? "distributed2D" : "lumped",
        thermal_enabled=true, per_element_spme=multi, mechanicalmodel=mechanics)
    opt.Current = t -> 0.5
    opt.time = [0.0, 0.03]; opt.dt = [0.01, 0.01]; opt.dtType = "constant"
    opt.jacobi = "update"; opt.cool_method = "surface"
    opt.czm.enabled = false; opt.czm.area_loss_enabled = false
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

const GLOBAL_KEYS = ("cell voltage", "cell current", "temperature", "thermal2D element current",
    "thermal2D element branch current [A]", "thermal2D element voltages",
    "thermal2D temperature at nodes", "heat_source_fields", "total heat source",
    "thermal2D element soc_n", "thermal2D element soc_p")

function check_element_outputs(c, y, vars, hist, column)
    ne = size(c.mesh["thermal2D"].element, 1)
    temperatures = JuBat.element_nodal_mean(c.mesh["thermal2D"], JuBat.get_thermal_dofs(y,c))
    @test vars["cell current"] == c.opt.Current(0.0) / c.param_dim.cell.I1C
    @test vars["temperature"] == JuBat.thermal2D_volume_average_temperature(c.mesh["thermal2D"], JuBat.get_thermal_dofs(y,c))
    for e in 1:ne
        local_y = JuBat.extract_element_state(y,e,c)
        _,_,_,local_vars = JuBat.SPMe(c, local_y, 0.0; e=e,
            I_e=vars["thermal2D element current"][e], T_e=temperatures[e],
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
            if mode == "candidate"
                @test isequal(observed[tag],reference[tag])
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
        y0 = heterogeneous_state(c,0.0)
        events = NamedTuple[]
        observer = if mode == "candidate"
            ev -> begin
                if ev.kind == :accepted_commit
                    push!(events,(y_before=copy(ev.y_before),y_after=copy(ev.y_after),
                                  t_start=ev.t_start,t_end=ev.t_end,t_load=ev.t_load))
                end
            end
        else
            nothing
        end
        result = JuBat.Solve(c; initial_state=(y=y0,mech=nothing,t_global=0.0),
            return_final_state=true,chemical_step_observer=observer)
        key = "multi_solve_" * mechanics
        stable = Dict(k=>v for (k,v) in scientific_result(result) if startswith(k,"thermal2D ") ||
            k in ("final_state","time [s]","cell current [A]","cell voltage [V]","temperature [K]","termination_reason"))
        observed[key] = stable
        observed[key*"_profile_size"] = size(result["negative particle lithium concentration [mol/m^3]"])
        if mode == "candidate"
            @test isequal(stable,reference[key])
            profile = result["negative particle lithium concentration [mol/m^3]"]
            ne = size(c.mesh["thermal2D"].element,1)
            nt = length(result["time [s]"])
            @test size(profile) == (c.mesh["negative particle"].nlen,ne,nt)
            @test reference[key*"_profile_size"] != size(profile) # Old representative output is rejected.
            @test length(events) == nt-1
            @test events[end].y_after == result["final_state"].y
            for e in 1:ne
                @test profile[:,e,1] == JuBat.extract_element_state(y0,e,c)[c.index["negative particle lithium concentration"]] .* c.param.scale.cn_max
                # Solve deliberately samples chemistry from the accepted left state.
                # Check the real production event, not an assumed endpoint refresh.
                for (i,event) in enumerate(events)
                    @test profile[:,e,i+1] == JuBat.extract_element_state(event.y_before,e,c)[c.index["negative particle lithium concentration"]] .* c.param.scale.cn_max
                end
            end
            @test all(event.t_load == event.t_start for event in events)
        end
    end
end

@testset "Single SPMe plus lumped thermal exact parent comparison" begin
    for mechanics in ("none", "full")
        c = output_case(;multi=false, mechanics)
        y = JuBat.ModelInitialisation(c)
        y[c.index["temperature"]] .+= 0.01
        M,K,F,vars,phi = JuBat.CallModel(c,y,0.0;jacobi="update",mech=nothing)
        result = JuBat.Solve(c;initial_state=(y=y,mech=nothing,t_global=0.0),return_final_state=true)
        tag = "single_" * mechanics
        observed[tag] = (M=M,K=K,F=F,vars=vars,phi=phi,result=scientific_result(result))
        if mode == "candidate"
            @test isequal(observed[tag],reference[tag])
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
