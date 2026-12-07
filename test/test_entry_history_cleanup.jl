using Test, Serialization, Statistics

mode, source_root, reference_file = ARGS
mode in ("reference", "candidate", "checks") || error("expected reference, candidate or checks")
include(joinpath(source_root,"src","JuBat.jl"))
using .JuBat

function cleanup_case(multi,custom)
    o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=5,
        thermalmodel=multi ? "distributed2D" : "lumped",thermal_enabled=true,
        per_element_spme=multi,mechanicalmodel="none")
    o.Current=t->0.5; o.time=[0.0,0.02]; o.dt=[0.01,0.01]; o.dtType="constant"
    o.jacobi="update"; o.cool_method="surface"; o.czm.enabled=false
    c=JuBat.SetCase(JuBat.ChooseCell("Jellyroll"),o)
    if multi
        md=JuBat.jellyroll_collector_seed_mesh(c.param;nθ=8,gsorder=2)
        c=JuBat.setup_thermal2D_mesh(c,md)
    end
    if custom
        initial=multi ? JuBat.ModelInitialisation_MultiSPMe(c) : JuBat.ModelInitialisation(c)
        chemistry_length=multi ? c.index["SPMe chemical block length"] : length(initial)
        c.opt.y0=reshape(copy(initial[1:chemistry_length]),:,1)
        c.opt.y0[c.index["negative particle lithium concentration"]] .*= 0.999
    end
    return c
end

physical_result(r)=Dict(k=>v for (k,v) in r if !startswith(k,"timing ") || k=="timing CallModel calls")
reference=mode=="candidate" ? deserialize(reference_file) : Dict{String,Any}()
observed=Dict{String,Any}()

@testset "Entry, custom initial state, and thermal output" begin
    for multi in (false,true), custom in (false,true)
        c=cleanup_case(multi,custom)
        opt_y0=c.opt.y0; opt_before=copy(opt_y0)
        vars=JuBat.StandardVariables(c,2)
        # Only the explicitly deleted key is excluded from the parent comparison.
        retained=Dict(k=>v for (k,v) in vars if k!="thermal2D temperature history")
        fresh=JuBat.Solve(c;return_final_state=true)
        seed=fresh["final_state"]; seed_before=copy(seed.y)
        repeated=JuBat.Solve(c;return_final_state=true)
        tag=string(multi,"_",custom)
        observed[tag]=(variables=retained,fresh=physical_result(fresh))
        if mode!="reference"
            if mode=="candidate"
                @test isequal(observed[tag], (;reference[tag].variables, reference[tag].fresh))
            end
            @test !haskey(vars,"thermal2D temperature history")
            @test c.opt.y0===opt_y0 && c.opt.y0==opt_before
            @test seed.y==seed_before
            @test isequal(physical_result(repeated),physical_result(fresh))
            @test repeated["final_state"].y !== seed.y
            if multi
                nodes=fresh["thermal2D temperature at nodes [K]"]
                elems=fresh["thermal2D temperature [K]"]
                @test size(elems)==(size(c.mesh["thermal2D"].element,1),size(nodes,2))
                expected=[mean(nodes[c.mesh["thermal2D"].element[e,:],it]) for e in axes(elems,1),it in axes(elems,2)]
                @test isapprox(elems,expected;rtol=16eps(Float64),atol=0.0)
            else
                @test length(fresh["thermal lumped internal heat [W]"])==length(fresh["time [s]"])
            end
        end
    end
end

@testset "Cell retains all other constructor fields" begin
    removed=(:Nr_th,:Nθ_th,:n_windings)
    cell=JuBat.Cell()
    observed["cell"]=Dict(string(k)=>getfield(cell,k) for k in fieldnames(JuBat.Cell) if k ∉ removed)
    if mode!="reference"
        @test all(k ∉ fieldnames(JuBat.Cell) for k in removed)
        mode=="candidate" && @test isequal(observed["cell"],reference["cell"])
    end
end

if mode=="reference"
    serialize(reference_file,observed)
    println("REFERENCE_WRITTEN=",reference_file)
end
