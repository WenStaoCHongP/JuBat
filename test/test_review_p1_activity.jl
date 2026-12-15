using Test, LinearAlgebra, Statistics, CSV
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

function activity_case(; current=(_->0.5), boundary=:ordinary, mechanics=false, voltage_window=nothing)
    p=JuBat.ChooseCell("Jellyroll")
    if boundary != :ordinary
        # An explicit constant-OCP, single-ion limit places C1 on the voltage
        # bound without evolving invalid local chemical state.
        # 128*phi normalizes exactly to 128; zero current is at the valid bound.
        potential=128p.scale.phi
        p.NE.U=x->zero.(x); p.PE.U=x->potential .+ zero.(x)
        p.NE.dUdT=x->zero.(x); p.PE.dUdT=x->zero.(x)
        p.EL.tplus=Returns(1.0)
        if boundary==:lower
            p.cell.v_l=potential; p.cell.v_h=potential+0.5
        elseif boundary==:upper
            p.cell.v_l=potential-0.5; p.cell.v_h=potential
        else
            error("unknown fixture boundary")
        end
    end
    if voltage_window !== nothing
        p.cell.v_l,p.cell.v_h=voltage_window
    end
    o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,
        thermalmodel="distributed2D",thermal_enabled=true,per_element_spme=true)
    o.mechanicalmodel="none";o.Current=current;o.time=[0.0,0.03]
    o.dt=[0.01,0.01];o.dtType="constant"
    o.czm.enabled=mechanics
    o.czm.iter_method="gp_basic"
    mechanics && (o.output_dir=mktempdir())
    c=JuBat.SetCase(p,o)
    md=JuBat.jellyroll_collector_seed_mesh(c.param;nθ=8,gsorder=2,czm_enabled=mechanics)
    c=JuBat.setup_thermal2D_mesh(c,md)
    if mechanics
        c.mesh["czm"]=JuBat.create_czm_mesh(md.czm_submesh,c.mesh["thermal2D"])
        c.mesh["mechanical boundary nodes"] = (
            bonded=JuBat.mechanical_boundary_nodes(md.czm_submesh.mesh_bonded,
                md.czm_submesh.mesh_bonded.element,md.czm_submesh,c.param),
            czm=JuBat.mechanical_boundary_nodes(c.mesh["czm"],
                c.mesh["czm"].bulk_element,md.czm_submesh,c.param))
    end
    c
end

function activity_branch(c,y; current=0.5,heterogeneous=false)
    ne=size(c.mesh["thermal2D"].element,1)
    local_y=[copy(JuBat.extract_element_state(y,e,c)) for e in 1:ne]
    if heterogeneous
        for e in 1:ne
            local_y[e][c.index["negative particle lithium concentration"]] .*= 1.0-0.01e/ne
            local_y[e][c.index["positive particle lithium concentration"]] .*= 1.0+0.01e/ne
        end
    end
    T=fill(c.param.cell.T0,ne)
    vars=JuBat.StandardVariables(c,1)
    JuBat.solve_branch_currents(c,vars,0.0,current,
        c.mesh["thermal2D element area"],T,nothing;yt_chem=local_y,
        electrical=JuBat.electrical_resistance_data(c,nothing))
end

@testset "T01a activity contract" begin
@testset "T01a actual branch outcomes" begin
    c=activity_case();y=JuBat.ModelInitialisation_MultiSPMe(c)
    for current in (0.5,0.0,-0.5)
        vars,I,V=activity_branch(c,y;current,heterogeneous=current==0.0)
        @test vars["thermal2D Vsolve status"]==3.0
        @test vars["thermal2D Vsolve converged"]==1.0
        @test isfinite(V) && vars["thermal2D n_active_elements"]>0
        @test abs(sum(vars["thermal2D branch material fraction"].*I)-current)<=1e-10
        current==0.0 && @test minimum(I)<0<maximum(I)
    end
    for (boundary,current) in ((:lower,0.5),(:upper,-0.5))
        c=activity_case(;boundary,current=(_->current));y=JuBat.ModelInitialisation_MultiSPMe(c)
        vars,I,V=activity_branch(c,y;current)
        @test vars["thermal2D n_active_elements"]==length(I)
        @test all(==(1.0),vars["thermal2D active_mask"])
        @test vars["thermal2D active_mask"]==vars["thermal2D electronic connected mask"]
        @test vars["thermal2D Vsolve status"]==3.0
        @test vars["thermal2D Vsolve converged"]==1.0
        @test abs(sum(vars["thermal2D branch material fraction"].*I)-current)<=1e-10
        @test vars["thermal2D voltage_in_bounds"]==0.0
        @test boundary==:lower ? V*c.param.scale.phi<c.param.cell.v_l : V*c.param.scale.phi>c.param.cell.v_h
    end
end

@testset "T01a C1 bounds retain loaded reverse balancing" begin
    for current in (1e-6,-1e-6)
        c=activity_case();y=JuBat.ModelInitialisation_MultiSPMe(c)
        resting,_,_=activity_branch(c,y;current=0.0,heterogeneous=true)
        V_zero_current_V = resting["thermal2D element zero-current voltage"] .* c.param.scale.phi
        @test minimum(V_zero_current_V) < maximum(V_zero_current_V)
        voltage_window = if current>0.0
            (maximum(V_zero_current_V),maximum(V_zero_current_V)+0.5)
        else
            (minimum(V_zero_current_V)-0.5,minimum(V_zero_current_V))
        end
        c=activity_case(;voltage_window);y=JuBat.ModelInitialisation_MultiSPMe(c)
        vars,I,V=activity_branch(c,y;current,heterogeneous=true)
        # Every C1 meets the old direction-dependent exclusion, while local
        # chemistry remains valid and connected branches still share a port.
        @test vars["thermal2D n_active_elements"]==length(I)
        @test all(==(1.0),vars["thermal2D active_mask"])
        @test vars["thermal2D Vsolve status"]==3.0
        @test vars["thermal2D Vsolve converged"]==1.0
        @test minimum(I)<0<maximum(I)
        @test abs(sum(vars["thermal2D branch material fraction"].*I)-current)<=1e-10
        @test maximum(abs.(vars["thermal2D branch terminal voltage"].-V))<=1e-8
    end
end

@testset "T01a initial public terminal voltage cutoff publishes accepted interval" begin
    for (boundary,current,reason) in ((:lower,0.5,"voltage_cutoff_low"),(:upper,-0.5,"voltage_cutoff_high"))
        c=activity_case(;boundary,current=(_->current),mechanics=true)
        y=JuBat.ModelInitialisation_MultiSPMe(c)
        ms=JuBat.MechState(c.mesh["czm"])
        _,_,_,direct,_=JuBat.CallModel(c,y,0.0;jacobi="update",mech=ms)
        @test direct["thermal2D Vsolve status"]==3.0
        @test direct["thermal2D Vsolve converged"]==1.0
        @test direct["thermal2D terminal voltage valid"]==1.0
        @test direct["thermal2D voltage_in_bounds"]==0.0
        rt=Dict{String,Any}()
        result=JuBat.Solve(c;variables=rt,return_final_state=true)
        @test result["termination_reason"]==reason
        @test rt["accepted"].t_global>0.0
        @test last(result["time [s]"])==rt["accepted"].t_global
        @test result["final_state"].t_global==rt["accepted"].t_global
        records=collect(CSV.File(joinpath(c.opt.output_dir,"mechanical_steps.csv")))
        @test [row.step for row in records]==[0,1]
        @test last(records).time_s==rt["accepted"].t_global
        @test last(records).mechanical_dt_s==rt["accepted"].t_global
        @test rt["accepted"].mech.mechanics_initialized
    end
end

@testset "T01a mid-phase public terminal voltage cutoff publishes accepted interval" begin
    # Zero current is legal at the exact lower bound. The later positive
    # current lowers the common terminal voltage and ends an accepted interval.
    c=activity_case(;boundary=:lower,current=(t->t<0.015 ? 0.0 : 0.5),mechanics=true)
    rt=Dict{String,Any}()
    result=JuBat.Solve(c;variables=rt,return_final_state=true)
    @test result["termination_reason"]=="voltage_cutoff_low"
    @test 0.015<=rt["accepted"].t_global<c.opt.time[end]
    @test last(result["cell voltage [V]"])<c.param.cell.v_l
    @test last(result["time [s]"])==rt["accepted"].t_global
    @test result["final_state"].t_global==rt["accepted"].t_global
    times=vec(result["time [s]"])
    records=collect(CSV.File(joinpath(c.opt.output_dir,"mechanical_steps.csv")))
    @test length(records)>2
    @test [row.time_s for row in records]==times
    @test [row.mechanical_dt_s for row in records[2:end]] ≈ diff(times) rtol=0 atol=1e-15
    @test last(records).time_s==rt["accepted"].t_global
    @test rt["accepted"].mech.mechanics_initialized
end

end
