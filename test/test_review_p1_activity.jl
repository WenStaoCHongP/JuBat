using Test, LinearAlgebra, Serialization, Statistics
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

function activity_case(; current=(_->0.5), boundary=:ordinary, mechanics=false)
    p=JuBat.ChooseCell("Jellyroll")
    if boundary != :ordinary
        # An explicit constant-OCP, single-ion limit isolates the activity
        # transition without editing cutoff metadata or evolving invalid state.
        # 128*phi normalizes exactly to 128; zero current is at the valid bound.
        potential=128p.scale.phi
        p.NE.U=x->zero.(x); p.PE.U=x->potential .+ zero.(x)
        p.NE.dUdT=x->zero.(x); p.PE.dUdT=x->zero.(x)
        p.EL.tplus=1.0
        if boundary==:lower
            p.cell.v_l=potential; p.cell.v_h=potential+0.5
        elseif boundary==:upper
            p.cell.v_l=potential-0.5; p.cell.v_h=potential
        else
            error("unknown fixture boundary")
        end
    end
    o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,
        thermalmodel="distributed2D",thermal_enabled=true,per_element_spme=true)
    o.mechanicalmodel="none";o.Current=current;o.time=[0.0,0.03]
    o.dt=[0.01,0.01];o.dtType="constant"
    o.czm.enabled=mechanics;o.czm.area_loss_enabled=false
    o.czm.iter_method="gp_basic";o.czm.update_interval=100
    c=JuBat.SetCase(p,o)
    md=JuBat.jellyroll_collector_seed_mesh(c.param;nθ=8,gsorder=2,czm_enabled=mechanics)
    c=JuBat.setup_thermal2D_mesh(c,md)
    mechanics && (c.mesh["czm"]=JuBat.create_czm_mesh(md.czm_submesh,c.mesh["thermal2D"],c.param))
    c
end

function activity_branch(c,y; current=0.5,damage=nothing,heterogeneous=false)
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
    JuBat.solve_branch_currents(c,vars,mean(local_y),0.0,current,
        c.mesh["thermal2D element area"],T,nothing;yt_chem=local_y,D_elem=damage)
end

activity_error(f)=try f(); nothing catch err; err end
function activity_bytes(x)
    io=IOBuffer();serialize(io,x);take!(io)
end

@testset "T01a activity contract" begin
@testset "T01a actual branch outcomes" begin
    c=activity_case();y=JuBat.ModelInitialisation_MultiSPMe(c)
    for current in (0.5,0.0,-0.5)
        vars,I,V=activity_branch(c,y;current,heterogeneous=current==0.0)
        @test vars["thermal2D Vsolve status"]==3.0
        @test vars["thermal2D Vsolve converged"]==1.0
        @test isfinite(V) && vars["thermal2D n_active_elements"]>0
        @test abs(sum(vars["thermal2D branch area factor"].*I)-current)<=1e-10
        current==0.0 && @test minimum(I)<0<maximum(I)
    end
    for (boundary,current) in ((:lower,0.5),(:upper,-0.5))
        c=activity_case(;boundary,current=(_->current));y=JuBat.ModelInitialisation_MultiSPMe(c)
        vars,I,V=activity_branch(c,y;current)
        @test vars["thermal2D n_cutoff_elements"]==length(I)
        @test vars["thermal2D n_active_elements"]==0.0
        @test all(iszero,I) && isfinite(V)
        @test vars["thermal2D Vsolve status"]==5.0
        @test vars["thermal2D Vsolve converged"]==0.0
        @test vars["thermal2D Vsolve iters"]==0.0
        # Nonzero requested current is unfulfilled, so this is not Newton success.
        @test abs(sum(vars["thermal2D branch area factor"].*I)-current)>1e-10
    end
    c=activity_case();y=JuBat.ModelInitialisation_MultiSPMe(c)
    c.opt.czm.area_loss_enabled=true
    ne=size(c.mesh["thermal2D"].element,1)
    vars,I,V=activity_branch(c,y;current=0.0,damage=ones(ne))
    @test vars["thermal2D Vsolve status"]==4.0
    @test vars["thermal2D Vsolve converged"]==0.0
    @test vars["thermal2D n_deactivated_elements"]==ne
    @test all(iszero,I) && isfinite(V)
    @test activity_error(()->activity_branch(c,y;current=0.5,damage=ones(ne))) isa ErrorException
    coeffs=[(C1=1.0,C2=0.0,alpha_p=-1.0,alpha_n=1.0,C5=1.0)]
    @test_throws ArgumentError JuBat.newton_iteration(zeros(1),1.0,1,ones(1),0.5,coeffs;active_mask=falses(1))
end

@testset "T01a initial voltage cutoff fails before BE and publication" begin
    for (boundary,current) in ((:lower,0.5),(:upper,-0.5))
        c=activity_case(;boundary,current=(_->current),mechanics=true)
        y=JuBat.ModelInitialisation_MultiSPMe(c)
        # Direct CallModel must not present a terminal branch diagnosis as a
        # complete SPMe/thermal assembly.
        ms=JuBat.MechState(c.mesh["czm"])
        direct=activity_error(()->JuBat.CallModel(c,y,0.0;jacobi="update",mech=ms))
        @test direct isa ErrorException
        if direct isa Exception
            @test occursin("status=5",sprint(showerror,direct))
            @test occursin("I_total",sprint(showerror,direct))
        end
        prior=(y=[123.0],mech=nothing,t_global=7.0)
        prior_history=Dict("sentinel"=>[9.0])
        rt=Dict{String,Any}("accepted"=>prior,"history"=>prior_history)
        shots=JuBat.CZMSnapshot[];events=Symbol[];mechanical=Ref(0)
        saved=JuBat.mechanical_step_observer[]
        JuBat.mechanical_step_observer[]=ev->(ev.phase==:before && (mechanical[]+=1))
        failure=try
            activity_error(()->JuBat.Solve(c;variables=rt,return_final_state=true,
                czm_snapshots=shots,chemical_step_observer=ev->push!(events,ev.kind)))
        finally
            JuBat.mechanical_step_observer[]=saved
        end
        @test failure isa ErrorException
        @test isempty(events) && isempty(shots) && mechanical[]==0
        @test rt["accepted"]===prior && rt["history"]===prior_history
    end
end

@testset "T01a mid-phase voltage cutoff preserves prior accepted interval" begin
    # With I=0 the exact lower bound is legal. A later positive prescribed
    # current makes all actual OCVs meet the direction-dependent cutoff.
    c=activity_case(;boundary=:lower,current=(t->t<0.015 ? 0.0 : 0.5),mechanics=true)
    rt=Dict{String,Any}();shots=JuBat.CZMSnapshot[]
    events=Symbol[];commits=Float64[];last_accepted=Ref{Any}();last_history=Ref{Any}()
    accepted_bytes=Ref{Any}();history_bytes=Ref{Any}();mechanical=Ref(0)
    observer=ev->begin
        push!(events,ev.kind)
        if ev.kind==:attempt_begin
            last_accepted[]=rt["accepted"];last_history[]=rt["history"]
            accepted_bytes[]=activity_bytes(last_accepted[])
            history_bytes[]=activity_bytes(last_history[])
        elseif ev.kind==:accepted_commit
            push!(commits,ev.t_end*c.param.scale.t0)
        end
    end
    saved=JuBat.mechanical_step_observer[]
    JuBat.mechanical_step_observer[]=ev->(ev.phase==:before && (mechanical[]+=1))
    failure=try
        activity_error(()->JuBat.Solve(c;variables=rt,return_final_state=true,
            czm_snapshots=shots,chemical_step_observer=observer))
    finally
        JuBat.mechanical_step_observer[]=saved
    end
    @test failure isa ErrorException
    if failure isa Exception
        @test occursin("status=5",sprint(showerror,failure))
    end
    @test count(==(:init_BE),events)==1 && length(commits)==2
    @test last(commits)>36e-6 && last(commits)<0.015
    @test rt["accepted"]===last_accepted[] && rt["history"]===last_history[]
    @test activity_bytes(rt["accepted"])==accepted_bytes[]
    @test activity_bytes(rt["history"])==history_bytes[]
    @test rt["accepted"].t_global==last(commits)
    @test isempty(shots) && mechanical[]==0
    # Earlier accepted time is not relabelled as the failed attempted endpoint;
    # pending mechanics is not flushed to disguise a failed phase as complete.
    @test !rt["accepted"].mech.mechanics_initialized
end

@testset "T01a status4 remains a real zero-current diffusion/thermal mode" begin
    c=activity_case(;current=(_->0.0),mechanics=true)
    c.opt.czm.enabled=false;c.opt.czm.area_loss_enabled=true
    ms=JuBat.MechState(c.mesh["czm"])
    # Explicit frozen element damage is the existing area-feedback input; it
    # is not claimed to be a simulated GP damage-growth result.
    for s in ms.damage_states
        s.D=1.0;s.D_visc=1.0;s.fractured=true
    end
    y=JuBat.ModelInitialisation_MultiSPMe(c)
    ne=size(c.mesh["thermal2D"].element,1)
    for e in 1:ne
        off=(e-1)*c.index["SPMe chemical block length"]
        idx=off .+ c.index["negative particle lithium concentration"]
        y[idx] .*= range(0.99,1.01;length=length(idx))
    end
    state=(y=copy(y),mech=ms,t_global=0.0)
    ms_before=activity_bytes(ms)
    M,K,F,vars,_=JuBat.CallModel(c,copy(y),0.0;jacobi="update",mech=ms)
    @test vars["thermal2D Vsolve status"]==4.0 && vars["thermal2D Vsolve converged"]==0.0
    @test size(M,1)==length(y) && all(isfinite,F)
    @test activity_bytes(ms)==ms_before
    r=JuBat.Solve(c;initial_state=state,return_final_state=true)
    @test r["termination_reason"]=="time_limit" && isapprox(r["final_state"].t_global,0.03;atol=1e-15,rtol=0)
    @test all(==(4.0),r["thermal2D Vsolve status"])
    @test all(iszero,r["thermal2D Vsolve converged"])
    @test r["final_state"].y != y
    @test activity_bytes(ms)==ms_before
    @test activity_bytes(r["final_state"].mech)==ms_before
    c.opt.Current=(_->0.5)
    rt=Dict{String,Any}()
    @test activity_error(()->JuBat.Solve(c;initial_state=state,variables=rt)) isa ErrorException
    @test isempty(rt)
end
end
