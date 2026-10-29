using Test, Serialization
include(joinpath(@__DIR__, "..", "tools", "validate_case_batch_c_trace.jl"))

const OUT75 = normpath(joinpath(@__DIR__, "..", "output", "test_coupling_time75"))
mkpath(OUT75)
state_numbers75(a)=(;y=copy(a.y),mech=mech_numbers(a.mech),t=a.t_global)

function clock_case75(; stop=0.025, adaptive=false,param=JuBat.ChooseCell("Jellyroll"))
    o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,
        thermalmodel="none",per_element_spme=false)
    o.Current=adaptive ? (t->t<0.006 ? 0.0 : 0.5) : (_->0.5)
    o.time=[0.0,stop]; o.dt=adaptive ? [0.001,0.008] : [0.01,0.01]
    o.dtType=adaptive ? "auto" : "constant"
    adaptive && (o.dtThreshold=1e-10)
    JuBat.SetCase(param,o)
end

@testset "75 direct successful mechanical entries commit actual load" begin
    c=fixture_c("gp");m=c.mesh["czm"];n=size(m.bulk_element,1)
    for solver in (JuBat.solve_czm_basic_step,JuBat.newton_raphson_czm,JuBat.solve_czm_arc_target_step)
        ms=JuBat.MechState(m);z=zeros(n)
        # An explicit zero-duration static loading point, without time evolution.
        load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=zeros(length(ms.u_prev)),dt_seconds=0.0,sample_time_seconds=0.0)
        options=JuBat.CzmOptions(max_iter=50,tol=1e-8,load_steps=10,model="model1",
            fix_inner=true,geo_nonlinear=false,j2_plasticity=false)
        czm,initial=if solver===JuBat.solve_czm_arc_target_step
            JuBat.prepare_czm_arc_target_variables(m,c.param,ms,load,options;
                czm_workspace=JuBat.CZMWorkspace(m,c.param),visc_beta=1.0,boundary=nothing)
        else
            JuBat.prepare_czm_solver_variables(m,c.param,ms,load,options;
                czm_workspace=JuBat.CZMWorkspace(m,c.param),visc_beta=1.0,
                prestress=nothing,boundary=nothing)
        end
        r=solver(m,c.param,ms,initial;czm)
        @test r.converged && ms.mechanics_initialized
        @test ms.last_eigenstrain==(dT=z,Δsn=z,Δsp=z)
        z[1]=1.0
        @test ms.last_eigenstrain.dT[1]==ms.last_eigenstrain.Δsn[1]==ms.last_eigenstrain.Δsp[1]==0.0
    end
    for solver in (JuBat.solve_czm_basic_step,JuBat.newton_raphson_czm)
        ms=JuBat.MechState(m);z=zeros(n)
        load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=zeros(length(ms.u_prev)),dt_seconds=0.0,sample_time_seconds=0.0)
        options=JuBat.CzmOptions(max_iter=50,tol=1e-8,load_steps=10,model="model1",
            fix_inner=true,geo_nonlinear=true,j2_plasticity=false)
        czm,initial=JuBat.prepare_czm_solver_variables(m,c.param,ms,load,options;
            czm_workspace=JuBat.CZMWorkspace(m,c.param),visc_beta=1.0,
            prestress=nothing,boundary=nothing)
        r=solver(m,c.param,ms,initial;czm)
        @test r.converged && ms.mechanics_initialized
        @test all(iszero,ms.last_eigenstrain.dT) && all(iszero,ms.last_eigenstrain.Δsn) && all(iszero,ms.last_eigenstrain.Δsp)
        @test ms.last_eigenstrain==(dT=load.dT,Δsn=load.Δsoc_n,Δsp=load.Δsoc_p)
        # The retired second channel must fail instead of selecting a priority.
        @test_throws MethodError solver(m,c.param,ms,initial;czm,
            dT_elem=ones(n),Δsoc_n_elem=ones(n),Δsoc_p_elem=ones(n),
            eigenstrain=(dT=z,Δsn=z,Δsp=z))
    end
end

function clock_trace75(c; phase=false)
    rt=Dict{String,Any}(); events=Any[]
    observer=ev->begin
        if ev.kind==:init_BE
            push!(events,(kind=ev.kind,h=ev.h*c.param.scale.t0,t=ev.t_eval*c.param.scale.t0))
        elseif ev.kind==:accepted_commit
            push!(events,(kind=ev.kind,h=ev.h_used*c.param.scale.t0,
                next=ev.dt_next*c.param.scale.t0,t=ev.t_eval*c.param.scale.t0,
                published=rt["accepted"].t_global,
                y_before=copy(ev.y_before),y_after=copy(ev.y_after)))
        elseif ev.kind==:rejected
            push!(events,(kind=ev.kind,h=ev.h_used*c.param.scale.t0,t=ev.t_eval*c.param.scale.t0,
                published=rt["accepted"].t_global))
        end
    end
    result=if phase
        JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,c.opt.time[end],nothing;
            dt_range=vec(copy(c.opt.dt)),variables=rt,chemical_step_observer=observer).solve_result
    else
        JuBat.Solve(c;return_final_state=true,variables=rt,chemical_step_observer=observer)
    end
    (;events,history=vec(result["time [s]"]),final=result["final_state"].t_global,
        published=rt["accepted"].t_global)
end

function mechanical_trace75(stop)
    c=fixture_c("gp"); c.opt.time=[0.0,stop]
    rt=Dict{String,Any}(); events=Any[]; mech=Any[]; attempt=Ref(0.0)
    JuBat.mechanical_step_observer[]=ev->begin
        ev.phase==:before && push!(mech,(dt=ev.load.dt_seconds,t_eval=attempt[],
            dT=copy(ev.load.dT),soc_n=copy(ev.load.Δsoc_n),soc_p=copy(ev.load.Δsoc_p)))
    end
    observer=ev->begin
        ev.kind==:attempt_begin && (attempt[]=ev.t_eval*c.param.scale.t0)
        ev.kind==:accepted_commit && push!(events,(h=ev.h_used*c.param.scale.t0,
            t_eval=attempt[],published=rt["accepted"].t_global))
    end
    r=try
        JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,stop,nothing;
            dt_range=[0.01,0.01],variables=rt,chemical_step_observer=observer)
    finally
        JuBat.mechanical_step_observer[]=nothing
    end
    # A second phase consumes the actual preceding accepted y and displacement.
    before=mech_numbers(r.final_state.mech)
    seam=JuBat.solve_phase(c,JuBat.PHASE_REST,0.0,r.final_state;dt_range=[0.01,0.01])
    stress1=r.solve_result["diffusion stress xx [Pa]"][:,end]
    stress2=seam.solve_result["diffusion stress xx [Pa]"][:,1]
    (;events,mech,duration=r.duration,final=r.final_state.t_global,
        seam_stress_difference=maximum(abs.(stress2.-stress1)),
        seam_mechanics_unchanged=mech_numbers(seam.final_state.mech)==before)
end

traces=Dict{String,Any}()
@testset "75 production time and pending mechanical duration" begin
    for (name,stop,adaptive) in (("constant_exact",0.03,false),
        ("constant_tail",0.025,false),("adaptive_rejection",0.025,true))
        direct=clock_trace75(clock_case75(;stop,adaptive))
        phase=clock_trace75(clock_case75(;stop,adaptive);phase=true)
        traces[name]=(;direct,phase)
        commits=filter(ev->ev.kind==:accepted_commit,direct.events)
        total=0.0
        println("TRACE75 ",name," direct_final=",direct.final," phase_final=",phase.final,
            " history=",direct.history)
        for ev in commits
            total+=ev.h
            println("COMMIT75 ",name," h_used=",ev.h," h_next=",ev.next,
                " t_eval=",ev.t," accepted=",ev.published," integrated=",total)
            @test isapprox(ev.published,total;rtol=16eps(Float64),atol=1e-15)
        end
        @test isapprox(direct.final,total;rtol=16eps(Float64),atol=1e-15)
        @test isapprox(direct.final,phase.final;rtol=16eps(Float64),atol=1e-15)
        @test isapprox(total,stop;rtol=16eps(Float64),atol=1e-15)
    end
    for stop in (0.03,0.025)
        trace=mechanical_trace75(stop); traces["mechanical_$(stop)"]=trace
        consumed=sum(ev.dt for ev in trace.mech;init=0.0)
        integrated=sum(ev.h for ev in trace.events;init=0.0)
        println("MECH75 stop=",stop," consumed=",consumed," integrated=",integrated,
            " duration=",trace.duration," dt=",[ev.dt for ev in trace.mech],
            " seam_stress_difference_Pa=",trace.seam_stress_difference,
            " seam_mechanics_unchanged=",trace.seam_mechanics_unchanged)
        @test isapprox(consumed,integrated;rtol=16eps(Float64),atol=1e-15)
        @test trace.seam_stress_difference==0.0 && trace.seam_mechanics_unchanged
    end
    serialize(joinpath(OUT75,"candidate_trace.bin"),traces)
end

@testset "75 actual origins, startup interval and requested output endpoints" begin
    for origin in (0.0,2.0), initial_global in (nothing,10.0), duration in (0.0,1e-5,0.025)
        c=clock_case75(); c.opt.time=[origin,origin+duration]
        y=JuBat.ModelInitialisation(c)
        seed=initial_global===nothing ? nothing : (y=copy(y),mech=nothing,t_global=initial_global)
        global_start=initial_global===nothing ? origin : initial_global
        rt=Dict{String,Any}();events=Any[];startup=Any[]
        observer=ev->begin
            if ev.kind==:init_BE
                push!(startup,deepcopy(ev))
            elseif ev.kind==:accepted_commit
                @test ev.t_load==ev.t_start
                @test ev.t_end>ev.t_start
                @test ev.h_used==ev.t_end-ev.t_start
                @test isapprox(rt["accepted"].t_global,
                    global_start+(ev.t_end-c.opt.time[1]/c.param.scale.t0)*c.param.scale.t0;
                    rtol=16eps(Float64),atol=1e-15)
                push!(events,(h=ev.h_used,endpoint=ev.t_end))
            end
        end
        r=JuBat.Solve(c;initial_state=seed,variables=rt,return_final_state=true,
            chemical_step_observer=observer)
        @test r["final_state"].t_global==rt["accepted"].t_global
        @test isapprox(r["final_state"].t_global,global_start+duration;atol=1e-14,rtol=0)
        @test isapprox(sum(ev.h for ev in events;init=0.0)*c.param.scale.t0,duration;atol=1e-14,rtol=0)
        @test r["time [s]"][1]==origin
        if duration==0.0
            @test isempty(startup) && isempty(events) && r["final_state"].y==y
        else
            @test length(startup)==1
            @test isapprox(startup[1].h*c.param.scale.t0,min(36e-6,duration);atol=1e-14,rtol=0)
        end
    end
    c=clock_case75();c.opt.time=[0.0,1e-5,2e-5,1e-4];c.opt.outputType="manual"
    r=JuBat.Solve(c;return_final_state=true)
    @test vec(r["time [s]"])==c.opt.time
    # At a nonzero origin, subtraction does not reproduce the step proposal
    # bit for bit. Zero current provides a true low-error growth trace; an
    # interior requested time clips one interval without losing its proposal.
    c=clock_case75(;adaptive=true);c.opt.Current=_->0.0
    c.opt.time=[2.0,2.0025,2.02];steps=Any[]
    JuBat.Solve(c;chemical_step_observer=ev->begin
        ev.kind==:accepted_commit && push!(steps,(h=ev.h_used*c.param.scale.t0,
            next=ev.dt_next*c.param.scale.t0,endpoint=ev.t_end*c.param.scale.t0))
    end)
    @test isapprox(steps[2].h,0.001;atol=1e-15,rtol=0) && steps[2].next==0.002
    @test steps[3].h<0.002 && steps[3].next==0.002 && steps[3].endpoint==2.0025
    @test isapprox(steps[4].h,0.002;atol=1e-15,rtol=0) && steps[4].next==0.004
end

@testset "75 rejected voltage candidate and accepted cutoff tail" begin
    # A real narrow voltage window makes the current onset cross the lower
    # bound; the adaptive solver first rejects that chemical candidate.
    p=JuBat.ChooseCell("Jellyroll");p.cell.v_l=4.17;p.cell.v_h=4.3
    c=clock_case75(;adaptive=true,param=p)
    rt=Dict{String,Any}();rejected=Any[];accepted=Any[];ordered=Any[];prior=Ref{Any}()
    observer=ev->if ev.kind==:attempt_begin
        prior[]=state_numbers75(rt["accepted"])
    elseif ev.kind==:rejected
        @test state_numbers75(rt["accepted"])==prior[]
        push!(rejected,(t=ev.t_end,voltage=ev.voltage))
        push!(ordered,(kind=:rejected,t=ev.t_end,voltage=ev.voltage))
    elseif ev.kind==:accepted_commit
        push!(accepted,(t=ev.t_end,voltage=ev.voltage))
        push!(ordered,(kind=:accepted,t=ev.t_end,voltage=ev.voltage))
    end
    r=JuBat.Solve(c;variables=rt,return_final_state=true,chemical_step_observer=observer)
    @test any(ev.voltage<4.17 for ev in rejected)
    first_reject=findfirst(ev->ev.kind==:rejected,ordered)
    @test ordered[first_reject+1].kind==:accepted &&
        ordered[first_reject+1].t<ordered[first_reject].t && ordered[first_reject+1].voltage>=4.17
    @test length(rejected)>=1 && length(accepted)>=4
    @test r["termination_reason"]=="voltage_cutoff_low"
    @test last(accepted).voltage<4.17
    @test isapprox(last(accepted).t*c.param.scale.t0,r["final_state"].t_global;atol=1e-15,rtol=0)
    # The accepted BE candidate crosses the same physical cutoff, with a
    # scheduling interval far beyond this first step. Its actual dt must flush.
    p=JuBat.ChooseCell("Jellyroll");p.cell.v_l=4.17;p.cell.v_h=4.3
    c=fixture_c("gp";param=p);c.opt.czm.update_interval=100
    dt=Float64[];shots=JuBat.CZMSnapshot[]
    JuBat.mechanical_step_observer[]=ev->(ev.phase==:before && push!(dt,ev.load.dt_seconds))
    r=try
        JuBat.Solve(c;return_final_state=true,czm_snapshots=shots)
    finally
        JuBat.mechanical_step_observer[]=nothing
    end
    @test r["termination_reason"]=="voltage_cutoff_low"
    @test length(dt)==length(shots)==1
    @test isapprox(only(dt),36e-6;atol=1e-15,rtol=0)
    @test sum(dt)==r["final_state"].t_global==last(r["time [s]"])
end

function left_load75(c,y)
    ne=size(c.mesh["thermal2D"].element,1)
    nn=c.mesh["negative particle"].nlen;np=c.mesh["positive particle"].nlen
    sn=Float64[];sp=Float64[]
    for e in 1:ne
        ye=JuBat.extract_element_state(y,e,c)
        push!(sn,JuBat.particle_volume_average(ye[1:nn],c.mesh["negative particle"]))
        push!(sp,JuBat.particle_volume_average(ye[nn+1:nn+np],c.mesh["positive particle"]))
    end
    vars=Dict("thermal2D element soc_n"=>sn,"thermal2D element soc_p"=>sp)
    JuBat.compute_czm_strain_inputs(c,vars,JuBat.get_thermal_dofs(y,c))
end

@testset "75 actual left load, successful state source and tail transaction" begin
    for interval in (1,2,3,100), duration in (0.0,1e-5,0.02,0.025)
        c=fixture_c("gp");c.opt.czm.update_interval=interval
        rt=Dict{String,Any}();events=Any[];actual=Float64[];snapshots=JuBat.CZMSnapshot[]
        left=Ref{Any}(); times=Ref{Any}()
        observer=ev->if ev.kind==:attempt_begin
            left[]=left_load75(c,rt["accepted"].y)
            times[]=(start=ev.t_start,endpoint=ev.t_end,load=ev.t_load,eval=ev.t_eval)
        elseif ev.kind==:accepted_commit
            push!(events,ev.h_used*c.param.scale.t0)
        end
        JuBat.mechanical_step_observer[]=ev->begin
            if ev.phase==:before
                @test ev.load.dT==left[].dT_czm
                @test ev.load.Δsoc_n==left[].Δsoc_n_czm
                @test ev.load.Δsoc_p==left[].Δsoc_p_czm
                @test times[].load==times[].start
                @test ev.load.sample_time_seconds==rt["accepted"].t_global
                push!(actual,ev.load.dt_seconds)
            elseif ev.phase==:after && ev.result.converged
                @test ev.ms.mechanics_initialized
                load=ev.ms.last_eigenstrain
                @test load.dT==ev.load.dT && load.Δsn==ev.load.Δsoc_n && load.Δsp==ev.load.Δsoc_p
                @test load.dT!==ev.load.dT && load.Δsn!==ev.load.Δsoc_n && load.Δsp!==ev.load.Δsoc_p
            end
        end
        r=try
            JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,duration,nothing;
                dt_range=[0.01,0.01],variables=rt,chemical_step_observer=observer,czm_snapshots=snapshots)
        finally
            JuBat.mechanical_step_observer[]=nothing
        end
        @test isapprox(sum(actual;init=0.0),duration;atol=1e-15,rtol=0)
        @test isapprox(sum(events;init=0.0),duration;atol=1e-15,rtol=0)
        @test length(actual)==cld(length(events),interval)
        @test all(isnan,r.solve_result["diffusion stress xx [Pa]"][:,1])
        if duration>0
            @test all(isfinite,r.solve_result["diffusion stress xx [Pa]"][:,end])
            @test snapshots[end].time_s==duration
            bad=deepcopy(r.final_state);bad.mech.last_eigenstrain=nothing
            @test_throws ArgumentError JuBat.Solve(c;initial_state=bad)
            m=c.mesh["czm"];z=zeros(size(m.bulk_element,1))
            load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
                F_ext=zeros(length(bad.mech.u_prev)),dt_seconds=0.0,sample_time_seconds=bad.t_global)
            options=JuBat.CzmOptions(max_iter=50,tol=1e-8,model="model1",
                fix_inner=true,geo_nonlinear=false,j2_plasticity=false)
            @test_throws ArgumentError begin
                czm,initial=JuBat.prepare_czm_solver_variables(m,c.param,bad.mech,load,options;
                    czm_workspace=JuBat.CZMWorkspace(m,c.param),visc_beta=1.0,
                    prestress=nothing,boundary=nothing)
                JuBat.solve_czm_basic_step(m,c.param,bad.mech,initial;czm)
            end
        end
    end
    # Fail during final output preparation, after a successful real tail solve.
    # Retry from the original phase seed; a partial phase is not a checkpoint
    # for transporting the phase-local pending schedule into a new Solve.
    c=fixture_c("gp");c.opt.czm.update_interval=100
    rt=Dict{String,Any}();snapshots=JuBat.CZMSnapshot[];prior=Ref{Any}();history=Ref{Any}()
    JuBat.mechanical_step_observer[]=ev->if ev.phase==:after && ev.result.converged
        prior[]=state_numbers75(rt["accepted"])
        rt["history"]["cell voltage"]=zeros(2,size(rt["history"]["cell voltage"],2))
        history[]=deepcopy(rt["history"])
    end
    try
        @test_throws DimensionMismatch JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,0.025,nothing;
            dt_range=[0.01,0.01],variables=rt,czm_snapshots=snapshots)
    finally
        JuBat.mechanical_step_observer[]=nothing
    end
    @test state_numbers75(rt["accepted"])==prior[] && isequal(rt["history"],history[]) && isempty(snapshots)
    retry=JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,0.025,nothing;dt_range=[0.01,0.01])
    fresh=fixture_c("gp");fresh.opt.czm.update_interval=100
    clean=JuBat.solve_phase(fresh,JuBat.PHASE_DISCHARGE,0.025,nothing;dt_range=[0.01,0.01])
    @test isequal(numerical_result(retry.solve_result),numerical_result(clean.solve_result))
    @test state_numbers75(retry.final_state)==state_numbers75(clean.final_state)
end
