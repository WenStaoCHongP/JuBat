using Test, Serialization, CSV
include(joinpath(@__DIR__, "..", "tools", "validate_case_batch_c_trace.jl"))

const OUT75 = normpath(joinpath(@__DIR__, "..", "output", "test_coupling_time75"))
mkpath(OUT75)
mechanical_steps75(c) = collect(CSV.File(joinpath(c.opt.output_dir,"mechanical_steps.csv")))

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
            boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,options)
            bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
            JuBat.prepare_czm_arc_target_variables(m,c.param,ms,load,options;
                czm_workspace=JuBat.CZMWorkspace(m,c.param),visc_beta=1.0,boundary=boundary,bc_dofs,bc_vals)
        else
            boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,options)
            bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
            JuBat.prepare_czm_solver_variables(m,c.param,ms,load,options;
                czm_workspace=JuBat.CZMWorkspace(m,c.param),visc_beta=1.0,
                prestress=nothing,boundary=boundary,bc_dofs,bc_vals)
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
        boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,options)
        bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
        czm,initial=JuBat.prepare_czm_solver_variables(m,c.param,ms,load,options;
            czm_workspace=JuBat.CZMWorkspace(m,c.param),visc_beta=1.0,
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals)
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
    rt=Dict{String,Any}()
    result=if phase
        JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,c.opt.time[end],nothing;
            dt_range=vec(copy(c.opt.dt)),variables=rt).solve_result
    else
        JuBat.Solve(c;return_final_state=true,variables=rt)
    end
    raw=vec(rt["history"]["time"])[1:length(result["time [s]"])]
    (;steps=diff(raw).*c.param.scale.t0,history=vec(result["time [s]"]),final=result["final_state"].t_global,
        published=rt["accepted"].t_global)
end

function mechanical_trace75(stop)
    c=fixture_c("gp"); c.opt.time=[0.0,stop]
    rt=Dict{String,Any}()
    r=JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,stop,nothing;
        dt_range=[0.01,0.01],variables=rt)
    mechanical_seconds=[row.mechanical_dt_s for row in mechanical_steps75(c)[2:end]]
    raw=vec(rt["history"]["time"])[1:length(r.solve_result["time [s]"])]
    # A second phase consumes the actual preceding accepted y and displacement.
    before=mech_numbers(r.final_state.mech)
    seam=JuBat.solve_phase(c,JuBat.PHASE_REST,0.0,r.final_state;dt_range=[0.01,0.01])
    stress1=r.solve_result["diffusion stress xx [Pa]"][:,end]
    stress2=seam.solve_result["diffusion stress xx [Pa]"][:,1]
    (;steps=diff(raw).*c.param.scale.t0,mechanical_seconds,
        duration=r.duration,final=r.final_state.t_global,
        seam_stress_difference=maximum(abs.(stress2.-stress1)),
        seam_mechanics_unchanged=mech_numbers(seam.final_state.mech)==before)
end

traces=Dict{String,Any}()
@testset "75 production time and accepted mechanical duration" begin
    for (name,stop,adaptive) in (("constant_exact",0.03,false),
        ("constant_tail",0.025,false),("adaptive_rejection",0.025,true))
        direct=clock_trace75(clock_case75(;stop,adaptive))
        phase=clock_trace75(clock_case75(;stop,adaptive);phase=true)
        traces[name]=(;direct,phase)
        total=sum(direct.steps;init=0.0)
        println("TRACE75 ",name," direct_final=",direct.final," phase_final=",phase.final,
            " history=",direct.history)
        @test isapprox(direct.final,total;rtol=16eps(Float64),atol=1e-15)
        @test isapprox(direct.final,phase.final;rtol=16eps(Float64),atol=1e-15)
        @test isapprox(total,stop;rtol=16eps(Float64),atol=1e-15)
    end
    for stop in (0.03,0.025)
        trace=mechanical_trace75(stop); traces["mechanical_$(stop)"]=trace
        recorded=sum(trace.mechanical_seconds;init=0.0)
        integrated=sum(trace.steps;init=0.0)
        println("MECH75 stop=",stop," csv_seconds=",recorded," integrated=",integrated,
            " duration=",trace.duration," dt=",trace.mechanical_seconds,
            " seam_stress_difference_Pa=",trace.seam_stress_difference,
            " seam_mechanics_unchanged=",trace.seam_mechanics_unchanged)
        @test isapprox(recorded,integrated;rtol=16eps(Float64),atol=1e-15)
        @test trace.mechanical_seconds ≈ trace.steps rtol=0 atol=1e-15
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
        rt=Dict{String,Any}()
        r=if seed===nothing
            JuBat.Solve(c;variables=rt,return_final_state=true)
        else
            JuBat.advance_segment(c,seed,nothing,1,"single";variables=rt,return_final_state=true)
        end
        raw=vec(rt["history"]["time"])[1:length(r["time [s]"])]
        steps=diff(raw).*c.param.scale.t0
        @test r["final_state"].t_global==rt["accepted"].t_global
        @test isapprox(r["final_state"].t_global,global_start+duration;atol=1e-14,rtol=0)
        @test isapprox(sum(steps;init=0.0),duration;atol=1e-14,rtol=0)
        @test r["time [s]"][1]==origin
        if duration==0.0
            @test isempty(steps) && r["final_state"].y==y
        else
            @test isapprox(first(steps),min(36e-6,duration);atol=1e-14,rtol=0)
        end
    end
    c=clock_case75();c.opt.time=[0.0,1e-5,2e-5,1e-4];c.opt.outputType="manual"
    r=JuBat.Solve(c;return_final_state=true)
    @test vec(r["time [s]"])==c.opt.time
end

@testset "75 accepted cutoff result and CSV tail" begin
    p=JuBat.ChooseCell("Jellyroll");p.cell.v_l=4.17;p.cell.v_h=4.3
    c=clock_case75(;adaptive=true,param=p)
    rt=Dict{String,Any}()
    r=JuBat.Solve(c;variables=rt,return_final_state=true)
    @test r["termination_reason"]=="voltage_cutoff_low"
    @test last(r["cell voltage [V]"])<4.17
    @test isapprox(last(r["time [s]"]),r["final_state"].t_global;atol=1e-15,rtol=0)
    # The first accepted BE interval crosses the same physical cutoff.
    p=JuBat.ChooseCell("Jellyroll");p.cell.v_l=4.17;p.cell.v_h=4.3
    c=fixture_c("gp";param=p)
    r=JuBat.Solve(c;return_final_state=true)
    records=mechanical_steps75(c)
    dt=[row.mechanical_dt_s for row in records[2:end]]
    @test r["termination_reason"]=="voltage_cutoff_low"
    @test [row.step for row in records]==[0,1]
    @test isapprox(only(dt),36e-6;atol=1e-15,rtol=0)
    @test sum(dt)==r["final_state"].t_global==last(r["time [s]"])
end

@testset "75 one CSV record per accepted mechanical step and valid state history" begin
    for duration in (0.0,1e-5,0.02,0.025)
        c=fixture_c("gp")
        rt=Dict{String,Any}()
        r=JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,duration,nothing;
            dt_range=[0.01,0.01],variables=rt)
        records=mechanical_steps75(c)
        raw=vec(rt["history"]["time"])[1:length(r.solve_result["time [s]"])]
        steps=diff(raw).*c.param.scale.t0
        recorded=Float64[row.mechanical_dt_s for row in records[2:end]]
        @test isapprox(sum(recorded;init=0.0),duration;atol=1e-15,rtol=0)
        @test isapprox(sum(steps;init=0.0),duration;atol=1e-15,rtol=0)
        @test [row.step for row in records]==collect(0:length(steps))
        @test recorded ≈ steps rtol=0 atol=1e-15
        @test [row.time_s for row in records]==vec(r.solve_result["time [s]"])
        @test all(isnan,r.solve_result["diffusion stress xx [Pa]"][:,1])
        if duration>0
            @test all(isfinite,r.solve_result["diffusion stress xx [Pa]"][:,end])
            @test last(records).time_s==duration
            bad=deepcopy(r.final_state);bad.mech.last_eigenstrain=nothing
            @test_throws ArgumentError JuBat.with_mechanical_csv(c) do csv
                JuBat.advance_segment(c,bad,csv,1,"single")
            end
            m=c.mesh["czm"];z=zeros(size(m.bulk_element,1))
            load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
                F_ext=zeros(length(bad.mech.u_prev)),dt_seconds=0.0,sample_time_seconds=bad.t_global)
            options=JuBat.CzmOptions(max_iter=50,tol=1e-8,model="model1",
                fix_inner=true,geo_nonlinear=false,j2_plasticity=false)
            @test_throws ArgumentError begin
                boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,options)
                bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
                czm,initial=JuBat.prepare_czm_solver_variables(m,c.param,bad.mech,load,options;
                    czm_workspace=JuBat.CZMWorkspace(m,c.param),visc_beta=1.0,
                    prestress=nothing,boundary=boundary,bc_dofs,bc_vals)
                JuBat.solve_czm_basic_step(m,c.param,bad.mech,initial;czm)
            end
        end
    end
end
