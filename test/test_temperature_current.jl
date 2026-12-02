using Test, LinearAlgebra
include(joinpath(@__DIR__,"..","tools","validate_case_batch_c_trace.jl"))
const TC_OUT=normpath(joinpath(@__DIR__,"..","output","test_temperature_current"))
mkpath(TC_OUT)

if !("--dt-scope-only" in ARGS)
@testset "Fixed temperature reference and phase waveform" begin
    @test !isdefined(JuBat,:AcceptedState)
    @test !isdefined(JuBat,:PhaseInputs)
    @test !isdefined(JuBat,:reset_cycle_temperature!)
    @test !(:reset_T_each_cycle in fieldnames(JuBat.CycleOption))
    @test !(:reset_T_before_charge in fieldnames(JuBat.CycleOption))
    @test !(:I_charge in fieldnames(JuBat.CycleOption))
    @test !(:I_discharge in fieldnames(JuBat.CycleOption))
    c=fixture_c("export");wave=t->0.5+2t;c.opt.Current=wave;T0=c.param.cell.T0
    a=(y=copy((c.opt.per_element_spme ? JuBat.ModelInitialisation_MultiSPMe(c) : JuBat.ModelInitialisation(c))),mech=deepcopy((haskey(c.mesh,"czm") ? JuBat.MechState(c.mesh["czm"]) : nothing)),t_global=0.0);idx=c.index["thermal2D temperature"]
    a.y[idx].=T0+0.02
    for (phase,sgn) in ((JuBat.PHASE_DISCHARGE,1),(JuBat.PHASE_REST,0),(JuBat.PHASE_CHARGE,-1))
        before=copy(a.y);runtime=Dict{String,Any}()
        r=JuBat.solve_phase(c,phase,0.03,a;dt_range=[0.01,0.01],variables=runtime)
        @test c.opt.Current===wave
        sr=r.solve_result;times=sr["time [s]"];current=sr["cell current [A]"]
        @test sr["thermal2D temperature at nodes [K]"][:,1]==before[idx]*c.param.scale.T_ref
        # The real BE interval uses its start forcing; subsequent CN samples
        # use the candidate endpoint. Both retain the actual physical clock.
        eval_times=copy(times);eval_times[2]=times[1]
        @test all(isapprox.(current,sgn.*wave.(eval_times);rtol=8eps(Float64),atol=0.0))
        expected=sgn==0 ? 0.0 : (0.5*times[end]+times[end]^2-times[2]*times[3])/3600
        @test isapprox(r.capacity,expected;rtol=8eps(Float64),atol=0.0)
        @test c.param.cell.T0==T0 && a.y==before
        @test maximum(JuBat.get_thermal_dofs(r.final_state.y,c))>T0+0.01
        a=r.final_state
    end
    # The phase entry restores the identical function when initialization fails.
    bad=(;a...,y=a.y[1:end-1])
    @test_throws BoundsError JuBat.solve_phase(c,JuBat.PHASE_CHARGE,0.03,bad;dt_range=[0.01,0.01])
    @test c.opt.Current===wave
end

@testset "Two real microcycles inherit every phase and cycle seam" begin
    p=JuBat.ChooseCell("Jellyroll")
    p.NE.cs0,p.PE.cs0=JuBat.compute_cs0_from_soc(p,0.65)
    c=fixture_c("export";param=p);wave=t->0.5+2t;c.opt.Current=wave
    c.opt.cycle=JuBat.CycleOption(n_cycles=2,t_discharge=0.03,t_rest1=0.03,t_charge=0.03,t_rest2=0.03,
        dt_cycle=[0.01,0.01],verbose=false,save_detailed=true)
    rt=Dict{String,Any}();r=JuBat.Solve(c;variables=rt)
    @test r.n_cycles==2 && c.opt.Current===wave
    previous=nothing;changed=false
    for cycle in r.cycle_results
        for phase in (cycle.discharge,cycle.rest1,cycle.charge,cycle.rest2)
            idx=c.index["thermal2D temperature"]
            firstT=phase.solve_result["thermal2D temperature at nodes [K]"][:,1]
            if previous!==nothing
                @test firstT==previous*c.param.scale.T_ref
                changed |= any(previous .!= c.param.cell.T0)
            end
            previous=copy(phase.final_state.y[idx])
        end
    end
    @test changed
    @test rt["accepted"].y[c.index["thermal2D temperature"]]==previous
end

@testset "Solve half cycle retains discharge and first rest only" begin
    p=JuBat.ChooseCell("Jellyroll")
    p.NE.cs0,p.PE.cs0=JuBat.compute_cs0_from_soc(p,0.65)
    c=fixture_c("export";param=p)
    @test_throws MethodError JuBat.Solve(c;initial_state=nothing)
    c.opt.cycle=JuBat.CycleOption(n_cycles=1,half_cycle=true,t_discharge=0.03,t_rest1=0.02,
        dt_cycle=[0.01,0.01],verbose=false)
    started=Tuple{Int,Symbol,Float64}[];completed=Tuple{Int,Symbol}[]
    phase_started=(cycle,name,state)->push!(started,(cycle,name,state.t_global))
    phase_completed=(cycle,name,_)->push!(completed,(cycle,name))
    rt=Dict{String,Any}()
    r=JuBat.Solve(c;variables=rt,phase_started,phase_completed)
    d=r.half_cycle.discharge;rest=r.half_cycle.rest1
    @test started==[(1,:discharge,0.0),(1,:rest1,d.final_state.t_global)]
    @test completed==[(1,:discharge),(1,:rest1)]
    @test d.t_start==0.0 && rest.t_start==d.t_end
    @test d.duration≈0.03 && rest.duration≈0.02
    @test all(length(phase.solve_result["time [s]"])>1 for phase in (d,rest))
    @test rt["accepted"].t_global==rest.final_state.t_global==rest.t_end
    @test rt["accepted"].y==rest.final_state.y
    @test r.n_cycles==0 && isempty(r.cycle_results) && isempty(r.coulombic_efficiency)
end

@testset "Lumped temperature inherits; no-thermal model uses fixed T0" begin
    for model in ("SPM","SPMe","P2D")
        o=JuBat.Option(model=model,Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,thermalmodel="none",per_element_spme=false)
        c=JuBat.SetCase(JuBat.ChooseCell("Jellyroll"),o);y=JuBat.ModelInitialisation(c)
        vars=model=="SPM" ? JuBat.SPM_variables(c,y,0.0) : model=="SPMe" ? JuBat.SPMe_variables(c,y,0.0) : JuBat.P2D_variables(c,y,0.0)
        @test vars["temperature"]==c.param.cell.T0
    end
    o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,thermalmodel="lumped",per_element_spme=false)
    o.Current=_ ->0.5;o.thermal_enabled=true
    c=JuBat.SetCase(JuBat.ChooseCell("Jellyroll"),o);a=(y=copy((c.opt.per_element_spme ? JuBat.ModelInitialisation_MultiSPMe(c) : JuBat.ModelInitialisation(c))),mech=deepcopy((haskey(c.mesh,"czm") ? JuBat.MechState(c.mesh["czm"]) : nothing)),t_global=0.0);a.y[c.index["temperature"]].+=0.02
    for phase in (JuBat.PHASE_DISCHARGE,JuBat.PHASE_REST,JuBat.PHASE_CHARGE)
        before=copy(a.y);r=JuBat.solve_phase(c,phase,0.03,a;dt_range=[0.01,0.01])
        @test r.solve_result["temperature [K]"][1]==only(before[c.index["temperature"]])*c.param.scale.T_ref
        a=r.final_state
    end
end

end

@testset "Phase time and dt scope restore original configuration references" begin
    let
        c=fixture_c("export");original_dt=[0.01 0.02];c.opt.dt=original_dt
        original_time=[2.0 3.0];c.opt.time=original_time;original_time_contents=copy(original_time)
        original_contents=copy(original_dt);a=nothing
        for phase in (JuBat.PHASE_DISCHARGE,JuBat.PHASE_CHARGE)
            phase_dt=[0.005,0.005];seen=Bool[]
            c.opt.Current=t->begin
                push!(seen,c.opt.dt===phase_dt && size(c.opt.time)==(1,2) && c.opt.time==[0.0 0.02])
                0.5
            end
            original_current=c.opt.Current
            result=JuBat.solve_phase(c,phase,0.02,a;dt_range=phase_dt)
            @test !isempty(seen) && all(seen)
            @test c.opt.dt===original_dt && c.opt.dt==original_contents
            @test c.opt.time===original_time && c.opt.time==original_time_contents
            @test phase_dt==[0.005,0.005] && c.opt.Current===original_current
            times=vec(result.solve_result["time [s]"])
            @test length(times)>=3 && all(0 .< diff(times) .<= 0.005+8eps(Float64))
            @test isapprox(times[2],36e-6;rtol=8eps(Float64),atol=0.0)
            phase_result=result
            @test isapprox(phase_result.duration,0.02;rtol=8eps(Float64),atol=0.0)
            a=phase_result.final_state
        end
        bad=(;a...,y=a.y[1:end-1]);phase_dt=[0.005,0.005]
        @test_throws BoundsError JuBat.solve_phase(c,JuBat.PHASE_CHARGE,0.02,bad;dt_range=phase_dt)
        @test c.opt.dt===original_dt && c.opt.dt==original_contents
        @test c.opt.time===original_time && c.opt.time==original_time_contents
        times_seen=Float64[]
        wave=t->begin
            push!(times_seen,t)
            t>0.0 && error("dt scope mid-solve fixture")
            0.5
        end
        c.opt.Current=wave
        @test_throws ErrorException JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,0.02,a;dt_range=phase_dt)
        @test any(>(0.0),times_seen)
        @test c.opt.dt===original_dt && c.opt.dt==original_contents
        @test c.opt.time===original_time && c.opt.time==original_time_contents
        @test c.opt.Current===wave && phase_dt==[0.005,0.005]
    end
end
