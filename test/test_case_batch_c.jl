using Test, Serialization, CSV
include(joinpath(@__DIR__,"..","tools","validate_case_batch_c_trace.jl"))
const OUT_C=normpath(joinpath(@__DIR__,"..","output","test_case_batch_c"))
mkpath(OUT_C)
state_numbers(a)=(;y=copy(a.y),mech=mech_numbers(a.mech),t=a.t_global)

if !("--entry-only" in ARGS)
@testset "C repeated solves preserve the seed and numerical results" begin
    c=fixture_c("gp")
    seed=(y=copy(JuBat.ModelInitialisation_MultiSPMe(c)),
        mech=JuBat.MechState(c.mesh["czm"]),t_global=0.0)
    seed_before=state_numbers(seed)
    off=JuBat.with_mechanical_csv(c) do csv
        JuBat.advance_segment(c,seed,csv,1,"single";return_final_state=true)
    end
    rt=Dict{String,Any}()
    on=JuBat.with_mechanical_csv(c) do csv
        JuBat.advance_segment(c,seed,csv,1,"single";variables=rt,return_final_state=true)
    end
    published_times=vec(on["time [s]"])
    @test length(published_times)>1
    @test all(diff(published_times).>0)
    @test last(published_times)==on["final_state"].t_global
    @test state_numbers(seed)==seed_before
    @test isequal(state_numbers(off["final_state"]),state_numbers(on["final_state"]))
    @test isequal(numerical_result(off),numerical_result(on))
end

@testset "C real ownership and restoration contracts" begin
    @test fieldnames(JuBat.Case)==(:param_dim,:param,:opt,:mesh,:index)
    @test !(:contact in fieldnames(JuBat.MechState))
    for kind in ("gp","geo")
        c=fixture_c(kind); rt=Dict{String,Any}()
        r=JuBat.solve_phase(c,JuBat.PHASE_DISCHARGE,0.03,nothing;dt_range=[0.01,0.01],variables=rt)
        records=collect(CSV.File(joinpath(c.opt.output_dir,"mechanical_steps.csv")))
        times=vec(r.solve_result["time [s]"])
        mechanical_dt=[row.mechanical_dt_s for row in records[2:end]]
        @test [row.time_s for row in records]==times
        @test mechanical_dt ≈ diff(times) rtol=0 atol=1e-15
        @test mechanical_dt ≈ [36e-6,0.01,0.01,0.009964] rtol=0 atol=1e-15
        a=r.final_state
        @test state_numbers(a)==state_numbers(rt["accepted"])
        @test a !== rt["accepted"] && a.y !== rt["accepted"].y && a.mech !== rt["accepted"].mech
        @test [row.step for row in records]==collect(0:4)
        displacement=CSV.File(joinpath(c.opt.output_dir,"displacement.csv"))
        tail=filter(row->row.step==last(records).step,displacement)
        @test [value for row in tail for value in (row.ux_m,row.uy_m)] ≈ a.mech.u_prev .* c.param.scale.L
        @test !isdefined(JuBat,:validate_mechanical_state)
        @test a.mech.mechanics_initialized
        @test_throws ArgumentError JuBat.with_mechanical_csv(c) do csv
            JuBat.advance_segment(c,(;a...,y=reshape(copy(a.y),:,1)),csv,1,"single")
        end
        bad=deepcopy(a); bad.y[1]=NaN
        @test_throws ArgumentError JuBat.with_mechanical_csv(c) do csv
            JuBat.advance_segment(c,bad,csv,1,"single")
        end
        bad=(;a...,t_global=NaN)
        @test_throws ArgumentError JuBat.with_mechanical_csv(c) do csv
            JuBat.advance_segment(c,bad,csv,1,"single")
        end
        bad=deepcopy(a)
        if kind=="gp"
            @test all(iszero(s.D) for s in a.mech.gp_damage_states)
            bad.mech.gp_damage_states=nothing
        else
            bad.mech.plastic_states=nothing
        end
        history_error=kind=="gp" ? ArgumentError : ErrorException
        @test_throws history_error JuBat.with_mechanical_csv(c) do csv
            JuBat.advance_segment(c,bad,csv,1,"single")
        end
        old=state_numbers(a)
        # Same input physical checkpoint on an independently built Case, with a new workspace.
        fresh=fixture_c(kind); same_rt=Dict{String,Any}(); new_rt=Dict{String,Any}()
        same=JuBat.solve_phase(c,JuBat.PHASE_REST,0.03,a;dt_range=[0.01,0.01],variables=same_rt)
        other=JuBat.solve_phase(fresh,JuBat.PHASE_REST,0.03,a;dt_range=[0.01,0.01],variables=new_rt)
        aa=numerical_result(same.solve_result);bb=numerical_result(other.solve_result)
        for key in keys(aa)
            aa[key]==bb[key] || println("C_RESULT_EQUALITY key=",key," isequal=",isequal(aa[key],bb[key])," value=",aa[key])
        end
        @test isequal(aa,bb)
        @test state_numbers(same.final_state)==state_numbers(other.final_state)
        @test state_numbers(same.final_state)==state_numbers(same_rt["accepted"])
        @test state_numbers(other.final_state)==state_numbers(new_rt["accepted"])
        @test same_rt["czm_workspace"] !== new_rt["czm_workspace"]
        @test state_numbers(a)==old
    end
end

@testset "C real mechanical solver failure publishes only the initial CSV state" begin
    c=fixture_c("geo");c.opt.czm.max_iter=1
    a=(y=JuBat.ModelInitialisation_MultiSPMe(c),mech=JuBat.MechState(c.mesh["czm"]),t_global=0.0)
    a.y[c.index["thermal2D temperature"]].=1.2
    before=state_numbers(a)
    rt=Dict{String,Any}()
    @test_throws "CZM solve did not converge" JuBat.with_mechanical_csv(c) do csv
        JuBat.advance_segment(c,a,csv,1,"single";variables=rt)
    end
    row=only(CSV.File(joinpath(c.opt.output_dir,"mechanical_steps.csv")))
    @test row.step==0 && row.time_s==a.t_global && ismissing(row.converged)
    @test state_numbers(rt["accepted"])==before
    @test state_numbers(a)==before
end

@testset "C cycling uses a copied seed and inherited temperature" begin
    p=JuBat.ChooseCell("Jellyroll")
    p.NE.cs0,p.PE.cs0=JuBat.compute_cs0_from_soc(p,0.65)
    c=fixture_c("gp";param=p);rt=Dict{String,Any}();seed=JuBat.MechState(c.mesh["czm"]);before=mech_numbers(seed)
    c.opt.cycle=JuBat.CycleOption(n_cycles=1,t_charge=0.03,t_rest1=0.03,t_discharge=0.03,t_rest2=0.03,
        dt_cycle=[0.01,0.01],verbose=false,save_detailed=true)
    old_current=c.opt.Current;old_time=copy(c.opt.time);old_dt=copy(c.opt.dt)
    r=JuBat.Solve(c;mechanical_seed=seed,variables=rt)
    @test r.n_cycles==1
    @test mech_numbers(seed)==before
    @test r.final_mech !== rt["accepted"].mech
    @test mech_numbers(r.final_mech)==mech_numbers(rt["accepted"].mech)
    @test c.opt.Current===old_current && c.opt.time==old_time && c.opt.dt==old_dt
end

@testset "C active plastic checkpoint carries and unloads" begin
    # Generate the original opposite-sign SOC load on the actual ntheta=8
    # production path. The old partial snapshot omitted required GP history.
    c=fixture_c("geo");c.opt.czm.winding_prestress=false
    c.opt.czm.iter_method="load_substep";c.opt.czm.max_iter=200;c.opt.czm.tol=1e-8
    m=c.mesh["czm"];ms=JuBat.MechState(m)
    ne=size(m.bulk_element,1);w=JuBat.CZMWorkspace(m,c.param)
    eig=(dT=zeros(ne),Δsn=fill(-1.0,ne),Δsp=fill(1.0,ne))
    for _ in 1:2
        # dt=0 at sample time 0 is an explicit static fixture, not a physical-time step.
        boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,c.opt.czm)
        bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
        seeded=JuBat.solve_czm_step(m, c.param, ms;
            czm=(;load=JuBat.MechanicalLoad(m;dT=eig.dT,Δsoc_n=eig.Δsn,Δsoc_p=eig.Δsp,
            F_ext=zeros(length(ms.u_prev)),dt_seconds=0.0,sample_time_seconds=0.0),options=c.opt.czm,workspace=w,
                prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
        @test seeded.converged
    end
    @test ms.mechanics_initialized
    @test size(ms.gp_damage_states)==(length(m.cohesive_elements),length(JuBat.NCweight(m.czm_submesh.mesh_bonded.gs.order)[1]))
    @test size(ms.plastic_states)==(ne,4)
    JuBat.ensure_node_ref!(c,ms)
    println("C_ACTIVE_RESTORE max_kappa=",maximum(s.kappa for s in ms.plastic_states)," max_D=",maximum(s.D for s in ms.damage_states))
    @test maximum(s.kappa for s in ms.plastic_states)>0
    a=(y=copy((c.opt.per_element_spme ? JuBat.ModelInitialisation_MultiSPMe(c) : JuBat.ModelInitialisation(c))),mech=deepcopy(ms),t_global=0.0)
    a=(;a...,t_global=0.1)
    before=state_numbers(a);rt=Dict{String,Any}()
    r=JuBat.solve_phase(c,JuBat.PHASE_REST,0.0,a;dt_range=[0.01,0.01],variables=rt)
    @test mech_numbers(r.final_state.mech)==mech_numbers(ms)
    @test r.final_state.mech.node_ref !== ms.node_ref
    @test maximum(s.kappa for s in r.final_state.mech.plastic_states)==maximum(s.kappa for s in ms.plastic_states)
    @test state_numbers(a)==before
    fresh=fixture_c("geo");fresh.opt.czm.winding_prestress=false
    fresh.opt.czm.iter_method="load_substep";fresh.opt.czm.max_iter=200;fresh.opt.czm.tol=1e-8
    same=JuBat.solve_phase(c,JuBat.PHASE_REST,0.02,a;dt_range=[0.01,0.01])
    other=JuBat.solve_phase(fresh,JuBat.PHASE_REST,0.02,a;dt_range=[0.01,0.01])
    @test same.final_state.mech.mechanics_initialized
    @test maximum(s.kappa for s in same.final_state.mech.plastic_states)>=maximum(s.kappa for s in ms.plastic_states)
    @test state_numbers(same.final_state)==state_numbers(other.final_state)
    @test isequal(numerical_result(same.solve_result),numerical_result(other.solve_result))
end

@testset "C constitutive nonzero damage seed survives model evaluation" begin
    c=fixture_c("gp");m=c.mesh["czm"];ms=JuBat.MechState(m)
    G=JuBat.gp_history_for_step(ms,m)
    e=1;ip=JuBat.collector_params(c.param,m.cohesive_elements[e].interface_type)
    _,_,peak=JuBat.cohesive_response(JuBat.BilinearCohesiveLaw(ip,"model1"),
        (1.5ip.δ_0,0.0),JuBat.DamageState(),JuBat.CohesiveStepData(1.0,false))
    @test 0<peak.D<1
    for g in axes(G,2);G[e,g]=JuBat.clone_damage_state(peak);end
    ms.gp_damage_states=G
    ms.damage_states=JuBat.aggregate_gp_damage_states(G,JuBat.NCweight(m.czm_submesh.mesh_bonded.gs.order)[1])
    a=(y=copy((c.opt.per_element_spme ? JuBat.ModelInitialisation_MultiSPMe(c) : JuBat.ModelInitialisation(c))),mech=deepcopy(ms),t_global=0.0);before=state_numbers(a)
    vars=JuBat.CallModel(c,copy(a.y),0.0;jacobi="update",mech=a.mech)[4]
    expected=JuBat.map_czm_damage_to_thermal(m,a.mech.damage_states,size(c.mesh["thermal2D"].element,1),c.param)
    @test max(maximum(expected.Dp), maximum(expected.Dn))>0
    areas=c.mesh["thermal2D element area"]
    @test vars["thermal2D branch material fraction"]==areas./sum(areas)
    r=JuBat.solve_phase(c,JuBat.PHASE_REST,0.02,a;dt_range=[0.01,0.01])
    @test all(n.D>=old.D for (n,old) in zip(r.final_state.mech.gp_damage_states,a.mech.gp_damage_states))
    @test r.final_state.mech.mechanics_initialized
    @test state_numbers(a)==before
    fresh=fixture_c("gp")
    rr=JuBat.solve_phase(fresh,JuBat.PHASE_REST,0.02,a;dt_range=[0.01,0.01])
    @test state_numbers(r.final_state)==state_numbers(rr.final_state)
    @test isequal(numerical_result(r.solve_result),numerical_result(rr.solve_result))
end
end

@testset "Plain state input copying and voltage fail-fast" begin
    @test all(!isdefined(JuBat,n) for n in (:AcceptedState,:AcceptedStamp,:PhaseInputs,:initial_accepted_state,:phase_inputs,:replace_accepted,:accepted_from_step))
    p=JuBat.ChooseCell("Jellyroll");o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,thermalmodel="none",per_element_spme=false)
    o.Current=_ ->0.5;o.time=[0.0,0.02];o.dt=[0.01,0.01];o.dtType="constant"
    c=JuBat.SetCase(p,o);c.opt.y0=copy(JuBat.ModelInitialisation(c));seed=copy(c.opt.y0)
    valid=JuBat.Solve(c;return_final_state=true)
    @test valid["final_state"].y !== c.opt.y0 && c.opt.y0==seed
    # A real electrochemical module can produce non-finite voltage with finite y;
    # the numerical-entry guard must stop before history/accepted publication.
    c.param.NE.U=x->NaN;rt=Dict{String,Any}()
    @test_throws ErrorException JuBat.Solve(c;variables=rt)
    @test isempty(rt)
    c=fixture_c("gp");m=c.mesh["czm"];ms=JuBat.MechState(m);w=JuBat.CZMWorkspace(m,c.param);ne=size(m.bulk_element,1)
    @test !ms.mechanics_initialized
    boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,c.opt.czm)
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    r=JuBat.solve_czm_step(m, c.param, ms;
        czm=(;load=JuBat.MechanicalLoad(m;dT=zeros(ne),Δsoc_n=zeros(ne),Δsoc_p=zeros(ne),
            F_ext=zeros(2size(m.node,1)),dt_seconds=0.02,sample_time_seconds=0.0),options=c.opt.czm,workspace=w,
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
    @test r.converged && ms.mechanics_initialized
    @test all(iszero(s.D) for s in ms.gp_damage_states)
end
@testset "Initialized mechanics never reconstructs missing histories" begin
    c=fixture_c("gp");m=c.mesh["czm"];w=JuBat.CZMWorkspace(m,c.param);n=size(m.bulk_element,1);z=zeros(n)
    ms=JuBat.MechState(m)
    boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,c.opt.czm)
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    r=JuBat.solve_czm_step(m, c.param, ms;
        czm=(;load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=zeros(2size(m.node,1)),dt_seconds=0.02,sample_time_seconds=0.0),options=c.opt.czm,workspace=w,
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
    @test r.converged && ms.mechanics_initialized && ms.gp_damage_states!==nothing
    @test all(iszero(s.D) for s in ms.gp_damage_states)
    bad=deepcopy(ms);bad.gp_damage_states=nothing;before=mech_numbers(bad)
    boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,c.opt.czm)
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    @test_throws ArgumentError JuBat.solve_czm_step(m, c.param, bad;
        czm=(;load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=zeros(2size(m.node,1)),dt_seconds=0.02,sample_time_seconds=0.02),options=c.opt.czm,workspace=w,
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
    @test mech_numbers(bad)==before
    c=fixture_c("geo");c.opt.czm.winding_prestress=false;m=c.mesh["czm"];w=JuBat.CZMWorkspace(m,c.param);n=size(m.bulk_element,1);z=zeros(n);ms=JuBat.MechState(m)
    boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,c.opt.czm)
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    r=JuBat.solve_czm_step(m, c.param, ms;
        czm=(;load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=zeros(2size(m.node,1)),dt_seconds=0.02,sample_time_seconds=0.0),options=c.opt.czm,workspace=w,
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
    @test r.converged && ms.mechanics_initialized && ms.plastic_states!==nothing
    bad=deepcopy(ms);bad.plastic_states=nothing;before=mech_numbers(bad)
    boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,c.opt.czm)
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    @test_throws ArgumentError JuBat.solve_czm_step(m, c.param, bad;
        czm=(;load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=zeros(2size(m.node,1)),dt_seconds=0.02,sample_time_seconds=0.02),options=c.opt.czm,workspace=w,
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
    @test mech_numbers(bad)==before
    c=fixture_c("geo");m=c.mesh["czm"];w=JuBat.CZMWorkspace(m,c.param);n=size(m.bulk_element,1);z=zeros(n);ms=JuBat.MechState(m);before=mech_numbers(ms)
    boundary = JuBat.resolve_mechanical_bc(c.mesh["mechanical boundary nodes"].czm,m.node,c.opt.czm)
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    @test_throws ArgumentError JuBat.solve_czm_step(m, c.param, ms;
        czm=(;load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=zeros(2size(m.node,1)),dt_seconds=0.02,sample_time_seconds=0.0),options=c.opt.czm,workspace=w,
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
    @test mech_numbers(ms)==before
    y=JuBat.ModelInitialisation_MultiSPMe(c)
    r=JuBat.update_czm_damage!(c,ms,y;dt_seconds=0.02,sample_time_seconds=0.0,czm_workspace=w)
    @test r.converged && ms.mechanics_initialized && ms.winding_prestress!==nothing
    @test any(any(!iszero(v) for v in s) for s in ms.winding_prestress)
    bad=deepcopy(ms);bad.winding_prestress=nothing;before=mech_numbers(bad)
    @test_throws ArgumentError JuBat.update_czm_damage!(c,bad,y;dt_seconds=0.02,sample_time_seconds=0.0,czm_workspace=w)
    @test mech_numbers(bad)==before
end
