using Test, LinearAlgebra, Serialization, CSV, DelimitedFiles

include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat
include(joinpath(@__DIR__, "..", "example", "cycling_csv_time.jl"))

const OUT77=normpath(joinpath(@__DIR__,"..","output","test_czm_output77"))

function output77_fixture(; viscous=true, factors=(1.05,1.05), method="gp_basic",
        model="mix", tangent=0.0, geo=false, plasticity=false)
    case=JuBat.SetCase(JuBat.ChooseCell("Jellyroll"),JuBat.Option())
    mesh,_=JuBat.create_unit_czm_strip(case.param;gsorder=2)
    selected=1
    element=mesh.cohesive_elements[selected]
    pins=Dict{Int64,Symbol}(n=>:fixed_xy for n in axes(mesh.node,1)
        if !(n in element.nodes_top))
    boundary=JuBat.MechanicalBoundary(pins,mesh.node,Dict{Int64,Vector{Symbol}}(),
        Set{Int64}(),Set{Int64}(),Set{Int64}(),Set{Int64}(),0,0,0,0)
    ms=JuBat.MechState(mesh)
    gp=JuBat.gp_history_for_step(ms,mesh)
    _,normal,tangent_vector,_=JuBat.cohesive_local_frame(mesh,element)
    ip=JuBat.collector_params(case.param,element.interface_type)
    for (node,factor) in zip(element.nodes_top,factors)
        ms.u_prev[2node-1:2node] .= ip.δ_c * case.param.scale.δ_czm / case.param.scale.L .*
            (factor .* normal .+ tangent .* tangent_vector)
    end
    z=zeros(size(mesh.bulk_element,1));eig=(dT=z,Δsn=z,Δsp=z)
    committed,trial=JuBat.prepare_plastic_state_buffers(ms,mesh,plasticity)
    beta=viscous ? 1/6 : 1.0
    _,force,_,_=JuBat.assemble_coupled_system(mesh,ms.u_prev,case.param;
        czm=(;workspace=JuBat.CZMWorkspace(mesh,case.param),gp_damage_states=gp,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,
            visc_beta=beta,options=(;model,geo_nonlinear=geo,j2_plasticity=plasticity),
            eigenstrain=geo ? eig : nothing,committed_plastic_states=committed,
            trial_plastic_states=trial,prestress=nothing))
    force=copy(force)
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(boundary)
    force[bc_dofs] .= 0.0
    options=JuBat.CzmOptions(iter_method=method,model=model,geo_nonlinear=geo,j2_plasticity=plasticity,
        viscous_enabled=viscous,viscous_tau=5.0,tol=1e-8)
    result=JuBat.solve_czm_step(mesh, case.param, ms;
        czm=(;load=JuBat.MechanicalLoad(mesh;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=force,dt_seconds=1.0,sample_time_seconds=0.0),options=options,workspace=JuBat.CZMWorkspace(mesh,case.param),
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
    case.mesh["czm"]=mesh
    (;case,mesh,ms,result,selected,options,boundary)
end

function output77_snapshot(f; time_s=1.0,cycle=1,phase="discharge")
    JuBat.CZMSnapshot(f.result,f.ms,f.mesh,f.case.param;
        time_s=time_s,mechanical_dt_s=1.0,cycle=cycle,phase=phase,
        method=f.options.iter_method,czm_model=f.options.model,plasticity=f.options.j2_plasticity,
        czm_workspace=JuBat.CZMWorkspace(f.mesh,f.case.param))
end

function output77_csv_result(snaps)
    phase=(t_start=7.0,duration=3.0)
    (;cycle_results=[(cycle_idx=1,discharge=phase,rest1=nothing,charge=nothing,rest2=nothing)],
        czm_snapshots=snaps)
end

output77_variables()=Dict{String,Union{Array{Float64},Float64}}()
function output77_bytes(value)
    io=IOBuffer();serialize(io,value);take!(io)
end

@testset "77 CZM result and snapshot publication" begin
@testset "77 production viscous state must travel with its output" begin
    f=output77_fixture()
    @test f.result.converged
    @test f.result.damage[f.selected] == 1.0
    @test f.ms.damage_states[f.selected].D_visc ≈ 1/6
    @test !f.ms.damage_states[f.selected].fractured
    @test f.result.traction_n[f.selected] > 0.0
    @test hasproperty(f.result,:fractured)
    @test hasproperty(f.result,:damage_visc)
    # Same D is insufficient to identify the same physical state: viscous
    # relaxation can change traction and fracture without changing D_eq.
    wrong=JuBat.clone_damage_states(f.ms.damage_states)
    wrong[f.selected].D_visc=1.0;wrong[f.selected].fractured=true
    @test_throws ArgumentError JuBat.czm_output_to_variables(f.result,
        output77_variables();committed_states=wrong)
end

@testset "77 public physical output rejects failure and malformed fields" begin
    f=output77_fixture()
    bad=deepcopy(f.result);bad.converged=false
    @test_throws ArgumentError JuBat.czm_output_to_variables(bad,
        output77_variables();committed_states=f.ms.damage_states)
    bad=deepcopy(f.result);bad.traction_n[f.selected]=NaN
    @test_throws ArgumentError JuBat.czm_output_to_variables(bad,
        output77_variables();committed_states=f.ms.damage_states)
    bad=deepcopy(f.result);pop!(bad.separation_t)
    @test_throws DimensionMismatch JuBat.czm_output_to_variables(bad,
        output77_variables();committed_states=f.ms.damage_states)
end

@testset "77 element flags preserve near-saturation and model1 semantics" begin
    near=output77_fixture(;viscous=false,factors=(0.999,0.999))
    @test 0.99 < near.result.damage[near.selected] < 1.0
    @test !near.result.fractured[near.selected]
    @test near.result.damage_visc == near.result.damage
    broken=output77_fixture(;viscous=false,model="model1",tangent=0.1)
    @test broken.result.fractured[broken.selected]
    @test broken.result.damage_visc[broken.selected] == 1.0
    @test broken.result.traction_n[broken.selected] == 0.0
    @test broken.result.traction_t[broken.selected] > 0.0 # model1 keeps its elastic tangent response
    @test JuBat.czm_output_to_variables(broken.result,output77_variables();
        committed_states=broken.ms.damage_states)["czm n_fractured"] == count(broken.result.fractured)
    partial=output77_fixture(;viscous=false,factors=(1.05,0.8))
    @test count(p->p.fractured,partial.ms.gp_damage_states[partial.selected,:]) == 1
    @test !partial.result.fractured[partial.selected]
    @test !output77_snapshot(partial).fractured[partial.selected]
    for (method,geo) in (("basic",false),("gp_basic",false),("load_substep",false),
            ("arc_length",false),("arc_length",true))
        f=output77_fixture(;viscous=false,factors=(0.0,0.0),method=method,geo=geo)
        @test f.result.converged
        @test f.result.damage_visc == [s.D_visc for s in f.ms.damage_states]
        @test f.result.fractured == [s.fractured for s in f.ms.damage_states]
        @test f.result.displacement !== f.ms.u_prev
    end
end

@testset "77 snapshot captures nonuniform current GP response without advancing history" begin
    f=output77_fixture(;viscous=false,factors=(0.01,0.8))
    before=output77_bytes(f.ms);result_before=output77_bytes(f.result)
    s=output77_snapshot(f)
    @test output77_bytes(f.ms) == before
    @test output77_bytes(f.result) == result_before
    @test s.gp_damage_states[f.selected,1] !== f.ms.gp_damage_states[f.selected,1]
    @test s.displacement !== f.result.displacement && s.damage !== f.result.damage
    @test s.damage_visc !== f.result.damage_visc && s.fractured !== f.result.fractured
    @test s.gp_separation_n[f.selected,1] != s.gp_separation_n[f.selected,2]
    ip=JuBat.collector_params(f.case.param,f.mesh.cohesive_elements[f.selected].interface_type)
    @test s.gp_separation_n[f.selected,:] ≈ [0.01,0.8].*ip.δ_c
    weights,_=JuBat.NCweight(2)
    for (gp,element) in ((s.gp_separation_n,s.separation_n),(s.gp_separation_t,s.separation_t),
            (s.gp_traction_n,s.traction_n),(s.gp_traction_t,s.traction_t))
        @test vec(gp*weights/sum(weights)) ≈ element rtol=1e-14 atol=1e-14
    end
    @test s.bulk_kappa === nothing && !s.plasticity
    vars=JuBat.czm_output_to_variables(f.result,output77_variables();committed_states=f.ms.damage_states)
    vars["czm damage"][1]=-1.0;vars["czm traction normal"][1]=-1.0
    @test output77_bytes(f.result) == result_before && output77_bytes(f.ms) == before
    # A real unloading solve retains history peaks while its current opening falls.
    target=0.5f.ms.u_prev
    _,force,_,_=JuBat.assemble_coupled_system(f.mesh,target,f.case.param;
        czm=(;workspace=JuBat.CZMWorkspace(f.mesh,f.case.param),
            gp_damage_states=f.ms.gp_damage_states,gp_trial_states=nothing,
            gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
            options=(;model="mix",geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,
            trial_plastic_states=nothing,prestress=nothing))
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(f.boundary)
    force=copy(force);force[bc_dofs].=0.0
    z=zeros(size(f.mesh.bulk_element,1))
    r=JuBat.solve_czm_step(f.mesh, f.case.param, f.ms;
        czm=(;load=JuBat.MechanicalLoad(f.mesh;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=force,dt_seconds=1.0,sample_time_seconds=1.0),options=f.options,workspace=JuBat.CZMWorkspace(f.mesh,f.case.param),
            prestress=nothing,boundary=f.boundary,bc_dofs,bc_vals))
    current_f=(;f...,result=r)
    current=output77_snapshot(current_f;time_s=2.0)
    @test current.gp_separation_n[f.selected,2] < current.gp_damage_states[f.selected,2].δ_max_n
    @test s.gp_damage_states[f.selected,2].δ_max_n == current.gp_damage_states[f.selected,2].δ_max_n
    @test s.displacement != current.displacement
    current_vars=JuBat.czm_output_to_variables(r,output77_variables();committed_states=f.ms.damage_states)
    @test only(current_vars["czm δ_max_eff"]) == maximum(p.δ_max_eff for p in f.ms.damage_states)
    @test maximum(current_vars["czm separation effective"]) < only(current_vars["czm δ_max_eff"])
    # The exact mechanical mesh is checked before the @inbounds COH loop.
    bad=deepcopy(current_f);resize!(bad.result.displacement,2);resize!(bad.ms.u_prev,2)
    @test_throws DimensionMismatch output77_snapshot(bad)
    missing=deepcopy(current_f);missing.ms.gp_damage_states=nothing
    @test_throws ArgumentError output77_snapshot(missing)
end

@testset "77 bulk kappa uses actual bulk GP history and independent topology" begin
    f=output77_fixture(;viscous=false,factors=(0.0,0.0),geo=true,plasticity=true)
    @test f.result.converged
    s=output77_snapshot(f)
    @test s.plasticity && s.bulk_kappa !== nothing
    @test size(s.bulk_kappa) == (size(f.mesh.bulk_element,1),4)
    @test s.bulk_kappa == map(p->p.kappa,f.ms.plastic_states)
    @test size(s.bulk_kappa) != size(s.gp_damage_states)
    f.ms.plastic_states[1,1].kappa=0.25
    @test s.bulk_kappa[1,1] == 0.0
    missing=deepcopy(f);missing.ms.plastic_states=nothing
    @test_throws ArgumentError output77_snapshot(missing)
    empty_bulk=deepcopy(s);empty_bulk.bulk_kappa=zeros(0,4)
    @test_throws DimensionMismatch JuBat.check_czm_snapshot(empty_bulk)
end

@testset "77 actual shared CSV writer preserves original columns and explicit new sources" begin
    f=output77_fixture()
    s=output77_snapshot(f)
    result=output77_csv_result([s]);before=output77_bytes(f.ms)
    out=joinpath(OUT77,"valid")
    mapped=write_result_csv(f.case,out,result;cohesive_long=true)
    @test only(mapped).time_s == 8.0
    long=collect(CSV.File(joinpath(out,"cohesive_damage.csv")))
    @test collect(propertynames(first(long)))[1:9] == [:cycle,:phase,:time_s,:coh_id,:D,:sep_n_m,:sep_t_m,:traction_n_Pa,:traction_t_Pa]
    scale=f.case.param.scale;row=long[f.selected]
    @test row.D == s.damage[f.selected] && row.D_visc == s.damage_visc[f.selected]
    @test row.fractured == s.fractured[f.selected]
    @test row.sep_n_m ≈ s.separation_n[f.selected]*scale.δ_czm
    @test row.traction_n_Pa ≈ s.traction_n[f.selected]*scale.σ_czm
    for (file,values) in (("damage",s.damage),("sep_n",s.separation_n.*scale.δ_czm),
            ("sep_t",s.separation_t.*scale.δ_czm),("traction_n",s.traction_n.*scale.σ_czm),
            ("traction_t",s.traction_t.*scale.σ_czm),("damage_visc",s.damage_visc))
        data=readdlm(joinpath(out,"$(file)_history_cyc1.csv"),',',Float64;skipstart=1)
        @test data[1,1] == 8.0
        @test vec(data[1,2:end]) ≈ values
    end
    gp=collect(CSV.File(joinpath(out,"cohesive_gp_history.csv")))
    @test length(gp) == length(s.gp_damage_states)
    @test [(r.coh_id,r.gp_id) for r in gp] == [(e,g) for e in axes(s.gp_damage_states,1) for g in axes(s.gp_damage_states,2)]
    for r in gp
        @test r.D_visc == s.gp_damage_states[r.coh_id,r.gp_id].D_visc
        @test r.sep_n_m ≈ s.gp_separation_n[r.coh_id,r.gp_id]*scale.δ_czm
        @test r.traction_n_Pa ≈ s.gp_traction_n[r.coh_id,r.gp_id]*scale.σ_czm
        @test r.mechanical_dt_s == s.mechanical_dt_s
        @test r.czm_model == s.czm_model && r.plasticity_enabled == s.plasticity
    end
    @test isempty(CSV.File(joinpath(out,"bulk_plastic_history.csv")))
    @test output77_bytes(f.ms) == before
    previous=read(joinpath(out,"cohesive_damage.csv"))
    bad=deepcopy(s);bad.converged=false
    @test_throws ArgumentError write_result_csv(f.case,out,output77_csv_result([bad]);cohesive_long=true)
    @test read(joinpath(out,"cohesive_damage.csv")) == previous
    fresh=joinpath(OUT77,"invalid_fresh")
    @test_throws ArgumentError write_result_csv(f.case,fresh,output77_csv_result([bad]))
    @test !ispath(fresh)
    malformed=deepcopy(s);malformed.gp_traction_n[1,1]=NaN
    @test_throws ArgumentError write_result_csv(f.case,fresh,output77_csv_result([malformed]))
    contradictory=deepcopy(s);contradictory.gp_traction_n[1,1]+=1.0
    @test_throws ArgumentError write_result_csv(f.case,fresh,output77_csv_result([contradictory]))
    missing=deepcopy(s);missing.plasticity=true
    @test_throws ArgumentError write_result_csv(f.case,fresh,output77_csv_result([missing]))
    zero=output77_fixture(;viscous=false,factors=(0.0,0.0))
    other_rule=output77_snapshot(zero)
    n=length(other_rule.damage)
    other_rule.gp_damage_states=[JuBat.DamageState() for _ in 1:n, _ in 1:3]
    other_rule.gp_points=JuBat.NCweight(3)[2]
    other_rule.gp_separation_n=zeros(n,3);other_rule.gp_separation_t=zeros(n,3)
    other_rule.gp_traction_n=zeros(n,3);other_rule.gp_traction_t=zeros(n,3)
    @test JuBat.check_czm_snapshot(other_rule) === other_rule
    @test_throws DimensionMismatch write_result_csv(zero.case,fresh,output77_csv_result([other_rule]))
    @test !ispath(fresh)
    plastic=output77_fixture(;viscous=false,factors=(0.0,0.0),geo=true,plasticity=true)
    ps=output77_snapshot(plastic)
    write_result_csv(plastic.case,joinpath(OUT77,"plastic"),output77_csv_result([ps]))
    bulk=collect(CSV.File(joinpath(OUT77,"plastic","bulk_plastic_history.csv")))
    @test length(bulk) == length(ps.bulk_kappa)
    @test all(r.kappa == ps.bulk_kappa[r.bulk_elem_id,r.gp_id] for r in bulk)
end

@testset "77 Solve snapshots record every accepted interval in physical seconds" begin
    o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,
        thermalmodel="distributed2D",thermal_enabled=true,per_element_spme=true)
    o.mechanicalmodel="none";o.Current=_ -> 0.5;o.time=[0.0,0.025]
    o.dt=[0.01,0.01];o.dtType="constant"
    o.czm.enabled=true;o.czm.iter_method="gp_basic"
    c=JuBat.SetCase(JuBat.ChooseCell("Jellyroll"),o)
    md=JuBat.jellyroll_collector_seed_mesh(c.param;nθ=8,gsorder=2,czm_enabled=true)
    c=JuBat.setup_thermal2D_mesh(c,md)
    c.mesh["czm"]=JuBat.create_czm_mesh(md.czm_submesh,c.mesh["thermal2D"])
    c.mesh["mechanical boundary nodes"] = (
        bonded=JuBat.mechanical_boundary_nodes(md.czm_submesh.mesh_bonded,
            md.czm_submesh.mesh_bonded.element,md.czm_submesh,c.param),
        czm=JuBat.mechanical_boundary_nodes(c.mesh["czm"],
            c.mesh["czm"].bulk_element,md.czm_submesh,c.param))
    shots=JuBat.CZMSnapshot[];rt=Dict{String,Any}()
    result=JuBat.Solve(c;czm_snapshots=shots,variables=rt,return_final_state=true)
    times=vec(result["time [s]"])
    mechanical_seconds=[s.mechanical_dt_s for s in shots]
    @test [s.time_s for s in shots]==times[2:end]
    @test mechanical_seconds ≈ diff(times) rtol=0 atol=1e-15
    @test mechanical_seconds ≈ [36e-6,0.01,0.01,0.004964] rtol=0 atol=1e-15
    @test sum(mechanical_seconds) ≈ 0.025 rtol=16eps(Float64)
    @test shots[end].time_s == 0.025
    @test result["final_state"].t_global == 0.025
    @test all(s.czm_model==o.czm.model && s.bulk_kappa===nothing for s in shots)
    accepted_before=output77_bytes(rt["accepted"])
    shots[end].displacement[1]+=1.0
    shots[end].gp_damage_states[1,1].D=0.5
    @test output77_bytes(rt["accepted"]) == accepted_before
end
end
