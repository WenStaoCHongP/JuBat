using Test, LinearAlgebra, Serialization, CSV

include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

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
    options=JuBat.CzmOptions(enabled=true,iter_method=method,model=model,geo_nonlinear=geo,j2_plasticity=plasticity,
        viscous_enabled=viscous,viscous_tau=5.0,tol=1e-8)
    result=JuBat.solve_czm_step(mesh, case.param, ms;
        czm=(;load=JuBat.MechanicalLoad(mesh;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=force,dt_seconds=1.0,sample_time_seconds=0.0),options=options,workspace=JuBat.CZMWorkspace(mesh,case.param),
            prestress=nothing,boundary=boundary,bc_dofs,bc_vals))
    case.mesh["czm"]=mesh
    case.opt.czm=options
    (;case,mesh,ms,result,selected,options,boundary)
end

function output77_prepare(f; time_s=1.0,stress=nothing)
    JuBat.prepare_mechanical_csv_step(f.case,f.ms,stress;
        cycle=1,phase="discharge",step=1,time_s,phase_time_s=time_s,mechanical_dt_s=1.0,
        workspace=JuBat.CZMWorkspace(f.mesh,f.case.param),result=f.result)
end

function output77_write(f, label;time_s=1.0,stress=nothing)
    report=output77_prepare(f;time_s,stress)
    directory=joinpath(OUT77,label)
    f.case.opt.output_dir=directory
    JuBat.with_mechanical_csv(f.case) do writer
        JuBat.publish_mechanical_csv_step!(writer, report.tables)
    end
    return directory
end

output77_rows(directory,file) = collect(CSV.File(joinpath(directory,file*".csv")))

output77_variables()=Dict{String,Union{Array{Float64},Float64}}()
function output77_bytes(value)
    io=IOBuffer();serialize(io,value);take!(io)
end

@testset "77 CZM result and CSV publication" begin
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
    damage=output77_rows(output77_write(partial,"partial"),"cohesive_damage")
    @test !damage[partial.selected].fractured
    for (method,geo) in (("basic",false),("gp_basic",false),("load_substep",false),
            ("arc_length",false),("arc_length",true))
        f=output77_fixture(;viscous=false,factors=(0.0,0.0),method=method,geo=geo)
        @test f.result.converged
        @test f.result.damage_visc == [s.D_visc for s in f.ms.damage_states]
        @test f.result.fractured == [s.fractured for s in f.ms.damage_states]
        @test f.result.displacement !== f.ms.u_prev
    end
end

@testset "77 CSV captures nonuniform current GP response without advancing history" begin
    f=output77_fixture(;viscous=false,factors=(0.01,0.8))
    before=output77_bytes(f.ms);result_before=output77_bytes(f.result)
    directory=output77_write(f,"nonuniform")
    gp=filter(row->row.element==f.selected,output77_rows(directory,"cohesive_gp_history"))
    damage=output77_rows(directory,"cohesive_damage")[f.selected]
    displacement=read(joinpath(directory,"displacement.csv"))
    @test output77_bytes(f.ms) == before
    @test output77_bytes(f.result) == result_before
    @test [row.D for row in gp]==[g.D for g in f.ms.gp_damage_states[f.selected,:]]
    @test gp[1].separation_n_m != gp[2].separation_n_m
    ip=JuBat.collector_params(f.case.param,f.mesh.cohesive_elements[f.selected].interface_type)
    @test [row.separation_n_m for row in gp] ≈ [0.01,0.8].*ip.δ_c.*f.case.param.scale.δ_czm
    weights,_=JuBat.NCweight(2)
    for key in (:separation_n_m,:separation_t_m,:traction_n_Pa,:traction_t_Pa)
        @test sum(weights .* [row[key] for row in gp])/sum(weights) ≈ damage[key] rtol=1e-14 atol=1e-14
    end
    @test isempty(output77_rows(directory,"bulk_plastic_history")) && all(row->!row.plasticity_enabled,gp)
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
    unloaded=output77_write(current_f,"unloaded";time_s=2.0)
    current=only(filter(row->row.element==f.selected && row.gp==2,output77_rows(unloaded,"cohesive_gp_history")))
    @test current.separation_n_m < current.delta_max_n_m
    @test gp[2].delta_max_n_m == current.delta_max_n_m
    current_displacement=output77_rows(unloaded,"displacement")
    @test [x for row in current_displacement for x in (row.ux_m,row.uy_m)] !=
        [x for row in output77_rows(directory,"displacement") for x in (row.ux_m,row.uy_m)]
    @test read(joinpath(directory,"displacement.csv"))==displacement
    current_vars=JuBat.czm_output_to_variables(r,output77_variables();committed_states=f.ms.damage_states)
    @test only(current_vars["czm δ_max_eff"]) == maximum(p.δ_max_eff for p in f.ms.damage_states)
    @test maximum(current_vars["czm separation effective"]) < only(current_vars["czm δ_max_eff"])
    # The exact mechanical mesh is checked before the @inbounds COH loop.
    bad=deepcopy(current_f);resize!(bad.result.displacement,2);resize!(bad.ms.u_prev,2)
    @test_throws DimensionMismatch output77_prepare(bad)
    missing=deepcopy(current_f);missing.ms.gp_damage_states=nothing
    @test_throws ArgumentError output77_prepare(missing)
end

@testset "77 bulk kappa uses actual bulk GP history and independent topology" begin
    f=output77_fixture(;viscous=false,factors=(0.0,0.0),geo=true,plasticity=true)
    @test f.result.converged
    directory=output77_write(f,"plastic")
    bulk=output77_rows(directory,"bulk_plastic_history")
    n=size(f.mesh.bulk_element,1)
    @test [(r.bulk_elem_id,r.gp_id) for r in bulk]==[(e,g) for e in 1:n for g in 1:4]
    @test all(r.kappa==f.ms.plastic_states[r.bulk_elem_id,r.gp_id].kappa for r in bulk)
    @test length(bulk)!=length(f.ms.gp_damage_states)
    @test only(output77_rows(directory,"mechanical_steps")).plasticity_enabled
    f.ms.plastic_states[1,1].kappa=0.25
    @test first(output77_rows(directory,"bulk_plastic_history")).kappa == 0.0
    missing=deepcopy(f);missing.ms.plastic_states=nothing
    @test_throws ArgumentError output77_prepare(missing)
    empty_bulk=deepcopy(f);empty_bulk.ms.plastic_states=empty_bulk.ms.plastic_states[1:0,:]
    @test_throws DimensionMismatch output77_prepare(empty_bulk)
end

@testset "77 shared CSV writer exports dimensional responses and accepted histories" begin
    f=output77_fixture()
    before=output77_bytes(f.ms)
    stress=JuBat.compute_macro_stress(f.mesh,f.case.param,f.ms;plasticity=false)
    out=output77_write(f,"valid";stress)
    summary=only(output77_rows(out,"mechanical_steps"))
    @test summary.time_s == summary.phase_time_s == summary.mechanical_dt_s == 1.0
    @test summary.converged && summary.iterations==f.result.iterations
    @test summary.residual_norm==f.result.residual_norm
    long=output77_rows(out,"cohesive_damage")
    @test collect(propertynames(first(long)))[1:6] == [:cycle,:phase,:step,:time_s,:phase_time_s,:mechanical_dt_s]
    scale=f.case.param.scale
    @test [row.element for row in long]==collect(eachindex(f.result.damage))
    @test [row.D for row in long]==f.result.damage
    @test [row.D_visc for row in long]==f.result.damage_visc
    @test [row.fractured for row in long]==f.result.fractured
    for (col,values) in ((:separation_n_m,f.result.separation_n.*scale.δ_czm),
            (:separation_t_m,f.result.separation_t.*scale.δ_czm),
            (:traction_n_Pa,f.result.traction_n.*scale.σ_czm),
            (:traction_t_Pa,f.result.traction_t.*scale.σ_czm))
        @test [row[col] for row in long] ≈ values
    end
    bulk=output77_rows(out,"bulk_stress")
    @test [r.von_Mises_Pa for r in bulk] ≈ stress.sigma_vm.*scale.σ_czm
    gp=output77_rows(out,"cohesive_gp_history")
    accepted=f.ms.gp_damage_states
    @test [(r.element,r.gp) for r in gp] == [(e,g) for e in axes(accepted,1) for g in axes(accepted,2)]
    _,points=JuBat.NCweight(2)
    for r in gp
        state=accepted[r.element,r.gp]
        @test r.D_visc==state.D_visc && r.delta_max_n_m ≈ state.δ_max_n*scale.δ_czm
        @test r.xi==points[r.gp]
        @test r.mechanical_dt_s==summary.mechanical_dt_s
        @test r.czm_model==f.options.model && !r.plasticity_enabled
    end
    @test isempty(output77_rows(out,"bulk_plastic_history"))
    @test output77_bytes(f.ms) == before
    previous=read(joinpath(out,"cohesive_damage.csv"))
    bad=deepcopy(f);bad.result.converged=false
    @test_throws ArgumentError output77_prepare(bad)
    @test read(joinpath(out,"cohesive_damage.csv")) == previous
    malformed=deepcopy(f);malformed.ms.gp_damage_states[1,1].δ_max_n=NaN
    @test_throws ArgumentError output77_prepare(malformed)
    contradictory=deepcopy(f);contradictory.result.traction_n[1]+=1.0
    @test_throws ArgumentError output77_prepare(contradictory)
    no_plastic=deepcopy(f);no_plastic.case.opt.czm.j2_plasticity=true
    @test_throws ArgumentError output77_prepare(no_plastic)
    other_rule=deepcopy(f)
    other_rule.ms.gp_damage_states=[JuBat.DamageState() for _ in eachindex(f.ms.damage_states), _ in 1:3]
    @test_throws DimensionMismatch output77_prepare(other_rule)
    @test_throws DimensionMismatch output77_prepare(f;stress=(;stress...,sigma_xx=Float64[]))
    @test_throws ArgumentError output77_prepare(f;stress=(;stress...,sigma_xx=fill(NaN,length(stress.sigma_xx))))
end

@testset "77 Solve CSV records every accepted interval in physical seconds" begin
    o=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,
        thermalmodel="distributed2D",thermal_enabled=true,per_element_spme=true)
    o.mechanicalmodel="none";o.Current=_ -> 0.5;o.time=[0.0,0.025]
    o.dt=[0.01,0.01];o.dtType="constant"
    o.czm.enabled=true;o.czm.iter_method="gp_basic"
    o.output_dir=joinpath(OUT77,"solve")
    c=JuBat.SetCase(JuBat.ChooseCell("Jellyroll"),o)
    md=JuBat.jellyroll_collector_seed_mesh(c.param;nθ=8,gsorder=2,czm_enabled=true)
    c=JuBat.setup_thermal2D_mesh(c,md)
    c.mesh["czm"]=JuBat.create_czm_mesh(md.czm_submesh,c.mesh["thermal2D"])
    c.mesh["mechanical boundary nodes"] = (
        bonded=JuBat.mechanical_boundary_nodes(md.czm_submesh.mesh_bonded,
            md.czm_submesh.mesh_bonded.element,md.czm_submesh,c.param),
        czm=JuBat.mechanical_boundary_nodes(c.mesh["czm"],
            c.mesh["czm"].bulk_element,md.czm_submesh,c.param))
    rt=Dict{String,Any}()
    result=JuBat.Solve(c;variables=rt,return_final_state=true)
    records=output77_rows(c.opt.output_dir,"mechanical_steps")
    times=vec(result["time [s]"])
    mechanical_seconds=[r.mechanical_dt_s for r in records[2:end]]
    @test [r.time_s for r in records]==times
    @test mechanical_seconds ≈ diff(times) rtol=0 atol=1e-15
    @test mechanical_seconds ≈ [36e-6,0.01,0.01,0.004964] rtol=0 atol=1e-15
    @test sum(mechanical_seconds) ≈ 0.025 rtol=16eps(Float64)
    @test last(records).time_s == 0.025
    @test result["final_state"].t_global == 0.025
    @test all(r.czm_model==o.czm.model && !r.plasticity_enabled for r in records)
    @test isempty(output77_rows(c.opt.output_dir,"bulk_plastic_history"))
    accepted_before=output77_bytes(rt["accepted"])
    displacement=filter(r->r.step==last(records).step,output77_rows(c.opt.output_dir,"displacement"))
    @test [value for row in displacement for value in (row.ux_m,row.uy_m)] ≈ result["final_state"].mech.u_prev.*c.param.scale.L
    result["final_state"].mech.u_prev[1]+=1.0
    result["final_state"].mech.gp_damage_states[1,1].D=0.5
    @test output77_bytes(rt["accepted"]) == accepted_before
end
end
