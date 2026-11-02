# Current exports contain external endpoints only; private continuation and injected-stop diagnostics are retired.
# One COH2D4 with two real Q4 hosts; paired normal nodal-force load/unload/reload.
# The elastic hosts provide real restoring stiffness; this is not a snap-back demonstration.
using LinearAlgebra, Serialization, SHA, Printf, TOML, Test

const ROOT_SC = normpath(joinpath(@__DIR__, ".."))
iseven(length(ARGS)) || error("usage: [--output-dir PATH]")
all(ARGS[i] == "--output-dir" for i in 1:2:length(ARGS)) || error("unknown option")
const CLI_SC = Dict(ARGS[i]=>ARGS[i+1] for i in 1:2:length(ARGS))
const OUT_SC = abspath(get(CLI_SC,"--output-dir",joinpath(ROOT_SC,"output","czm_single_element_cycle")))

function source_identity_sc()
    sources=[joinpath(dir,name) for (dir,_,names) in walkdir(joinpath(ROOT_SC,"src"))
        for name in names if endswith(name,".jl")]
    paths=sort(vcat(sources,[joinpath(ROOT_SC,"Project.toml"),joinpath(ROOT_SC,"Manifest.toml"),
        joinpath(@__DIR__,"czm_cycling.jl"),@__FILE__]))
    Dict(relpath(p,ROOT_SC)=>bytes2hex(sha256(read(p))) for p in paths)
end
const BEFORE_SC=source_identity_sc()
include(joinpath(ROOT_SC,"src","JuBat.jl"))
using .JuBat
bytes_sc(x)=(io=IOBuffer();serialize(io,x);take!(io))
write_toml_sc(path,data)=open(io->TOML.print(io,data),path,"w")
function write_csv_sc(path,rows)
    open(path,"w") do io
        isempty(rows) && return
        println(io,join(string.(keys(first(rows))),','))
        for row in rows
            println(io,join(string.(values(row)),','))
        end
    end
end

function parameters_sc()
    p=JuBat.ChooseCell("Jellyroll")
    # Same dimensional interface assignments and reference scales as czm_cycling.jl.
    for (ip,strength,stiffness,energy) in ((p.PCC,7.38e6,2.4e16,50.6),(p.NCC,8.28e6,1.2e16,12.4))
        ip.σ_max=ip.τ_max=strength
        ip.K_n=ip.K_t=stiffness
        ip.G_c=ip.G_c_t=energy
        ip.δ_0=ip.σ_max/ip.K_n; ip.δ_0_t=ip.τ_max/ip.K_t
        ip.δ_c=2ip.G_c/ip.σ_max; ip.δ_c_t=2ip.G_c_t/ip.τ_max
    end
    p.scale.σ_czm=p.PCC.σ_max
    p.scale.δ_czm=2p.PCC.G_c/p.PCC.σ_max
    p.scale.G_czm=p.scale.σ_czm*p.scale.δ_czm
    p.scale.K_czm=p.scale.σ_czm/p.scale.δ_czm
    p,JuBat.SetCase(p,JuBat.Option()).param
end

function fixture_sc(param,coating,collector,kind)
    a=getproperty(param,coating).thickness
    b=getproperty(param,collector).thickness
    W=a+b
    # x>0, interface y=0: native radial constraints fix x exactly and leave y free.
    node=[W -a; 2W -a; 2W 0.0; W 0.0; W 0.0; 2W 0.0; 2W b; W b]
    bulk=Int64[1 2 3 4;5 6 7 8]
    gs=JuBat.GetGS(bulk,node,2,"Q4")
    host=JuBat.Mesh("Q4",2,node,8,bulk,gs)
    sub=JuBat.CzmSubmesh(host,[coating,collector],[1,1],[1,1],Tuple{Int,Int}[],host,collect(1:8))
    coh=JuBat.CohesiveElement(1,Int64[4,3,6,5],Int64[4,3],Int64[5,6],W,kind,2,1)
    mesh=JuBat.CohesiveMesh(node,bulk,[coh],sub)
    modes=Dict{Int64,Symbol}(i=>:fixed_xy for i in (1,2,7,8))
    for i in (3,4,5,6)
        modes[i]=:radial
    end
    bc=JuBat.MechanicalBoundary(modes,node,Dict{Int64,Vector{Symbol}}(),
        Set{Int64}(),Set{Int64}(),Set{Int64}(),Set{Int64}(),0,0,0,0)
    mesh,bc,W,[a,b]
end

function run_material_sc(param_dim,param,coating,collector,kind)
    out=joinpath(OUT_SC,string(kind));mkpath(out)
    mesh,bc,W,heights=fixture_sc(param,coating,collector,kind)
    @assert size(mesh.bulk_element,1)==2 && length(mesh.cohesive_elements)==1 && size(mesh.node,1)==8
    _,normal,_,_=JuBat.cohesive_local_frame(mesh,only(mesh.cohesive_elements))
    @assert normal≈[0.0,1.0]
    dofs,vals=JuBat.mechanical_boundary_dofs(bc)
    probe=ones(16);JuBat.apply_czm_dirichlet!(probe,dofs,vals)
    @assert findall(!iszero,probe)==[6,8,10,12]
    ip=JuBat.collector_params(param,kind);dimip=getproperty(param_dim,collector)
    mods=[JuBat.moduli_of(param,m) for m in (coating,collector)]
    compliance=sum(h/(E/(1-nu^2)) for (h,(E,nu)) in zip(heights,mods))
    kb=1/compliance
    gapscale=param.scale.L/param.scale.δ_czm
    d0=ip.δ_0/gapscale;dc=ip.δ_c/gapscale;K=ip.K_n*gapscale
    strength=ip.K_n*ip.δ_0
    softslope=-strength/(dc-d0)
    @assert kb+softslope>0
    damage_ref(m)=m<=d0 ? 0.0 : (m>=dc ? 1.0 : dc*(m-d0)/(m*(dc-d0)))
    traction_ref(d,D)=(1-D)*K*d
    Penv(d)=W*(kb*d+traction_ref(d,damage_ref(d)))
    peak1=.005dc;peak2=.01dc
    P1=Penv(peak1);P2=Penv(peak2)
    targets=vcat([0.0,.25P1,.5P1,.75P1,P1],[.75P1,.5P1,.25P1,0.0],
        [.25P1,.5P1,.75P1,P1],[P2],[.75P2,.5P2,.25P2,0.0])
    force_shape=zeros(16)
    for n in (3,4)
        force_shape[2n-1:2n].=-normal/2
    end
    for n in (5,6)
        force_shape[2n-1:2n].=normal/2
    end
    phases=vcat(fill("loading",5),fill("unloading",4),fill("reload_within_peak",4),
        ["reload_beyond_peak"],fill("final_unloading",4))
    options=JuBat.CzmOptions(iter_method="arc_length",model="mix",geo_nonlinear=false,
        j2_plasticity=false,viscous_enabled=false,load_steps=10,tol=1e-3,wall_time_limit_seconds=60.0)
    state=JuBat.MechState(mesh);workspace=JuBat.CZMWorkspace(mesh,param)
    points=Any[];history=Any[];endpoints=Any[]
    active=Ref(0);Pstart=Ref(0.0);Ptarget=Ref(0.0);peak=Ref(0.0)
    config=Dict("status"=>"RUNNING","interface"=>string(kind),"coating"=>string(coating),
        "collector"=>string(collector),"bulk_elements"=>2,"cohesive_elements"=>1,"nodes"=>8,
        "solver"=>options.iter_method,"model"=>options.model,"tol"=>options.tol,
        "max_iter"=>options.max_iter,"load_steps"=>options.load_steps,"wall_time_limit_seconds"=>60.0,
        "viscosity"=>false,"j2_plasticity"=>false,"geo_nonlinear"=>false,
        "continuation_is_physical_time"=>false,
        "load_definition"=>"paired interface nodal forces, bottom -P/2 each and top +P/2 each; dT/SOC all zero",
        "width_m"=>W*param.scale.L,"host_heights_m"=>heights.*param.scale.L,
        "normal_stiffness_Pa_per_m"=>dimip.K_n,"shear_stiffness_Pa_per_m"=>dimip.K_t,
        "normal_strength_Pa"=>dimip.σ_max,"shear_strength_Pa"=>dimip.τ_max,
        "normal_energy_J_per_m2"=>dimip.G_c,"shear_energy_J_per_m2"=>dimip.G_c_t,
        "delta0_m"=>d0*param.scale.L,"deltac_m"=>dc*param.scale.L,
        "bulk_traction_gap_stiffness_Pa_per_m"=>kb*param.scale.σ_czm/param.scale.L,
        "softening_stability_margin"=>1+compliance*softslope,
        "force_targets_N_per_m"=>targets.*(param.scale.σ_czm*param.scale.L),"phases"=>phases,
        "peak_openings_m"=>[peak1,peak2].*param.scale.L,
        "git_head"=>readchomp(`git -C $ROOT_SC rev-parse HEAD`),
        "git_branch"=>readchomp(`git -C $ROOT_SC branch --show-current`),
        "julia_version"=>string(VERSION),"julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads())
    write_toml_sc(joinpath(out,"configuration.toml"),config)
    function record(kindpt,lambda,u,gp,residual)
        step=active[];P=Pstart[]+lambda*(Ptarget[]-Pstart[])
        gaps=[u[10]-u[8],u[12]-u[6]]
        d=sum(gaps)/2;peak[]=max(peak[],d);Dref=damage_ref(peak[])
        Tbulk=P/W-kb*d;Tref=traction_ref(d,Dref)
        @test isapprox(gaps[1],gaps[2];atol=1e-11,rtol=1e-7)
        # Independent scalar spring/cohesive reference; production tolerance stays unchanged.
        @test abs(Tbulk-Tref)*W <= 2options.tol
        @test all(isapprox(s.D,Dref;atol=2e-5,rtol=2e-5) for s in gp)
        p=length(points)+1
        push!(points,(point=p,step=step,phase=phases[step],kind=kindpt,published=kindpt=="endpoint",
            lambda=lambda,force_N_per_m=P*param.scale.σ_czm*param.scale.L,
            opening_m=d*param.scale.L,traction_Pa=Tbulk*param.scale.σ_czm,
            damage_max=maximum(s.D for s in gp),analytic_damage=Dref,
            analytic_traction_Pa=Tref*param.scale.σ_czm,residual_norm=residual))
        for g in axes(gp,2)
            s=gp[1,g]
            push!(history,(point=p,step=step,phase=phases[step],gp=g,D=s.D,D_visc=s.D_visc,
                delta_max_n=s.δ_max_n,delta_max_t=s.δ_max_t,delta_max_eff=s.δ_max_eff,
                accumulated_damage=s.accumulated_damage,fractured=s.fractured,
                opening_m=gaps[g]*param.scale.L,
                traction_Pa=(1-s.D_visc)*K*gaps[g]*param.scale.σ_czm))
        end
        last(points)
    end
    try
        @testset "single interface $kind" begin
            for (step,P) in enumerate(targets)
                active[]=step;Ptarget[]=P
                before=bytes_sc(state);gp_before=JuBat.gp_history_for_step(state,mesh)
                load=JuBat.MechanicalLoad(mesh;dT=zeros(2),Δsoc_n=zeros(2),Δsoc_p=zeros(2),
                    F_ext=P*force_shape,dt_seconds=0.0,sample_time_seconds=0.0)
                result=JuBat.solve_czm_step(mesh,param,state;
                    czm=(;workspace,options,load,prestress=nothing,boundary=bc,bc_dofs=dofs,bc_vals=vals))
                if !result.converged
                    rollback=bytes_sc(state)==before
                    write_toml_sc(joinpath(out,"failed_target.toml"),Dict("step"=>step,"phase"=>phases[step],
                        "old_state_preserved"=>rollback,"completed_targets"=>length(endpoints),
                        "residual"=>result.residual_norm,
                        "iterations"=>result.iterations,"remaining_stages_executed"=>false))
                    serialize(joinpath(out,"failed_input.bin"),(;mesh,param,state=deepcopy(state),load,options,boundary=bc))
                    @test rollback
                    error("arc failed at target $step; no later stages executed")
                end
                @test result.residual_norm<options.tol
                @test all(s.D_visc==s.D && s.D>=p.D && s.δ_max_n>=p.δ_max_n && s.δ_max_eff>=p.δ_max_eff
                    for (s,p) in zip(state.gp_damage_states,gp_before))
                _,fint,_,_=JuBat.assemble_coupled_system(mesh,state.u_prev,param;
                    czm=(;workspace=workspace,gp_damage_states=state.gp_damage_states,
                        gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
                        options=(;model="mix",geo_nonlinear=false,j2_plasticity=false),
                        eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
                total=load.F_ext+JuBat.assemble_thermal_chemical_load(mesh,param,load.dT,load.Δsoc_n,load.Δsoc_p)
                residual=norm(dofs.projector*(total-fint))
                @test residual<options.tol
                row=record("endpoint",1.0,state.u_prev,state.gp_damage_states,residual)
                push!(endpoints,merge(row,(iterations=result.iterations,)))
                @printf("%s %2d %-20s P=%.5e N/m gap/dc=%.6f D=%.8f T=%.6f MPa R=%.3e\n",
                    string(kind),step,phases[step],row.force_N_per_m,row.opening_m/(dc*param.scale.L),
                    row.damage_max,row.traction_Pa/1e6,residual)
                Pstart[]=P
            end
            D1=damage_ref(peak1);D2=damage_ref(peak2)
            @test isapprox(endpoints[5].damage_max,D1;atol=2e-4)
            @test all(isapprox(r.damage_max,D1;atol=2e-4) for r in endpoints[6:13])
            @test isapprox(endpoints[14].damage_max,D2;atol=2e-4)
            @test all(isapprox(r.damage_max,D2;atol=2e-4) for r in endpoints[15:18])
            @test endpoints[14].damage_max>endpoints[5].damage_max>0
        end
        config["status"]="PASS"
        config["max_endpoint_residual"]=maximum(r.residual_norm for r in endpoints)
        config["first_peak_damage"]=endpoints[5].damage_max
        config["second_peak_damage"]=endpoints[14].damage_max
    catch err
        config["status"]="FAIL";config["error"]=sprint(showerror,err)
        rethrow()
    finally
        for (name,rows) in (("accepted_points.csv",points),("endpoints.csv",endpoints),
                ("gp_history.csv",history))
            write_csv_sc(joinpath(out,name),rows)
        end
        write_toml_sc(joinpath(out,"configuration.toml"),config)
        write_toml_sc(joinpath(out,"run_status.toml"),Dict("status"=>config["status"]))
    end
end

function main_sc()
    VERSION==v"1.11.2" || error("requires Julia 1.11.2")
    Threads.nthreads()==1 || error("requires -t1")
    BLAS.get_num_threads()==1 || error("requires OPENBLAS_NUM_THREADS=1")
    mkpath(OUT_SC)
    p,param=parameters_sc()
    errors=String[]
    try
        for (coat,collector,kind) in ((:PE,:PCC,:PE_PCC),(:NE,:NCC,:NE_NCC))
            try
                run_material_sc(p,param,coat,collector,kind)
            catch err
                push!(errors,"$kind: $(sprint(showerror,err))")
                showerror(stderr,err,catch_backtrace());println(stderr)
            end
        end
    finally
        after=source_identity_sc()
        write_toml_sc(joinpath(OUT_SC,"source_identity.toml"),Dict("before"=>BEFORE_SC,"after"=>after))
        @assert after==BEFORE_SC "source changed during run"
        write(joinpath(OUT_SC,"git_status.txt"),read(`git -C $ROOT_SC status --short`,String))
    end
    write_toml_sc(joinpath(OUT_SC,"run_status.toml"),Dict("status"=>isempty(errors) ? "PASS" : "FAIL","errors"=>errors))
    isempty(errors) || error(join(errors,'\n'))
end
main_sc()
