# Frozen source/BC diagnostic; its saved-input identity gate and old boundary semantics do not apply to the MB candidate.
# Read-only reassembly of saved onset states; no nonlinear solve or state commit.
using LinearAlgebra, SparseArrays, Serialization, SHA, TOML, Printf
const ONSET_ROOT=normpath(joinpath(@__DIR__,".."))
include(joinpath(ONSET_ROOT,"src","JuBat.jl"))
using .JuBat
onset_sha(p)=bytes2hex(sha256(read(p)))
onset_bytes(x)=(io=IOBuffer();serialize(io,x);take!(io))
function onset_csv(path,rows)
    isempty(rows) && return
    open(path,"w") do io
        println(io,join(string.(keys(first(rows))),','))
        for r in rows; println(io,join(string.(values(r)),','));end
    end
end
function onset_matrix(path,A)
    I,J,V=findnz(A)
    open(path,"w") do io
        println(io,"%%MatrixMarket matrix coordinate real general")
        println(io,size(A,1),' ',size(A,2),' ',length(V))
        for k in eachindex(V); println(io,I[k],' ',J[k],' ',V[k]);end
    end
end
function main()
    length(ARGS)==1 || error("Supply a unique run id")
    VERSION==v"1.11.2" && Threads.nthreads()==1 && BLAS.get_num_threads()==1 || error("runtime mismatch")
    manifest=joinpath(ONSET_ROOT,"docs/validation/arc_cycle_20261025/proposal_candidate/source_manifest.csv")
    expected=Dict(p[1]=>p[2] for p in [split(s,',';limit=2) for s in readlines(manifest)[2:end]])
    identity()=Dict(p=>onset_sha(joinpath(ONSET_ROOT,p)) for p in keys(expected))
    length(expected)==83 && identity()==expected || error("candidate identity mismatch")
    out=joinpath(ONSET_ROOT,"output/diagnose_czm_onset_modes",ARGS[1]);ispath(out) && error("output exists")
    mkpath(out);cp(manifest,joinpath(out,"source_manifest_before.csv"))
    JuBat.ChooseCell("Jellyroll");JuBat.ChooseCell("Jellyroll")
    input=joinpath(ONSET_ROOT,"output/check_czm_n20_arc_cycle/20261025_arc_current_235321_1ce220b6/failed_mechanical_step.bin")
    snapshot=deserialize(input);snapshot_before=onset_bytes(snapshot)
    mesh,param,load,opt=snapshot.czm_mesh,snapshot.param,snapshot.load,snapshot.czm_opt
    @assert snapshot.format_version==2 && !opt.viscous_enabled && !opt.geo_nonlinear && !opt.j2_plasticity
    replay=joinpath(ONSET_ROOT,"output/diagnose_arc_frozen_2011/20261026_frozen2011_001138_a8d57e74/states")
    points=Dict(i=>deserialize(joinpath(replay,@sprintf("point_%03d.bin",i))) for i in (0,3,4,5))
    point_before=Dict(i=>onset_bytes(p) for (i,p) in points)
    ws=JuBat.CZMWorkspace(mesh,param)
    bc,vals=JuBat.extract_bc_dofs(mesh,param;fix_inner=opt.fix_inner)
    if bc isa JuBat.MechanicalBCDOFs
        bc.gauge===nothing || error("gauge requires explicit nullspace elimination")
        P=bc.projector; expectedP=spdiagm(0=>[i in bc ? 0.0 : 1.0 for i in 1:length(points[0].u)])
        P==expectedP || error("directional BC needs a free-space basis")
    end
    free=setdiff(collect(eachindex(points[0].u)),collect(bc))
    onset_csv(joinpath(out,"free_dofs.csv"),[(free_index=j,dof=i,node=(i+1)÷2,component=isodd(i) ? "x" : "y") for (j,i) in enumerate(free)])
    onset_csv(joinpath(out,"nodes.csv"),[(node=i,x_m=mesh.node[i,1]*param.scale.L,y_m=mesh.node[i,2]*param.scale.L,fixed_x=(2i-1 in bc),fixed_y=(2i in bc)) for i in axes(mesh.node,1)])
    geom=JuBat.cohesive_geometry(mesh;czm_workspace=ws)
    topology=Any[];allgp=Any[]
    for (i,e) in enumerate(mesh.cohesive_elements), (g,xi) in enumerate(geom[i].gauss_pts)
        n1,n2=e.nodes_bottom;n4,n3=e.nodes_top
        N1,N2=(1-xi)/2,(1+xi)/2
        x=(N1*(mesh.node[n1,1]+mesh.node[n4,1])+N2*(mesh.node[n2,1]+mesh.node[n3,1]))/2*param.scale.L
        y=(N1*(mesh.node[n1,2]+mesh.node[n4,2])+N2*(mesh.node[n2,2]+mesh.node[n3,2]))/2*param.scale.L
        row=(coh=i,gp=g,xi=xi,n1=n1,n2=n2,n3=n3,n4=n4,bottom_endpoint=(xi == -1 ? n1 : xi == 1 ? n2 : 0),top_endpoint=(xi == -1 ? n4 : xi == 1 ? n3 : 0),x_m=x,y_m=y,length_m=geom[i].length*param.scale.L,nx=geom[i].n_vec[1],ny=geom[i].n_vec[2],tx=geom[i].t_vec[1],ty=geom[i].t_vec[2],interface=string(e.interface_type),weight=geom[i].gauss_wts[g]*geom[i].length/2)
        push!(allgp,row); (i,g) in ((839,2),(840,1)) && push!(topology,row)
    end
    onset_csv(joinpath(out,"target_topology.csv"),topology);onset_csv(joinpath(out,"gp_geometry.csv"),allgp)
    _,fref,_,_=JuBat.assemble_coupled_system(mesh,snapshot.mech.u_prev,param;
        czm=(;workspace=ws,gp_damage_states=JuBat.gp_history_for_step(snapshot.mech,mesh),
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
            options=(;model=opt.model,geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
    fref=copy(fref);fdelta=load.F_ext+JuBat.assemble_thermal_chemical_load(mesh,param,load.dT,load.Δsoc_n,load.Δsoc_p)-fref
    Kref,_,_,_=JuBat.assemble_coupled_system(mesh,points[0].u,param;
        czm=(;workspace=ws,gp_damage_states=points[0].gp,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
            options=(;model=opt.model,geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
    B=copy(Kref[free,free]);dropzeros!(B)
    symB=norm(B-transpose(B),Inf)/norm(B,Inf);symB<1e-12 || error("elastic reference not symmetric")
    chol=cholesky(Symmetric(B));issuccess(chol) || error("elastic reference not SPD")
    onset_matrix(joinpath(out,"elastic_reference.mtx"),B)
    specs=[("p3_accepted_natural",3,:accepted,false),("p4_accepted_unloading",4,:accepted,false),("p4_accepted_loading",4,:accepted,true),("p5_incoming_natural",5,:incoming,false),("p5_accepted_natural",5,:accepted,false)]
    summaries=Dict{String,Any}[]
    for (name,i,hkind,loading_side) in specs
        p=points[i];H=hkind==:incoming ? p.gp_start : p.gp
        gaps=JuBat.cohesive_gp_separations(mesh,p.u,param;czm_workspace=ws)
        branch=JuBat.arc_gp_history_boundary(gaps,mesh,param,H,opt.model)
        mask=loading_side ? copy(branch.boundary) : falses(size(H))
        applied=fref+p.lambda*fdelta
        trial=JuBat.arc_equilibrium_trial(mesh,p.u,param;
            czm=(;workspace=ws,options=(;model=opt.model),gp_damage_states=H,
                rhs=applied,bc_dofs=bc,bc_vals=vals,visc_beta=1.0,gp_history_loading=mask))
        K=copy(trial.K_total[free,free]);dropzeros!(K)
        asym=K-transpose(K);relative_asym=norm(asym,Inf)/norm(K,Inf)
        relative_asym<1e-12 || error("$name tangent asymmetry requires nonsymmetric eigensolver")
        onset_matrix(joinpath(out,name*".mtx"),K)
        gp_rows=Any[]
        for c in axes(H,1),g in axes(H,2)
            ip=JuBat.collector_params(param,mesh.cohesive_elements[c].interface_type)
            dn,dt=gaps.separation_n[c,g],gaps.separation_t[c,g]
            env=JuBat.bilinear_opening_envelope(dn,dt,ip,opt.model)
            q,_=JuBat.bilinear_damage_gradient(dn,dt,H[c,g],trial.gp_damage_states[c,g],ip,opt.model,1.0;history_loading=mask[c,g])
            if H[c,g].D>0 || trial.gp_damage_states[c,g].D>0 || (c,g) in ((839,2),(840,1))
                push!(gp_rows,(coh=c,gp=g,D_history=H[c,g].D,Dv_history=H[c,g].D_visc,D_trial=trial.gp_damage_states[c,g].D,Denv=JuBat.bilinear_envelope_damage(env),e=env.e,a=env.a,c=env.c,boundary=branch.boundary[c,g],mask_loading=mask[c,g],q_n=q[1],q_t=q[2],branch_q_n=branch.q_n[c,g],branch_q_t=branch.q_t[c,g]))
            end
        end
        onset_csv(joinpath(out,name*"_gp.csv"),gp_rows)
        push!(summaries,Dict("name"=>name,"point"=>i,"history"=>string(hkind),"lambda"=>p.lambda,"nnz"=>nnz(K),"free_dofs"=>length(free),"asymmetry_relative_inf"=>relative_asym,"asymmetry_max_entry"=>maximum(abs,nonzeros(asym);init=0.0),"K_inf"=>norm(K,Inf),"residual"=>trial.residual_norm,"Dmax"=>maximum(s.D for s in H),"boundary_count"=>count(branch.boundary),"forced_loading_count"=>count(mask)))
        println("ASSEMBLED ",name," Dmax=",maximum(s.D for s in H)," boundary=",count(branch.boundary)," nnz=",nnz(K)," asym=",relative_asym);flush(stdout)
    end
    identity()==expected || error("source changed during audit")
    onset_bytes(snapshot)==snapshot_before || error("snapshot object mutated")
    all(onset_bytes(p)==point_before[i] for (i,p) in points) || error("saved input state mutated")
    cp(manifest,joinpath(out,"source_manifest_after.csv"));cp(@__FILE__,joinpath(out,"executed_entry.jl"))
    open(joinpath(out,"assembly_receipt.toml"),"w") do io
        TOML.print(io,Dict("source_identity_83_unchanged"=>true,"script_sha256"=>onset_sha(@__FILE__),"frozen_snapshot_sha256"=>onset_sha(input),"inputs_unchanged"=>true,"nonlinear_solver_calls"=>0,"scale_L_m"=>param.scale.L,"scale_delta_m"=>param.scale.δ_czm,"phi_pairs_merged_in_mesh_bonded"=>length(mesh.czm_submesh.phi_pairs),"BC_type"=>string(typeof(bc)),"BC_count"=>length(bc),"elastic_reference_cholesky_SPD"=>true,"elastic_reference_asymmetry"=>symB,"states"=>summaries))
    end
    println("OUTPUT=",out)
end
main()
