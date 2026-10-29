using Dates, SHA, Serialization, Statistics, TOML, LinearAlgebra

arc_savebin(path,x)=open(io->serialize(io,x),path,"w")
function arc_source_manifest(root,path)
    paths=[relpath(joinpath(d,f),root) for (d,_,fs) in walkdir(joinpath(root,"src")) for f in fs]
    append!(paths,["Project.toml","Manifest.toml","example/czm_cycling_n20.jl","example/cycling_csv_time.jl","example/check_czm_n20_arc_cycle.jl",
        "test/test_czm_arc_failure_20261025.jl","test/test_czm_arc_path76.jl","test/test_czm_arc_gp_history.jl",
        "test/test_czm_constitutive_physics.jl",
        "example/arc_validation_identity_20261025.jl","test/arc_frozen_bridge_20261025.jl"])
    identity=Dict(replace(p,'\\'=>'/')=>bytes2hex(sha256(read(joinpath(root,p)))) for p in paths)
    open(path,"w") do io
        println(io,"path,sha256")
        for p in sort!(collect(keys(identity)))
            println(io,p,",",identity[p])
        end
    end
    return identity
end

function arc_check_candidate_identity(root,out,reviewed_manifest)
    base="fad98ae3d6441b49e4e7da2ae76e2efd084a2786"
    success(`git -C $root merge-base --is-ancestor $base HEAD`) || error("Candidate does not descend from frozen base")
    VERSION==v"1.11.2" && Threads.nthreads()==1 || error("Use Julia 1.11.2 -t1")
    ENV["OPENBLAS_NUM_THREADS"]=="1" && ENV["GKSwstype"]=="100" || error("Unexpected validation environment")
    lines=readlines(reviewed_manifest)
    first(lines)=="path,sha256" || error("Reviewed identity must be a source manifest CSV")
    pairs=[split(line,',';limit=2) for line in lines[2:end]]
    reviewed=Dict(p[1]=>p[2] for p in pairs)
    length(reviewed)==length(pairs) || error("Duplicate reviewed identity path")
    identity=arc_source_manifest(root,joinpath(out,"source_manifest_before.csv"))
    identity==reviewed || error("Current source/config/entry differs from the explicitly reviewed candidate")
    identity["Project.toml"]=="91880334711fe9261233c679dba9369c61252803b0ddc8db15b8b23c55e8ab2e" || error("Frozen Project.toml changed")
    identity["Manifest.toml"]=="216e8b2ff87697619ac281178c3be69caaea72e72e8e22baee9774fcc96a8f50" || error("Frozen Manifest.toml changed")
    changed=split(strip(read(`git -c core.autocrlf=false -C $root diff --name-only $base -- src`,String)),'\n';keepempty=false)
    solver_parts=("src/CzmSolveCommon.jl","src/CzmSolveBasic.jl",
        "src/CzmSolveLoadSubstep.jl","src/CzmSolveArcLength.jl")
    allowed_paths=("src/CzmSolve.jl","src/czm.jl","src/Materialmatrix.jl",
        "src/CouplingState.jl","src/Solve.jl","src/JuBat.jl","src/CzmPostProcess.jl","src/CzmBC.jl",solver_parts...)
    all(p->p in allowed_paths,changed) || error("Source changes exceed reviewed arc candidate scope: $changed")
    untracked=split(strip(read(`git -C $root ls-files --others --exclude-standard -- src`,String)),'\n';keepempty=false)
    all(p->p in solver_parts,untracked) || error("Untracked source is outside the reviewed CZM split: $untracked")
    for relative in solver_parts
        destination=joinpath(out,"candidate_split_sources",relative)
        mkpath(dirname(destination))
        cp(joinpath(root,relative),destination)
        bytes2hex(sha256(read(destination)))==identity[relative] || error("Copied split source differs: $relative")
    end
    write(joinpath(out,"candidate_vs_base.patch"),read(`git -c core.autocrlf=false -C $root diff --binary $base -- src`,String))
    write(joinpath(out,"candidate_uncommitted.patch"),read(`git -c core.autocrlf=false -C $root diff --binary HEAD -- src`,String))
    cp(reviewed_manifest,joinpath(out,"reviewed_source_manifest.csv"))
    head=readchomp(`git -C $root rev-parse HEAD`)
    open(joinpath(out,"candidate_identity.toml"),"w") do io
        TOML.print(io,Dict("base_head"=>base,"candidate_head"=>head,
            "branch"=>readchomp(`git -C $root branch --show-current`),
            "reviewed_manifest_sha256"=>bytes2hex(sha256(read(reviewed_manifest))),
            "julia_version"=>string(VERSION),"threads"=>Threads.nthreads(),
            "changed_source_paths"=>changed,"untracked_source_paths"=>untracked,
            "split_source_archive"=>"candidate_split_sources"))
    end
    return identity,head
end

function arc_committed_target_residual(mesh,param,ms,F_ext,opt,dT,Δsn,Δsp)
    _,f_int,_,_=JuBat.assemble_coupled_system(mesh,ms.u_prev,param;
        czm=(;workspace=JuBat.CZMWorkspace(mesh,param),gp_damage_states=ms.gp_damage_states,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,visc_beta=0.0,
            options=(;model=opt.model,geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,trial_plastic_states=nothing,prestress=nothing))
    force=F_ext+JuBat.assemble_thermal_chemical_load(mesh,param,dT,Δsn,Δsp)
    bc_dofs,bc_vals=JuBat.extract_bc_dofs(mesh,param;fix_inner=opt.fix_inner)
    residual=force-f_int
    JuBat.set_czm_residual!(residual,ms.u_prev,bc_dofs,bc_vals)
    return norm(residual)
end

