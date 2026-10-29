# Candidate-only replay. The original replay and its strict source gate stay unchanged.
using Test, Logging
include(joinpath(@__DIR__,"..","example","arc_validation_identity_20261025.jl"))
include(joinpath(@__DIR__,"arc_frozen_bridge_20261025.jl"))

arc_frozen_bytes(x)=(io=IOBuffer();serialize(io,x);take!(io))

function run_frozen_arc_candidate()
    length(ARGS)==2 || error("Supply unique RUN_ID and explicitly reviewed candidate_source_manifest.csv")
    root=normpath(joinpath(@__DIR__,".."))
    input=joinpath(root,"output","check_czm_n20_arc_cycle","20261025_arc_visc_off","failed_mechanical_step.bin")
    bytes2hex(sha256(read(input)))=="5235951d144ecd4280f8551d4b1620342c612d19ab17b445e58bad2897d64588" || error("Frozen mechanical input changed")
    out=joinpath(root,"output","test_czm_arc_failure_20261025",ARGS[1])
    ispath(out) && error("Run directory exists: $out")
    mkpath(out)
    identity,_=arc_check_candidate_identity(root,out,abspath(ARGS[2]))
    external=Dict(k=>v for (k,v) in ENV if startswith(k,"JUBAT"))
    foreach(k->delete!(ENV,k),keys(external))
    try
    snapshot=arc_load_frozen_base_then_candidate(root,out,input,ARGS[1])
    Base.invokelatest(run_frozen_arc_checks,root,out,input,identity,snapshot,external)
    finally
        merge!(ENV,external)
    end
end

function run_frozen_arc_checks(root,out,input,identity,snapshot,external)
    snapshot.format_version==1 || error("Unexpected frozen snapshot format")
    snapshot.source.git_head=="fad98ae3d6441b49e4e7da2ae76e2efd084a2786" || error("Unexpected frozen source base")
    isempty(snapshot.source.source_status) && isempty(snapshot.source.source_diff) || error("Frozen base was dirty")
    snapshot.source.project_toml==read(joinpath(root,"Project.toml"),String) || error("Frozen dependency contract changed")
    snapshot.source.julia_version==string(VERSION) || error("Frozen Julia version changed")
    snapshot_before=arc_frozen_bytes(snapshot)
    opt=deepcopy(snapshot.czm_opt);opt.snapshot_path=""
    @assert opt.iter_method=="arc_length" && opt.model=="mix"
    @assert !opt.viscous_enabled && !opt.geo_nonlinear && !opt.j2_plasticity && !opt.area_loss_enabled && !opt.continuous_feedback
    @assert opt.tol==1e-3 && opt.max_iter==100 && opt.load_steps==10
    @assert size(snapshot.mech.gp_damage_states)==(1680,2) && length(snapshot.mech.u_prev)==10144
    open(joinpath(out,"input_identity.toml"),"w") do io
        TOML.print(io,Dict("snapshot_sha256"=>bytes2hex(sha256(read(input))),
            "base_head"=>snapshot.source.git_head,"dt_seconds"=>snapshot.dt_seconds,
            "scientific_fields_sha256"=>Dict(string(k)=>bytes2hex(sha256(arc_frozen_bytes(getproperty(snapshot,k))))
                for k in (:czm_mesh,:param,:mech,:F_ext,:dT_elem,:Δsoc_n_elem,:Δsoc_p_elem)),
            "external_JUBAT_removed"=>external))
    end
    ms=deepcopy(snapshot.mech);before=arc_frozen_bytes(ms)
    try
        @testset "Frozen 20261025 production mechanical step" begin
            result=JuBat.solve_czm_step(snapshot.czm_mesh,ms,snapshot.param,copy(snapshot.F_ext),opt;
                czm_workspace=JuBat.CZMWorkspace(snapshot.czm_mesh,snapshot.param),boundary=nothing,
                dT_elem=snapshot.dT_elem,Δsoc_n_elem=snapshot.Δsoc_n_elem,
                Δsoc_p_elem=snapshot.Δsoc_p_elem,dt_seconds=snapshot.dt_seconds)
            arc_savebin(joinpath(out,"candidate_result.bin"),
                (result=result,mech=ms))
            @test result.converged
            if result.converged
                @test result.residual_norm<opt.tol
                @test arc_committed_target_residual(snapshot.czm_mesh,snapshot.param,ms,snapshot.F_ext,opt,
                    snapshot.dT_elem,snapshot.Δsoc_n_elem,snapshot.Δsoc_p_elem)<opt.tol
                @test all(s.D>=h.D && s.D_visc==s.D for (s,h) in zip(ms.gp_damage_states,snapshot.mech.gp_damage_states))
                @test ms.u_prev==result.displacement
            else
                @test arc_frozen_bytes(ms)==before
            end
            @test arc_frozen_bytes(snapshot)==snapshot_before
        end
    finally
        after=arc_source_manifest(root,joinpath(out,"source_manifest_after.csv"))
        @assert after==identity
        @assert bytes2hex(sha256(read(input)))=="5235951d144ecd4280f8551d4b1620342c612d19ab17b445e58bad2897d64588"
    end

    # Deliberately exhaust a zero-correction candidate, without rerunning the old solver.
    @testset "Frozen input failure preserves physical state" begin
        failed=deepcopy(snapshot.mech);failed_before=arc_frozen_bytes(failed)
        bounded=deepcopy(opt);bounded.max_iter=0
        failed_result=JuBat.solve_czm_step(snapshot.czm_mesh,failed,snapshot.param,copy(snapshot.F_ext),bounded;
            czm_workspace=JuBat.CZMWorkspace(snapshot.czm_mesh,snapshot.param),boundary=nothing,
            dT_elem=snapshot.dT_elem,Δsoc_n_elem=snapshot.Δsoc_n_elem,
            Δsoc_p_elem=snapshot.Δsoc_p_elem,dt_seconds=snapshot.dt_seconds)
        @test !failed_result.converged && arc_frozen_bytes(failed)==failed_before
    end
    @assert arc_frozen_bytes(snapshot)==snapshot_before
    @assert arc_source_manifest(root,joinpath(out,"source_manifest_after.csv"))==identity
end

if abspath(PROGRAM_FILE)==@__FILE__
    with_logger(ConsoleLogger(stdout,Logging.Debug)) do
        run_frozen_arc_candidate()
    end
end
