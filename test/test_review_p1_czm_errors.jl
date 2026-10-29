using Test, LinearAlgebra, SparseArrays, Serialization
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat
const CZM_ERRORS_OUT = normpath(joinpath(@__DIR__, "..", "output", "test_review_p1_czm_errors"))
mkpath(CZM_ERRORS_OUT)

state_bytes_t03a(ms) = (io=IOBuffer();serialize(io,ms);take!(io))
function fixture_t03a()
    c=JuBat.SetCase(JuBat.ChooseCell("Jellyroll"),JuBat.Option())
    mesh,_=JuBat.create_unit_czm_strip(c.param;gsorder=2)
    selected=1
    free_nodes=mesh.cohesive_elements[selected].nodes_top
    pins=Dict{Int64,Symbol}(n=>:fixed_xy for n in axes(mesh.node,1) if !(n in free_nodes))
    bc=JuBat.MechanicalBoundary(pins,mesh.node,Dict{Int64,Vector{Symbol}}(),
        Set{Int64}(),Set{Int64}(),Set{Int64}(),Set{Int64}(),0,0,0,0)
    return c.param,mesh,bc,selected
end
function opening_t03a(p,m,e)
    element=m.cohesive_elements[e]
    _,normal,_,_=JuBat.cohesive_local_frame(m,element)
    ip=JuBat.collector_params(p,element.interface_type)
    opening=ip.δ_0*p.scale.δ_czm/p.scale.L
    u=zeros(2size(m.node,1))
    for (node,factor) in zip(element.nodes_top,(10.0,50.0))
        u[2node-1]=factor*opening*normal[1]
        u[2node]=factor*opening*normal[2]
    end
    return u
end
function force_t03a(p,m,bc,u,gp)
    _,f,_,_=JuBat.assemble_coupled_system(m,u,p;
        czm=(;workspace=JuBat.CZMWorkspace(m,p),gp_damage_states=gp,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,
            visc_beta=1.0,options=(;model="mix",geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,
            trial_plastic_states=nothing,prestress=nothing))
    force=copy(f); dofs,_=JuBat.mechanical_boundary_dofs(bc)
    force[dofs].=0.0
    return force
end
function solve_t03a(method,p,m,bc,ms,force,w;max_iter=50,tol=1e-8)
    z=zeros(size(m.bulk_element,1))
    if method==:basic
        options=JuBat.CzmOptions(iter_method="basic",model="mix",tol=tol,max_iter=max_iter)
        # dt=0 at sample time 0 is an explicit static fixture, not a physical-time step.
        bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(bc)
        return JuBat.solve_czm_step(m, p, ms;
            czm=(;load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,
            F_ext=force,dt_seconds=0.0,sample_time_seconds=0.0),options=options,workspace=w,
                prestress=nothing,boundary=bc,bc_dofs,bc_vals))
    end
    load=JuBat.MechanicalLoad(m;dT=z,Δsoc_n=z,Δsoc_p=z,F_ext=force,
        dt_seconds=0.0,sample_time_seconds=0.0)
    options=JuBat.CzmOptions(model="mix",max_iter=max_iter,tol=tol,
        fix_inner=true,geo_nonlinear=false,j2_plasticity=false)
    bc_dofs,bc_vals = JuBat.mechanical_boundary_dofs(bc)
    czm,initial=JuBat.prepare_czm_arc_target_variables(m,p,ms,load,options;
        czm_workspace=w,boundary=bc,bc_dofs,bc_vals,visc_beta=1.0)
    return JuBat.solve_czm_arc_target_step(m,p,ms,initial;czm)
end
function accepted_damage_t03a(p,m,bc,e)
    ms=JuBat.MechState(m)
    ms.u_prev=opening_t03a(p,m,e)
    force=force_t03a(p,m,bc,ms.u_prev,JuBat.gp_history_for_step(ms,m))
    result=solve_t03a(:basic,p,m,bc,ms,force,JuBat.CZMWorkspace(m,p))
    @test result.converged
    @test ms.mechanics_initialized
    @test 0.0 < ms.gp_damage_states[e,1].D < ms.gp_damage_states[e,2].D < 1.0
    # Reference nodes and prestress are persistent physical fields, even when zero.
    ms.node_ref=copy(m.node)
    ms.winding_prestress=fill((0.0,0.0,0.0),size(m.bulk_element,1))
    return ms
end
function cached_tangent_t03a(p,m,bc,ms,w)
    gp=JuBat.gp_history_for_step(ms,m)
    ws=JuBat.assembly_workspace(m;czm_workspace=w)
    K,_,_,_=JuBat.assemble_coupled_system(m,ms.u_prev,p;
        czm=(;workspace=w,gp_damage_states=gp,gp_trial_states=similar(gp),
            gp_capture=nothing,gp_history_loading=nothing,visc_beta=1.0,
            options=(;model="mix",geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,
            trial_plastic_states=nothing,prestress=nothing))
    dofs,vals=JuBat.mechanical_boundary_dofs(bc)
    Kbc,_=JuBat.apply_bc_czm(K,zeros(length(ms.u_prev));bc_dofs=dofs,bc_vals=vals)
    ws.K_bc_factor_matrix=copy(Kbc)
    return ws
end
function residual_t03a(p,m,bc,ms,force)
    _,f,_,_=JuBat.assemble_coupled_system(m,ms.u_prev,p;
        czm=(;workspace=JuBat.CZMWorkspace(m,p),gp_damage_states=ms.gp_damage_states,
            gp_trial_states=nothing,gp_capture=nothing,gp_history_loading=nothing,
            visc_beta=0.0,options=(;model="mix",geo_nonlinear=false,j2_plasticity=false),
            eigenstrain=nothing,committed_plastic_states=nothing,
            trial_plastic_states=nothing,prestress=nothing))
    R=force-f; dofs,vals=JuBat.mechanical_boundary_dofs(bc)
    JuBat.set_czm_residual!(R,ms.u_prev,dofs,vals)
    return norm(R)
end

@testset "T03a CZM linear errors" begin
    p,m,bc,e=fixture_t03a()
    @testset "Actual Julia 1.11.2 backends; algebraic singularity, not a physical FE test" begin
        singular=sparse([1.0 1.0;1.0 1.0]); rhs=[1.0,0.0]
        w=JuBat.CZMWorkspace(m,p); ws=JuBat.assembly_workspace(m;czm_workspace=w)
        @test_throws ZeroPivotException JuBat.solve_czm_linear_system_cached!(ws,singular,rhs)
        @test ws.K_bc_factor_matrix===nothing && ws.K_bc_factorization===nothing
        @test_throws SingularException JuBat.solve_equilibrated(singular,rhs)
        println((gate=:actual_backends,cached=:ZeroPivotException,equilibrated=:SingularException))
    end
    @testset "Wrong-sized cached factor must propagate; complete accepted state stays intact" begin
        seed=accepted_damage_t03a(p,m,bc,e)
        for method in (:basic,:target)
            @testset "$method" begin
                ms=deepcopy(seed); w=JuBat.CZMWorkspace(m,p)
                force=force_t03a(p,m,bc,ms.u_prev,ms.gp_damage_states)
                force[2last(m.cohesive_elements[e].nodes_top)] += 1e-5
                ws=cached_tangent_t03a(p,m,bc,ms,w)
                # A controlled session-cache contract fault: no replacement assembler/solver.
                bad_factor=lu(Matrix{Float64}(I,2,2)); ws.K_bc_factorization=bad_factor
                native_error=try bad_factor\force; nothing catch ex; ex end
                @test native_error isa DimensionMismatch
                println((gate=:fault_probe,method,native_error=typeof(native_error),load_norm=norm(force)))
                before=state_bytes_t03a(ms)
                error_frames=Base.StackTraces.StackFrame[]
                err=try
                    returned=solve_t03a(method,p,m,bc,ms,force,w)
                    println((gate=:unexpected_return,method,converged=returned.converged,iterations=returned.iterations,residual=returned.residual_norm))
                    nothing
                catch caught
                    error_frames=stacktrace(catch_backtrace())
                    caught
                end
                println((gate=:cache_contract,method,error_type=typeof(err),
                    cache_reused=ws.K_bc_factorization===bad_factor,
                    state_unchanged=state_bytes_t03a(ms)==before))
                @test err isa DimensionMismatch
                if err isa DimensionMismatch
                    @test any(frame->frame.func==:solve_czm_linear_system_cached!,error_frames)
                end
                @test ws.K_bc_factorization===bad_factor
                @test state_bytes_t03a(ms)==before
            end
        end
    end
    if !("--red" in ARGS)
        @testset "Original tolerance/budget and success paths" begin
            for method in (:basic,:target)
                ms=JuBat.MechState(m); force=zeros(length(ms.u_prev))
                force[2last(m.cohesive_elements[e].nodes_top)]=1e-5
                result=solve_t03a(method,p,m,bc,ms,force,JuBat.CZMWorkspace(m,p);max_iter=50,tol=1e-8)
                @test result.converged
                @test result.residual_norm < 1e-8
                @test residual_t03a(p,m,bc,ms,force) < 1e-8
                @test 0 < result.iterations <= 50
                println((gate=:normal,method,iterations=result.iterations,residual=result.residual_norm))
                before=state_bytes_t03a(ms)
                failed=solve_t03a(method,p,m,bc,ms,2force,JuBat.CZMWorkspace(m,p);max_iter=0,tol=1e-8)
                @test !failed.converged
                @test failed.iterations==0
                @test state_bytes_t03a(ms)==before
            end
        end
        @testset "Real nonuniform accepted GP history unloads through both entries" begin
            seed=accepted_damage_t03a(p,m,bc,e)
            for method in (:basic,:target)
                ms=deepcopy(seed); target=0.9ms.u_prev
                force=force_t03a(p,m,bc,target,ms.gp_damage_states)
                old_damage=[s.D for s in ms.gp_damage_states]
                result=solve_t03a(method,p,m,bc,ms,force,JuBat.CZMWorkspace(m,p);max_iter=50,tol=1e-8)
                @test result.converged
                @test result.residual_norm < 1e-8
                @test residual_t03a(p,m,bc,ms,force) < 1e-8
                @test ms.u_prev ≈ target rtol=1e-5
                @test [s.D for s in ms.gp_damage_states]==old_damage
                @test ms.last_eigenstrain!==nothing
                println((gate=:damaged_unload,method,iterations=result.iterations,
                    residual=result.residual_norm,gp_damage=ms.gp_damage_states[e,:]))
            end
        end
    end
end
