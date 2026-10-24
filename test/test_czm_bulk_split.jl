using Test, LinearAlgebra, SparseArrays, Serialization
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

const OUT = normpath(joinpath(@__DIR__, "..", "output", "test_czm_bulk_split"))
mkpath(OUT)
mode = only(ARGS)
mode in ("capture", "compare") || error("expected capture or compare")
state_values(states) = [(s.eps_p, s.kappa, s.sigma) for s in states]
p = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), JuBat.Option()).param
mesh, meta = JuBat.create_unit_czm_strip(p)
ne = size(mesh.bulk_element, 1)
ndof = 2size(mesh.node, 1)
eig = (dT=fill(1e-4, ne), Δsn=fill(1e-5, ne), Δsp=fill(2e-5, ne))
prestress = [(1e-5, -2e-5, 3e-6) for _ in 1:ne]
numeric = Dict{String,Any}()
@testset "bulk split/non-split elastic and real J2 contracts" begin
    @test ne == 8
    @test length(mesh.cohesive_elements) == 4
    for plasticity in (false, true)
        workspace = JuBat.CZMWorkspace(mesh, p)
        u = zeros(ndof)
        for n in axes(mesh.node, 1)
            x, y = mesh.node[n, :]
            u[2n-1] = (plasticity ? 0.02 : 1e-4)*x
            u[2n] = -1e-4*(y - minimum(mesh.node[:, 2]))
        end
        committed = [JuBat.PlasticState() for _ in 1:ne, _ in 1:4]
        before = state_values(committed)
        trial = JuBat.clone_plastic_states(committed)
        trial_split = JuBat.clone_plastic_states(committed)
        states = plasticity ? (; committed_plastic_states=committed, trial_plastic_states=trial) : (;)
        split_states = plasticity ? (; committed_plastic_states=committed, trial_plastic_states=trial_split) : (;)
        kwargs = (;geo_nl=true, eigenstrain=eig, prestress, plasticity, czm_workspace=workspace)
        f, K = JuBat.assemble_bulk_residual_tangent(mesh, u, p; kwargs..., states...)
        fsplit, Kmat, KG = JuBat.assemble_bulk_residual_tangent(mesh, u, p;
            kwargs..., split_states..., split_KG=true)
        @test isapprox(f, fsplit; rtol=2e-12, atol=1e-13)
        @test isapprox(Matrix(K), Matrix(Kmat+KG); rtol=2e-12, atol=1e-13)
        @test all(isfinite, f)
        @test all(isfinite, nonzeros(K))
        @test norm(KG) > 0
        @test isequal(state_values(committed), before)
        if plasticity
            @test any(s -> s.kappa > 0, trial)
            @test any(s -> s.kappa > 0, trial_split)
            @test all(s -> all(isfinite, s.sigma), trial)
            @test all(s -> all(isfinite, s.sigma), trial_split)
            @test state_values(trial) == state_values(trial_split)
        end
        saved_K = copy(K)
        @test K.nzval !== workspace.bulk_asm.nzval
        numeric[string(plasticity)] = (; f, K=Matrix(K), fsplit, Kmat=Matrix(Kmat), KG=Matrix(KG),
            trial=state_values(trial), trial_split=state_values(trial_split))
        trial_next = JuBat.clone_plastic_states(committed)
        next_states = plasticity ? (;committed_plastic_states=committed, trial_plastic_states=trial_next) : (;)
        JuBat.assemble_bulk_residual_tangent(mesh, 1.1u, p;kwargs..., next_states...)
        @test K == saved_K
        @test K.nzval !== workspace.bulk_asm.nzval
        @test isequal(state_values(committed), before)
    end
end
if mode == "capture"
    serialize(joinpath(OUT, "parent.bin"), numeric)
else
    parent_result = deserialize(joinpath(OUT, "parent.bin"))
    @testset "exact parent/candidate assembly and J2 trial identity" begin
        @test keys(numeric) == keys(parent_result)
        for mode in keys(numeric), key in keys(numeric[mode])
            @test isequal(numeric[mode][key], parent_result[mode][key])
        end
    end
    serialize(joinpath(OUT, "candidate.bin"), numeric)
end
