using LinearAlgebra, Test
include(joinpath(@__DIR__, "../src/JuBat.jl"))

@testset "Split corrector locates the first real onset" begin
    dimensional = JuBat.ChooseCell("Jellyroll")
    dimensional.PCC.δ_0_t = dimensional.PCC.δ_0
    dimensional.PCC.δ_c_t = dimensional.PCC.δ_c
    param = JuBat.SetCase(dimensional, JuBat.Option()).param
    level = param.PCC.δ_0
    node = [0.0 -1.0; 1.0 -1.0; 1.0 0.0; 0.0 0.0;
            0.0  0.0; 1.0  0.0; 1.0 1.0; 0.0 1.0]
    bulk = [1 2 3 4; 5 6 7 8]
    host = JuBat.Mesh("Q4", 2, node, 8, bulk, JuBat.GetGS(bulk, node, 2, "Q4"))
    submesh = JuBat.CzmSubmesh(host, [:PE, :PCC], [1, 1], [1, 1],
        Tuple{Int,Int}[], host, collect(1:8))
    interface = JuBat.CohesiveElement(1, [4,3,6,5], [4,3], [5,6], 1.0, :PE_PCC, 2, 1)
    mesh = JuBat.CohesiveMesh(node, bulk, [interface], submesh)
    workspace = JuBat.CZMWorkspace(mesh, param)
    history = JuBat.gp_history_for_step(JuBat.MechState(mesh), mesh)

    # Hold opening just below onset and sweep shear through zero. The load
    # direction also contributes shear, so the gap follows a split conic.
    onset_displacement = level * param.scale.δ_czm / param.scale.L
    u, q_R, q_F = zeros(16), zeros(16), zeros(16)
    u[[9,11]] .= -0.1onset_displacement
    u[[10,12]] .= 0.999onset_displacement
    q_R[[9,11]] .= 4onset_displacement
    q_F[[5,7]] .= -0.25onset_displacement
    p = 100q_F
    radius_sq = dot(p,p)
    conic = JuBat.cylindrical_arc_split_path(p, q_R, q_F, radius_sq)
    @test conic.max_fraction == 1.0
    bc_dofs, bc_vals = [1], [0.0]
    function path(s)
        s == 0.0 && return (;u=copy(u), lambda=0.0, eta=0.0)
        correction = JuBat.cylindrical_arc_correction(p, q_R, q_F, radius_sq, p;
            residual_fraction=s, path=conic)
        correction === nothing && return nothing
        candidate = JuBat.apply_czm_dirichlet!(u + correction.delta_u, bc_dofs, bc_vals)
        return (;u=candidate, lambda=correction.delta_lambda, eta=correction.delta_lambda)
    end
    gaps(s) = JuBat.cohesive_gp_separations(mesh, path(s).u, param; czm_workspace=workspace)
    function opening_error(s)
        gap = gaps(s)
        return hypot(gap.separation_n[1,1], gap.separation_t[1,1]) - level
    end
    function locate()
        max_fraction = conic.max_fraction
        return JuBat.arc_event_fractions(path, gaps(0.0), gaps(max_fraction), mesh, param,
            history, "mix", max_fraction, false, time_ns(), 0.0; czm_workspace=workspace,
            split_data=(;conic, q_R, q_F, bc_dofs, bc_vals))
    end

    @testset "Two crossings inside a single sampling interval" begin
        @test opening_error(0.0) > 0.0
        @test opening_error(1.0/16) > 0.0
        @test opening_error(0.025) < 0.0
        lo, hi = 0.0, 0.025
        for _ in 1:45
            mid = (lo + hi)/2
            if opening_error(mid) > 0.0
                lo = mid
            else
                hi = mid
            end
        end
        expected = (lo + hi)/2
        events = locate()
        @test events.status == :located
        @test events.key[3] == 2
        @test any(s -> isapprox(s, expected; atol=1e-11, rtol=0.0), events.fractions)
    end

    @testset "Both conic sheets reach onset at the same fraction" begin
        # η² + 2p₀η + s² = 0. The physical shear is p₀ − s₀ + s + η,
        # in units of the onset displacement. At s₀, the two sheets have
        # signed shears ±sqrt(1−0.999²) and one shared resultant root.
        opening = 0.999
        shear_at_onset = sqrt(1.0 - opening^2)
        s0 = 0.07shear_at_onset
        p0 = hypot(s0, shear_at_onset)
        u[[9,11]] .= (p0 - s0)*onset_displacement
        u[[10,12]] .= opening*onset_displacement
        q_R[[9,11]] .= onset_displacement
        q_F[[5,7]] .= -onset_displacement
        p .= p0*q_F
        radius_sq = dot(p,p)
        conic = JuBat.cylindrical_arc_split_path(p, q_R, q_F, radius_sq)
        @test opening_error(0.99s0) < 0.0
        @test opening_error(1.01s0) > 0.0
        events = locate()
        @test events.status == :located
        @test events.key[3] == 2
        @test any(s -> isapprox(s, s0; atol=1e-11, rtol=0.0), events.fractions)
    end
end
