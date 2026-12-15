using Test, LinearAlgebra, Serialization, SparseArrays

include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

function contact_fixture_bytes(value)
    io = IOBuffer()
    serialize(io, value)
    return take!(io)
end

function contact_jellyroll_case(opt)
    case = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), opt)
    seed = JuBat.jellyroll_collector_seed_mesh(case.param; nθ=8, gsorder=2, czm_enabled=true)
    case = JuBat.setup_thermal2D_mesh(case, seed)
    return case, seed.czm_submesh
end

function node_chain(elements, rows, first_col, last_col)
    return [elements[rows, first_col]; elements[last(rows), last_col]]
end

function separator_faces_by_segment(mesh, submesh, node_on_inner_side)
    q4 = mesh.bulk_element
    host_by_outer_edge = Dict((q4[e, 2], q4[e, 3]) => e for e in axes(q4, 1))
    face_count = zeros(Int, maximum(submesh.thermal_elem_map))
    for e_outer in axes(q4, 1)
        left = node_on_inner_side(q4[e_outer, 1])
        right = node_on_inner_side(q4[e_outer, 4])
        e_inner = get(host_by_outer_edge, (left, right), 0)
        e_inner == 0 && continue
        m_inner, m_outer = submesh.material_type[e_inner], submesh.material_type[e_outer]
        if (m_inner === :SP && m_outer in (:PE, :NE)) || (m_outer === :SP && m_inner in (:PE, :NE))
            segment = submesh.thermal_elem_map[e_outer]
            @test submesh.winding_turn[e_outer] == submesh.winding_turn[segment]
            face_count[segment] += 1
        end
    end
    return face_count
end

@testset "Separator contact mesh" begin
    case, submesh = contact_jellyroll_case(JuBat.Option())
    thermal = case.mesh["thermal2D"]
    default_mesh = JuBat.create_czm_mesh(submesh, thermal)
    merged = JuBat.create_czm_mesh(submesh, thermal; separator_interface=:merged)
    @test JuBat.CzmOptions().separator_interface === :merged
    @test default_mesh.separator_interface === merged.separator_interface === :merged
    @test isempty(default_mesh.contact_pairs) && isempty(merged.contact_pairs)
    @test default_mesh.node == merged.node
    @test default_mesh.bulk_element == merged.bulk_element
    @test contact_fixture_bytes(default_mesh.cohesive_elements) == contact_fixture_bytes(merged.cohesive_elements)

    mesh = JuBat.create_czm_mesh(submesh, thermal; separator_interface=:frictional)
    @test mesh.separator_interface === :frictional
    @test mesh.czm_submesh.thermal_elem_map == merged.czm_submesh.thermal_elem_map
    n_seg = size(mesh.bulk_element, 1) ÷ 8
    @test length(mesh.cohesive_elements) == length(merged.cohesive_elements) == 4n_seg
    @test [(e.interface_type, e.host_inner_elem, e.host_outer_elem) for e in mesh.cohesive_elements] ==
          [(e.interface_type, e.host_inner_elem, e.host_outer_elem) for e in merged.cohesive_elements]
    @test length(mesh.contact_pairs) == 3(n_seg + 1) + length(submesh.phi_pairs)
    @test size(mesh.node, 1) - size(merged.node, 1) == length(mesh.contact_pairs)
    pairs = Dict((p.inner, p.outer) => p for p in mesh.contact_pairs)
    @test length(pairs) == length(mesh.contact_pairs)
    @test length(unique([p.inner for p in mesh.contact_pairs])) == length(pairs)
    @test length(unique([p.outer for p in mesh.contact_pairs])) == length(pairs)
    @test all(p -> p.inner != p.outer && norm(mesh.node[p.inner, :] - mesh.node[p.outer, :]) < 1e-10,
        mesh.contact_pairs)

    for (layer, material) in ((3, :SP_PE), (4, :SP_NE), (7, :SP_NE))
        rows = ((layer-1)*n_seg + 1):(layer*n_seg)
        adjacent = (first(rows)+n_seg):(last(rows)+n_seg)
        inner = node_chain(mesh.bulk_element, rows, 2, 3)
        outer = node_chain(mesh.bulk_element, adjacent, 1, 4)
        chain = [pairs[(i, j)] for (i, j) in zip(inner, outer)]
        @test all(p -> p.interface_type === material && !p.interturn, chain)
        chords = [norm(mesh.node[j, :] - mesh.node[i, :]) for (i, j) in zip(inner[1:end-1], inner[2:end])]
        @test sum(p.weight for p in chain) ≈ sum(chords)
        @test chain[1].weight ≈ chords[1] / 2
        @test chain[end].weight ≈ chords[end] / 2
    end

    interturn = [p for p in mesh.contact_pairs if p.interturn]
    @test Set((p.inner, p.outer) for p in interturn) == Set(submesh.phi_pairs)
    @test all(p -> p.interface_type === :SP_PE, interturn)
    chain_nodes = first.(submesh.phi_pairs)
    overlap_length = sum(norm(mesh.node[j, :] - mesh.node[i, :])
        for (i, j) in zip(chain_nodes[1:end-1], chain_nodes[2:end]))
    @test sum(p.weight for p in interturn) ≈ overlap_length
    # A face segment requires both contact endpoints on one real edge of each host.
    # Attribute the cross-turn face to the PE of the covering (outer) turn.
    node_on_inner_side = Dict(p.outer => p.inner for p in mesh.contact_pairs)
    friction_faces = separator_faces_by_segment(mesh, submesh, node -> get(node_on_inner_side, node, 0))
    merged_faces = separator_faces_by_segment(merged, submesh, identity)
    turns = submesh.winding_turn[1:n_seg]
    first_turn, second_turn = turns .== 1, turns .== 2
    @test count(first_turn) == count(second_turn) == 8
    @test all(==(3), friction_faces[first_turn])
    @test all(==(4), friction_faces[.!first_turn])
    @test friction_faces == merged_faces
    @test sum(friction_faces[first_turn]) == 24
    @test sum(friction_faces[second_turn]) == 32
    @test sum(friction_faces) == 3n_seg + (n_seg - count(first_turn))
    n_sp_pe_inner = count(p -> p.interface_type === :SP_PE && !p.interturn, mesh.contact_pairs)
    n_sp_ne_inner = count(p -> p.interface_type === :SP_NE && !p.interturn, mesh.contact_pairs)
    @test n_sp_pe_inner == n_seg + 1
    @test n_sp_ne_inner == 2(n_seg + 1)
    @test length(interturn) == n_seg - count(first_turn) + 1
    @info "Separator mesh counts" n_seg first_turn_faces=sum(friction_faces[first_turn]) second_turn_faces=sum(friction_faces[second_turn]) total_faces=sum(friction_faces) n_sp_pe_inner n_sp_ne_inner n_sp_pe_interturn=length(interturn)

    for p in mesh.contact_pairs
        n, t = collect(p.normal), collect(p.tangent)
        x, y = mesh.node[p.inner, :]
        @test norm(n) ≈ 1.0
        @test norm(t) ≈ 1.0
        @test abs(dot(n, t)) ≤ 1e-12
        @test dot(n, [x, y]) > 0
        @test dot(t, [-y, x]) > 0
        @test p.weight > 0
    end

    bonded_bc = JuBat.mechanical_boundary_nodes(merged, merged.bulk_element, submesh, case.param)
    bc = JuBat.mechanical_boundary_nodes(mesh, mesh.bulk_element, submesh, case.param)
    @test mesh.node[bc.a, :] ≈ merged.node[bonded_bc.a, :] atol=1e-10 rtol=0.0
    @test mesh.node[bc.b, :] ≈ merged.node[bonded_bc.b, :] atol=1e-10 rtol=0.0
    @test bc.a in bc.inner && bc.a in bc.start_nodes
    @test bc.b in bc.outer && bc.b in bc.end_nodes
    @test any(p -> p.interturn && p.inner == bc.a, mesh.contact_pairs)
    @test any(p -> p.interturn && p.outer == bc.b, mesh.contact_pairs)
    opt = JuBat.CzmOptions(fix_inner=true, start_bc=:fixed_except_a, end_bc=:fixed_except_b)
    boundary = JuBat.resolve_mechanical_bc(bc, mesh.node, opt)
    @test boundary.nodes[bc.a] === boundary.nodes[bc.b] === :fixed_xy
    @test :inner in boundary.provenance[bc.a] && :start ∉ boundary.provenance[bc.a]
    @test :outer in boundary.provenance[bc.b] && :end ∉ boundary.provenance[bc.b]

    broken = deepcopy(submesh)
    deleteat!(broken.phi_pairs, length(broken.phi_pairs) ÷ 2)
    @test_throws ArgumentError JuBat.create_czm_mesh(broken, thermal; separator_interface=:frictional)
end

@testset "Mechanical mesh options and selected assembly" begin
    opt = JuBat.Option()
    case, submesh = contact_jellyroll_case(opt)
    thermal = case.mesh["thermal2D"]
    param = case.param
    bonded = JuBat.create_czm_mesh(submesh, thermal, opt.czm)
    @test bonded.node === submesh.mesh_bonded.node
    @test bonded.bulk_element === submesh.mesh_bonded.element
    @test isempty(bonded.cohesive_elements) && isempty(bonded.contact_pairs)
    @test_throws ArgumentError JuBat.create_czm_mesh(submesh, thermal,
        JuBat.CzmOptions(enabled=false, separator_interface=:frictional))

    workspace = JuBat.CZMWorkspace(bonded, param)
    assembly = (; workspace, options=opt.czm, eigenstrain=nothing, prestress=nothing,
        committed_plastic_states=nothing, trial_plastic_states=nothing)
    u = collect(range(0.0, 1e-6; length=2size(bonded.node, 1)))
    K, f, seps, tractions = JuBat.assemble_coupled_system(bonded, u, param; czm=assembly)
    @test K == workspace.K_bulk && K !== workspace.K_bulk
    @test f == K * u
    @test isempty(seps) && isempty(tractions)
    @test workspace.cohesive_geom === workspace.ws === nothing

    for mode in (:merged, :frictional)
        options = JuBat.CzmOptions(enabled=true, separator_interface=mode,
            friction_mu=mode === :frictional ? 0.1 : nothing)
        mesh = JuBat.create_czm_mesh(submesh, thermal, options)
        legacy = JuBat.create_czm_mesh(submesh, thermal; separator_interface=mode)
        @test contact_fixture_bytes(mesh) == contact_fixture_bytes(legacy)
        @test length(mesh.cohesive_elements) == 4size(thermal.element, 1)
        workspace = JuBat.CZMWorkspace(mesh, param)
        state = JuBat.MechState(mesh)
        u = state.u_prev
        czm = (; assembly..., workspace, options, gp_damage_states=JuBat.gp_history_for_step(state, mesh),
            gp_trial_states=nothing, gp_capture=nothing, gp_history_loading=nothing, visc_beta=1.0)
        if mode === :merged
            K, f, seps, tractions = JuBat.assemble_coupled_system(mesh, u, param; czm)
            @test K != workspace.K_bulk
            @test iszero(norm(f))
            @test length(seps) == length(tractions) == length(mesh.cohesive_elements)
            # Low-level callers can also assemble an explicit cohesive mesh with default options.
            K_legacy, f_legacy, _, _ = JuBat.assemble_coupled_system(mesh, u, param;
                czm=(; czm..., options=opt.czm))
            @test K_legacy == K && f_legacy == f
        else
            @test_throws ArgumentError JuBat.assemble_coupled_system(mesh, u, param; czm)
            contact = JuBat.prepare_separator_contact(mesh, param, options.plane_assumption,
                state.separator_contact, options.friction_mu)
            fill!(contact.multiplier, 0.1)
            K, f, _, _ = JuBat.assemble_coupled_system(mesh, u, param; czm, separator_contact=contact)
            @test all(s -> s.pressure == 0.1 && s.status === :stick, contact.state)
            @test norm(f) > 0.0
            @test norm(sum(reshape(f, 2, :); dims=2)) <= 1e-12 * norm(f)
            pair = first(mesh.contact_pairs)
            @test !iszero(K[2 * pair.inner, 2 * pair.outer])
        end
    end
end

@testset "Loaded separator contact through Solve(case) and continuation" begin
    mktempdir() do output_dir
        opt = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=4,
            thermalmodel="distributed2D", thermal_enabled=true, per_element_spme=true)
        opt.Current = _ -> 0.5
        opt.time = [0.0, 0.01]
        opt.dt = [0.01, 0.01]
        opt.output_dir = output_dir
        opt.czm = JuBat.CzmOptions(enabled=true, separator_interface=:frictional, friction_mu=0.10,
            iter_method="gp_basic", fix_inner=true, start_bc=:fixed, end_bc=:fixed, tol=1e-8)

        case, submesh = contact_jellyroll_case(opt)
        mesh = JuBat.create_czm_mesh(submesh, case.mesh["thermal2D"]; separator_interface=opt.czm.separator_interface)
        node_sets = JuBat.mechanical_boundary_nodes(mesh, mesh.bulk_element, submesh, case.param)
        case.mesh["czm"] = mesh
        case.mesh["mechanical boundary nodes"] = (
            bonded=JuBat.mechanical_boundary_nodes(submesh.mesh_bonded,
                submesh.mesh_bonded.element, submesh, case.param), czm=node_sets)

        result = JuBat.Solve(case; return_final_state=true)
        final = result["final_state"]
        @test final.t_global ≈ 0.01
        @test all(isfinite, final.y) && all(isfinite, final.mech.u_prev)
        @test final.mech.mechanics_initialized
        @test length(final.mech.separator_contact) == length(mesh.contact_pairs)
        @test result["cell current [A]"][end] ≈ 0.5
        @test length(readlines(joinpath(output_dir, "mechanical_steps.csv"))) > 2

        # A confined spiral of layers with different CTEs receives an additional
        # uniform 5 K rise, then a second 5 K rise with the accepted SOC held fixed.
        boundary = JuBat.resolve_mechanical_bc(node_sets, mesh.node, opt.czm)
        bc_dofs, bc_vals = JuBat.mechanical_boundary_dofs(boundary)
        ms = final.mech
        workspace = JuBat.CZMWorkspace(mesh, case.param; plane_assumption=opt.czm.plane_assumption)
        reference = ms.last_eigenstrain
        contact = JuBat.prepare_separator_contact(mesh, case.param, workspace.plane_assumption,
            ms.separator_contact, opt.czm.friction_mu)
        for (step, rise) in enumerate((5.0, 10.0))
            previous = ms.separator_contact
            dT = reference.dT .+ rise / case.param.scale.T_ref
            load = JuBat.MechanicalLoad(mesh; dT, Δsoc_n=reference.Δsn, Δsoc_p=reference.Δsp,
                F_ext=zeros(length(ms.u_prev)), dt_seconds=1.0, sample_time_seconds=final.t_global+step)
            czm = (; load, options=opt.czm, workspace, prestress=nothing, boundary, bc_dofs, bc_vals)
            step_result = JuBat.solve_czm_step(mesh, case.param, ms; czm)
            @test step_result.converged
            @test step_result.residual_norm ≤ opt.czm.tol
            @test any(s -> s.pressure > 0.0, ms.separator_contact)
            @test any(p -> p[1].pressure != p[2].pressure, zip(previous, ms.separator_contact))
            for state in ms.separator_contact
                @test isfinite(state.gap) && isfinite(state.pressure) && isfinite(state.tangential_traction)
                @test state.gap ≥ -contact.gap_tolerance
                if state.pressure > 0.0
                    @test state.gap ≤ contact.gap_tolerance
                    @test abs(state.tangential_traction) ≤ opt.czm.friction_mu * state.pressure
                else
                    @test state.tangential_traction == 0.0
                end
            end
            if step == 1
                missing = deepcopy(ms)
                missing.separator_contact = nothing
                @test_throws ArgumentError JuBat.solve_czm_step(mesh, case.param, missing; czm)
            end
        end

        @testset "Positive thermal contact pressure with default boundary constraints" begin
            options = JuBat.CzmOptions(enabled=true, separator_interface=:frictional, friction_mu=0.10,
                iter_method="basic", tol=1e-8)
            @test !options.fix_inner && options.start_bc === :none && options.end_bc === :fixed
            boundary = JuBat.resolve_mechanical_bc(node_sets, mesh.node, options)
            bc_dofs, bc_vals = JuBat.mechanical_boundary_dofs(boundary)
            ms = JuBat.MechState(mesh)
            load = JuBat.MechanicalLoad(mesh; dT=fill(5.0 / case.param.scale.T_ref, length(reference.dT)),
                Δsoc_n=zeros(length(reference.Δsn)), Δsoc_p=zeros(length(reference.Δsp)),
                F_ext=zeros(length(ms.u_prev)), dt_seconds=1.0, sample_time_seconds=1.0)
            czm = (; load, options, workspace, prestress=nothing, boundary, bc_dofs, bc_vals)
            step_result = JuBat.solve_czm_step(mesh, case.param, ms; czm)
            @test step_result.converged && ms.mechanics_initialized
            @test step_result.residual_norm ≤ options.tol
            @test norm(ms.u_prev) > 0.0
            @test any(s -> s.pressure > 0.0, ms.separator_contact)
            @test maximum(s -> max(0.0, -s.gap), ms.separator_contact) ≤ contact.gap_tolerance
        end
    end
end

@testset "Equilibrated contact correction and cache" begin
    ws = JuBat.CZMAssemblyWorkspace(3, 0)
    K = sparse([4e-4 -0.01 0.0; 0.02 3.0 -1.0; 0.0 0.5 2e5])
    original = copy(K)
    b = [0.5, -2.0, 4.0]
    solve(rhs) = JuBat.solve_czm_linear_system_cached!(ws, K, rhs; equilibrated=true)
    x = solve(b)
    @test K*x ≈ b && JuBat.same_csc_contents(K, original)
    scaled = ws.K_bc_factorization
    @test scaled isa JuBat.EquilibratedCZMFactor
    b2 = [0.25, 3.0, -0.5]
    @test K*solve(b2) ≈ b2
    @test ws.K_bc_factorization === scaled
    @test K*JuBat.solve_czm_linear_system_cached!(ws, K, b) ≈ b
    @test !(ws.K_bc_factorization isa JuBat.EquilibratedCZMFactor)
    @test K*solve(b2) ≈ b2
    saved = ws.K_bc_factorization
    K[2,2] += 0.1
    @test K*solve(b) ≈ b
    @test ws.K_bc_factorization !== saved
    saved = ws.K_bc_factorization
    @test_throws SingularException JuBat.solve_czm_linear_system_cached!(ws, spzeros(3,3), b; equilibrated=true)
    @test ws.K_bc_factorization === saved && JuBat.same_csc_contents(ws.K_bc_factor_matrix, K)
end

@testset "Reclosure prediction uses the open part of the actual normal law" begin
    param = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), JuBat.Option()).param
    mesh, _ = JuBat.create_unit_czm_strip(param; separator_interface=:frictional)
    ms = JuBat.MechState(mesh)
    c = JuBat.prepare_separator_contact(mesh, param, :plane_strain, ms.separator_contact, 0.10)
    pair = first(mesh.contact_pairs)
    kn, _ = c.stiffness[1]
    gap = 1e-5
    # Nonzero multiplier, strictly open at the base point.
    c.multiplier[1] = 0.25 * kn * gap
    u = zeros(length(ms.u_prev))
    u[2pair.outer-1:2pair.outer] .= gap .* pair.normal
    f = zero(u)
    JuBat.assemble_separator_contact!(f, mesh, u, c)
    @test all(iszero, f)
    before = contact_fixture_bytes(c)
    predict(step, tol) = JuBat.separator_reclosure_stiffness(mesh, c, step, Int[], tol)
    @test predict(u, 0.0) === nothing
    @test predict(-0.5u, 0.0) === nothing
    d = -2u
    @test predict(d, 10kn*pair.weight*gap) === nothing
    extra = predict(d, 0.0)
    @test extra !== nothing
    @test contact_fixture_bytes(c) == before
    end_force = zero(u)
    JuBat.assemble_separator_contact!(end_force, mesh, u+d, c)
    @test c.state[1].pressure > 0
    @test extra*d ≈ end_force-f
    @test dot(d,extra*d) > 0
    @test predict(d, 0.0) === nothing
end

@testset "Opening and sliding overshoot caps" begin
    pair=JuBat.SeparatorContactPair(1,2,(1.,0.),(0.,1.),1.,:SP_PE,false)
    old=JuBat.SeparatorContactState(0.,1.,0.,0.,:stick)
    c=JuBat.SeparatorContactTrial([old],[1.],[old],[(1.,1.)],0.5,1.e-8,0.)
    czm=(;separator_contact=c,workspace=(;mesh=(;contact_pairs=[pair])),bc_dofs=Int[],bc_vals=Float64[])
    u=zeros(4)
    before=deepcopy(c)
    @test JuBat.separator_constraint_weight(czm,u,[0.,0.,0.5,0.]) == 1.
    @test JuBat.separator_constraint_weight(czm,u,[0.,0.,1.1,0.]) == 1.
    @test JuBat.separator_constraint_weight(czm,u,[0.,0.,2.,0.]) ≈ 0.65
    @test JuBat.separator_constraint_weight(czm,[0.,0.,2.,0.],u) ≈ 0.95
    for sign in (-1.,1.)
        @test JuBat.separator_constraint_weight(czm,u,[0.,0.,0.,2sign]) ≈ 0.4 atol=0.00025
    end
    @test JuBat.separator_constraint_weight(czm,[0.,0.,2.,0.],[0.,0.,2.,20.]) == 1.
    # The first residual-decreasing trial must be discarded after damping.
    # The returned assembly must be the one at the constrained displacement.
    rhs=[0.,0.,2.,0.]
    loaded=merge(czm,(;rhs))
    spring(v)=(nothing,copy(v),nothing,nothing)
    x,R,ok,α,assembly=JuBat.backtrack_line_search!(spring,u,rhs,2.;czm=loaded,limit_contact=true)
    @test ok && α≈0.65 && R≈0.7 && x==assembly[2] && x[3]≈1.3
    @test !JuBat.backtrack_line_search!(spring,u,rhs,2.;czm=loaded,limit_contact=true,max_halvings=1)[3]
    @test JuBat.backtrack_line_search!(spring,u,rhs,2.;czm=loaded)[4]==1.
    @test all(k -> getfield(c,k)==getfield(before,k),fieldnames(typeof(c))) && u==zeros(4)
end

@testset "Separator Coulomb return and tangent" begin
    fresh = JuBat.SeparatorContactState()
    kn, kt, mu = 100.0, 40.0, 0.10
    contact(g, s, old=fresh, λ=0.0) = JuBat.separator_contact_response(g, s, old, λ, kn, kt, mu)
    traction(g, s) = let state = contact(g, s).state
        [-state.pressure, state.tangential_traction]
    end
    @test contact(0.02, 1.0).state.status === :open
    @test traction(0.02, 1.0) == [0.0, 0.0]
    stick = contact(-0.01, 0.001).state
    @test stick.status === :stick
    @test stick.pressure > 0.0
    @test 0.0 < abs(stick.tangential_traction) < mu * stick.pressure
    for s in (-0.02, 0.02)
        slip = contact(-0.01, s, stick, stick.pressure).state
        @test slip.status === :slip
        @test abs(slip.tangential_traction) ≈ mu * slip.pressure
        @test slip.tangential_traction * (s - stick.tangential_displacement) > 0.0
        reopened = contact(0.1, s + 1.0, slip, slip.pressure).state
        @test reopened.status === :open
        @test reopened.pressure == reopened.tangential_traction == 0.0
        open_again = contact(0.04, s + 2.0, reopened).state
        @test open_again.status === :open
        @test open_again.tangential_traction == 0.0
        reclosed = contact(0.0, s + 3.0, open_again, slip.pressure).state
        @test reclosed.pressure > 0.0
        @test reclosed.tangential_traction == 0.0 # Motion up to first touch occurred in the open state.
    end
    for (g, s) in ((0.02, 0.01), (-0.01, 0.001), (-0.01, -0.02), (-0.01, 0.02))
        J = contact(g, s).tangent
        h = 1e-7
        fd_g = (traction(g+h, s) - traction(g-h, s)) / (2h)
        fd_s = (traction(g, s+h) - traction(g, s-h)) / (2h)
        @test [J.nn J.nt; J.tn J.tt] ≈ hcat(fd_g, fd_s) rtol=1e-7 atol=1e-10
    end
end

@testset "Pressed layered strip with free displacements" begin
    param = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), JuBat.Option()).param
    mesh, meta = JuBat.create_unit_czm_strip(param; separator_interface=:frictional)
    nodes = axes(mesh.node, 1)
    ndof = 2length(nodes)
    pins = Dict{Int64,Symbol}(n => :fixed_xy for n in meta.bottom_nodes)
    boundary = JuBat.MechanicalBoundary(pins, mesh.node, Dict{Int64,Vector{Symbol}}(),
        Set{Int64}(), Set{Int64}(), Set{Int64}(), Set{Int64}(), 0, 0, 0, 0)
    bc_dofs = sort!(vcat(2 .* nodes .- 1, 2 .* meta.bottom_nodes))
    bc_vals = zeros(length(bc_dofs))
    options = JuBat.CzmOptions(separator_interface=:frictional, friction_mu=0.10,
        iter_method="basic", geo_nonlinear=false, viscous_enabled=false, tol=1e-9)
    workspace = JuBat.CZMWorkspace(mesh, param; plane_assumption=options.plane_assumption)
    ms = JuBat.MechState(mesh)

    contact = JuBat.prepare_separator_contact(mesh, param, workspace.plane_assumption,
        ms.separator_contact, options.friction_mu)
    @test length(mesh.contact_pairs) == 6
    @test all(p -> p.normal[2] ≈ 1.0 && abs(p.tangent[1]) ≈ 1.0 && p.weight ≈ meta.width/2,
        mesh.contact_pairs)
    @test all(p -> 2p.inner ∉ bc_dofs && 2p.outer ∉ bc_dofs, mesh.contact_pairs)
    u = zeros(ndof)
    u[2:2:end] .= -0.001 .* mesh.node[:, 2]
    for pair in mesh.contact_pairs
        u[2pair.outer] -= 0.001
        u[2pair.outer-1] += 0.0001
    end
    force = zeros(ndof)
    K = JuBat.assemble_separator_contact!(force, mesh, u, contact)
    @test norm(force) > 0.0
    @test norm(sum(reshape(force, 2, :); dims=2)) ≤ 1e-12 * norm(force)
    direction = sin.(1:ndof)
    h = 1e-8
    f_plus, f_minus = zeros(ndof), zeros(ndof)
    JuBat.assemble_separator_contact!(f_plus, mesh, u + h*direction, contact)
    JuBat.assemble_separator_contact!(f_minus, mesh, u - h*direction, contact)
    @test K * direction ≈ (f_plus - f_minus) / (2h) rtol=1e-6

    pressure = 0.01
    fill!(force, 0.0)
    force[2 .* meta.top_nodes_after_czm] .= -pressure * meta.width / 2
    zeros_bulk = zeros(length(meta.layer_materials))
    load = JuBat.MechanicalLoad(mesh; dT=zeros_bulk, Δsoc_n=zeros_bulk, Δsoc_p=zeros_bulk,
        F_ext=force, dt_seconds=1.0, sample_time_seconds=1.0)
    czm = (; load, options, workspace, prestress=nothing, boundary, bc_dofs, bc_vals)
    @test_throws ArgumentError JuBat.validate_separator_options(JuBat.CzmOptions(iter_method="gp_ptc"))
    @testset "Pressure and rollback with $method" for method in ("basic", "gp_ptc")
        trial = JuBat.MechState(mesh)
        algorithm = deepcopy(options)
        algorithm.iter_method = method
        problem = merge(czm, (; options=algorithm))
        if method == "gp_ptc"
            @test_throws ArgumentError JuBat.solve_czm_step(mesh, param, trial; czm=problem, exact_separator_restart=true)
        end
        result = JuBat.solve_czm_step(mesh, param, trial; czm=problem)
        @test result.converged && trial.mechanics_initialized
        @test result.residual_norm ≤ algorithm.tol
        @test all(trial.u_prev[2 .* meta.top_nodes_after_czm] .< 0.0)
        for (p, state) in zip(mesh.contact_pairs, trial.separator_contact)
            u_jump = trial.u_prev[2p.outer-1:2p.outer] - trial.u_prev[2p.inner-1:2p.inner]
            @test state.gap ≈ dot(collect(p.normal), u_jump) atol=1e-12
            @test abs(state.gap) ≤ contact.gap_tolerance
            @test state.pressure ≈ pressure rtol=1e-4
            @test abs(state.tangential_traction) ≤ 1e-12
        end

        before = contact_fixture_bytes(trial)
        algorithm.max_iter = 1
        rejected = JuBat.MechanicalLoad(mesh; dT=zeros_bulk, Δsoc_n=zeros_bulk, Δsoc_p=zeros_bulk,
            F_ext=-5force, dt_seconds=1.0, sample_time_seconds=2.0)
        @test !JuBat.solve_czm_step(mesh, param, trial; czm=merge(problem, (; load=rejected))).converged
        @test contact_fixture_bytes(trial) == before
    end

    @testset "Plane-strain J2 with load substeps" begin
        options = JuBat.CzmOptions(separator_interface=:frictional, friction_mu=0.10,
            iter_method="load_substep", plane_assumption=:plane_strain, j2_plasticity=true, tol=1e-9)
        workspace = JuBat.CZMWorkspace(mesh, param; plane_assumption=options.plane_assumption)
        ms = JuBat.MechState(mesh)
        result = JuBat.solve_czm_step(mesh, param, ms; czm=merge(czm, (; options, workspace)))
        @test result.converged && ms.mechanics_initialized
        @test ms.plane_assumption === :plane_strain
        @test size(ms.plastic_states) == (length(meta.layer_materials), 4)
        @test all(s -> isfinite(s.kappa), ms.plastic_states)
        @test all(s -> isapprox(s.pressure, pressure; rtol=1e-4), ms.separator_contact)
        @test all(s -> abs(s.gap) ≤ contact.gap_tolerance, ms.separator_contact)
    end
end

@testset "Radial heat conduction across separator contact modes" begin
    merged, frictional = map((:merged, :frictional)) do mode
        opt = JuBat.Option(model="SPMe", thermalmodel="distributed2D", thermal_enabled=true,
            per_element_spme=true, cool_method="surface")
        mu = mode === :frictional ? 0.10 : nothing
        opt.czm = JuBat.CzmOptions(enabled=true, separator_interface=mode, friction_mu=mu)
        case, submesh = contact_jellyroll_case(opt)
        thermal = case.mesh["thermal2D"]
        case.mesh["czm"] = JuBat.create_czm_mesh(submesh, thermal;
            separator_interface=case.opt.czm.separator_interface)
        return case
    end

    merged_thermal = merged.mesh["thermal2D"]
    frictional_thermal = frictional.mesh["thermal2D"]
    @test merged_thermal.node == frictional_thermal.node
    @test merged_thermal.element == frictional_thermal.element
    @test merged_thermal.nlen == frictional_thermal.nlen == 177
    for thermal in (merged_thermal, frictional_thermal)
        q4 = thermal.element
        outer_edges = Set(Tuple.(eachrow(q4[:, [2, 3]])))
        inner_edges = Set(Tuple.(eachrow(q4[:, [1, 4]])))
        @test length(intersect(outer_edges, inner_edges)) == 160
        @test q4[1:160, [2, 3]] == q4[9:168, [1, 4]]
    end
    merged_mech = merged.mesh["czm"]
    frictional_mech = frictional.mesh["czm"]
    @test size(frictional_mech.node, 1) > size(merged_mech.node, 1)
    @test merged_mech.czm_submesh.thermal_elem_map == frictional_mech.czm_submesh.thermal_elem_map

    # Exercise the same volume assembly and surface cooling used by CallModel.
    source = Dict("heat_source_fields" => ones(size(merged_thermal.element, 1)))
    merged_M, merged_K, merged_F = JuBat.ThermalDistributed2D(merged, source)
    frictional_M, frictional_K, frictional_F = JuBat.ThermalDistributed2D(frictional, source)
    @test merged_K == frictional_K && norm(merged_K) > 0.0
    @test merged_M == frictional_M
    @test merged_F == frictional_F && norm(merged_F) > 0.0
    @test JuBat.ThermalDistributed2D_BC(merged_K, merged_F, merged, 0.0) ==
        JuBat.ThermalDistributed2D_BC(frictional_K, frictional_F, frictional, 0.0)
end
