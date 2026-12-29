using Test, LinearAlgebra, SparseArrays
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

@testset "Step-local arc boundary stiffness reuse" begin
    coordinates = [1.0 0.0; 1.0 1.0; -1.0 1.0]
    nodes = (; outer=Set([2]), inner=Set{Int}(), start_nodes=Set{Int}(),
        end_nodes=Set([1]), a=3, b=1)
    function resolve_dofs(outer_bc)
        boundary = JuBat.resolve_mechanical_bc(nodes, coordinates, JuBat.CzmOptions(;outer_bc))
        return JuBat.mechanical_boundary_dofs(boundary)
    end
    dofs, vals = resolve_dofs(:radial_slide)
    baseline(A, F) = JuBat.apply_bc_czm(A, F; bc_dofs=dofs, bc_vals=vals)
    apply_boundary = JuBat.arc_step_boundary(dofs, vals)
    K = spdiagm(0 => [3.0, 4.0, 5.0, 6.0, 7.0, 8.0])
    K[3,5] = 0.25
    original = copy(K)
    F = [1.0, -2.0, 3.0, -4.0, 5.0, -6.0]
    bounded, projected = apply_boundary(K, F)
    expected, expected_rhs = baseline(K, F)
    @test JuBat.same_csc_contents(bounded, expected)
    @test isequal(projected, expected_rhs)
    @test bounded !== expected

    next_F = reverse(F)
    K[3,3] += 0.5
    # A caller may reuse or overwrite its raw CSC storage.
    reused, next_rhs = apply_boundary(original, next_F)
    @test reused === bounded
    @test isequal(next_rhs, baseline(original, next_F)[2])
    @test !isequal(next_rhs, projected)

    changed, changed_rhs = apply_boundary(K, F)
    @test changed !== bounded
    @test JuBat.same_csc_contents(changed, baseline(K, F)[1])
    @test isequal(changed_rhs, expected_rhs)
    @test JuBat.same_csc_contents(bounded, expected)

    other_pattern = copy(K)
    other_pattern[4,6] = -0.25
    other, _ = apply_boundary(other_pattern, F)
    @test other !== changed
    @test JuBat.same_csc_contents(other, baseline(other_pattern, F)[1])

    @test_throws DimensionMismatch apply_boundary(other_pattern, F[1:5])
    @test_throws ArgumentError apply_boundary(spzeros(6,6), F)
    @test apply_boundary(other_pattern, F)[1] === other

    # The ordinary BC entry always allocates its own result.
    public_K, _ = baseline(other_pattern, F)
    @test public_K !== other
    @test baseline(other_pattern, F)[1] !== public_K

    next_dofs, next_vals = resolve_dofs(:fixed_xy)
    next_step = JuBat.arc_step_boundary(next_dofs, next_vals)
    new_K, new_rhs = next_step(other_pattern, F)
    reference_K, reference_rhs = JuBat.apply_bc_czm(other_pattern, F;
        bc_dofs=next_dofs, bc_vals=next_vals)
    @test new_K !== other && JuBat.same_csc_contents(new_K, reference_K)
    @test isequal(new_rhs, reference_rhs)
    @test !JuBat.same_csc_contents(new_K, other)
end

@testset "Cohesive CSC slots on repeated physical assembly" begin
    param = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), JuBat.Option()).param
    mesh, _ = JuBat.create_unit_czm_strip(param)
    workspace = JuBat.CZMWorkspace(mesh, param)
    history = JuBat.gp_history_for_step(JuBat.MechState(mesh), mesh)
    ctx = (; workspace, options=(;model="mix"), gp_damage_states=history,
        gp_trial_states=similar(history), gp_capture=nothing, gp_history_loading=nothing,
        visc_beta=0.0)
    elem = first(mesh.cohesive_elements)
    _, normal, _, _ = JuBat.cohesive_local_frame(mesh, elem)
    material = JuBat.collector_params(param, elem.interface_type)
    opening = 0.1 * material.δ_0 * param.scale.δ_czm / param.scale.L
    u = zeros(2 * size(mesh.node, 1))
    for node in elem.nodes_top
        u[2node-1] = opening * normal[1]
        u[2node] = opening * normal[2]
    end

    K, force, separations, tractions = JuBat.assemble_czm_system(mesh, u, param; czm=ctx)
    workspace_assembly = JuBat.assembly_workspace(mesh; czm_workspace=workspace)
    slots = workspace_assembly.K_coh_pmap
    geometry = JuBat.cohesive_geometry(mesh; czm_workspace=workspace)
    # Every local slot identifies the actual row and column in the same CSC.
    @test all(begin
        row, col = geometry[i].dofs[a], geometry[i].dofs[b]
        slot = slots[a,b,i]
        K.colptr[col] <= slot < K.colptr[col+1] && K.rowval[slot] == row
    end for i in eachindex(geometry), a in 1:8, b in 1:8)
    @test !iszero(norm(force))
    saved_K = copy(K)
    saved_force, saved_separations, saved_tractions = copy(force), copy(separations), copy(tractions)
    K, force, separations, tractions = JuBat.assemble_czm_system(mesh, 2 * u, param; czm=ctx)
    @test workspace_assembly.K_coh_pmap === slots
    @test JuBat.same_csc_contents(K, saved_K)
    @test isequal(force, 2 * saved_force)
    @test isequal(separations, map(v -> (2 * v[1], 2 * v[2]), saved_separations))
    @test isequal(tractions, map(v -> (2 * v[1], 2 * v[2]), saved_tractions))
    @test all(state -> state.D == state.D_visc == 0.0, ctx.gp_trial_states)
    assembled_outputs = (copy(separations), copy(tractions))
    @test JuBat.evaluate_czm_response(mesh, 2 * u, param; czm=ctx, assemble_equilibrium=false) ==
        assembled_outputs
    @test JuBat.same_csc_contents(K, saved_K)
end

@testset "Cylindrical arc stiffness factor reuse" begin
    ws = CZMAssemblyWorkspace(3, 1)
    K = sparse([4.0 1 0; 2 5 1; 0 1 3])
    b = [1.0, 2.0, -3.0]
    solve(A, rhs=b) = JuBat.solve_czm_linear_system_cached!(ws, A, rhs)
    x = solve(K)
    first_factor = ws.K_bc_factorization
    @test isequal(x, K \ b)
    @test isequal(solve(copy(K), -b), K \ (-b))
    @test ws.K_bc_factorization === first_factor

    changed = copy(K)
    changed[2, 2] += 0.5
    @test isequal(solve(changed), changed \ b)
    f = ws.K_bc_factorization
    @test f !== first_factor
    @test isequal(first_factor \ b, x)

    # Retain the CSC pattern and force failure at each stage of a cache update.
    singular = copy(changed)
    singular[1, 1] = singular[1, 2] = 0.0
    @test nnz(singular) == nnz(changed)
    @test_throws SingularException solve(singular)
    @test_throws DimensionMismatch solve(K, b[1:2])
    @test ws.K_bc_factorization === f
    @test JuBat.same_csc_contents(ws.K_bc_factor_matrix, changed)
    @test isequal(f.nzval, changed.nzval)
    @test isequal(solve(changed), changed \ b)

    # A change of values alone can change Julia's sparse factorize dispatch.
    symmetric = copy(K)
    symmetric[2, 1] = 1.0
    @test isequal(solve(symmetric), symmetric \ b)
    @test typeof(ws.K_bc_factorization) === typeof(factorize(symmetric))
    solve(K)
    triangular = copy(K)
    triangular[1, 2] = triangular[2, 3] = 0.0
    @test isequal(solve(triangular), triangular \ b)
    @test ws.K_bc_factorization isa LowerTriangular
    # LowerTriangular is a view. Mutating the caller's CSC must not silently
    # change the cached solve or prevent publishing a new matrix snapshot.
    original = copy(triangular)
    triangular[2, 2] += 0.5
    @test isequal(solve(original), original \ b)
    @test isequal(solve(triangular), triangular \ b)
    @test JuBat.same_csc_contents(ws.K_bc_factor_matrix, triangular)
    @test isequal(solve(original), original \ b)

    solve(K)
    old = ws.K_bc_factorization
    other = copy(K)
    other[1, 3] = 0.25
    @test isequal(solve(other), other \ b)
    @test ws.K_bc_factorization !== old
end

@testset "Cylindrical arc precision and direct updates" begin
    param = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), JuBat.Option()).param
    mesh, _ = JuBat.create_unit_czm_strip(param)
    workspace = JuBat.CZMWorkspace(mesh, param)
    ws = JuBat.assembly_workspace(mesh; czm_workspace=workspace)
    tol = 2.0^-10
    czm = (; workspace, bc_dofs=Int64[], options=JuBat.CzmOptions(;tol))
    n = 2size(mesh.node, 1)
    K = spdiagm(0 => ones(n))
    K[1,2], K[2,1] = 0.25, -0.5
    direction = zeros(n)
    direction[1] = 1.0
    load = K * direction
    function precision(R, mode=:split; A=K, F=load)
        return JuBat.cylindrical_arc_precision(mesh, param, czm, A, R, F, direction,
            1.0, 0.0, mode, Ref{Union{Nothing,JuBat.ArcBorderedFactor}}(nothing),
            Dict(:linear_solves => 0))
    end

    # R parallel to F gives a pure load correction with zero opening.
    @test precision(-0.5tol * load) == (passed=true, correction=nothing)
    @test ws.K_bc_factorization === nothing
    critical = precision(-tol * load)
    @test !critical.passed
    @test critical.correction.delta_lambda == tol
    @test isequal(critical, precision(-tol * load, :bordered))
    @test ws.K_bc_factorization === nothing

    # An opening above tolerance must reject even with no load correction.
    elem = first(mesh.cohesive_elements)
    ip = JuBat.collector_params(param, elem.interface_type)
    opening = zeros(n)
    opening[2 .* elem.nodes_top] .= 2tol * ip.δ_0 * param.scale.δ_czm / param.scale.L
    R = K * opening
    @test precision(R) == (passed=false, correction=nothing)
    factor = ws.K_bc_factorization
    @test JuBat.same_csc_contents(ws.K_bc_factor_matrix, K)
    @test isequal(JuBat.czm_linear_solve(K, R, czm.bc_dofs;
        czm_workspace=workspace), opening)
    @test ws.K_bc_factorization === factor
    direct = precision(R, :bordered)
    @test !direct.passed && iszero(direct.correction.delta_lambda)
    @test direct.correction.delta_u == opening

    # A near-orthogonal load direction and an actual fold both need the border.
    nearly_tangent = copy(direction)
    nearly_tangent[1:2] = [eps(Float64), 1.0]
    @test JuBat.arc_schur_precision(ws, K, R, K * nearly_tangent, direction, 0.0) === nothing
    singular = copy(K)
    singular[1,1] = singular[2,1] = 0.0
    singular[3,2] = 0.5
    @test_throws SingularException lu(singular)
    fold = precision(direction; A=singular, F=direction)
    @test !fold.passed && fold.correction.delta_lambda == -1.0
    @test all(iszero, fold.correction.delta_u)
    @test ws.K_bc_factorization === factor
end
