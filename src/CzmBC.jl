# CZM boundary-node identification and Dirichlet enforcement.

# ========================================================================
# 6. 边界条件
# ========================================================================

# Shared mechanical boundary description; Cartesian arrays retain their penalty API.
struct MechanicalBoundary
    nodes::Dict{Int64,Symbol}
    coordinates::Matrix{Float64}
    provenance::Dict{Int64,Vector{Symbol}}
    start_nodes::Set{Int64}
    end_nodes::Set{Int64}
    geometric_inner::Set{Int64}
    geometric_outer::Set{Int64}
    a::Int64
    b::Int64
    inner_count::Int64
    outer_count::Int64
end

# Internal directional constraint carrier; old Cartesian DOF arrays keep their
# original enforcement and arithmetic. The IDs are the full Cartesian pins;
# radial relations are represented by the orthogonal free-space projector.
struct MechanicalBCDOFs <: AbstractVector{Int64}
    ids::Vector{Int64}
    boundary::MechanicalBoundary
    projector::SparseMatrixCSC{Float64,Int64}
    gauge::Union{Nothing,Vector{Float64}}
end
Base.size(d::MechanicalBCDOFs) = size(d.ids)
Base.getindex(d::MechanicalBCDOFs, i::Int) = d.ids[i]
Base.IndexStyle(::Type{MechanicalBCDOFs}) = IndexLinear()

function apply_bc_czm(K::SparseMatrixCSC{Float64,Int64}, F::Vector{Float64}; bc_nodes=nothing, bc_dofs=nothing, bc_vals=nothing)
    if bc_dofs isa MechanicalBCDOFs
        return apply_mechanical_bc(K,F,bc_dofs,bc_vals)
    end
    # 相对罚（重设计 v2 §6）：跟随矩阵对角量级，避免固定罚值掩盖非法系统刚度。
    dmax = maximum(abs, diag(K))
    penalty = 1e6 * dmax
    K_new = copy(K)
    F_new = copy(F)
    if bc_nodes !== nothing
        offsets = (fixed_x=(0,), fixed_y=(1,), fixed_xy=(0, 1))
        for (node, bc_type) in bc_nodes
            for offset in offsets[bc_type]
                dof = 2 * node - 1 + offset
                K_new[dof, dof] += penalty
                F_new[dof] = 0.0
            end
        end
    else
        for (dof, val) in zip(bc_dofs, bc_vals)
            K_new[dof, dof] += penalty
            F_new[dof] = penalty * val
        end
    end

    return K_new, F_new
end

"""
    resolve_mechanical_bc(node_sets, coordinates, czm_opt)

Merge the mesh's circle and endpoint contributions for bonded and CZM solves.
Endpoint exclusions do not remove independent circle support.
"""
function resolve_mechanical_bc(node_sets, coordinates, czm_opt::CzmOptions)

    nodes = Dict{Int64,Symbol}()
    provenance = Dict{Int64,Vector{Symbol}}()
    function contribute!(node, mode, source)
        push!(get!(provenance, node, Symbol[]), source)
        if mode === :fixed_xy || !haskey(nodes, node)
            nodes[node] = mode
        end
        return nothing
    end

    outer_mode = (fixed_xy=:fixed_xy, radial_slide=:radial)[czm_opt.outer_bc]
    for node in node_sets.outer
        contribute!(node, outer_mode, :outer)
    end
    if czm_opt.fix_inner
        for node in node_sets.inner
            contribute!(node, :fixed_xy, :inner)
        end
    end
    start_nodes = (none=(), fixed=node_sets.start_nodes,
        fixed_except_a=setdiff(node_sets.start_nodes, (node_sets.a,)))[czm_opt.start_bc]
    end_nodes = (none=(), fixed=node_sets.end_nodes,
        fixed_except_b=setdiff(node_sets.end_nodes, (node_sets.b,)))[czm_opt.end_bc]
    for node in start_nodes
        contribute!(node, :fixed_xy, :start)
    end
    for node in end_nodes
        contribute!(node, :fixed_xy, :end)
    end

    inner_count = czm_opt.fix_inner ? length(node_sets.inner) : 0
    return MechanicalBoundary(nodes, coordinates, provenance,
        node_sets.start_nodes, node_sets.end_nodes,
        node_sets.inner, node_sets.outer,
        node_sets.a, node_sets.b, inner_count, length(node_sets.outer))
end

function mechanical_boundary_dofs(bc::MechanicalBoundary)
    n = size(bc.coordinates, 1)
    ndof = 2n
    ids = Int64[]
    rows = Int64[]; cols = Int64[]; values = Float64[]
    rigid = zeros(ndof, 3)
    rigid[1:2:end, 1] .= 1.0
    rigid[2:2:end, 2] .= 1.0
    radius = maximum(hypot.(bc.coordinates[:,1], bc.coordinates[:,2]))
    rigid[1:2:end, 3] .= -bc.coordinates[:,2] ./ radius
    rigid[2:2:end, 3] .= bc.coordinates[:,1] ./ radius
    gram = zeros(3,3)
    for node in 1:n
        i = 2node-1; j = i+1
        kind = get(bc.nodes, node, :free)
        if kind == :fixed_xy
            append!(ids, (i,j))
            for d in (i,j)
                v = rigid[d,:]
                gram .+= v*v'
            end
        elseif kind == :radial
            x,y = bc.coordinates[node,1], bc.coordinates[node,2]
            r = hypot(x,y)
            nx,ny = x/r,y/r
            tx,ty = -ny,nx
            append!(rows,(i,i,j,j)); append!(cols,(i,j,i,j))
            append!(values,(tx*tx,tx*ty,ty*tx,ty*ty))
            v = nx*rigid[i,:] + ny*rigid[j,:]
            gram .+= v*v'
        else
            identity_weights = (free=(1.0, 1.0),)[kind]
            append!(rows,(i,j)); append!(cols,(i,j)); append!(values,identity_weights)
        end
    end
    P = sparse(rows,cols,values,ndof,ndof)
    eigenvalues = eigvals(Symmetric(gram))
    rank = count(v -> v > 1e-10*max(1.0,maximum(eigenvalues)), eigenvalues)
    gauge = nothing
    if rank == 2
        z = rigid[:,3]
        gauge = z/norm(z)
    end
    dofs = MechanicalBCDOFs(ids,bc,P,gauge)
    return dofs, zeros(length(ids))
end

function apply_mechanical_bc(K::SparseMatrixCSC{Float64,Int64}, F::Vector{Float64},
                             d::MechanicalBCDOFs, ::AbstractVector)
    scale = maximum(abs,diag(K))
    P = d.projector
    # Orthogonal elimination in ambient coordinates. The complement has no
    # coupling to free DOFs, so this is exact rather than a finite-penalty BC.
    complement = spdiagm(0=>ones(length(F))) - P
    return P*K*P + scale*complement, P*F
end

function apply_czm_dirichlet!(u::AbstractVector{Float64}, d::MechanicalBCDOFs,
                              vals::AbstractVector{Float64})
    u .= d.projector*u
    d.gauge === nothing || (u .-= d.gauge*dot(d.gauge,u))
    return u
end
function zero_czm_bc_entries!(v::AbstractVector{Float64}, d::MechanicalBCDOFs)
    v .= d.projector*v
    return v
end

function set_czm_residual!(R, u, d::AbstractVector{Int64}, vals)
    for (dof,val) in zip(d,vals)
        R[dof] = val-u[dof]
    end
    return R
end
function set_czm_residual!(R, u, d::MechanicalBCDOFs, vals)
    free_u = d.projector*u
    R .= d.projector*R + free_u-u
    # The gauge fixes only coordinate choice. Leave the physical torque in the
    # equilibrium residual: an unsupported torque must never be hidden.
    d.gauge === nothing || (R .-= d.gauge*dot(d.gauge,u))
    return R
end

function czm_linear_solve(K, R, d::AbstractVector{Int64}; czm_workspace::Union{Nothing,CZMWorkspace}=nothing, equilibrated=false)
    equilibrated && return solve_equilibrated(K,R)
    return czm_workspace === nothing ? K\R : solve_czm_linear_system_cached!(
        assembly_workspace(czm_workspace.mesh;czm_workspace=czm_workspace),K,R)
end
function czm_linear_solve(K, R, d::MechanicalBCDOFs; czm_workspace::Union{Nothing,CZMWorkspace}=nothing, equilibrated=false)
    if d.gauge === nothing
        delta = equilibrated ? solve_equilibrated(K,R) :
            (czm_workspace === nothing ? K\R : solve_czm_linear_system_cached!(
                assembly_workspace(czm_workspace.mesh;czm_workspace=czm_workspace),K,R))
    else
        z = d.gauge
        # A sparse bordered equation imposes zero mean rotation without a
        # dense rank-one stiffness, or a hidden tangential pin at an endpoint.
        column = sparse(reshape(z,:,1))
        A = [K column; transpose(column) spzeros(1,1)]
        rhs = vcat(R,0.0)
        solution = solve_equilibrated(A,rhs)
        delta = solution[1:length(R)]
    end
    apply_czm_dirichlet!(delta,d,zeros(length(d)))
    return delta
end

function mechanical_boundary_signature(d::MechanicalBCDOFs)
    return repr((size(d.boundary.coordinates),d.projector.colptr,d.projector.rowval,
                 d.projector.nzval,d.gauge))
end

function mechanical_boundary_diagnostics(u, raw_R, d::MechanicalBCDOFs)
    bc = d.boundary
    constrained = u-d.projector*u
    gauge_coordinate = d.gauge === nothing ? 0.0 : dot(d.gauge,u)
    free_R = d.projector*raw_R
    z = zeros(length(u))
    z[1:2:end] .= -bc.coordinates[:,2]
    z[2:2:end] .= bc.coordinates[:,1]
    return (free_residual=norm(free_R),
        constraint_violation=hypot(norm(constrained),gauge_coordinate),
        gauge_present=d.gauge !== nothing, gauge_coordinate=gauge_coordinate,
        gauge_moment=d.gauge === nothing ? 0.0 : dot(z,raw_R),
        constraint_count=2count(==(:fixed_xy),values(bc.nodes))+
                         count(==(:radial),values(bc.nodes)),
        reaction=raw_R-free_R)
end
