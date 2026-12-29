include("CzmSolveCommon.jl")
include("CzmSolveBasic.jl")
include("CzmSolveLoadSubstep.jl")
include("CzmSplitEvents.jl")
include("CzmSolveArcLength.jl")

"""
    solve_czm_step(czm_mesh, param, ms; czm, exact_separator_restart=false, predict_separator_active_set=false, separator_constraint_search=false, predict_separator_reclosure=false)

实验选项 exact_separator_restart=true 仅用于隔膜摩擦接触 basic/gp_basic 的单步对照。
法向乘子更新后，在上一轮平衡位移直接组装精确方程，跳过活动集预测。
iter_method="gp_ptc" 独立选用伪瞬态 Newton 方向，不与平滑预测实验混用。
该方法要求摩擦接触和无整体转动零模的边界，仍按精确力和间隙验收。
predict_separator_active_set=true 在精确回溯连续被拒后，按预估的接触分支修正一次方向。
separator_constraint_search=true 用开闭与黏滑指标限制精确 Newton 试探步长。
predict_separator_reclosure=true 仅对预计重新承压的张开对做法向割线方向修正。
四个选项可独立启用，均不改变最终验收条件。

czm 是含 workspace/options/load/prestress/boundary/bc_dofs/bc_vals 的入口 NamedTuple；
边界及自由度在实际调用入口解析一次，求解与目标校正只读复用。
完整 CZMVariables 在算法准备阶段及求解异常作用域内构造。
load.F_ext 为二维单位高度节点力的无量纲向量：物理 N/m 除 σ_ref*L；若给定高度 H
上的物理总节点力 N，则除 σ_ref*L*H。坐标与位移除 L。load.dt_seconds 及 viscous_tau
均为实际物理秒；load.sample_time_seconds 为全局物理采样秒数，不是候选发布时刻。
此接口不按数值大小猜测或转换单位，纯外力调用须显式提供三组零热化场。
"""
function solve_czm_step(czm_mesh::CohesiveMesh, param::Params, ms::MechState;
        czm, exact_separator_restart::Bool=false, predict_separator_active_set::Bool=false,
        separator_constraint_search::Bool=false, predict_separator_reclosure::Bool=false)
    czm_opt, czm_workspace = czm.options, czm.workspace
    prestress, boundary = czm.prestress, czm.boundary
    validate_czm_arc_force_form(czm_opt; prestress)
    validate_separator_options(czm_opt)
    check_separator_mesh(czm_mesh, czm_opt)
    if (exact_separator_restart || predict_separator_active_set || separator_constraint_search || predict_separator_reclosure) && (czm_mesh.separator_interface !== :frictional ||
            lowercase(czm_opt.iter_method) ∉ ("basic", "gp_basic"))
        throw(ArgumentError("separator solver experiments require frictional basic or gp_basic"))
    end
    length(ms.u_prev)==2size(czm_mesh.node,1) || throw(DimensionMismatch("CZM displacement length"))
    all(isfinite,ms.u_prev) || throw(ArgumentError("non-finite CZM displacement"))
    check_separator_contact_history(czm_mesh, ms, czm_opt)
    length(ms.damage_states)==length(czm_mesh.cohesive_elements) || throw(DimensionMismatch("element damage history length"))
    all(s->all(f->isfinite(getfield(s,f)),fieldnames(typeof(s))) && 0<=s.D<=1 && 0<=s.D_visc<=1,ms.damage_states) || throw(ArgumentError("invalid element damage history"))
    czm_opt.winding_prestress && prestress===nothing && throw(ArgumentError(
        "winding_prestress=true requires explicit prestress input"))
    czm_mesh.separator_interface === :frictional && prestress !== nothing && throw(ArgumentError(
        "frictional separator contact requires small strain without winding prestress"))
    check_czm_workspace(czm_mesh, czm_workspace)
    czm_workspace.param === param || throw(ArgumentError("CZM workspace belongs to different frozen parameters"))
    check_czm_plane_assumption(czm_opt, czm_workspace)
    check_mechanical_plane_history(ms, czm_workspace.plane_assumption)
    czm_opt.outer_bc === :radial_slide && czm_opt.geo_nonlinear && throw(ArgumentError(
        "radial_slide requires geo_nonlinear=false"))
    boundary.coordinates == czm_mesh.node || throw(ArgumentError(
        "mechanical boundary coordinates differ from solver mesh"))
    result = _solve_czm_step_impl(czm_mesh, param, ms; czm, exact_separator_restart, predict_separator_active_set, separator_constraint_search, predict_separator_reclosure)
    result.converged && (ms.mechanics_initialized=true)
    return result
end

"""
    czm_viscous_beta(czm_opt, dt_seconds)

按两次 CZM 更新间实际经过的物理秒数计算后向 Euler 粘性松弛系数。
"""
function czm_viscous_beta(czm_opt::CzmOptions, dt_seconds::Union{Nothing, Real})
    czm_opt.viscous_enabled || return 1.0
    τ = czm_opt.viscous_tau
    isfinite(τ) && τ >= 0.0 || throw(ArgumentError(
        "CZM viscous_tau must be finite and nonnegative seconds, got $τ"))
    τ == 0.0 && return 1.0
    dt_seconds === nothing && throw(ArgumentError(
        "CZM viscosity requires the elapsed physical time in seconds"))
    Δt = Float64(dt_seconds)
    isfinite(Δt) && Δt > 0.0 || throw(ArgumentError(
        "CZM viscosity requires finite positive elapsed seconds, got $Δt"))
    return Δt / (τ + Δt)
end

function czm_snapshot_source_state()
    repo_root = normpath(joinpath(@__DIR__, ".."))
    return (
        git_head=readchomp(`git -c core.excludesFile= -C $repo_root rev-parse HEAD`),
        source_status=read(`git -c core.excludesFile= -c core.autocrlf=false -C $repo_root status --short -- src`, String),
        source_diff=read(`git -c core.excludesFile= -c core.autocrlf=false -C $repo_root diff -- src`, String),
        project_toml=read(joinpath(repo_root, "Project.toml"), String),
        julia_version=string(VERSION),
    )
end

function save_czm_step_snapshot(path::String, czm_mesh::CohesiveMesh,
        ms_before::MechState, param::Params, load::MechanicalLoad,
        czm_opt::CzmOptions, boundary)
    payload = (
        format_version=3,
        source=czm_snapshot_source_state(),
        czm_mesh=czm_mesh,
        mech=ms_before,
        param=param,
        load=deepcopy(load),
        czm_opt=deepcopy(czm_opt),
        boundary=deepcopy(boundary),
    )
    mkpath(dirname(path))
    temp_path = path * ".tmp"
    open(temp_path, "w") do io
        serialize(io, payload)
    end
    mv(temp_path, path; force=true)
    return path
end

function replay_czm_step_snapshot(path::String)
    snapshot = open(deserialize, path)
    snapshot.format_version == 1 && throw(ArgumentError(
        "CZM snapshot format 1 lacks the mechanical sampling time and cannot be migrated automatically"))
    snapshot.format_version == 3 || throw(ArgumentError(
        "unsupported CZM snapshot format $(snapshot.format_version)"))
    snapshot.source == czm_snapshot_source_state() || throw(ArgumentError(
        "CZM snapshot source differs from the current source tree"))
    ms = deepcopy(snapshot.mech)
    czm_opt = deepcopy(snapshot.czm_opt)
    czm_opt.snapshot_path = ""
    czm_workspace = CZMWorkspace(snapshot.czm_mesh, snapshot.param;
        plane_assumption=czm_opt.plane_assumption)
    boundary = snapshot.boundary
    bc_dofs, bc_vals = mechanical_boundary_dofs(boundary)
    result = solve_czm_step(snapshot.czm_mesh, snapshot.param, ms;
        czm=(;workspace=czm_workspace,options=czm_opt,load=deepcopy(snapshot.load),
            prestress=nothing,boundary,bc_dofs,bc_vals))
    return result, ms
end

"""
    _solve_czm_step_impl(czm_mesh, param, ms; czm, exact_separator_restart, predict_separator_active_set, separator_constraint_search, predict_separator_reclosure) -> CZMResult

CZM 单步统一入口。演化状态在 `ms::MechState` 上收敛提交；失败不触碰。
"""
function _solve_czm_step_impl(czm_mesh::CohesiveMesh, param::Params, ms::MechState;
        czm, exact_separator_restart::Bool=false, predict_separator_active_set::Bool=false,
        separator_constraint_search::Bool=false, predict_separator_reclosure::Bool=false)
    load, czm_opt, czm_workspace = czm.load, czm.options, czm.workspace
    prestress, boundary = czm.prestress, czm.boundary
    bc_dofs, bc_vals = czm.bc_dofs, czm.bc_vals
    method = lowercase(czm_opt.iter_method)
    arc_length = is_czm_arc_length(method)
    spherical_arc = arc_length && bulk_embeds_eigenstrain(czm_opt)
    cylindrical_arc = arc_length && !spherical_arc
    if cylindrical_arc && ms.gp_damage_states !== nothing &&
       any(s -> s.D_visc != s.D, ms.gp_damage_states)
        throw(ArgumentError("nongeometric arc_length cannot advance lagged GP viscous damage without physical-time relaxation"))
    end
    if czm_opt.viscous_enabled && czm_opt.viscous_tau > 0.0 && method ∉ ("gp_basic", "gp_ptc")
        throw(ArgumentError("Physical-time CZM viscosity requires gp_basic or gp_ptc so damage relaxes once per accepted time step"))
    end
    visc_beta = czm_viscous_beta(czm_opt, load.dt_seconds)

    if spherical_arc && !czm_opt.geo_nonlinear && !iszero(czm_opt.wall_time_limit_seconds)
        throw(ArgumentError("wall_time_limit_seconds is only supported by linear-elastic cylindrical arc_length"))
    end

    snapshot_enabled = !isempty(czm_opt.snapshot_path)
    snapshot_enabled && !cylindrical_arc && throw(ArgumentError(
        "CZM step snapshots currently require linear-elastic cylindrical arc_length"))
    ms_before = if snapshot_enabled
        deepcopy(ms)
    else
        nothing
    end
    load_before = if snapshot_enabled
        deepcopy(load)
    else
        nothing
    end

    result = try
        if czm_mesh.separator_interface === :frictional
            solve_czm_separator_step(czm_mesh, param, ms; czm, visc_beta, exact_separator_restart, predict_separator_active_set, separator_constraint_search, predict_separator_reclosure)
        elseif method == "load_substep"
            czm, initial = prepare_czm_solver_variables(czm_mesh, param, ms, load,
                deepcopy(czm_opt); czm_workspace, visc_beta, prestress, boundary, bc_dofs, bc_vals)
            newton_raphson_czm(czm_mesh, param, ms, initial; czm)
        elseif method == "basic" || method == "gp_basic"
            czm, initial = prepare_czm_solver_variables(czm_mesh, param, ms, load,
                deepcopy(czm_opt); czm_workspace, visc_beta, prestress, boundary, bc_dofs, bc_vals)
            solve_czm_basic_step(czm_mesh, param, ms, initial; czm)
        elseif spherical_arc
            czm, initial = prepare_czm_arc_geo_variables(czm_mesh, param, ms, load,
                deepcopy(czm_opt); czm_workspace, visc_beta, prestress, boundary, bc_dofs, bc_vals)
            solve_czm_arc_geo_step(czm_mesh, param, ms, initial; czm)
        elseif cylindrical_arc
            czm, initial = prepare_czm_arc_length_variables(czm_mesh, param, ms, load,
                deepcopy(czm_opt); czm_workspace, visc_beta, boundary, bc_dofs, bc_vals)
            solve_czm_arc_length_step(czm_mesh, param, ms, initial; czm)
        else
            error("Unknown CZM iteration method: $(czm_opt.iter_method). Use 'basic', 'gp_basic', 'gp_ptc' (frictional), 'load_substep', or 'arc_length'.")
        end
    catch err
        if snapshot_enabled
            try
                save_czm_step_snapshot(czm_opt.snapshot_path, czm_mesh,
                    ms_before, param, load_before, czm_opt, boundary)
            catch snapshot_err
                error("CZM solve failed: $(sprint(showerror, err)); snapshot failed: $(sprint(showerror, snapshot_err))")
            end
        end
        rethrow()
    end
    if snapshot_enabled && !result.converged
        save_czm_step_snapshot(czm_opt.snapshot_path, czm_mesh,
            ms_before, param, load_before, czm_opt, boundary)
    end
    return result
end

function solve_czm_separator_step(czm_mesh::CohesiveMesh, param::Params, ms::MechState;
        czm, visc_beta, exact_separator_restart::Bool=false, predict_separator_active_set::Bool=false,
        separator_constraint_search::Bool=false, predict_separator_reclosure::Bool=false)
    czm_workspace, options = czm.workspace, czm.options
    contact = prepare_separator_contact(czm_mesh, param, czm_workspace.plane_assumption,
        ms.separator_contact, options.friction_mu)
    separator_contact_gap_error(contact.previous) <= contact.gap_tolerance ||
        throw(ArgumentError("accepted separator contact history violates the gap tolerance"))
    use_substeps = lowercase(options.iter_method) == "load_substep"
    staged = MechState(czm_mesh)
    pseudo_transient = lowercase(options.iter_method) == "gp_ptc"
    # A diagonal shift would remove the null mode checked by the bordered solve.
    dofs = czm.bc_dofs
    pseudo_transient && dofs isa MechanicalBCDOFs && dofs.gauge !== nothing &&
        throw(ArgumentError("gp_ptc requires boundary constraints without a rotation gauge"))
    warm_start = nothing
    total_iterations = 0
    gap_error = Inf
    max_augmentations = 20
    for _ in 1:max_augmentations
        # All Newton trials re-evaluate material evolution from the accepted
        # time step, regardless of the number of multiplier updates.
        solver, initial = prepare_czm_solver_variables(czm_mesh, param, ms, czm.load,
            options; czm_workspace, visc_beta, prestress=czm.prestress, boundary=czm.boundary,
            bc_dofs=czm.bc_dofs, bc_vals=czm.bc_vals, separator_contact=contact)
        if warm_start !== nothing
            copyto!(initial.u, warm_start)
        end
        result = if use_substeps
            newton_raphson_czm(czm_mesh, param, ms, initial; czm=solver, commit_to=staged)
        else
            active = warm_start === nothing || exact_separator_restart || pseudo_transient ?
                nothing : SeparatorActivePredictor(contact.state)
            solve_czm_basic_step(czm_mesh, param, ms, initial; czm=solver, commit_to=staged,
                active, pseudo_transient, multiplier_updated=warm_start !== nothing, predict_separator_active_set, separator_constraint_search, predict_separator_reclosure)
        end
        total_iterations += result.iterations
        result.iterations = total_iterations
        result.converged || return result

        gap_error = separator_contact_gap_error(contact.state)
        if gap_error <= contact.gap_tolerance
            commit_czm_state!(ms, czm_workspace, staged.u_prev, staged.damage_states,
                staged.gp_damage_states, staged.last_eigenstrain; plastic_states=staged.plastic_states,
                plastic_geo_nonlinear=staged.plastic_geo_nonlinear, separator_contact=contact.state)
            return result
        end
        for i in eachindex(contact.multiplier)
            contact.multiplier[i] = contact.state[i].pressure
        end
        # load_substep uses accepted displacement to define its reference force.
        use_substeps || (warm_start = result.displacement)
    end
    error("separator contact did not converge after $max_augmentations normal augmentations " *
          "(maximum gap error = $gap_error, tolerance = $(contact.gap_tolerance))")
end
