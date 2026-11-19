include("CzmSolveCommon.jl")
include("CzmSolveBasic.jl")
include("CzmSolveLoadSubstep.jl")
include("CzmSplitEvents.jl")
include("CzmSolveArcLength.jl")

"""
    solve_czm_step(czm_mesh, param, ms; czm)

czm 是含 workspace/options/load/prestress/boundary/bc_dofs/bc_vals 的入口 NamedTuple；
边界及自由度在实际调用入口解析一次，求解与目标校正只读复用。
完整 CZMVariables 在算法准备阶段及求解异常作用域内构造。
load.F_ext 为二维单位高度节点力的无量纲向量：物理 N/m 除 σ_ref*L；若给定高度 H
上的物理总节点力 N，则除 σ_ref*L*H。坐标与位移除 L。load.dt_seconds 及 viscous_tau
均为实际物理秒；load.sample_time_seconds 为全局物理采样秒数，不是候选发布时刻。
此接口不按数值大小猜测或转换单位，纯外力调用须显式提供三组零热化场。
"""
function solve_czm_step(czm_mesh::CohesiveMesh, param::Params, ms::MechState; czm)
    result = _solve_czm_step_impl(czm_mesh,param,ms;czm)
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
    τ == 0.0 && return 1.0
    Δt = Float64(dt_seconds)
    return Δt / (τ + Δt)
end

function czm_snapshot_source_state()
    repo_root = normpath(joinpath(@__DIR__, ".."))
    return (
        git_head=readchomp(`git -c core.excludesFile= -C $repo_root rev-parse HEAD`),
        source_status=read(`git -c core.excludesFile= -c core.autocrlf=false -C $repo_root status --short -- src`, String),
        source_diff=read(`git -c core.excludesFile= -c core.autocrlf=false -C $repo_root diff -- src`, String),
        project_toml=read(joinpath(repo_root, "example", "Project.toml"), String),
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
    ms = deepcopy(snapshot.mech)
    czm_opt = deepcopy(snapshot.czm_opt)
    czm_opt.snapshot_path = ""
    czm_workspace = CZMWorkspace(snapshot.czm_mesh, snapshot.param)
    boundary = snapshot.boundary
    bc_dofs, bc_vals = mechanical_boundary_dofs(boundary)
    result = solve_czm_step(snapshot.czm_mesh, snapshot.param, ms;
        czm=(;workspace=czm_workspace,options=czm_opt,load=deepcopy(snapshot.load),
            prestress=nothing,boundary,bc_dofs,bc_vals))
    return result, ms
end

"""
    _solve_czm_step_impl(czm_mesh, param, ms; czm) -> CZMResult

CZM 单步统一入口。演化状态在 `ms::MechState` 上收敛提交；失败不触碰。
"""
function _solve_czm_step_impl(czm_mesh::CohesiveMesh, param::Params, ms::MechState; czm)
    load, czm_opt, czm_workspace = czm.load, czm.options, czm.workspace
    prestress, boundary = czm.prestress, czm.boundary
    bc_dofs, bc_vals = czm.bc_dofs, czm.bc_vals
    methods = (basic=:basic, gp_basic=:basic, load_substep=:load_substep,
        arc_length=:arc_length, arclength=:arc_length, var"arc-length"=:arc_length)
    method = methods[Symbol(lowercase(czm_opt.iter_method))]
    visc_beta = czm_viscous_beta(czm_opt, load.dt_seconds)
    geo_nl = czm_opt.geo_nonlinear

    snapshot_enabled = !isempty(czm_opt.snapshot_path)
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
        if method === :load_substep
            czm, initial = prepare_czm_solver_variables(czm_mesh, param, ms, load,
                deepcopy(czm_opt); czm_workspace, visc_beta, prestress, boundary, bc_dofs, bc_vals)
            newton_raphson_czm(czm_mesh, param, ms, initial; czm)
        elseif method === :basic
            czm, initial = prepare_czm_solver_variables(czm_mesh, param, ms, load,
                deepcopy(czm_opt); czm_workspace, visc_beta, prestress, boundary, bc_dofs, bc_vals)
            solve_czm_basic_step(czm_mesh, param, ms, initial; czm)
        elseif geo_nl
            czm, initial = prepare_czm_arc_geo_variables(czm_mesh, param, ms, load,
                deepcopy(czm_opt); czm_workspace, visc_beta, prestress, boundary, bc_dofs, bc_vals)
            solve_czm_arc_geo_step(czm_mesh, param, ms, initial; czm)
        else
            czm, initial = prepare_czm_arc_length_variables(czm_mesh, param, ms, load,
                deepcopy(czm_opt); czm_workspace, visc_beta, boundary, bc_dofs, bc_vals)
            solve_czm_arc_length_step(czm_mesh, param, ms, initial; czm)
        end
    catch
        if snapshot_enabled
            save_czm_step_snapshot(czm_opt.snapshot_path, czm_mesh,
                ms_before, param, load_before, czm_opt, boundary)
        end
        rethrow()
    end
    if snapshot_enabled && !result.converged
        save_czm_step_snapshot(czm_opt.snapshot_path, czm_mesh,
            ms_before, param, load_before, czm_opt, boundary)
    end
    return result
end
