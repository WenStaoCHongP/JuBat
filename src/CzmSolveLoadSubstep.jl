# ========================================================================
# 7. Newton-Raphson solver
# ========================================================================

"""
    newton_raphson_czm(czm_mesh, param, ms, initial; czm::CZMVariables)

Newton-Raphson nonlinear solver with load substeps.

# Returns
- `result`: CZMResult
- `new_czm_mesh`: updated CZM mesh with damage states
"""
function newton_raphson_czm(czm_mesh::CohesiveMesh, param::Params,
        ms::MechState, initial; czm::CZMVariables, commit_to::MechState=ms)
    czm.separator_contact !== nothing && commit_to === ms && throw(ArgumentError(
        "frictional separator contact must advance via solve_czm_step"))
    nnode = size(czm_mesh.node, 1)
    ndof = 2 * nnode
    n_coh = length(czm_mesh.cohesive_elements)

    result = CZMResult(ndof, n_coh)

    u = initial.u
    gp_start = czm.gp_damage_states
    gp_trial_states = czm.gp_trial_states
    gp_weights = initial.gp_weights
    damage_states = initial.damage_states
    visc_beta = czm.visc_beta

    # 增量载荷参考：u_prev 近似在上一时间步的平衡态
    # f_int(u_prev) ≈ 上一步外力，F_delta = 目标载荷 - 平衡内力（增量，通常很小）
    czm.gp_trial_states = nothing
    czm.visc_beta = 0.0
    _, f_int_ref, _, _ = assemble_czm_solver_system!(czm_mesh, u, param; czm)
    czm.gp_trial_states = gp_trial_states
    czm.visc_beta = visc_beta
    F_target = czm.rhs
    check_czm_external_load(czm.bc_dofs, F_target)
    F_delta = F_target - f_int_ref

    total_iter = 0
    load_progress = 0.0
    load_step = 0
    step_size = 1.0 / max(1, czm.options.load_steps)
    step_size_min = step_size / 128.0
    step_size_max = step_size

    last_R_norm = Inf
    converged_substep = false

    while load_progress < 1.0 - 1e-12
        load_step += 1
        target_progress = min(1.0, load_progress + step_size)
        # 从平衡态 f_int_ref 逐步推进到目标态 F_target
        F_applied = f_int_ref + target_progress * F_delta
        czm.rhs = F_applied

        u_start = copy(u)
        converged_substep = false
        last_R_norm = Inf
        cached_assembly = nothing

        for iter in 1:(czm.options.max_iter + 1)
            iter <= czm.options.max_iter && (total_iter += 1)

            if cached_assembly === nothing
                K_total, f_int_total, separations, tractions =
                    assemble_czm_solver_system!(czm_mesh, u, param; czm)
            else
                K_total, f_int_total, separations, tractions = cached_assembly
                cached_assembly = nothing
            end

            R = czm.rhs - f_int_total

            set_czm_residual!(R, u, czm.bc_dofs, czm.bc_vals)

            R_norm = norm(R)
            last_R_norm = R_norm
            if R_norm < czm.options.tol
                converged_substep = true
                load_progress = target_progress
                step_size = min(step_size * 1.25, step_size_max)
                break
            end

            # The last pass only judges the last permitted correction.
            iter > czm.options.max_iter && break

            K_bc, R_bc = apply_bc_czm(K_total, R;
                bc_dofs=czm.bc_dofs, bc_vals=czm.bc_vals)
            # R1-d：geo 路径与 basic 统一走对角均衡化（装配切线量级失衡，未均衡化
            # 分解填充 ~69×；非 geo 保持原路径）。失败语义不变：奇异即抛出
            Δu = czm_linear_solve(K_bc, R_bc, czm.bc_dofs;
                equilibrated=czm.options.geo_nonlinear)

            if any(isnan, Δu) || any(isinf, Δu)
                break
            end

            α = 1.0
            ls_accepted = false
            for _ in 1:8
                u_trial = u + α * Δu
                apply_czm_dirichlet!(u_trial, czm.bc_dofs, czm.bc_vals)

                K_trial, f_int_trial, sep_trial, trac_trial =
                    assemble_czm_solver_system!(czm_mesh, u_trial, param; czm)

                R_trial = czm.rhs - f_int_trial
                set_czm_residual!(R_trial, u_trial, czm.bc_dofs, czm.bc_vals)

                R_trial_norm = norm(R_trial)
                if R_trial_norm < R_norm
                    # 同一子步内输入不变；下一轮在任何新装配前消费响应。
                    # GP/塑性 trial 缓冲也保留在此接受点，不提交为历史。
                    u = u_trial
                    cached_assembly = (K_trial, f_int_trial, sep_trial, trac_trial)
                    ls_accepted = true
                    break
                end

                α *= 0.5
            end

            if !ls_accepted
                break
            end
        end

        if !converged_substep
            u = u_start
            step_size *= 0.5

            if step_size < step_size_min
                @warn "CZM adaptive load stepping stalled" load_progress=load_progress target_progress=target_progress residual=last_R_norm step_size=step_size
                break
            end

            @debug "Load substep $load_step failed, reducing step size and retrying..." load_progress=load_progress target_progress=target_progress residual=last_R_norm step_size=step_size
            continue
        end
    end

    K_total, f_int_total, separations, tractions =
        assemble_czm_solver_system!(czm_mesh, u, param; czm)

    F_applied_final = f_int_ref + load_progress * F_delta
    czm.rhs = F_applied_final
    R = czm.rhs - f_int_total
    set_czm_residual!(R, u, czm.bc_dofs, czm.bc_vals)
    R_norm = norm(R)

    result.converged = load_progress >= 1.0 - 1e-12 && R_norm < czm.options.tol
    result.iterations = total_iter
    result.residual_norm = R_norm
    result.displacement = u

    # 子步仅推进位移；所有试算固定目标本征应变并使用同一接受历史，只提交最终端点。
    if result.converged
        committed_gp = clone_damage_states(gp_trial_states)
        committed_damage = aggregate_gp_damage_states(committed_gp, gp_weights)
        czm.gp_damage_states = committed_gp
        czm.gp_trial_states = nothing
        czm.visc_beta = 0.0
        czm.rhs = F_target
        _, committed_force, committed_sep, committed_trac =
            assemble_czm_solver_system!(czm_mesh, u, param; czm)
        committed_R = czm.rhs - committed_force
        set_czm_residual!(committed_R, u, czm.bc_dofs, czm.bc_vals)
        result.residual_norm = norm(committed_R)
        result.converged = result.residual_norm < czm.options.tol
        if result.converged
            damage_states = committed_damage
            gp_start = committed_gp
            separations,tractions = committed_sep,committed_trac
        end
    end
    if !result.converged
        u = copy(ms.u_prev)
        damage_states = clone_damage_states(ms.damage_states)
        czm.gp_damage_states = gp_start
        czm.gp_trial_states = nothing
        czm.visc_beta = 0.0
        _, _, separations, tractions =
            assemble_czm_solver_system!(czm_mesh, u, param; czm)
        result.displacement = u
    end

    fill_czm_result!(result, u, damage_states, separations, tractions)

    if result.converged
        commit_czm_state!(commit_to,czm.workspace,u,damage_states,gp_start,czm.eigenstrain;
            plastic_states=czm.options.j2_plasticity ? czm.trial_plastic_states : ms.plastic_states,
            plastic_geo_nonlinear=czm.options.j2_plasticity ? czm.options.geo_nonlinear : nothing)
    end
    return result
end

