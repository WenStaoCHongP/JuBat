function solve_czm_basic_step(czm_mesh::CohesiveMesh, param::Params,
        ms::MechState, initial; czm::CZMVariables)
        nnode = size(czm_mesh.node, 1)
        ndof = 2 * nnode
        n_coh = length(czm_mesh.cohesive_elements)

        result = CZMResult(ndof, n_coh)
        u = initial.u
        u_start = copy(ms.u_prev)
        gp_states = czm.gp_damage_states
        gp_trial_states = czm.gp_trial_states
        gp_weights = initial.gp_weights
        damage_states = initial.damage_states
        check_czm_external_load(czm.bc_dofs, czm.rhs)
        evaluate = u_trial -> assemble_czm_solver_system!(czm_mesh, u_trial, param; czm)

        total_iter = 0
        R_norm = Inf
        failure_R_norm = Inf
        converged = false
        converged_R_norm = Inf
        separations = Vector{Tuple{Float64, Float64}}(undef, n_coh)
        tractions = Vector{Tuple{Float64, Float64}}(undef, n_coh)
        cached_K = nothing
        cached_f_int = nothing
        cached_separations = nothing
        cached_tractions = nothing

        # One final assembly after the last Newton correction is needed to
        # judge that correction; it does not grant an extra Newton step.
        for iter in 1:(czm.options.max_iter + 1)
            iter <= czm.options.max_iter && (total_iter += 1)

            # 线搜索接受的试探装配在相同输入下与入口装配逐位一致，可直接复用；
            # 缓存生命周期内唯一的 ws 写者是线性求解的因子缓存字段（与装配
            # 输出别名 disjoint），任何 break 路径都不再消费缓存
            if cached_K === nothing
                K_total, f_int_total, separations, tractions =
                    assemble_czm_solver_system!(czm_mesh, u, param; czm)
            else
                K_total = cached_K
                f_int_total = cached_f_int
                separations = cached_separations
                tractions = cached_tractions
                cached_K = nothing
                cached_f_int = nothing
                cached_separations = nothing
                cached_tractions = nothing
            end

            R = czm.rhs - f_int_total

            set_czm_residual!(R, u, czm.bc_dofs, czm.bc_vals)

            R_norm = norm(R)
            failure_R_norm = R_norm
            if R_norm < czm.options.tol
                trial_gp_states = clone_damage_states(gp_trial_states)
                trial_damage_states = aggregate_gp_damage_states(trial_gp_states, gp_weights)
                czm.gp_damage_states = trial_gp_states
                czm.gp_trial_states = nothing
                czm.visc_beta = 0.0
                _, f_int_committed, sep_committed, trac_committed =
                    assemble_czm_solver_system!(czm_mesh, u, param; czm)
                R_committed = czm.rhs - f_int_committed
                set_czm_residual!(R_committed, u, czm.bc_dofs, czm.bc_vals)
                committed_R_norm = norm(R_committed)
                failure_R_norm = committed_R_norm
                if committed_R_norm < czm.options.tol
                    damage_states = trial_damage_states
                    gp_states = trial_gp_states
                    converged = true
                    converged_R_norm = committed_R_norm
                    separations, tractions = sep_committed, trac_committed
                    break
                end
                break
            end

            iter > czm.options.max_iter && break
            K_bc, R_bc = apply_bc_czm(K_total, R;
                bc_dofs=czm.bc_dofs, bc_vals=czm.bc_vals)

            Δu = try
                if czm.options.geo_nonlinear
                    solve_equilibrated(K_bc, R_bc)
                else
                    czm_linear_solve(K_bc, R_bc, czm.bc_dofs;
                        czm_workspace=czm.workspace)
                end
            catch err
                err isa Union{SingularException,ZeroPivotException} || rethrow()
                break
            end

            if any(isnan, Δu) || any(isinf, Δu)
                break
            end

            u, R_norm, ls_accepted, α_used, ls_assembly =
                backtrack_line_search!(evaluate, u, Δu, R_norm; czm)
            failure_R_norm = R_norm

            if !ls_accepted
                break
            end
            cached_K, cached_f_int, cached_separations, cached_tractions = ls_assembly
        end

        if !converged
            u = u_start
            damage_states = clone_damage_states(ms.damage_states)   # 未收敛不触碰 ms（试探态丢弃）
        end

        if !converged
            czm.gp_damage_states = gp_states
            czm.gp_trial_states = nothing
            czm.visc_beta = 0.0
            _, f_int_total, separations, tractions =
                assemble_czm_solver_system!(czm_mesh, u, param; czm)
            R = czm.rhs - f_int_total
            set_czm_residual!(R, u, czm.bc_dofs, czm.bc_vals)
            R_norm = norm(R)
        end

        # 失败时位移/历史回滚，但报告最后试算残差；回滚态可能恰好
        # 在旧损伤下平衡，其小残差不能解释本次求解为何失败。
        final_R_norm = converged ? converged_R_norm : failure_R_norm

        result.converged = converged
        result.iterations = total_iter
        result.residual_norm = final_R_norm
        result.displacement = u
        fill_czm_result!(result, u, damage_states, separations, tractions)
        if converged
            commit_czm_state!(ms,czm.workspace,u,damage_states,gp_states,czm.eigenstrain;
                plastic_states=czm.options.j2_plasticity ? czm.trial_plastic_states : ms.plastic_states,
                plastic_geo_nonlinear=czm.options.j2_plasticity ? czm.options.geo_nonlinear : nothing)
        end
        return result
    end

