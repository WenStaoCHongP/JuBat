function solve_czm_basic_step(czm_mesh::CohesiveMesh, param::Params,
        ms::MechState, initial; czm::CZMVariables, commit_to::MechState=ms,
        active::Union{Nothing,SeparatorActivePredictor}=nothing, multiplier_updated::Bool=false,
        predict_separator_active_set::Bool=false, separator_constraint_search::Bool=false,
        predict_separator_reclosure::Bool=false, pseudo_transient::Bool=false)
        czm.separator_contact !== nothing && commit_to === ms && throw(ArgumentError(
            "frictional separator contact must advance via solve_czm_step"))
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
        contact = czm.separator_contact
        contact === nothing || (contact.smoothing_force = 0.0)
        initial_smoothing = 0.0
        # Shifts in normalized solver units regularize the direction alone. A
        # restart changes normal forces locally while retaining the previous u.
        shift = multiplier_updated ? 40.0 : 0.05
        start_force = start_normal = 0.0
        if pseudo_transient && !multiplier_updated
            # Keep smoothing at the force tolerance scale even for a large load
            # increment. Switch back to the exact law before checking equilibrium.
            contact.smoothing_force = czm.options.tol / sqrt(length(contact.previous))
        end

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
            if !pseudo_transient && !multiplier_updated && contact !== nothing && active === nothing &&
               advance_separator_predictor!(contact, R_norm, czm.options.tol, iter)
                if iter == 1
                    initial_smoothing = contact.smoothing_force
                end
                continue
            end
            if pseudo_transient && contact.smoothing_force > 0.0 &&
                    (R_norm < 0.75*czm.options.tol || iter >= 30)
                contact.smoothing_force = 0.0
                continue
            end
            # An updated multiplier may be below the global force tolerance
            # while the same gap is still violated. Reduce the imbalance before
            # advancing it again. Slow tangential modes need not meet the
            # additional forcing test once the normal residual has dropped.
            correct_gap = false
            # Limit this extra forcing to the multiplier correction and the
            # first active-set reassembly. Never extend the Newton budget.
            if pseudo_transient && multiplier_updated && iter <= min(2, czm.options.max_iter)
                normal = norm(first(separator_contact_displacement(pair, R)) for pair in czm_mesh.contact_pairs)
                if iter == 1
                    start_force, start_normal = R_norm, normal
                end
                correct_gap = R_norm > 0.45*start_force && normal > 0.3*start_normal &&
                    separator_contact_gap_error(contact.state) > contact.gap_tolerance
            end
            if R_norm < czm.options.tol && !correct_gap && (contact === nothing || iszero(contact.smoothing_force))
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
            if active !== nothing
                K_total, f_int_active, _, _ =
                    assemble_czm_solver_system!(czm_mesh, u, param; czm, separator_active=active)
                R = czm.rhs - f_int_active
                set_czm_residual!(R, u, czm.bc_dofs, czm.bc_vals)
            end
            K_step = pseudo_transient ? K_total + shift*I : K_total
            K_bc, R_bc = apply_bc_czm(K_step, R;
                bc_dofs=czm.bc_dofs, bc_vals=czm.bc_vals)

            Δu = try
                d = if czm.options.geo_nonlinear
                    solve_equilibrated(K_bc, R_bc)
                else
                    czm_linear_solve(K_bc, R_bc, czm.bc_dofs;
                        czm_workspace=czm.workspace)
                end
                if predict_separator_reclosure && active === nothing &&
                        iszero(contact.smoothing_force) && all(isfinite, d)
                    d = predict_separator_reclosure_direction(czm, d, K_total, R, R_norm)
                end
                d
            catch err
                err isa Union{SingularException,ZeroPivotException} || rethrow()
                break
            end

            if any(isnan, Δu) || any(isinf, Δu)
                break
            end

            if active !== nothing
                fraction = separator_contact_entry_fraction(czm_mesh, contact, Δu, R_norm)
                direction = fraction * Δu
                extrapolate_separator_traction!(active, czm_mesh, direction)
                u = u + direction
                apply_czm_dirichlet!(u, czm.bc_dofs, czm.bc_vals)
                continue
            end
            solve_correction = !pseudo_transient && contact !== nothing && contact.smoothing_force > 0.0 ?
                separator_affine_correction(K_bc, czm) : nothing
            contact_system = predict_separator_active_set && contact !== nothing &&
                iszero(contact.smoothing_force) ? (K_total, R) : nothing
            limit_contact = separator_constraint_search && contact !== nothing && iszero(contact.smoothing_force)
            base_norm = R_norm
            # When the shift accounts for most of the residual, a switch can
            # increase its norm even as unbalanced work along the step drops.
            work = pseudo_transient && shift*norm(Δu) > 0.7*R_norm ? abs(dot(R, Δu)) : nothing
            u, R_norm, ls_accepted, α_used, ls_assembly =
                backtrack_line_search!(evaluate, u, Δu, R_norm; czm, solve_correction, contact_system, limit_contact, work)
            failure_R_norm = R_norm

            if pseudo_transient
                # A rejected direction consumes this iteration. The next assembly
                # starts from the untouched base state, not the last trial.
                if !ls_accepted
                    shift *= 10
                    continue
                elseif work !== nothing && α_used >= 0.125
                    shift *= 0.5
                elseif α_used < 0.25
                    shift *= 3
                elseif α_used == 1.0
                    shift *= min(0.9, R_norm/base_norm)
                end
            elseif !ls_accepted
                if contact !== nothing && contact.smoothing_force > 0.0
                    if contact.smoothing_force <= 1e-4*initial_smoothing
                        # The rejected line-search point last wrote the
                        # output buffer. Seed at the current iterate instead.
                        evaluate(u)
                        active = SeparatorActivePredictor(contact.state)
                        contact.smoothing_force = 0.0
                        continue
                    elseif contact.smoothing_force <= 4*czm.options.tol / sqrt(length(contact.previous))
                        contact.smoothing_force = 0.0
                        continue
                    end
                end
                break
            end
            cached_K, cached_f_int, cached_separations, cached_tractions = ls_assembly
        end

        if !converged
            u = u_start
            damage_states = clone_damage_states(ms.damage_states)   # 未收敛不触碰 ms（试探态丢弃）
        end

        if !converged
            contact === nothing || (contact.smoothing_force = 0.0)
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
            commit_czm_state!(commit_to,czm.workspace,u,damage_states,gp_states,czm.eigenstrain;
                plastic_states=czm.options.j2_plasticity ? czm.trial_plastic_states : ms.plastic_states,
                plastic_geo_nonlinear=czm.options.j2_plasticity ? czm.options.geo_nonlinear : nothing)
        end
        return result
    end

