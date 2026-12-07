"""
    Solve(case; kwargs...)

Solve one coupled segment when `case.opt.cycle === nothing`. In this mode,
`return_final_state=true` includes a copy of the last accepted state.

With `voltage_cutoff_tolerance_s`, adaptive distributed-SPMe discharge locates
the lower cutoff using endpoint voltage and reports a `voltage_cutoff_bracket`
in seconds and volts when there are accepted states on both sides.
`accepted_step_callback(case, state, assembly; initial)` observes the initial
and each subsequent accepted state. Treat its borrowed inputs as read-only.
`retain_history=false` retains the initial and latest columns in the result.
Enabled CZM advances with each accepted interval using its actual duration.
Set `case.opt.output_dir` for CZM. Each call starts new mechanical CSV tables,
with one initial row and consecutive accepted-step numbers across all phases.

With a configured `CycleOption`, return a `CyclingResult`. The optional
`mechanical_seed` initializes the cycle mechanics. The callbacks
`phase_started(cycle, name, state)` and `phase_completed(cycle, name, result)`
observe each executed phase. Treat the state passed to `phase_started` as
read-only.
"""
function Solve(case::Case; kwargs...)
    case.opt.model == "thermal" &&
        throw(ArgumentError("Use solve_thermal for pure thermal cases."))
    cycle_opt = case.opt.cycle
    (; return_final_state, phase_type, variables, voltage_cutoff_tolerance_s,
        accepted_step_callback, retain_history, mechanical_seed, phase_started, phase_completed) =
        solve_options(cycle_opt; kwargs...)

    mechanical_csv = open_mechanical_csv(case)
    try
        cycling = cycle_opt !== nothing
        if cycling
            if case.opt.czm.enabled
                case.mesh["czm"] # Enabled mechanics requires its real topology.
            end
            (; n_cycles, half_cycle, charge_first, save_detailed, verbose) = cycle_opt
            if half_cycle
                n_cycles == 1 && !charge_first ||
                    throw(ArgumentError("half_cycle requires n_cycles=1 and charge_first=false"))
                all(t -> isfinite(t) && t > 0, (cycle_opt.t_discharge, cycle_opt.t_rest1)) ||
                    throw(ArgumentError("half_cycle requires positive finite t_discharge and t_rest1"))
            end
            cycling_result = CyclingResult(n_cycles)
            charge = (:charge, PHASE_CHARGE, cycle_opt.t_charge, "充电")
            discharge = (:discharge, PHASE_DISCHARGE, cycle_opt.t_discharge, "放电")
            rest1 = (:rest1, PHASE_REST, cycle_opt.t_rest1, "静置1")
            first_active, second_active = charge_first ? (charge, discharge) : (discharge, charge)
            phases = half_cycle ? (discharge, rest1) :
                (first_active, rest1, second_active, (:rest2, PHASE_REST, cycle_opt.t_rest2, "静置2"))

            # 初始化
            if verbose
                println("="^60)
                println("开始充放电循环仿真")
                println("="^60)
                @printf("  循环次数: %d\n", n_cycles)
                @printf("  负极初始浓度 cs0: %.1f mol/m³\n", case.param_dim.NE.cs0)
                @printf("  正极初始浓度 cs0: %.1f mol/m³\n", case.param_dim.PE.cs0)
                if half_cycle
                    println("  相位顺序: 放电 → 静置")
                    @printf("  放电: %.0fs, 截止 %.2fV\n", cycle_opt.t_discharge, case.param.cell.v_l)
                    @printf("  静置: %.0fs\n", cycle_opt.t_rest1)
                else
                    println("  循环顺序: ", first_active[4], " → 静置 → ", second_active[4], " → 静置")
                    @printf("  放电: %.0fs, 截止 %.2fV\n", cycle_opt.t_discharge, case.param.cell.v_l)
                    @printf("  充电: %.0fs, 截止 %.2fV\n", cycle_opt.t_charge, case.param.cell.v_h)
                    @printf("  静置: %.0fs + %.0fs\n", cycle_opt.t_rest1, cycle_opt.t_rest2)
                end
            end

            y0 = copy(ModelInitialisation(case))
            mech = if mechanical_seed !== nothing
                deepcopy(mechanical_seed)
            elseif haskey(case.mesh, "czm")
                MechState(case.mesh["czm"])
            else
                nothing
            end
            current_state = (; y=y0, mech, t_global=0.0)
            variables["accepted"] = current_state

            # SOH监控参数
            soh_threshold = case.opt.czm.soh_threshold
            initial_capacity = 0.0  # 初始放电容量（第一个循环结束后设置）
            soh_terminated = false  # SOH终止标志
        else
            n_cycles = 1
            phases = ((:single, phase_type, nothing, ""),)
        end

        for cycle in 1:n_cycles
            if cycling
                if verbose
                    println("\n" * "-"^40)
                    @printf("循环 %d/%d\n", cycle, n_cycles)
                    println("-"^40)
                end

                cycle_result = CycleResult(
                    cycle,
                    PhaseResult(), nothing, PhaseResult(), nothing,
                    0.0, 0.0, 0.0,
                    0.0, 0.0, 0,
                    0.0
                )

            end

            for (name, phase_type, duration, label) in phases
                if cycling
                    is_rest = phase_type == PHASE_REST
                    if is_rest && !(duration > 0)
                        verbose && println("  [", label, "] 跳过 (t=0，无扩散)")
                        continue
                    end

                    if verbose
                        print("  [", label, "] ")
                        is_rest && print("状态继承+锂扩散 ")
                    end
                    phase_started === nothing || phase_started(cycle, name, current_state)
                    configured_current = case.opt.Current
                    configured_dt = case.opt.dt
                    configured_time = case.opt.time
                    phase_result = PhaseResult()
                end
                phase_name = cycling ? string(name) : mechanical_phase_name(phase_type)
                try
                    if cycling
                        if phase_type === PHASE_CHARGE
                            case.opt.Current = t -> -configured_current(t)
                        elseif phase_type === PHASE_REST
                            case.opt.Current = t -> 0.0
                        end
                        case.opt.dt = cycle_opt.dt_cycle
                        case.opt.time = [0.0 duration]
                        phase_result.phase_type = phase_type
                        phase_result.t_start = current_state.t_global

                        mech = current_state.mech
                        D_max_init = mech === nothing ? 0.0 : maximum(s.D for s in mech.damage_states)
                        D_mean_init = mech === nothing ? 0.0 : mean(s.D for s in mech.damage_states)
                    end

                    locate_cutoff = voltage_cutoff_tolerance_s !== nothing
                    same_state_output = locate_cutoff || accepted_step_callback !== nothing
                    if same_state_output
                        case.opt.model == "SPMe" && case.opt.per_element_spme && case.opt.thermalmodel == "distributed2D" ||
                            throw(ArgumentError("accepted-step output requires distributed SPMe"))
                    end
                    if locate_cutoff
                        phase_type === PHASE_DISCHARGE && case.opt.dtType == "auto" ||
                            throw(ArgumentError("voltage cutoff localization requires adaptive discharge"))
                    end
                    # Normalize the physical input window once; never overwrite param.
                    v_l, v_h = case.param.cell.v_l / case.param.scale.phi, case.param.cell.v_h / case.param.scale.phi
                    isfinite(v_l) && isfinite(v_h) && v_l < v_h ||
                        throw(ArgumentError("invalid param.cell.v_l/v_h voltage window"))
                    # Electrochemical time still scaled by t0
                    dt_min = case.opt.dt[1] / case.param.scale.t0
                    dt_max = case.opt.dt[2] / case.param.scale.t0
                    RunTime = case.opt.time / case.param.scale.t0
                    t0 = RunTime[1]
                    t_end = RunTime[end]
                    cutoff_dt = locate_cutoff ? Float64(voltage_cutoff_tolerance_s) / case.param.scale.t0 : 0.0
                    if locate_cutoff
                        isfinite(cutoff_dt) && 0 < cutoff_dt / 2 && t_end + cutoff_dt / 2 > t_end ||
                            throw(ArgumentError("voltage cutoff tolerance must permit a positive half step at the phase end"))
                    end

                    # 判断是否启用多SPMe模式：与 CallModel 保持一致，由 per_element_spme 控制
                    multi_spme_enabled = case.opt.per_element_spme

                    if case.opt.czm.enabled
                        case.mesh["czm"] # Enabled mechanics requires its real topology.
                    end
                    if !cycling
                        phase_time_origin = case.opt.time[1]
                        y0 = copy(ModelInitialisation(case))
                        mech = if haskey(case.mesh, "czm")
                            MechState(case.mesh["czm"])
                        else
                            nothing
                        end
                    else
                        y0 = copy(current_state.y)
                        mech = deepcopy(current_state.mech)
                        y0 isa Vector{Float64} || throw(ArgumentError("restored chemistry must be a Float64 vector"))
                        if haskey(case.mesh,"czm")
                            mech === nothing && throw(ArgumentError("CZM topology requires mechanics"))
                        else
                            mech === nothing || throw(ArgumentError("mechanics requires CZM topology"))
                        end
                        phase_time_origin = current_state.t_global
                    end
                    all(isfinite,y0) || throw(ArgumentError("restored chemistry is non-finite"))
                    isfinite(phase_time_origin) || throw(ArgumentError("non-finite restored global time"))
                    mech === nothing || require_mechanical_load_history(mech)
                    if case.opt.solveType == "Crank-Nicolson"
                        theta = 0.5
                    elseif case.opt.solveType == "forward"
                        theta = 0
                    elseif case.opt.solveType == "backward"
                        theta = 1
                    else
                        error( "Error: $(case.opt.solveType) difference scheme has not been implemented!\n ")
                    end

                    dt = dt_min
                    # 计算预期时间步数，添加安全限制避免内存溢出
                    num_estimated = retain_history ? round(Int64, (t_end - t0)/dt * 1.5) : 0
                    # 限制最大预分配步数（避免内存溢出）
                    max_steps = if multi_spme_enabled
                        50000
                    else
                        100000
                    end
                    num = min(num_estimated+2, max_steps) # initial column and real BE interval

                    if num_estimated > max_steps
                        @warn "预期时间步数 $(num_estimated) 超过最大限制 $(max_steps)，将使用动态扩展策略"
                        @warn "这可能导致性能下降。建议增大时间步长 dt_min = $(dt*case.param.scale.t0) 秒"
                    end

                    history = StandardVariables(case, num)
                    czm_active = case.opt.czm.enabled
                    czm_workspace = if czm_active
                        CZMWorkspace(case.mesh["czm"],case.param)
                    else
                        nothing
                    end

                    t = t0
                    vt = 2
                    v = 1
                    timing_totals = Dict{String,Float64}("spme" => 0.0,"branch" => 0.0,"thermal" => 0.0,"czm" => 0.0,)
                    timing_call_count = 0
                    function accumulate_callmodel_timing!(totals::Dict{String,Float64}, vars::Dict{String, Union{Array{Float64},Float64}})
                        totals["spme"] += get(vars, "timing spme solve [s]", 0.0)
                        totals["branch"] += get(vars, "timing branch solver [s]", 0.0)
                        totals["thermal"] += get(vars, "timing thermal distributed [s]", 0.0)
                        totals["czm"] += get(vars, "timing czm model [s]", 0.0)
                        return nothing
                    end

                    M_old, K_old, F_old, step_variables, y_phi= CallModel(case, y0, t; jacobi="update", mech)
                    left_contact_damage = if case.opt.czm.contact_resistance_enabled
                        (Dp=copy(step_variables["thermal2D positive contact damage used"]),
                            Dn=copy(step_variables["thermal2D negative contact damage used"]))
                    else
                        nothing
                    end
                    left_sources = if multi_spme_enabled
                        (current=copy(step_variables["thermal2D element branch current"]),
                            collector=copy(step_variables["thermal2D collector power"]),
                            contact=copy(step_variables["thermal2D contact power"]))
                    else
                        nothing
                    end
                    # 相位起点的装配诊断积分；不继承或重建物理checkpoint历史。
                    phase_budget = if multi_spme_enabled
                        ne = length(left_sources.current)
                        (charge=zeros(ne), collector=zeros(ne), contact=zeros(ne))
                    else
                        nothing
                    end
                    timing_call_count += 1
                    accumulate_callmodel_timing!(timing_totals, step_variables)
                    # 打印初始信息
                    V_init = step_variables["cell voltage"]
                    voltage_valid = require_terminal_voltage(case, step_variables)
                    if voltage_valid
                        println("\n[Solve] 初始化完成: V*=$V_init, t_end=$(t_end * case.param.scale.t0)")
                    else
                        println("\n[Solve] 初始化完成: 端电压未定义（全电子断路、零总流）, t_end=$(t_end * case.param.scale.t0)")
                    end
                    # 持久化热场（跨 CallModel 迭代携带）
                    T_nodes_carry = if multi_spme_enabled
                        T_nodes_initial = step_variables["thermal2D temperature at nodes"]
                        T_nodes_initial = vec(T_nodes_initial)
                        copy(T_nodes_initial)
                    else
                        Float64[]
                    end

                    # 相位初态的宏观应力仅在已继承有效力学解时输出。
                    macro_stress_active = czm_active && (case.opt.czm.j2_plasticity || !(case.opt.czm.geo_nonlinear || case.opt.czm.winding_prestress))
                    initial_macro_stress = if macro_stress_active && mech.mechanics_initialized
                        compute_macro_stress(case.mesh["czm"], case.param, mech;
                            plasticity=case.opt.czm.j2_plasticity)
                    else
                        nothing
                    end

                    vc = 1:size(M_old,1)
                    # The BE startup changes physical chemistry/temperature, so it is a real
                    # first interval. Keep the original state/history at the actual start.
                    dt_init = min(1e-8,RunTime[vt]-t0,t_end-t0)
                    locate_cutoff && (dt_init = min(dt_init, cutoff_dt / 2))
                    dt_init = min(t0+dt_init,RunTime[vt],t_end)-t0
                    initial_trial = if dt_init > 0.0
                        y_c = (M_old - K_old * dt_init) \ (M_old * y0[vc] + F_old * dt_init)
                        all(isfinite,y_c) || error("non-finite initial numerical state")
                        vcat(y_c,y_phi)
                    else
                        nothing
                    end
                    initial_macro_stress===nothing || write_macro_stress!(step_variables,1,initial_macro_stress)
                    candidate = (; y=copy(y0), mech, t_global=phase_time_origin)
                    initial_csv = if mechanical_csv !== nothing && mechanical_csv.next_step == 0
                        prepare_mechanical_csv_step(case, mech, initial_macro_stress; cycle=cycle,
                            phase=phase_name, step=0, time_s=phase_time_origin, phase_time_s=0.0,
                            mechanical_dt_s=0.0, workspace=czm_workspace)
                    else
                        nothing
                    end
                    Variable_update!(history,step_variables,v;debug_coupling=case.opt.debug_coupling)
                    variables["history"]=history
                    czm_workspace===nothing || (variables["czm_workspace"]=czm_workspace)
                    variables["accepted"]=candidate
                    initial_csv === nothing || publish_mechanical_csv_step!(mechanical_csv, initial_csv.tables)
                    if accepted_step_callback !== nothing
                        step_variables["thermal2D transferred charge"] = phase_budget.charge
                        step_variables["thermal2D collector dissipated energy"] = phase_budget.collector
                        step_variables["thermal2D contact dissipated energy"] = phase_budget.contact
                        add_step_callback_diagnostics!(step_variables, step_variables, case, initial_csv)
                        accepted_step_callback(case, candidate, step_variables; initial=true)
                    end
                    first_step=true
                    if case.opt.jacobi == "constant"
                        RecordMatrix!(case, M_old, K_old)    # record system matrix information
                    end

                    print( "start to solve the problem \n")

                    cutoff_bracket = nothing
                    refining_cutoff = false
                    accepted_voltage = V_init
                    termination_reason = locate_cutoff && voltage_valid && V_init <= v_l ? "voltage_cutoff_low" : "time_limit"

                    # run the model
                    while t < t_end && termination_reason == "time_limit"
                        # 电化学步
                        y_old=variables["accepted"].y
                        t_start=t
                        t_candidate=min(t+(first_step ? dt_init : dt),RunTime[vt],t_end)
                        h_used=t_candidate-t_start
                        t_eval=first_step ? t_start : t_candidate
                        theta_used=first_step ? 1.0 : theta
                        if case.opt.czm.contact_resistance_enabled && theta_used != 1.0
                            accepted = variables["accepted"]
                            contact_now = map_czm_damage_to_thermal(case.mesh["czm"], accepted.mech.damage_states,
                                size(case.mesh["thermal2D"].element, 1), case.param)
                            if contact_now.Dp != left_contact_damage.Dp || contact_now.Dn != left_contact_damage.Dn
                                # 只刷新派生左装配，不发布为新的历史列，也不改旧接受物理状态。
                                _, K_left, F_left, vars_left, _ = CallModel(case, accepted.y, t_start;
                                    jacobi="update", mech=accepted.mech)
                                require_terminal_voltage(case, vars_left)
                                refreshed_damage = (Dp=copy(vars_left["thermal2D positive contact damage used"]),
                                    Dn=copy(vars_left["thermal2D negative contact damage used"]))
                                refreshed_sources = (current=copy(vars_left["thermal2D element branch current"]),
                                    collector=copy(vars_left["thermal2D collector power"]),
                                    contact=copy(vars_left["thermal2D contact power"]))
                                K_old, F_old = K_left, F_left
                                left_contact_damage = refreshed_damage
                                left_sources = refreshed_sources
                                timing_call_count += 1
                                accumulate_callmodel_timing!(timing_totals, vars_left)
                            end
                        end
                        if first_step
                            M_new,K_new,F_new=M_old,K_old,F_old
                        else
                            M_new, K_new, F_new, step_variables, y_phi = CallModel(case, y_old, t_eval; jacobi="update",mech=variables["accepted"].mech)
                            timing_call_count += 1
                            accumulate_callmodel_timing!(timing_totals, step_variables)
                        end
                        Mt = M_new - theta_used * K_new * h_used
                        Kt = (1 - theta_used) * K_old * h_used + M_new
                        Ft = theta_used * F_new * h_used + (1 - theta_used) * F_old * h_used
                        y_c = first_step ? initial_trial[vc] : convert(SparseMatrixCSC{Float64,Int}, Mt) \ (Kt * y_old[vc] + Ft)
                        y_new = first_step ? initial_trial : vcat(y_c, y_phi)
                        all(isfinite,y_new) || error("non-finite numerical state")
                        voltage_valid = require_terminal_voltage(case, step_variables)

                        # multi-SPMe：求解后提取温度自由度，用于记录/后处理
                        if multi_spme_enabled
                            T_nodes = get_thermal_dofs(y_c, case)
                            step_variables["thermal2D temperature at nodes"] = T_nodes
                        end
                        error_y = ErrorEstimation(case, y_old, y_new, dt_min/h_used)
                        # Preserve reduced steps near the lower voltage cutoff.
                        near_cutoff = locate_cutoff && (refining_cutoff ||
                            (accepted_voltage - v_l) * case.param.scale.phi < 0.05)
                        if !first_step && error_y > 2 * case.opt.dtThreshold && case.opt.dtType == "auto" && t_candidate >= t_start + dt_min * 4
                            # reduce dt to dt/2 and recaculate y_new
                            dt = h_used/2
                        else
                            V_cell=step_variables["cell voltage"]
                            candidate_reason="time_limit"
                            if voltage_valid && !locate_cutoff
                                if V_cell<v_l
                                    candidate_reason="voltage_cutoff_low"
                                elseif V_cell>v_h
                                    candidate_reason="voltage_cutoff_high"
                                elseif phase_type===PHASE_DISCHARGE && V_cell<=v_l
                                    candidate_reason="phase_target_low"
                                elseif phase_type===PHASE_CHARGE && V_cell>=v_h
                                    candidate_reason="phase_target_high"
                                end
                            end
                            # Keep the right-end mechanical trial separate until cutoff refinement accepts it.
                            accepted = variables["accepted"]
                            candidate_mech=accepted.mech
                            candidate_stress=nothing
                            czm_result=nothing
                            if czm_active
                                candidate_mech=deepcopy(accepted.mech)
                                mechanical_dt_s=h_used * case.param.scale.t0
                                t_czm_ns = time_ns()
                                try
                                    czm_result = update_czm_damage!(case, candidate_mech, y_new;
                                        dt_seconds=mechanical_dt_s,
                                        sample_time_seconds=phase_time_origin+(t_candidate-t0)*case.param.scale.t0,
                                        czm_workspace=variables["czm_workspace"])
                                finally
                                    timing_totals["czm"] += (time_ns() - t_czm_ns) * 1e-9
                                end
                                if macro_stress_active
                                    candidate_stress = compute_macro_stress(
                                        case.mesh["czm"], case.param, candidate_mech;
                                        plasticity=case.opt.czm.j2_plasticity)
                                end
                            end

                            output_variables = step_variables
                            if same_state_output
                                _, _, _, output_variables, _ = CallModel(case, y_new, t_candidate;
                                    jacobi="update", mech=candidate_mech)
                                timing_call_count += 1
                                accumulate_callmodel_timing!(timing_totals, output_variables)
                                right_voltage_valid = require_terminal_voltage(case, output_variables)
                                if locate_cutoff && right_voltage_valid
                                    right_voltage = output_variables["cell voltage"]
                                    if right_voltage <= v_l
                                        if h_used > cutoff_dt
                                            refining_cutoff = true
                                            dt = h_used / 2
                                            continue
                                        end
                                        cutoff_bracket = (before_s=accepted.t_global, before_V=accepted_voltage * case.param.scale.phi,
                                            after_s=phase_time_origin+(t_candidate-t0)*case.param.scale.t0,
                                            after_V=right_voltage * case.param.scale.phi)
                                        candidate_reason = "voltage_cutoff_low"
                                    elseif right_voltage > v_h
                                        candidate_reason = "voltage_cutoff_high"
                                    end
                                end
                            end

                            phase_time_s = (t_candidate-t0) * case.param.scale.t0
                            time_s = phase_time_origin + phase_time_s
                            prepared_csv = nothing
                            if czm_active
                                prepared_csv = prepare_mechanical_csv_step(case, candidate_mech, candidate_stress;
                                    cycle=cycle, phase=phase_name, step=mechanical_csv.next_step, time_s,
                                    phase_time_s, mechanical_dt_s, workspace=czm_workspace, result=czm_result)
                                # Report mechanics at the accepted right end. The operator
                                # quantities below still come from their actual assembly.
                                record_czm_output!(output_variables, czm_result, candidate_mech.damage_states)
                                δ_max_n_vals = [s.δ_max_n for s in candidate_mech.damage_states]
                                output_variables["czm δ_max_n"] = [maximum(δ_max_n_vals)]
                                output_variables["czm δ_mean_n"] = [mean(δ_max_n_vals)]
                            end

                            terminal = t_candidate == t_end || candidate_reason != "time_limit"
                            output_variables["time"]=t_candidate
                            record_history = !retain_history || case.opt.outputType == "auto" || t_candidate==RunTime[vt] || terminal
                            if record_history
                                candidate_stress===nothing || write_macro_stress!(output_variables,1,candidate_stress)
                                if t_candidate==RunTime[vt]
                                    vt=min(vt+1,length(RunTime))
                                end
                            end
                            # adjust time incremental step dt
                            if !first_step && t_candidate==t_start+dt && case.opt.dtType == "auto"
                                if error_y < 0.5 * case.opt.dtThreshold
                                    dt = min(dt * 2, dt_max)
                                elseif error_y >= 1.5 * case.opt.dtThreshold
                                    dt = near_cutoff ? min(dt, dt_min) : dt_min
                                elseif error_y > case.opt.dtThreshold
                                    dt = max(dt / 2, min(dt, dt_min))
                                end
                            end

                            # Publish only after chemistry, mechanics, stress and output preparation succeed.
                            candidate=(y=copy(y_new),mech=candidate_mech,t_global=time_s)
                            prepared_K_old=copy(K_new);prepared_F_old=copy(F_new)
                            prepared_contact_damage = if case.opt.czm.contact_resistance_enabled
                                # 右装配消费的旧接受损伤；不能替换成此后力学求得的candidate_mech损伤。
                                (Dp=copy(step_variables["thermal2D positive contact damage used"]),
                                    Dn=copy(step_variables["thermal2D negative contact damage used"]))
                            else
                                nothing
                            end
                            prepared_sources, prepared_budget = if multi_spme_enabled
                                right = (current=copy(step_variables["thermal2D element branch current"]),
                                    collector=copy(step_variables["thermal2D collector power"]),
                                    contact=copy(step_variables["thermal2D contact power"]))
                                budget = (charge=phase_budget.charge + h_used *
                                        ((1-theta_used) * left_sources.current + theta_used * right.current),
                                    collector=phase_budget.collector + h_used *
                                        ((1-theta_used) * left_sources.collector + theta_used * right.collector),
                                    contact=phase_budget.contact + h_used *
                                        ((1-theta_used) * left_sources.contact + theta_used * right.contact))
                                all(isfinite, budget.charge) && all(isfinite, budget.collector) && all(isfinite, budget.contact) ||
                                    error("non-finite accepted assembly charge or dissipated energy")
                                output_variables["thermal2D transferred charge"] = budget.charge
                                output_variables["thermal2D collector dissipated energy"] = budget.collector
                                output_variables["thermal2D contact dissipated energy"] = budget.contact
                                (right, budget)
                            else
                                (nothing, nothing)
                            end
                            prepared_T_nodes = if multi_spme_enabled
                                get_thermal_dofs(candidate.y,case)
                            else
                                T_nodes_carry
                            end
                            if record_history
                                v_next = retain_history ? v+1 : 2
                                Variable_update!(variables["history"],output_variables,v_next;debug_coupling=case.opt.debug_coupling)
                                v = v_next
                            end
                            variables["accepted"]=candidate
                            prepared_csv === nothing || publish_mechanical_csv_step!(mechanical_csv, prepared_csv.tables)
                            T_nodes_carry=prepared_T_nodes
                            K_old=prepared_K_old; F_old=prepared_F_old
                            left_contact_damage=prepared_contact_damage
                            left_sources=prepared_sources
                            phase_budget=prepared_budget
                            t=t_candidate
                            accepted_voltage=output_variables["cell voltage"]
                            first_step=false
                            termination_reason=candidate_reason
                            if accepted_step_callback !== nothing
                                add_step_callback_diagnostics!(output_variables, step_variables, case, prepared_csv)
                                accepted_step_callback(case, candidate, output_variables; initial=false)
                            end
                            terminal && break
                        end

                    end

                    solve_result = PostProcessing(case, variables["history"], v)
                    # 汇总耗时统计（用于识别主要瓶颈）
                    timing_total = timing_totals["spme"] + timing_totals["branch"] + timing_totals["thermal"] + timing_totals["czm"]

                    solve_result["timing SPMe solve total [s]"] = timing_totals["spme"]
                    solve_result["timing branch solver total [s]"] = timing_totals["branch"]
                    solve_result["timing thermal distributed total [s]"] = timing_totals["thermal"]
                    solve_result["timing CZM model total [s]"] = timing_totals["czm"]

                    solve_result["timing SPMe solve avg [ms]"] = 1000.0 * timing_totals["spme"] / timing_call_count
                    solve_result["timing branch solver avg [ms]"] = 1000.0 * timing_totals["branch"] / timing_call_count
                    solve_result["timing thermal distributed avg [ms]"] = 1000.0 * timing_totals["thermal"] / timing_call_count
                    solve_result["timing CZM model avg [ms]"] = 1000.0 * timing_totals["czm"] / timing_call_count
                    solve_result["timing CallModel calls"] = Float64(timing_call_count)

                    if timing_total > 0
                        solve_result["timing SPMe solve ratio [%]"] = 100.0 * timing_totals["spme"] / timing_total
                        solve_result["timing branch solver ratio [%]"] = 100.0 * timing_totals["branch"] / timing_total
                        solve_result["timing thermal distributed ratio [%]"] = 100.0 * timing_totals["thermal"] / timing_total
                        solve_result["timing CZM model ratio [%]"] = 100.0 * timing_totals["czm"] / timing_total
                    else
                        solve_result["timing SPMe solve ratio [%]"] = 0.0
                        solve_result["timing branch solver ratio [%]"] = 0.0
                        solve_result["timing thermal distributed ratio [%]"] = 0.0
                        solve_result["timing CZM model ratio [%]"] = 0.0
                    end

                    if case.opt.debug_coupling
                        println("\n[Solve-Timing] CallModel 阶段累计耗时（用于优化定位）")
                        println("  calls = $(timing_call_count)")
                        @printf("  SPMe solve           : %.3f s (%.2f%%), avg %.3f ms/call\n",
                            timing_totals["spme"], solve_result["timing SPMe solve ratio [%]"], solve_result["timing SPMe solve avg [ms]"])
                        @printf("  Branch solver        : %.3f s (%.2f%%), avg %.3f ms/call\n",
                            timing_totals["branch"], solve_result["timing branch solver ratio [%]"], solve_result["timing branch solver avg [ms]"])
                        @printf("  Thermal distributed  : %.3f s (%.2f%%), avg %.3f ms/call\n",
                            timing_totals["thermal"], solve_result["timing thermal distributed ratio [%]"], solve_result["timing thermal distributed avg [ms]"])
                        @printf("  CZM model            : %.3f s (%.2f%%), avg %.3f ms/call\n",
                            timing_totals["czm"], solve_result["timing CZM model ratio [%]"], solve_result["timing CZM model avg [ms]"])
                    end

                    solve_result["termination_reason"] = termination_reason
                    locate_cutoff && (solve_result["voltage_cutoff_bracket"] = cutoff_bracket)

                    # 附加热相关历史数据
                    if case.opt.per_element_spme && case.opt.thermalmodel == "distributed2D"
                        T_ref = case.param_dim.scale.T_ref
                        solve_result["thermal2D final temperature at nodes [K]"] = T_nodes_carry .* T_ref
                        solve_result["thermal2D nodes xy [m]"] = case.mesh["thermal2D"].node .* case.param.scale.L
                    end
                    print("finish the simulation\n")
                    if return_final_state
                        solve_result["final_state"]=deepcopy(variables["accepted"])
                    end

                    if !cycling
                        return solve_result
                    end
                    reason = solve_result["termination_reason"]
                    reason in ("time_limit", "phase_target_low", "phase_target_high") ||
                        error("$(phase_type) stopped with $(reason); refusing to continue cycling")

                    phase_result.final_state = deepcopy(variables["accepted"])
                    PostProcessPhase!(phase_result, case, solve_result, current_state, D_max_init, D_mean_init)
                    solve_result["final_state"] = phase_result.final_state
                    phase_result.solve_result = solve_result
                finally
                    if cycling
                        case.opt.Current = configured_current
                        case.opt.dt = configured_dt
                        case.opt.time = configured_time
                    end
                end

                setproperty!(cycle_result, name, phase_result)
                current_state = phase_result.final_state
                phase_completed === nothing || phase_completed(cycle, name, phase_result)

                if verbose
                    if is_rest
                        @printf("%.1fs, T_max=%.2fK\n", phase_result.duration, phase_result.T_max)
                    else
                        @printf("%.1fs, %s→%s, %.3fAh (%s)\n",
                                phase_result.duration, phase_voltage_label(phase_result.V_start),
                                phase_voltage_label(phase_result.V_end), phase_result.capacity,
                                phase_result.terminated_by)
                    end
                end
            end

            if half_cycle
                cycling_result.half_cycle = (discharge=cycle_result.discharge, rest1=cycle_result.rest1)
                break
            end

            # ============ 循环汇总与后处理 ============
            PostProcessCycle!(cycle_result, current_state.mech)
            append_cycle_result!(cycling_result, cycle, cycle_result; save_detailed=save_detailed)
            initial_capacity, current_soh = update_soh_and_capacity!(cycling_result, cycle, cycle_result, initial_capacity)

            if verbose
                print_cycle_summary(cycle, cycle_result, current_soh)
            end

            should_stop, soh_hit = check_cycle_termination(cycle, cycle_result, current_state.mech, current_soh, soh_threshold; verbose=verbose)
            if soh_hit
                soh_terminated = true
                cycling_result.soh_terminated = true
            end
            if should_stop
                break
            end
        end

        cycling_result.final_mech = deepcopy(current_state.mech)
        if verbose && !half_cycle
            print_cycling_summary(cycling_result, initial_capacity, soh_terminated)
        end

        return cycling_result
    finally
        close_mechanical_csv(mechanical_csv)
    end
end

function solve_options(::Nothing;
        return_final_state::Bool=false, phase_type::Union{Nothing,PhaseType}=nothing,
        variables::Dict{String,Any}=Dict{String,Any}(),
        voltage_cutoff_tolerance_s::Union{Real,Nothing}=nothing, accepted_step_callback=nothing,
        retain_history::Bool=true)
    return (; return_final_state, phase_type, variables, voltage_cutoff_tolerance_s,
        accepted_step_callback, retain_history, mechanical_seed=nothing, phase_started=nothing, phase_completed=nothing)
end

function solve_options(::CycleOption;
        mechanical_seed=nothing, variables::Dict{String,Any}=Dict{String,Any}(),
        phase_started=nothing, phase_completed=nothing)
    return (; return_final_state=false, phase_type=nothing, variables, voltage_cutoff_tolerance_s=nothing,
        accepted_step_callback=nothing, retain_history=true, mechanical_seed, phase_started, phase_completed)
end

function mechanical_phase_name(phase_type)
    phase_type === nothing && return "single"
    phase_type === PHASE_DISCHARGE && return "discharge"
    phase_type === PHASE_CHARGE && return "charge"
    return "rest"
end

function add_step_callback_diagnostics!(output, assembled, case, prepared_csv)
    # Endpoint observations keep their original keys. These values are from
    # the actual right operator (the startup BE interval uses the initial operator).
    for key in ("cell current", "cell voltage", "thermal2D element branch current",
            "thermal2D q_mix_ne", "thermal2D q_mix_pe", "thermal2D q_contact",
            "thermal2D collector power", "thermal2D contact power")
        output["assembled " * key] = assembled[key]
    end
    if case.opt.foil_collection_enabled
        output["assembled thermal2D q_foil_collection"] = assembled["thermal2D q_foil_collection"]
        if case.opt.cool_method == "tab"
            output["assembled thermal2D positive tab currents"] = assembled["thermal2D positive tab currents"]
            output["assembled thermal2D negative tab currents"] = assembled["thermal2D negative tab currents"]
        end
    end
    if case.opt.czm.contact_resistance_enabled
        output["assembled thermal2D positive contact damage used"] = assembled["thermal2D positive contact damage used"]
        output["assembled thermal2D negative contact damage used"] = assembled["thermal2D negative contact damage used"]
    end
    if prepared_csv !== nothing
        (; D_max_GP, D_visc_GP_max, max_stress) = prepared_csv.diagnostics
        if !ismissing(D_max_GP)
            output["czm D_max_GP"] = D_max_GP
            output["czm D_visc_GP_max"] = D_visc_GP_max
        end
        ismissing(max_stress) || (output["czm bulk_max_von_Mises [Pa]"] = max_stress)
    end
    return nothing
end

function require_terminal_voltage(case::Case, variables)
    valid = !case.opt.per_element_spme || variables["thermal2D terminal voltage valid"] == 1.0
    voltage = variables["cell voltage"]
    if valid
        isfinite(voltage) || error("non-finite defined terminal voltage")
    else
        variables["thermal2D Vsolve status"] == 4.0 && variables["cell current"] == 0.0 && isnan(voltage) ||
            error("undefined terminal voltage requires all-disconnected zero-current mode")
    end
    return valid
end

function RecordMatrix!(case::Case, M::SparseArrays.SparseMatrixCSC{Float64, Int64}, K::SparseArrays.SparseMatrixCSC{Float64, Int64})
    if !case.opt.per_element_spme && case.opt.mechanicalmodel != "full"
        # The explicit constant mode freezes only the already-scaled particle diffusion blocks.
        l_np = case.mesh["negative particle"].nlen
        l_pp = case.mesh["positive particle"].nlen
        np = 1:l_np
        pp = (l_np + 1):(l_np + l_pp)
        case.mesh["particle diffusion matrices"] = (M[np, np], K[np, np], M[pp, pp], K[pp, pp])
    end
    return case
end

function ErrorEstimation(case::Case, y_old::Array{Float64}, y_new::Array{Float64}, coeff::Float64)
    error_y = 0.0
    if case.opt.model == "SPM" || case.opt.model == "SPMe"
        error_y = norm(y_new - y_old) / norm(y_old) * coeff
    else
        v_c_np = case.index["negative particle lithium concentration"]
        v_c_pp = case.index["positive particle lithium concentration"]
        v_c_el = case.index["electrolyte lithium concentration"]
        v_phi_np = case.index["negative electrode potential"]
        v_phi_pp = case.index["positive electrode potential"]
        v_phi_el = case.index["electrolyte potential"]
        for i in [v_c_np, v_c_pp, v_c_el, v_phi_pp, v_phi_el]
            if norm(y_old[i])>0
                error_y = max(error_y, norm(y_new[i] - y_old[i]) / norm(y_old[i]) * coeff)
            end
        end

    end
    return error_y
end
