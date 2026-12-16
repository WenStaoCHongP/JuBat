# ========================================================================
# solve_branch_currents - 辅助函数
# ========================================================================

"""Branch voltage coefficients evaluated on the same state as the local SPMe."""
function compute_element_coefficients(case::Case, yt, T)
    param = case.param
    isfinite(T) && T > 0.0 || throw(DomainError(T, "invalid SPMe absolute temperature"))
    ne, pe = param.NE, param.PE
    mesh_ne = case.mesh["negative electrode"]
    mesh_sp = case.mesh["separator"]
    mesh_pe = case.mesh["positive electrode"]
    meshes = (mesh_ne, mesh_sp, mesh_pe)
    csn_surf = yt[case.index["negative particle surface lithium concentration"]]
    csp_surf = yt[case.index["positive particle surface lithium concentration"]]
    ce = (yt[case.index["electrolyte lithium concentration in negative electrode"]],
        yt[case.index["electrolyte lithium concentration in separator"]],
        yt[case.index["electrolyte lithium concentration in positive electrode"]])
    ce_gs = map((mesh, c) -> sum(mesh.gs.Ni .* c[mesh.element[mesh.gs.ele, :]], dims=2), meshes, ce)
    ce_n_gs = ce_gs[1]
    all(x -> isfinite(x) && x > 0.0, ce_n_gs) ||
        throw(DomainError(ce_n_gs, "exchange current requires positive electrolyte concentration"))
    all(x -> 0.0 < x < 1.0, csn_surf) ||
        throw(DomainError(csn_surf, "inverse Butler–Volmer requires interior surface stoichiometry"))
    j0_n_gs = if ne.i0 === nothing
        ne.k * Arrhenius(ne.Eac_k, T, param.cell.T0) .* sqrt.(csn_surf .* (1 .- csn_surf) .* ce_n_gs)
    else
        ne.i0(ce_n_gs, csn_surf, T)
    end
    j0_n_av = IntV(j0_n_gs, meshes[1]) / ne.thickness

    ce_p_gs = ce_gs[3]
    all(x -> isfinite(x) && x > 0.0, ce_p_gs) ||
        throw(DomainError(ce_p_gs, "exchange current requires positive electrolyte concentration"))
    all(x -> 0.0 < x < 1.0, csp_surf) ||
        throw(DomainError(csp_surf, "inverse Butler–Volmer requires interior surface stoichiometry"))
    j0_p_gs = if pe.i0 === nothing
        pe.k * Arrhenius(pe.Eac_k, T, param.cell.T0) .* sqrt.(csp_surf .* (1 .- csp_surf) .* ce_p_gs)
    else
        pe.i0(ce_p_gs, csp_surf, T)
    end
    j0_p_av = IntV(j0_p_gs, meshes[3]) / pe.thickness
    all(x -> isfinite(x) && x > 0.0, (j0_n_av, j0_p_av)) ||
        throw(DomainError((j0_n_av, j0_p_av), "invalid electrode-average exchange current density"))
    u_n = ne.U(csn_surf) + (T - param.cell.T0) * ne.dUdT(csn_surf)
    u_p = pe.U(csp_surf) + (T - param.cell.T0) * pe.dUdT(csp_surf)
    layers = (ne, param.SP, pe)
    kappa_ne_av, kappa_sp_av, kappa_pe_av = map(layers, meshes, ce_gs) do layer, mesh, c
        kappa_gs = param.EL.kappa(c, T) * layer.eps^layer.brugg
        IntV(kappa_gs, mesh) / layer.thickness
    end
    ce_n_av = IntV(ce_n_gs, mesh_ne) / ne.thickness
    ce_p_av = IntV(ce_p_gs, mesh_pe) / pe.thickness
    tplus = param.EL.tplus(param.EL.ce0, T)
    C1 = u_p - u_n + 2.0 * T * (1 - tplus) * (ce_p_av - ce_n_av) / param.EL.ce0
    C2 = 2T
    alpha_p = -1.0 / (2.0 * j0_p_av * param.PE.as * param.PE.thickness)
    alpha_n = 1.0 / (2.0 * j0_n_av * param.NE.as * param.NE.thickness)
    C5 = ne.thickness / (3.0 * kappa_ne_av) + param.SP.thickness / kappa_sp_av +
        pe.thickness / (3.0 * kappa_pe_av) +
        (ne.thickness / (ne.sig(T) * ne.eps_s^ne.brugg_s) +
        pe.thickness / (pe.sig(T) * pe.eps_s^pe.brugg_s)) / 3
    return (; C1, C2, alpha_p, alpha_n, C5)
end

# 分支电压模型
"""计算分支的电化学电压 C1 + C2*(asinh(α_p*I_e) - asinh(α_n*I_e)) - C5*I_e"""
function branch_voltage(coeff, I_e::Float64)
	apI = coeff.alpha_p * I_e
	anI = coeff.alpha_n * I_e
	return coeff.C1 + coeff.C2 * (asinh(apI) - asinh(anI)) - coeff.C5 * I_e
end

"""计算分支电化学电压对 I_e 的导数。"""
function branch_dVdI(coeff, I_e::Float64)
	apI = coeff.alpha_p * I_e
	anI = coeff.alpha_n * I_e
	denom_p = hypot(1.0, apI)
	denom_n = hypot(1.0, anI)
	return coeff.C2 * (coeff.alpha_p / denom_p - coeff.alpha_n / denom_n) - coeff.C5
end

# 初始化和边界检查
"""初始化单元电流猜测"""
function initialize_currents(ne, area_fraction, I_total, I_e_prev; active_mask=trues(ne))
	I_e = if I_e_prev === nothing
		zeros(Float64, ne)
	else
		copy(I_e_prev)
	end
	length(I_e) == ne || throw(DimensionMismatch("branch current initial guess length"))
	all(isfinite, I_e) || error("nonfinite branch current initial guess")
	I_e[.!active_mask] .= 0.0
	active_idx = findall(active_mask)
	isempty(active_idx) && return I_e
	# Uniform density shift satisfies the linear constraint without erasing rest balancing currents.
	correction = (I_total - sum(area_fraction .* I_e)) / sum(area_fraction[active_idx])
	I_e[active_idx] .+= correction
	all(isfinite, I_e) || error("nonfinite branch current initial guess")
	return I_e
end

"""检查电压边界"""
function check_voltage_bounds(V_cell, v_l, v_h)
    
	if V_cell < v_l
		# 放电截止
		return false, 1
	elseif V_cell > v_h
		# 充电截止
		return false, 2
	end

	return true, 0
end

"""接触开启时用电导残量；关闭时用独立的基础电压残量。"""
function branch_equation(coeff, I_e, V_cell, r_collector, g_contact)
	gap = branch_voltage(coeff, I_e) - r_collector * I_e - V_cell
	slope = branch_dVdI(coeff, I_e) - r_collector
	if g_contact === nothing
		return gap, slope, -1.0
	end
	return I_e - g_contact * gap, 1.0 - g_contact * slope, g_contact
end

"""仅在电子连接的支路计算真实端电压。"""
function branch_terminal_voltage(coeff, I_e, r_collector, g_contact)
	V_branch_terminal = branch_voltage(coeff, I_e) - r_collector * I_e
	if g_contact !== nothing
		V_branch_terminal -= I_e / g_contact
	end
	return V_branch_terminal
end

"""Invert one connected branch at the common held voltage."""
function hold_branch_voltage(coeff, V_cell, r_collector, g_contact; tol_V=1e-8, max_iters=25)
	q = 0.0
	residual, _, _ = branch_equation(coeff, q, V_cell, r_collector, g_contact)
	# The kinetic terms oppose the current. The Ohmic-only solution bounds
	# the root and the conductance form avoids 1/g for a nearly open contact.
	r_ohmic = coeff.C5 + r_collector
	isfinite(r_ohmic) && r_ohmic > 0.0 || error("invalid Ohmic slope bound in fixed-voltage branch solve")
	slope_bound = g_contact === nothing ? -r_ohmic : 1.0 + g_contact * r_ohmic
	q_bound = -residual / slope_bound
	isfinite(q_bound) || error("unrepresentable fixed-voltage branch current bracket")
	lo, hi = minmax(0.0, q_bound)
	for iter in 1:max_iters
		gap = branch_terminal_voltage(coeff, q, r_collector, g_contact) - V_cell
		isfinite(gap) || error("non-finite fixed-voltage branch terminal residual")
		abs(gap) <= tol_V && return q, iter
		if gap > 0.0
			lo = q
		else
			hi = q
		end
		residual, slope, _ = branch_equation(coeff, q, V_cell, r_collector, g_contact)
		isfinite(residual) && isfinite(slope) && (g_contact === nothing ? slope < 0.0 : slope > 0.0) ||
			error("invalid fixed-voltage branch residual or derivative")
		trial = q - residual / slope
		q = lo <= trial <= hi ? trial : lo + (hi - lo) / 2
	end
	abs(branch_terminal_voltage(coeff, q, r_collector, g_contact) - V_cell) <= tol_V && return q, max_iters
	error("fixed-voltage branch solver failed to converge after $max_iters iterations")
end

"""Newton/Schur 求解；电压验收独立于可能很小的接触电导残量。"""
function newton_iteration(I_e, V_cell, ne, area_fraction, I_total, coeffs;
		r_collector, g_contact, active_mask=trues(ne), tol_V=1e-8, tol_I=1e-10, max_iters=25)
	active_idx = findall(active_mask)
	isempty(active_idx) && error("branch-current Newton requires a nonempty active set")
	F, a, b, h, F_scale = [zeros(Float64, ne) for _ in 1:5]
	I_e_trial, ΔI_e = copy(I_e), zeros(Float64, ne)
	I_scale = max(1.0, abs(I_total))
	last_iter = 0
	for iter in 1:max_iters
		last_iter = iter
		for e in active_idx
			g_e = g_contact === nothing ? nothing : g_contact[e]
			F[e], a[e], b[e] = branch_equation(coeffs[e], I_e[e], V_cell, r_collector[e], g_e)
			valid_derivative = g_contact === nothing ? a[e] < 0.0 : a[e] > 0.0 && b[e] > 0.0
			isfinite(F[e]) && isfinite(a[e]) && isfinite(b[e]) && valid_derivative ||
				error("invalid branch residual or derivative at element $e")
			h[e] = b[e] / a[e]
			isfinite(h[e]) && h[e] > 0.0 || error("unrepresentable branch Schur coefficient at element $e")
			F_scale[e] = if g_contact === nothing
				max(1.0, abs(V_cell), abs(branch_voltage(coeffs[e], I_e[e])))
			else
				max(1.0, abs(I_e[e]), abs(F[e]))
			end
		end
		res_I = sum(area_fraction .* I_e) - I_total
		isfinite(res_I) || error("nonfinite branch total-current residual")
		res_V = maximum(abs(branch_terminal_voltage(coeffs[e], I_e[e], r_collector[e],
			g_contact === nothing ? nothing : g_contact[e]) - V_cell) for e in active_idx)
		if isfinite(res_V) && res_V <= tol_V && abs(res_I) <= tol_I
			return V_cell, true, last_iter
		end

		# 各 h 同号；缩放后求 Schur，不以固定阈值拒绝合法小电导。
		s = maximum(h[e] for e in active_idx)
		denom = sum(area_fraction[e] * (h[e] / s) for e in active_idx)
		isfinite(denom) && denom > 0.0 || error("invalid scaled branch Schur denominator")
		num = (res_I - sum(area_fraction[e] * (F[e] / a[e]) for e in active_idx)) / s
		ΔV_cell = num / denom
		isfinite(ΔV_cell) || error("unrepresentable branch voltage increment")
		for e in active_idx
			ΔI_e[e] = -F[e] / a[e] - h[e] * ΔV_cell
			isfinite(ΔI_e[e]) || error("unrepresentable branch current increment at element $e")
		end
		merit = max(maximum(abs(F[e]) / F_scale[e] for e in active_idx), abs(res_I) / I_scale)
		λ, V_cell_trial = line_search(I_e, V_cell, ΔI_e, ΔV_cell, I_e_trial, area_fraction, I_total, coeffs,
			r_collector, g_contact, active_idx, F_scale, I_scale, merit)
		λ == 0.0 && break
		I_e .= I_e_trial
		V_cell = V_cell_trial
	end
	res_V = maximum(abs(branch_terminal_voltage(coeffs[e], I_e[e], r_collector[e],
		g_contact === nothing ? nothing : g_contact[e]) - V_cell) for e in active_idx)
	res_I = sum(area_fraction .* I_e) - I_total
	converged = isfinite(res_V) && res_V <= tol_V && isfinite(res_I) && abs(res_I) <= tol_I
	return V_cell, converged, last_iter
end

"""线搜索：有限试探值及固定尺度下的残差下降，迭代预算不变。"""
function line_search(I_e, V_cell, ΔI_e, ΔV_cell, I_e_trial, area_fraction, I_total, coeffs,
		r_collector, g_contact, active_idx, F_scale, I_scale, merit; max_attempts=12)
	λ = 1.0
	for attempt in 1:max_attempts
		V_cell_trial = V_cell + λ * ΔV_cell
		I_e_trial .= I_e .+ λ .* ΔI_e
		if isfinite(V_cell_trial) && all(isfinite, I_e_trial)
			merit_trial = abs(sum(area_fraction .* I_e_trial) - I_total) / I_scale
			for e in active_idx
				F_trial = branch_equation(coeffs[e], I_e_trial[e], V_cell_trial, r_collector[e],
					g_contact === nothing ? nothing : g_contact[e])[1]
				merit_trial = max(merit_trial, abs(F_trial) / F_scale[e])
			end
			if isfinite(merit_trial) && merit_trial <= (1.0 - 1e-4 * λ) * merit
				return λ, V_cell_trial
			end
		end
		λ *= 0.5
	end
	return 0.0, V_cell
end

# ========================================================================
# 主函数：固定完整材料份额，接触开启时加入金属与接触压降。
# ========================================================================

"""
	solve_branch_currents(case, variables, t, I_total, areas, T_e, I_e_prev; yt_chem, electrical, hold_voltage)

非线性分流求解器。活动集仅由电子连接状态确定，所有连接支路共同等压，允许反向均衡电流。

使用牛顿法求解电流分配问题：
- 未知量：各单元电流 I_e 和公共端电压 V_cell
- I_e 为完整材料电流；无量纲支路电流为 area_fraction[e] * I_e[e]。
- 接触开启时约束：V_electrochemical[e] - r_collector[e]*I_e[e] - I_e[e]/g_contact[e] = V_cell；关闭时为 V_electrochemical[e] = V_cell。
- 规定总流时满足 sum(area_fraction .* I_e) = I_total；规定公共端压时令 I_total=nothing，从各支路反求总流。
- 关闭压降不取消独立计算的金属热。
- 静置沿用同一 Newton，仅将总电流设为零，允许内部均衡电流。
- yt_chem 为必需输入；逐支路直接提取浓度，不回退到平均状态。

# 无电子连接时只允许零总流，status=4、V_cell=NaN；化学扩散仍推进。

# 参数
- `case`: 案例对象
- `variables`: 变量字典
- `t`: 时间
- `I_total`: 总电流（无量纲），恒压时传入 nothing
- `hold_voltage`: 公共端电压（无量纲），定流时传入 nothing
- `areas`: 各单元面积
- `T_e`: 各单元温度
- `I_e_prev`: 上一步的电流分配（可选）
- `yt_chem`: 各支路电化学状态（必需，长度与单元数一致）

# 返回
- `variables`: 更新后的变量字典
- `I_e`: 各单元电流
- `V_cell`: 有效公共端电压；全断路零流时 NaN。
"""
function solve_branch_currents(case::Case, variables::Dict{String,Union{Array{Float64},Float64}}, t::Float64, I_total::Union{Nothing,Float64}, areas::Vector{Float64}, T_e::Vector{Float64}, I_e_prev::Union{Nothing,Vector{Float64}}=nothing; yt_chem, electrical, hold_voltage::Union{Nothing,Float64}=nothing)
	(I_total === nothing) != (hold_voltage === nothing) ||
		throw(ArgumentError("branch solve requires either a total current or a held voltage"))
	if hold_voltage === nothing
		isfinite(I_total) || error("unrepresentable branch density target $I_total")
	else
		isfinite(hold_voltage) || error("non-finite held branch voltage")
	end
	ne = length(areas)
	area_sum = sum(areas)
	all(x -> isfinite(x) && x > 0.0, areas) && isfinite(area_sum) && area_sum > 0.0 ||
		throw(ArgumentError("branch reference areas must be finite and positive"))
	area_fraction = areas ./ area_sum
	variables["thermal2D branch material fraction"] = area_fraction
	contact_enabled = case.opt.czm.contact_resistance_enabled
	contact_enabled == (electrical.contact !== nothing) || error("contact mode and electrical data disagree")
	Rcc_p, Rcc_n = electrical.Rcc_p, electrical.Rcc_n
	length(Rcc_p) == ne && length(Rcc_n) == ne || throw(DimensionMismatch("collector resistance branch count"))
	r_collector = area_fraction .* (Rcc_p .+ Rcc_n)
	all(x -> isfinite(x) && x >= 0.0, r_collector) || error("invalid collector resistance result")
	# OFF uses the original SPMe port voltage; real Rcc remains available to the thermal model.
	contact_enabled || fill!(r_collector, 0.0)
	connected_mask = trues(ne)
	g_contact = if contact_enabled
		contact = electrical.contact
		length(contact.Rp0) == ne && length(contact.Rn0) == ne && length(contact.Dp) == ne && length(contact.Dn) == ne ||
			throw(DimensionMismatch("contact electrical branch count"))
		g = zeros(Float64, ne)
		for e in 1:ne
			if contact.Dp[e] == 1.0 || contact.Dn[e] == 1.0
				connected_mask[e] = false
				continue
			end
			fp, fn = 1.0 - contact.Dp[e], 1.0 - contact.Dn[e]
			g[e] = fp * fn / (contact.Rp0[e] * fn + contact.Rn0[e] * fp)
			isfinite(g[e]) && g[e] > 0.0 || error("unrepresentable connected contact conductance at element $e")
		end
		variables["thermal2D positive contact damage used"] = contact.Dp
		variables["thermal2D negative contact damage used"] = contact.Dn
		variables["thermal2D contact conductance"] = g
		gtilde = g ./ area_fraction
		all(e -> !connected_mask[e] || isfinite(gtilde[e]) && gtilde[e] > 0.0, 1:ne) ||
			error("unrepresentable dimensionless contact conductance")
		gtilde
	else
		nothing
	end

	phi_scale = case.param.scale.phi
	# 公共端电压与 Solve 读取同一 param 电压窗口，充电/放电/静置不改写边界。
	# 伏特/phi_scale = 无量纲，单位一致；不引入第二套阈值。
	v_l, v_h = case.param.cell.v_l / phi_scale, case.param.cell.v_h / phi_scale

	# 沿用现有系数函数；生产路径逐支路消费与 SPMe 分布式单元装配相同的状态、温度。
	length(yt_chem) == ne || throw(DimensionMismatch("local chemistry branch count"))
	coeffs = Vector{NamedTuple{(:C1,:C2,:alpha_p,:alpha_n,:C5)}}(undef, ne)
	for e in 1:ne
		yt_e = yt_chem[e]
		coeffs[e] = compute_element_coefficients(case, yt_e, T_e[e])
		if case.opt.mechanicalmodel == "full"
			# Same fixed-state particle-stress voltage as Mechanical.
			# It is independent of trial current, so dV/dI is unchanged.
			cs_n = yt_e[case.index["negative particle lithium concentration"]]
			cs_p = yt_e[case.index["positive particle lithium concentration"]]
			stress_theta_n_surf = Calstressdisp(case.param.NE, case.mesh["negative particle"], cs_n, T_e[e])[2]::Float64
			stress_theta_p_surf = Calstressdisp(case.param.PE, case.mesh["positive particle"], cs_p, T_e[e])[2]::Float64
			C1 = coeffs[e].C1 - (2/3)*stress_theta_p_surf*case.param.PE.Omega + (2/3)*stress_theta_n_surf*case.param.NE.Omega
			coeffs[e] = merge(coeffs[e], (; C1))
		end
	end

	# 仅真实电子断路移出分流方程；C1 不决定支路能否承载电流。
	active_mask = connected_mask
	active_idx = findall(active_mask)
	all_disconnected = !any(connected_mask)
	if all_disconnected
		hold_voltage === nothing || error("all electronic branches are disconnected under voltage control")
		I_total == 0.0 || error("all electronic branches are disconnected under nonzero applied current")
		(all(isfinite, T_e) && minimum(T_e) > 0.0) || error(
			"solve_branch_currents: 全失活静置诊断拒绝非法温度（NaN/非正绝对温度），T_e 最小值=$(if isempty(T_e)
				NaN
			else
				minimum(T_e)
			end)")
	end

	V_zero_current = [coeffs[e].C1 for e in 1:ne]
	diagnostic_voltage = mean(V_zero_current)
	isfinite(diagnostic_voltage) || error("nonfinite zero-current diagnostic voltage")

	converged, last_iter = false, 0
	if hold_voltage === nothing
		I_e = initialize_currents(ne, area_fraction, I_total, I_e_prev; active_mask=active_mask)
		V_cell = NaN
		if !all_disconnected
			# 初猜不先做 I_e/g；极小电导支路可先由电导 Newton 降低电流。
			V_cell = mean([branch_voltage(coeffs[e], I_e[e]) - r_collector[e] * I_e[e] for e in active_idx])
			V_cell, converged, last_iter = newton_iteration(I_e, V_cell, ne, area_fraction, I_total, coeffs;
				r_collector=r_collector, g_contact=g_contact, active_mask=active_mask)
			converged = converged && abs(sum(area_fraction .* I_e) - I_total) <= 1e-10
			converged || error("branch-current Newton solver failed to converge after $last_iter iterations")
		end
	else
		V_cell = hold_voltage
		I_e = zeros(Float64, ne)
		for e in active_idx
			g_e = g_contact === nothing ? nothing : g_contact[e]
			I_e[e], iters = hold_branch_voltage(coeffs[e], V_cell, r_collector[e], g_e)
			last_iter = max(last_iter, iters)
		end
		converged = true
	end

	terminal_valid = !isempty(active_idx)
	voltage_in_bounds, cutoff_type_global = false, 0
	if terminal_valid
		voltage_in_bounds, cutoff_type_global = check_voltage_bounds(V_cell, v_l, v_h)
	end
	I_branch = area_fraction .* I_e
	collector_drop = r_collector .* I_e
	contact_drop = zeros(Float64, ne)
	contact_drop_valid = trues(ne)
	if contact_enabled
		contact_drop_valid .= connected_mask
		for e in 1:ne
			if connected_mask[e]
				contact_drop[e] = I_e[e] / g_contact[e]
			else
				contact_drop[e] = NaN
			end
		end
	end
	V_electrochemical = [branch_voltage(coeffs[e], I_e[e]) for e in 1:ne]
	V_branch_terminal = fill(NaN, ne)
	for e in active_idx
		V_branch_terminal[e] = V_electrochemical[e] - collector_drop[e] - contact_drop[e]
	end
	all(isfinite, I_e) && all(isfinite, I_branch) && all(isfinite, V_electrochemical) && all(isfinite, collector_drop) &&
		all(e -> isfinite(V_branch_terminal[e]), active_idx) &&
		all(e -> !contact_drop_valid[e] || isfinite(contact_drop[e]), 1:ne) || error("invalid branch voltage result")

	# 写入 variables
	variables["thermal2D element normalized full-material current"] = I_e
	variables["thermal2D element branch current"] = I_branch
	variables["thermal2D electrical contact enabled"] = Float64(contact_enabled)
	variables["thermal2D electrochemical voltage"] = V_electrochemical
	variables["thermal2D collector voltage drop"] = collector_drop
	variables["thermal2D contact voltage drop"] = contact_drop
	variables["thermal2D contact voltage drop valid"] = Float64.(contact_drop_valid)
	variables["thermal2D branch terminal voltage"] = V_branch_terminal
	variables["thermal2D branch terminal voltage valid"] = Float64.(active_mask)
	variables["thermal2D terminal voltage valid"] = Float64(terminal_valid)
	variables["thermal2D diagnostic zero-current voltage"] = diagnostic_voltage
	variables["thermal2D electronic connected mask"] = Float64.(connected_mask)
	variables["thermal2D common voltage"] = V_cell
	variables["thermal2D Vsolve status"] = all_disconnected ? 4.0 : 3.0
	variables["thermal2D Vsolve iters"] = Float64(last_iter)
	variables["thermal2D Vsolve converged"] = Float64(converged)
	variables["thermal2D n_active_elements"] = Float64(sum(active_mask))
	variables["thermal2D active_mask"] = Float64.(active_mask)
	variables["thermal2D voltage_in_bounds"] = if voltage_in_bounds
		1.0
	else
		0.0
	end
	variables["thermal2D cutoff_type_global"] = Float64(cutoff_type_global)
	variables["thermal2D element zero-current voltage"] = V_zero_current
	return variables, I_e, V_cell
end
