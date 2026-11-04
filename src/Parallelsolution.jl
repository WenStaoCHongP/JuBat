# ========================================================================
# solve_branch_currents - 辅助函数
# ========================================================================

# 电化学计算函数
"""标量化：将数组转为标量（取第一个元素）"""
scalarize(x) = if isa(x, Number)
	Float64(x)
else
	Float64(x[1])
end

"""计算电化学预因子"""
function compute_prefactors(variables, param, mesh_ne, mesh_pe, mesh_sp)
	cn_surf = variables["negative particle surface lithium concentration"]
	cp_surf = variables["positive particle surface lithium concentration"]
	ce_n_gs = variables["electrolyte lithium concentration at negative electrode Gauss point"]
	ce_p_gs = variables["electrolyte lithium concentration at positive electrode Gauss point"]
	ce_sp_gs = variables["electrolyte lithium concentration at separator Gauss point"]
    
	# 预因子计算
	prefactor_n = IntV(abs.(cn_surf .* (1.0 .- cn_surf) .* ce_n_gs) .^ 0.5, mesh_ne) / param.NE.thickness
	prefactor_p = IntV(abs.(cp_surf .* (1.0 .- cp_surf) .* ce_p_gs) .^ 0.5, mesh_pe) / param.PE.thickness
	csn_av = IntV(ce_n_gs, mesh_ne) / param.NE.thickness
	csp_av = IntV(ce_p_gs, mesh_pe) / param.PE.thickness
    
	# 开路电位
	u_n_ref = param.NE.U(cn_surf)
	u_p_ref = param.PE.U(cp_surf)
	du_n_dT = param.NE.dUdT(cn_surf)
	du_p_dT = param.PE.dUdT(cp_surf)
    
	# 标量化
	u_n_ref_val = scalarize(u_n_ref)
	u_p_ref_val = scalarize(u_p_ref)
	du_n_dT_val = scalarize(du_n_dT)
	du_p_dT_val = scalarize(du_p_dT)
    
	# 固相电导
	c_sigma = (param.NE.thickness / (param.NE.sig * param.NE.eps_s) + param.PE.thickness / (param.PE.sig * param.PE.eps_s)) / 3.0
    
	return (prefactor_n=prefactor_n, prefactor_p=prefactor_p,
			csn_av=csn_av, csp_av=csp_av,
			u_n_ref_val=u_n_ref_val, u_p_ref_val=u_p_ref_val,
			du_n_dT_val=du_n_dT_val, du_p_dT_val=du_p_dT_val,
			c_sigma=c_sigma,
			cn_surf=cn_surf, cp_surf=cp_surf, ce_n_gs=ce_n_gs, ce_p_gs=ce_p_gs,
			ce_sp_gs=ce_sp_gs, mesh_ne=mesh_ne, mesh_pe=mesh_pe, mesh_sp=mesh_sp)
end

"""计算单个单元的电化学系数"""
function compute_element_coefficients(T_e, param, prefactors, T_ref)
	# 交换电流密度
	arr_n = Arrhenius(param.NE.Eac_k, T_e)
	arr_p = Arrhenius(param.PE.Eac_k, T_e)
	j0_n = param.NE.k * arr_n * prefactors.prefactor_n
	j0_p = param.PE.k * arr_p * prefactors.prefactor_p
    
	# 与局部 SPMe 一致：在当前 Gauss 浓度和支路温度上评价后积分平均。
	kappa_ne = IntV(param.EL.kappa(prefactors.ce_n_gs, T_e) * param.NE.eps^param.NE.brugg, prefactors.mesh_ne) / param.NE.thickness
	kappa_pe = IntV(param.EL.kappa(prefactors.ce_p_gs, T_e) * param.PE.eps^param.PE.brugg, prefactors.mesh_pe) / param.PE.thickness
	kappa_sp = IntV(param.EL.kappa(prefactors.ce_sp_gs, T_e) * param.SP.eps^param.SP.brugg, prefactors.mesh_sp) / param.SP.thickness
	R_EL = param.NE.thickness / (3.0 * kappa_ne) + param.SP.thickness / kappa_sp + param.PE.thickness / (3.0 * kappa_pe)
    
	# 开路电位（温度相关）
	u_n = prefactors.u_n_ref_val + (T_e - T_ref) * prefactors.du_n_dT_val
	u_p = prefactors.u_p_ref_val + (T_e - T_ref) * prefactors.du_p_dT_val
    
	# 计算系数
	C1 = (u_p - u_n) + 2.0 * T_e * (1.0 - param.EL.tplus) * (prefactors.csp_av - prefactors.csn_av) / param.EL.ce0
	C2 = 2.0 * T_e
	alpha_p = -1.0 / (2.0 * j0_p * param.PE.as * param.PE.thickness)
	alpha_n = 1.0 / (2.0 * j0_n * param.NE.as * param.NE.thickness)
	C5 = R_EL + prefactors.c_sigma

	return (C1=C1, C2=C2, alpha_p=alpha_p, alpha_n=alpha_n, C5=C5)
end

# 分支电压模型
"""计算分支电压 V = C1 + C2*(asinh(α_p*I) - asinh(α_n*I)) - C5*I"""
function branch_voltage(coeff, I::Float64)
	apI = coeff.alpha_p * I
	anI = coeff.alpha_n * I
	return coeff.C1 + coeff.C2 * (asinh(apI) - asinh(anI)) - coeff.C5 * I
end

"""计算分支电压对电流的导数 dV/dI"""
function branch_dVdI(coeff, I::Float64)
	apI = coeff.alpha_p * I
	anI = coeff.alpha_n * I
	denom_p = hypot(1.0, apI)
	denom_n = hypot(1.0, anI)
	return coeff.C2 * (coeff.alpha_p / denom_p - coeff.alpha_n / denom_n) - coeff.C5
end

# 初始化和边界检查
"""初始化单元电流猜测"""
function initialize_currents(ne, w, I_total, x_prev; active_mask=trues(ne))
	I_e = if x_prev === nothing
		zeros(Float64, ne)
	else
		copy(x_prev)
	end
	length(I_e) == ne || throw(DimensionMismatch("branch current initial guess length"))
	all(isfinite, I_e) || error("nonfinite branch current initial guess")
	I_e[.!active_mask] .= 0.0
	active_idx = findall(active_mask)
	isempty(active_idx) && return I_e
	# Uniform density shift satisfies the linear constraint without erasing rest balancing currents.
	correction = (I_total - sum(w .* I_e)) / sum(w[active_idx])
	I_e[active_idx] .+= correction
	all(isfinite, I_e) || error("nonfinite branch current initial guess")
	return I_e
end

"""检查电压边界"""
function check_voltage_bounds(V, V_MIN, V_MAX)
    
	if V < V_MIN
		# 放电截止
		return false, 1
	elseif V > V_MAX
		# 充电截止
		return false, 2
	end

	return true, 0
end

"""接触开启时用电导残量；关闭时用独立的基础电压残量。"""
function branch_equation(coeff, q, V, r_collector, g_contact)
	gap = branch_voltage(coeff, q) - r_collector * q - V
	slope = branch_dVdI(coeff, q) - r_collector
	if g_contact === nothing
		return gap, slope, -1.0
	end
	return q - g_contact * gap, 1.0 - g_contact * slope, g_contact
end

"""仅在电子连接的支路计算真实端电压。"""
function branch_terminal_voltage(coeff, q, r_collector, g_contact)
	V = branch_voltage(coeff, q) - r_collector * q
	if g_contact !== nothing
		V -= q / g_contact
	end
	return V
end

"""Newton/Schur 求解；电压验收独立于可能很小的接触电导残量。"""
function newton_iteration(I_e, V, ne, w, I_total, coeffs;
		r_collector, g_contact, active_mask=trues(ne), tol_V=1e-8, tol_I=1e-10, max_iters=25)
	active_idx = findall(active_mask)
	isempty(active_idx) && error("branch-current Newton requires a nonempty active set")
	F, a, b, h, F_scale = [zeros(Float64, ne) for _ in 1:5]
	I_trial, ΔI = copy(I_e), zeros(Float64, ne)
	I_scale = max(1.0, abs(I_total))
	last_iter = 0
	for iter in 1:max_iters
		last_iter = iter
		for e in active_idx
			g_e = g_contact === nothing ? nothing : g_contact[e]
			F[e], a[e], b[e] = branch_equation(coeffs[e], I_e[e], V, r_collector[e], g_e)
			valid_derivative = g_contact === nothing ? a[e] < 0.0 : a[e] > 0.0 && b[e] > 0.0
			isfinite(F[e]) && isfinite(a[e]) && isfinite(b[e]) && valid_derivative ||
				error("invalid branch residual or derivative at element $e")
			h[e] = b[e] / a[e]
			isfinite(h[e]) && h[e] > 0.0 || error("unrepresentable branch Schur coefficient at element $e")
			F_scale[e] = if g_contact === nothing
				max(1.0, abs(V), abs(branch_voltage(coeffs[e], I_e[e])))
			else
				max(1.0, abs(I_e[e]), abs(F[e]))
			end
		end
		res_I = sum(w .* I_e) - I_total
		isfinite(res_I) || error("nonfinite branch total-current residual")
		res_V = maximum(abs(branch_terminal_voltage(coeffs[e], I_e[e], r_collector[e],
			g_contact === nothing ? nothing : g_contact[e]) - V) for e in active_idx)
		if isfinite(res_V) && res_V <= tol_V && abs(res_I) <= tol_I
			return V, true, last_iter
		end

		# 各 h 同号；缩放后求 Schur，不以固定阈值拒绝合法小电导。
		s = maximum(h[e] for e in active_idx)
		denom = sum(w[e] * (h[e] / s) for e in active_idx)
		isfinite(denom) && denom > 0.0 || error("invalid scaled branch Schur denominator")
		num = (res_I - sum(w[e] * (F[e] / a[e]) for e in active_idx)) / s
		ΔV = num / denom
		isfinite(ΔV) || error("unrepresentable branch voltage increment")
		for e in active_idx
			ΔI[e] = -F[e] / a[e] - h[e] * ΔV
			isfinite(ΔI[e]) || error("unrepresentable branch current increment at element $e")
		end
		merit = max(maximum(abs(F[e]) / F_scale[e] for e in active_idx), abs(res_I) / I_scale)
		λ, V_trial = line_search(I_e, V, ΔI, ΔV, I_trial, w, I_total, coeffs,
			r_collector, g_contact, active_idx, F_scale, I_scale, merit)
		λ == 0.0 && break
		I_e .= I_trial
		V = V_trial
	end
	res_V = maximum(abs(branch_terminal_voltage(coeffs[e], I_e[e], r_collector[e],
		g_contact === nothing ? nothing : g_contact[e]) - V) for e in active_idx)
	res_I = sum(w .* I_e) - I_total
	converged = isfinite(res_V) && res_V <= tol_V && isfinite(res_I) && abs(res_I) <= tol_I
	return V, converged, last_iter
end

"""线搜索：有限试探值及固定尺度下的残差下降，迭代预算不变。"""
function line_search(I_e, V, ΔI, ΔV, I_trial, w, I_total, coeffs,
		r_collector, g_contact, active_idx, F_scale, I_scale, merit; max_attempts=12)
	λ = 1.0
	for attempt in 1:max_attempts
		V_trial = V + λ * ΔV
		I_trial .= I_e .+ λ .* ΔI
		if isfinite(V_trial) && all(isfinite, I_trial)
			merit_trial = abs(sum(w .* I_trial) - I_total) / I_scale
			for e in active_idx
				F_trial = branch_equation(coeffs[e], I_trial[e], V_trial, r_collector[e],
					g_contact === nothing ? nothing : g_contact[e])[1]
				merit_trial = max(merit_trial, abs(F_trial) / F_scale[e])
			end
			if isfinite(merit_trial) && merit_trial <= (1.0 - 1e-4 * λ) * merit
				return λ, V_trial
			end
		end
		λ *= 0.5
	end
	return 0.0, V
end

# ========================================================================
# 主函数：固定完整材料份额，接触开启时加入金属与接触压降。
# ========================================================================

"""
	solve_branch_currents(case, variables, t, I_total, areas, Te_prev, x_prev; yt_chem, electrical)

非线性分流求解器。活动集仅由电子连接状态确定，所有连接支路共同等压，允许反向均衡电流。

使用牛顿法求解电流分配问题：
- 未知量：各单元电流 I_e 和公共端电压 V
- I_e 为完整材料电流 q；无量纲支路电流为 β_e*q_e。
- 接触开启时约束：V0_e(q_e)−r_cc,e*q_e−q_e/gtilde_e = V；关闭时为 V0_e(q_e) = V。
- 两种模式均满足 Σ(β_e*q_e) = I_total；关闭压降不取消独立计算的金属热。
- 静置沿用同一 Newton，仅将总电流设为零，允许内部均衡电流。
- yt_chem 为必需输入；逐支路直接提取浓度，不回退到平均状态。

# 无电子连接时只允许零总流，status=4、V=NaN；化学扩散仍推进。

# 参数
- `case`: 案例对象
- `variables`: 变量字典
- `t`: 时间
- `I_total`: 总电流（无量纲）
- `areas`: 各单元面积
- `Te_prev`: 各单元温度
- `x_prev`: 上一步的电流分配（可选）
- `yt_chem`: 各支路电化学状态（必需，长度与单元数一致）

# 返回
- `variables`: 更新后的变量字典
- `I_e`: 各单元电流
- `V`: 有效公共端电压；全断路零流时 NaN。
"""
function solve_branch_currents(case::Case, variables::Dict{String,Union{Array{Float64},Float64}}, t::Float64, I_total::Float64, areas::Vector{Float64}, Te_prev::Vector{Float64}, x_prev::Union{Nothing,Vector{Float64}}=nothing; yt_chem, electrical)
	ne = length(areas)
	area_sum = sum(areas)
	all(x -> isfinite(x) && x > 0.0, areas) && isfinite(area_sum) && area_sum > 0.0 ||
		throw(ArgumentError("branch reference areas must be finite and positive"))
	β = areas ./ area_sum
	variables["thermal2D branch material fraction"] = β
	contact_enabled = case.opt.czm.contact_resistance_enabled
	contact_enabled == (electrical.contact !== nothing) || error("contact mode and electrical data disagree")
	Rcc_p, Rcc_n = electrical.Rcc_p, electrical.Rcc_n
	length(Rcc_p) == ne && length(Rcc_n) == ne || throw(DimensionMismatch("collector resistance branch count"))
	r_collector = β .* (Rcc_p .+ Rcc_n)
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
		gtilde = g ./ β
		all(e -> !connected_mask[e] || isfinite(gtilde[e]) && gtilde[e] > 0.0, 1:ne) ||
			error("unrepresentable dimensionless contact conductance")
		gtilde
	else
		nothing
	end

	phi_scale = case.param.scale.phi
	# 公共端电压与 Solve 读取同一 param 电压窗口，充电/放电/静置不改写边界。
	# 伏特/phi_scale = 无量纲，单位一致；不引入第二套阈值。
	V_MIN, V_MAX = case.param.cell.v_l / phi_scale, case.param.cell.v_h / phi_scale

	# 沿用现有系数函数；生产路径逐支路消费与 SPMe 分布式单元装配相同的状态、温度。
	mesh_ne, mesh_pe, mesh_sp = case.mesh["negative electrode"], case.mesh["positive electrode"], case.mesh["separator"]
	length(yt_chem) == ne || throw(DimensionMismatch("local chemistry branch count"))
	coeffs = Vector{NamedTuple{(:C1,:C2,:alpha_p,:alpha_n,:C5)}}(undef, ne)
	local_concentrations = Dict{String,Union{Array{Float64},Float64}}()
	for e in 1:ne
		yt_e = yt_chem[e]
		local_concentrations["negative particle surface lithium concentration"] = yt_e[case.index["negative particle surface lithium concentration"]]
		local_concentrations["positive particle surface lithium concentration"] = yt_e[case.index["positive particle surface lithium concentration"]]
		ce_n = yt_e[case.index["electrolyte lithium concentration in negative electrode"]]
		ce_p = yt_e[case.index["electrolyte lithium concentration in positive electrode"]]
		ce_sp = yt_e[case.index["electrolyte lithium concentration in separator"]]
		local_concentrations["electrolyte lithium concentration at negative electrode Gauss point"] = sum(mesh_ne.gs.Ni .* ce_n[mesh_ne.element[mesh_ne.gs.ele, :]], dims = 2)
		local_concentrations["electrolyte lithium concentration at positive electrode Gauss point"] = sum(mesh_pe.gs.Ni .* ce_p[mesh_pe.element[mesh_pe.gs.ele, :]], dims = 2)
		local_concentrations["electrolyte lithium concentration at separator Gauss point"] = sum(mesh_sp.gs.Ni .* ce_sp[mesh_sp.element[mesh_sp.gs.ele, :]], dims = 2)
		prefactors = compute_prefactors(local_concentrations, case.param, mesh_ne, mesh_pe, mesh_sp)
		coeffs[e] = compute_element_coefficients(Te_prev[e], case.param, prefactors, case.param.cell.T0)
		if case.opt.mechanicalmodel == "full"
			# Same fixed-state particle-stress voltage as Mechanicaloutput.
			# It is independent of trial current, so dV/dI is unchanged.
			cn = yt_e[case.index["negative particle lithium concentration"]]
			cp = yt_e[case.index["positive particle lithium concentration"]]
			sn = Calstressdisp(case.param.NE, case.mesh["negative particle"], cn, Te_prev[e])[2]::Float64
			sp = Calstressdisp(case.param.PE, case.mesh["positive particle"], cp, Te_prev[e])[2]::Float64
			C1 = coeffs[e].C1 - (2/3)*sp*case.param.PE.Omega + (2/3)*sn*case.param.NE.Omega
			coeffs[e] = merge(coeffs[e], (; C1))
		end
	end

	isfinite(I_total) || error("unrepresentable branch density target $I_total")

	# 仅真实电子断路移出分流方程；C1 不决定支路能否承载电流。
	active_mask = connected_mask
	active_idx = findall(active_mask)
	all_disconnected = !any(connected_mask)
	all_disconnected && I_total != 0.0 && error("all electronic branches are disconnected under nonzero applied current")
	if all_disconnected
		(all(isfinite, Te_prev) && minimum(Te_prev) > 0.0) || error(
			"solve_branch_currents: 全失活静置诊断拒绝非法温度（NaN/非正绝对温度），Te_prev 最小值=$(if isempty(Te_prev)
				NaN
			else
				minimum(Te_prev)
			end)")
	end

	# 初始化电流（非活跃单元置零）
	I_e = initialize_currents(ne, β, I_total, x_prev; active_mask=active_mask)

	diagnostic_voltage = mean([coeffs[e].C1 for e in 1:ne])
	isfinite(diagnostic_voltage) || error("nonfinite zero-current diagnostic voltage")
	V = if all_disconnected
		NaN
	else
		# 初猜不先做 q/g；极小电导支路可先由电导 Newton 降低电流。
		mean([branch_voltage(coeffs[e], I_e[e]) - r_collector[e] * I_e[e] for e in active_idx])
	end

	converged, last_iter = false, 0
	if !isempty(active_idx)
		V, converged, last_iter = newton_iteration(I_e, V, ne, β, I_total, coeffs;
			r_collector=r_collector, g_contact=g_contact, active_mask=active_mask)
		converged = converged && abs(sum(β .* I_e) - I_total) <= 1e-10
		converged || error("branch-current Newton solver failed to converge after $last_iter iterations")
	end

	terminal_valid = !isempty(active_idx)
	voltage_in_bounds, cutoff_type_global = false, 0
	if terminal_valid
		voltage_in_bounds, cutoff_type_global = check_voltage_bounds(V, V_MIN, V_MAX)
	end
	I_branch = β .* I_e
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
	V0 = [branch_voltage(coeffs[e], I_e[e]) for e in 1:ne]
	terminal_voltage = fill(NaN, ne)
	for e in active_idx
		terminal_voltage[e] = V0[e] - collector_drop[e] - contact_drop[e]
	end
	all(isfinite, I_e) && all(isfinite, I_branch) && all(isfinite, V0) && all(isfinite, collector_drop) &&
		all(e -> isfinite(terminal_voltage[e]), active_idx) &&
		all(e -> !contact_drop_valid[e] || isfinite(contact_drop[e]), 1:ne) || error("invalid branch voltage result")

	# 写入 variables
	variables["thermal2D branch current ratio"] = I_e
	variables["thermal2D element branch current"] = I_branch
	variables["thermal2D electrical contact enabled"] = Float64(contact_enabled)
	variables["thermal2D electrochemical voltage"] = V0
	variables["thermal2D collector voltage drop"] = collector_drop
	variables["thermal2D contact voltage drop"] = contact_drop
	variables["thermal2D contact voltage drop valid"] = Float64.(contact_drop_valid)
	variables["thermal2D branch terminal voltage"] = terminal_voltage
	variables["thermal2D branch terminal voltage valid"] = Float64.(active_mask)
	variables["thermal2D terminal voltage valid"] = Float64(terminal_valid)
	variables["thermal2D diagnostic zero-current voltage"] = diagnostic_voltage
	variables["thermal2D electronic connected mask"] = Float64.(connected_mask)
	variables["thermal2D common voltage"] = V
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
	variables["thermal2D element OCV"] = [coeffs[e].C1 for e in 1:ne]
	return variables, I_e, V
end
