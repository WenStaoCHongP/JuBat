"""
    Jellyroll with O'Regan2022 temperature-dependent electrochemistry.
    Electrochemical parameters follow PyBaMM v24.9.0 ORegan2022
    (DOI 10.1016/j.electacta.2022.140700). Winding, tabs, and thermal and
    mechanical properties use the JuBat jellyroll geometry and material inputs.
"""
# Positive Electrode
PE = Electrode()
# PyBaMM 24.9.0 lithium_ion.get_min_max_stoichiometries with its default
# cyclable lithium inventory and 2.5–4.4 V limits defines the SOC endpoints.
# The native ORegan2022 initial concentrations below define a separate starting SOC.
PE.theta_100 = 0.252369336459964
PE.theta_0 = 0.957268994917462
PE.thickness = 75.6e-6
PE.lambda = 0.892  # Conductivity_ca (W/m/K, PE.lambda = 1.58)
# x = c_s/c_s,max, T in K. Diffusivity includes the published model adjustment.
PE.Ds = (x, T) -> 2.7 .* 10.0 .^(-13.96 .-
    0.9231 .* exp.(-((x .- 0.3216).^2) ./ 0.002534) .-
    0.4066 .* exp.(-((x .- 0.4532).^2) ./ 0.003926) .-
    0.993  .* exp.(-((x .- 0.8098).^2) ./ 0.09924)) .* exp(1449 * (1 / 298.15 - 1 / T))
PE.rho = 3216    # Density_ca (kg/m³)
PE.heat_Q = 983      # Specific_heat_capacity_ca (J/kg/K)
PE.eps = 0.335
PE.eps_fi = 0
PE.brugg = 1.5
PE.brugg_s = 0           # The fitted electronic conductivity is effective.
PE.k = 3.42e-6           # Legacy square-root exchange current prefactor.
PE.cs_max = 51765
PE.cs0 = 13975
PE.rs = 5.22e-6
PE.sig = T -> 0.8473 * exp((3500 / 8.31446261815324) * (1 / 298.15 - 1 / T))
# Mechanical/thermal expansion (example values)
PE.E = 3.75e10         # Pa颗粒的弹性模量
PE.nu = 0.20          # -颗粒的泊松比
PE.alphaT = 1.5e-5    # 1/K
PE.E_coat = 1e9         # Pa 正极片弹性模量 (500 MPa)
PE.nu_coat = 0.3          # 正极片泊松比
PE.Omega = 7.88e-7     # m^3/mol 正极偏摩尔体积（嵌锂膨胀；2026-08-29 由负值更正）
PE.Eac_D = 0
PE.Eac_k = 17800          # Legacy square-root exchange current activation energy.
# Complete interfacial exchange current in A/m². Concentration exponents are distinct from BV alpha.
PE.i0 = (ce, x, T) -> 5.028 .* (ce ./ 1000).^0.57 .* x.^0.43 .* (1 .- x).^0.57 .*
    exp((24010 / 8.31446261815324) * (1 / 298.15 - 1 / T))
PE.alpha = 0.5
PE.U = x-> -0.8090*x .+ 4.4875 - 0.0428*tanh.(18.5138*(x .- 0.5542)) - 17.7326*tanh.(15.7890*(x .- 0.3117)) + 17.5842*tanh.(15.9308*(x .- 0.3120))
PE.dUdT = x-> 1e-3 .* (0.04006 .* exp.(-((x .- 0.2828).^2) ./ 0.0009855) .-
    0.06656 .* exp.(-((x .- 0.8032).^2) ./ 0.02179))
PE.dUdx = x-> -0.8090 - 0.0428 * 18.5138 / cosh(18.5138 * (x - 0.5542))^2 -
    17.7326 * 15.7890 / cosh(15.7890 * (x - 0.3117))^2 +
    17.5842 * 15.9308 / cosh(15.9308 * (x - 0.3120))^2
PE.d2UdxdT = x-> 1e-3 .* ((-2 * 0.04006 / 0.0009855) .* (x .- 0.2828) .*
    exp.(-((x .- 0.2828).^2) ./ 0.0009855) .+
    (2 * 0.06656 / 0.02179) .* (x .- 0.8032) .* exp.(-((x .- 0.8032).^2) ./ 0.02179))

# Negative Electrode
NE = Electrode()
NE.theta_100 = 0.9999938671070878
NE.theta_0 = 0.029564596200106725
NE.thickness = 85.2e-6
NE.lambda = 4.058     # Conductivity_an (W/m/K, PyECN)
NE.Ds = (x, T) -> 3.0321 .* 10.0 .^(11.17 .* x .- 15.11 .-
    1.553 .* exp.(-((x .- 0.2031).^2) ./ 0.0006091) .-
    6.136 .* exp.(-((x .- 0.5375).^2) ./ 0.06438) .-
    9.725 .* exp.(-((x .- 0.9144).^2) ./ 0.0578) .+
    1.85  .* exp.(-((x .- 0.5953).^2) ./ 0.001356)) .* exp(2092 * (1 / 298.15 - 1 / T))
NE.rho = 2213      # Density_an (kg/m³)
NE.heat_Q = 809        # Specific_heat_capacity_an (J/kg/K)
NE.eps = 0.25
NE.eps_fi = 0
NE.brugg = 1.5
NE.brugg_s = 0           # The electronic conductivity is effective.
NE.k = 6.48e-7           # Legacy square-root exchange current prefactor.
NE.cs_max = 29583.0
NE.cs0 = 28866
NE.rs = 5.86e-6
NE.sig = T -> 215.0
# Mechanical/thermal expansion (example values)
NE.E = 1.5e10         # Pa颗粒的弹性模量
NE.nu = 0.28          # -颗粒的泊松比
NE.alphaT = 8.0e-6    # 1/K
NE.E_coat = 1e9         # Pa 负极片弹性模量 (500 MPa)
NE.nu_coat = 0.25          # 负极片泊松比
NE.Omega = 3.1e-6    # m^3/mol (placeholder if diffusion-stress needed)
NE.Eac_D = 0.
NE.Eac_k = 35000.         # Legacy square-root exchange current activation energy.
NE.i0 = (ce, x, T) -> 2.668 .* (ce ./ 1000).^0.208 .* x.^0.792 .* (1 .- x).^0.208 .*
    exp((40000 / 8.31446261815324) * (1 / 298.15 - 1 / T))
NE.alpha = 0.5
NE.U = x-> 1.9793*exp.(-39.3631*x) .+ 0.2482 - 0.0909*tanh.(29.8538*(x .- 0.1234)) - 0.04478*tanh.(14.9159*(x .- 0.2769)) - 0.0205*tanh.(30.4444*(x .- 0.6103))
# The fixed PyBaMM fit sets the graphite tanh coefficient to zero.
NE.dUdT = x-> 1e-3 .* (-0.1112 .* x .+ 0.02914 .+
    0.3561 .* exp.(-((x .- 0.08309).^2) ./ 0.004616))
NE.dUdx = x-> -1.9793 * 39.3631 * exp(-39.3631 * x) -
    0.0909 * 29.8538 / cosh(29.8538 * (x - 0.1234))^2 -
    0.04478 * 14.9159 / cosh(14.9159 * (x - 0.2769))^2 -
    0.0205 * 30.4444 / cosh(30.4444 * (x - 0.6103))^2
NE.d2UdxdT = x-> 1e-3 .* (-0.1112 .- (2 * 0.3561 / 0.004616) .* (x .- 0.08309) .*
    exp.(-((x .- 0.08309).^2) ./ 0.004616))

# Electrolyte
EL = Electrolyte()
# Landesfeind2019, EC:EMC 3:7 by mass, as used in PyBaMM ORegan2022.
# ce in mol/m³ and T in K. De is the chemical diffusion coefficient.
EL.Eac_D = 0.0  # the De fit already contains its temperature dependence
EL.De = (ce, T) -> begin
    c = ce ./ 1000
    1.01e-7 .* exp.(1.01 .* c) .* exp(-1560 / T) .* exp.(-487 .* c ./ T)
end
EL.kappa = (ce, T) -> begin
    c = ce ./ 1000
    eT = exp(1000 / T)
    0.0521 * (1 + (T - 228)) .* c .* (1 .- 1.06 .* sqrt.(c) .+
        0.353 * (1 - 0.00359 * eT) .* c) ./ (1 .+ 0.00148 * eT .* c.^4)
end
let fit = (ce, T, p) -> begin
        c = ce ./ 1000
        p[1] .+ p[2] .* c .+ p[3] * T .+ p[4] .* c.^2 .+ p[5] .* c .* T .+
            p[6] * T^2 .+ p[7] .* c.^3 .+ p[8] .* c.^2 .* T .+ p[9] .* c .* T^2
    end
    EL.dlnf_dlnc = (ce, T) -> fit(ce, T,
        (25.7, -45.1, -0.177, 1.94, 0.295, 0.000308, 0.259, -0.00946, -0.000454))
    EL.tplus = (ce, T) -> fit(ce, T,
        (-12.8, -6.12, 0.0821, 0.904, 0.0318, -0.000127, 0.0175, -0.00312, -0.0000396))
end
EL.rho = 1290     # 密度 (kg/m³)
EL.heat_Q = 229     # 比热容 (J/kg/K)
EL.ce0 = 1000

# Separator
SP = Separator()
SP.thickness = 1.2e-5
SP.lambda = 0.3344   # 热导率 (W/m/K)
SP.rho = 1548      # 密度 (kg/m³)
SP.heat_Q = 1128        # Specific_heat_capacity_sep (J/kg/K)
SP.eps = 0.47
SP.eps_fi = 0.
SP.brugg = 1.5
SP.E = 750e6         # Pa 隔膜的弹性模量
SP.nu = 0.35          # 隔膜的泊松比
SP.alphaT = 30e-6    # 1/K 隔膜热膨胀系数（2026-08-31 用户指定，解除原显式置零）

# Positive Current Collector
PCC = CurrentCollector()
PCC.thickness = 16e-6
PCC.lambda = 237.   # 热导率 (W/m/K)
PCC.rho = 2702.    # 密度 (kg/m³)
PCC.heat_Q = 8.76e2      # 比热容 (J/kg/K)
PCC.sig = 36914000.0
PCC.E = 7e10         # Pa 正极集流体的弹性模量（软等效层，默认路径）
PCC.nu = 0.33          # 正极集流体的泊松比
PCC.alphaT = 23e-6   # 1/K Al 箔热膨胀系数（2026-08-31 用户指定，解除原显式置零）
# Batch 3：Al 箔塑性参数（本构模量直接用上面的 PCC.E/nu，用户参数修正后不再单列 foil 字段）
PCC.sigma_y = 60e6    # Pa（Shi 2026 屈服起始）
PCC.H = 0.0           # Pa 理想塑性（敏感性扫描 0–2 GPa）

# Negative Current Collector
NCC = CurrentCollector()
NCC.thickness = 12.00e-6
NCC.lambda = 401.   # 热导率 (W/m/K)
NCC.rho = 8933.    # 密度 (kg/m³)
NCC.heat_Q = 3.83e2      # 比热容 (J/kg/K)
NCC.sig = 58411000.0
NCC.E = 1.1e11         # Pa 负极集流体的弹性模量（软等效层，默认路径）
NCC.nu = 0.34         # 负极集流体的泊松比
NCC.alphaT = 17e-6   # 1/K Cu 箔热膨胀系数（2026-08-31 用户指定，解除原显式置零）
# Batch 3：Cu 箔塑性参数（本构模量直接用上面的 NCC.E/nu）
NCC.sigma_y = 200e6   # Pa（ED Cu 文献区间 108–441 MPa 中值）
NCC.H = 0.0           # Pa 理想塑性

# Tab
tab = Tab()
tab.width = 4e-3
tab.length = 0.75 * 9.9e-3
tab.area = tab.width * tab.length * 2
tab.h = 10.
# specify tab angles on circumference (radians)
tab.theta_pos = [15π]  #none or [1，... ,15π...]
tab.theta_neg = [44π]
# Jellyroll 已配置极耳电阻产热参数（任务 50）
# 参照：Li 2021 实测 LG M50T 极耳 165 µm × 3.5 mm × 11 mm（正 Al/负镀镍铜），
# 验算 R_pos≈0.54 mΩ、R_neg≈0.32 mΩ（5 A 各 ~13/8 mW）；纯镍负耳应设 sig_neg≈1.43e7
# 同极性多极耳为并联均分：每耳 (I/N)²·R；多极耳/尺寸扫描工况由 theta 数组+几何参数纯 param 驱动
tab.sig_pos = 3.55e7   # Al tab
tab.sig_neg = 5.96e7   # Nickel-plated copper tab
tab.thickness = 165e-6

# Cell parameters for thermal model
cell = Cell()
cell.Rout = 0.0203/2
cell.Rin = 1.92e-3
cell.winding_T_ne = 3.0e6   # Pa 负极侧卷绕张力（文献整理 §10.4.1：1–5 MPa 中值）
cell.winding_T_pe = 1.0e6   # Pa 正极侧卷绕张力（0.5–2 MPa 中值）
cell.length = 1.58   # ORegan2022 electrode width along the foil.
cell.width = 6.5e-2  # ORegan2022 electrode height along the cell axis.
cell.layer = 2 * (PE.thickness + NE.thickness + SP.thickness) + PCC.thickness + NCC.thickness
cell.wrapper = 0
cell.I1C = 5
cell.no_layers = 1
cell.capacity = 5
# 有效宏观受流面积（用于 1D 电化学归一化）
cell.area = cell.width * cell.length * cell.no_layers

# 外表面对流面积（用于团簇热模型）
cell.cooling_surface = 2π * cell.Rout * cell.width + 2 * π * (cell.Rout^2- cell.Rin^2)
cell.v_h = 4.4
cell.v_l = 2.5
cell.volume = pi * ( (cell.Rout)^2 - (cell.Rin)^2 ) * cell.width  # π (R_out^2 - R_in^2) * height
cell.rho = (2 * PE.rho * PE.thickness + 2 * NE.rho * NE.thickness + 2 * SP.rho * SP.thickness + PCC.rho * PCC.thickness + NCC.rho * NCC.thickness) / (2 * PE.thickness + 2 * NE.thickness + 2 * SP.thickness + PCC.thickness + NCC.thickness)
cell.mass = cell.rho * cell.volume # 质量 (kg)
cell.layer = 2 * (PE.thickness + NE.thickness + SP.thickness) + PCC.thickness + NCC.thickness
cell.heat_Q = (2 * PE.rho * PE.heat_Q * PE.thickness +2 * NE.rho * NE.heat_Q * NE.thickness +2 * SP.rho * SP.heat_Q * SP.thickness +PCC.rho * PCC.heat_Q * PCC.thickness +NCC.rho * NCC.heat_Q * NCC.thickness) / (2 * PE.rho * PE.thickness + 2 * NE.rho * NE.thickness + 2 * SP.rho * SP.thickness + PCC.rho * PCC.thickness + NCC.rho * NCC.thickness)
cell.alphaT = 0.
cell.h = 10.      # 对流换热系数 (W/m²/K)
cell.T0 = 298.15      # 初始温度兼材料参考温度 (K)
cell.T_amb = cell.T0  # 独立的环境边界温度，默认等于初温 (K)

# Binder
binder = Binder()
# binder.rho =

# === Interface parameters on current collectors ===
# 电子接触参数借用 Vogel2022，DOI 10.1149/1945-7111/ac8504，Table 2；干态压延样品，非本型号标定。
# 以下原值的 ± 为 95% 置信区间；这里只取均值，不据此定义四面组合或粗化 R_ref。
# --- PCC：PE-PCC 界面参数（Mode I + Mode II）---
PCC.rho_contact = 4.8e-5 # [Ω·m²] C 90% NMC532，原值 0.48 ± 0.03 Ω·cm²
# TODO 用户提供实测值（以下为占位，参考旧单一值 σ_max=82e6, G_c=25.3, K=2.4e17）
PCC.σ_max = 82e6       # [Pa] TODO 用户提供实测值
PCC.K_n   = 2.4e17     # [Pa/m] TODO 用户提供实测值
PCC.δ_0   = PCC.σ_max / PCC.K_n
PCC.G_c   = 25.3       # [J/m²] TODO 用户提供实测值
PCC.δ_c   = 2.0 * PCC.G_c / PCC.σ_max
# Mode II（若无独立测量，沿用 Mode I）
PCC.τ_max = PCC.σ_max
PCC.K_t   = PCC.K_n
PCC.δ_0_t = PCC.τ_max / PCC.K_t
PCC.G_c_t = PCC.G_c
PCC.δ_c_t = 2.0 * PCC.G_c_t / PCC.τ_max
PCC.eta = 1.45                 # mix 方向开度阈值插值指数（非能量 BK）[-]
PCC.h_c0 = 1e7                 # 界面热阻（沿用旧值）
PCC.k_air = 0.026
PCC.lambda_m = 70e-9
PCC.beta = 1.0
PCC.threshold = 70e-9

# --- NCC：NE-NCC 界面参数（Mode I + Mode II）---
NCC.rho_contact = 3.1e-5 # [Ω·m²] C Graphite，原值 0.31 ± 0.01 Ω·cm²
NCC.σ_max = 92e6       # [Pa] TODO 用户提供实测值
NCC.K_n   = 1.2e17     # [Pa/m] TODO 用户提供实测值
NCC.δ_0   = NCC.σ_max / NCC.K_n
NCC.G_c   = 6.2        # [J/m²] TODO 用户提供实测值
NCC.δ_c   = 2.0 * NCC.G_c / NCC.σ_max
NCC.τ_max = NCC.σ_max
NCC.K_t   = NCC.K_n
NCC.δ_0_t = NCC.τ_max / NCC.K_t
NCC.G_c_t = NCC.G_c
NCC.δ_c_t = 2.0 * NCC.G_c_t / NCC.τ_max
NCC.eta = 1.45                 # mix 开度插值指数（与 PCC 同值，非能量 BK）
NCC.h_c0 = 1e7                 # 界面热阻（与 PCC 同值）
NCC.k_air = 0.026
NCC.lambda_m = 70e-9
NCC.beta = 1.0
NCC.threshold = 70e-9
cell.lambda_r = (2 * NE.thickness + 2 * SP.thickness + 2 * PE.thickness + PCC.thickness + NCC.thickness) /(2 * NE.thickness/NE.lambda + 2 * SP.thickness/SP.lambda + 2 * PE.thickness/PE.lambda + PCC.thickness/PCC.lambda + NCC.thickness/NCC.lambda)
cell.lambda_t = (2 * NE.thickness*NE.lambda + 2 * SP.thickness*SP.lambda + 2 * PE.thickness*PE.lambda + PCC.thickness*PCC.lambda + NCC.thickness*NCC.lambda) /(2 * NE.thickness + 2 * SP.thickness + 2 * PE.thickness + PCC.thickness + NCC.thickness)

# Scale
scale = Scale()

# assemble to "param_dim"
param_dim = Params(PE, NE, EL, SP, cell, PCC, NCC, tab, binder, scale)
