"""
        Set up a structure for parameters of a lithium-ion cell
        The names of variables use the beginning uppercase words to specify the domain:    
            NE -- negative electrode
            PE -- positive electrode
            SP -- separator
            EL -- electrolyte
            NCC -- negative current collector
            PCC -- positive current collector
            Cell -- cell 
            Tab -- tab
            BD -- binder

        The variables are for properties of :
            theta -- stoichiometry
            thickness -- thickness [m]
            lambda -- thermal conductivities [W/(m K)]
            Ds -- solid phase diffusion coefficients [m^2/s]
            rho -- density [kg/m^3]
            heat_Q -- specific heat capacities [J/(kg K)]
            sig -- conductivity [S/m]
            eps -- porosity
            brugg -- Bruggeman coefficients
            k -- reaction rate constant [ A m^2.5/mol^1.5]
            tplus -- transference number 
            h -- heat exchange coefficient [W/(m^2 K)]
            Rs -- electrode particle radius [m]
            cs_max -- maximum concentration in solid phase [mol/m^3]
            ce0 -- electrolyte lithium-ions initial concentration [mol/m^3]
            U -- open-circuit potential (OCP) [V]
            dUdT -- entropic change of the OCP [V/K]
            theta_0 --  Theta @ 0% Lithium Concentration 
            theta_100 --  Theta @ 100% Lithium Concentration 
            alpha -- Alpha Factor
            dlnf_dlnc -- activity of electrolyte, i.e. 1 + dln(f)/dln(ce)
"""
@with_kw mutable struct Electrode
    theta_100::Float64 = 0
    theta_0::Float64 = 0
    thickness::Float64 = 0
    lambda::Float64 = 0
    Ds::Function = (x, T) -> 0.0  # particle diffusivity [m²/s] at stoichiometry x and T_K
    rho::Float64 = 0
    heat_Q::Float64 = 0
    eps::Float64 = 0
    eps_fi::Float64 = 0
    eps_s::Float64 = 0
    brugg::Float64 = 0
    brugg_s::Float64 = 1  # exponent for solid conductivity; zero for measured effective σ
    k::Float64 = 0
    i0::Union{Nothing,Function} = nothing  # nothing selects the legacy k law; otherwise i0(ce_SI,sto,T_K) [A/m²]
    cs_max::Float64 = 0
    cs0::Float64 = 0
    rs::Float64 = 0
    as::Float64 = 0
    sig::Function = T -> 0.0  # electronic conductivity [S/m] at T_K
    # Mechanical/thermal properties for stress
    E::Float64 = 0            # Young's modulus [Pa]
    nu::Float64 = 0           # Poisson's ratio [-]
    alphaT::Float64 = 0       # Thermal expansion coefficient [1/K]
    Omega::Float64 = 0        # Partial molar volume [m^3/mol]
    E_coat::Float64 = 0       # 极片（涂层）宏观弹性模量 [Pa]
    nu_coat::Float64 = 0      # 极片（涂层）宏观泊松比 [-]
    Eac_D::Float64 = 0
    Eac_k::Float64 = 0
    alpha::Float64 = 0
    U::Function = x-> 0.0
    dUdT::Function = x-> 0.0
    dUdx::Union{Nothing,Function} = nothing       # real sto -> dU_ref/dx [V]; required only with mix
    d2UdxdT::Union{Nothing,Function} = nothing    # real sto -> d(dU/dT)/dx [V/K]; required only with mix
    M_d::SparseArrays.SparseMatrixCSC{Float64, Int64} = spzeros(0,0)
    K_d::SparseArrays.SparseMatrixCSC{Float64, Int64} = spzeros(0,0)
    M_p::SparseArrays.SparseMatrixCSC{Float64, Int64} = spzeros(0,0)
    K_p::SparseArrays.SparseMatrixCSC{Float64, Int64} = spzeros(0,0)
end

@with_kw mutable struct Separator
    thickness::Float64 = 0
    lambda::Float64 = 0
    rho::Float64 = 0
    heat_Q::Float64 = 0
    eps::Float64 = 0
    eps_fi::Float64 = 0
    brugg::Float64 = 0
    E::Float64 = 0            # 弹性模量 [Pa]
    nu::Float64 = 0           # 泊松比 [-]
    alphaT::Float64 = 0       # 热膨胀系数 [1/K]
end

@with_kw mutable struct CurrentCollector
    thickness::Float64 = 0
    lambda::Float64 = 0
    rho::Float64 = 0 
    heat_Q::Float64 = 0
    sig::Float64 = 0
    E::Float64 = 0            # 弹性模量 [Pa]
    nu::Float64 = 0           # 泊松比 [-]
    alphaT::Float64 = 0       # 热膨胀系数 [1/K]
    # Batch 3：箔塑性参数（模量沿用 E/nu；用户参数修正后不重复定义）；sigma_y=0 视为未设置
    sigma_y::Float64 = 0      # 屈服应力 [Pa]
    H::Float64 = 0            # 各向同性硬化模量 [Pa]（0=理想塑性）
    # 界面本构（该集流体与其相邻涂层之间的 COH 界面；法向无后缀、切向 _t；2026-08-30 重构迁入）
    σ_max::Float64 = 0.0    # 最大法向牵引 [Pa]
    K_n::Float64 = 0.0      # 法向初始刚度 [Pa/m]
    δ_0::Float64 = 0.0      # 法向损伤起始位移 [m]
    G_c::Float64 = 0.0      # 法向断裂能 [J/m²]
    δ_c::Float64 = 0.0      # 法向临界位移 [m]
    τ_max::Float64 = 0.0    # Mode II 最大切向牵引 [Pa]
    K_t::Float64 = 0.0
    δ_0_t::Float64 = 0.0
    G_c_t::Float64 = 0.0
    δ_c_t::Float64 = 0.0
    eta::Float64 = 1.0      # mix 方向开度阈值插值指数（非能量 BK）[-]
    rho_contact::Union{Nothing,Float64} = nothing # 完好箔—涂层面积比接触电阻 [Ω·m²]；nothing 为未配置
    h_c0::Float64 = 1e7     # 界面热阻（md/07）
    k_air::Float64 = 0.026
    lambda_m::Float64 = 70e-9
    beta::Float64 = 1.0
    threshold::Float64 = 70e-9
end

@with_kw mutable struct Electrolyte
    De::Function = (x,y=0)-> 0
    kappa::Function = (x,y=0)-> 0
    dlnf_dlnc::Function = (ce, T) -> 0.0  # thermodynamic factor χ(ce_SI,T_K), including the ideal contribution
    rho::Float64 = 0 
    heat_Q::Float64 = 0
    tplus::Function = Returns(0.0)  # tplus(ce_SI,T_K)
    ce0::Float64 = 0
    Eac_D::Float64 = 0
    Eac_k::Float64 = 0
end

@with_kw mutable struct Cell
    length::Float64 = 0
    winding_T_ne::Float64 = 0   # Batch 2'：负极侧卷绕张力（Pa，厚度平均；0=未设置，开启 opt 即拦截）
    winding_T_pe::Float64 = 0   # Batch 2'：正极侧卷绕张力（Pa）
    width::Float64 = 0
    wrapper::Float64 = 0
    I1C::Float64 = 0
    no_layers::Int32 = 0 
    capacity::Float64 = 0 
    cooling_surface::Float64 = 0 
    area :: Float64 = 0
    v_h::Float64 = 0 
    v_l::Float64 = 0
    volume::Float64 = 0 
    rho::Float64 = 0
    mass::Float64 = 0
    alphaT::Float64 = 0
    heat_Q::Float64 = 0 
    h::Float64 = 0
    T0::Float64 = 298.
    T_amb::Float64 = 0
    # Jellyroll geometry (optional)
    Rin::Float64 = 0.0
    Rout::Float64 = 0.0
    # Effective thermal conductivities for jellyroll (optional)
    layer::Float64 = 0.0
    lambda_r::Float64 = 0.0
    lambda_t::Float64 = 0.0
end

@with_kw mutable struct Tab
    length::Float64 = 0
    width::Float64 = 0
    area::Float64 = 0
    h::Float64 = 0
    theta_pos::Vector{Float64} = Float64[]
    theta_neg::Vector{Float64} = Float64[]
    sig_pos::Float64 = 0     # 正极耳（Al）电导率 [S/m]；0=未配置；tab 产热入口须提供正值（参照 PCC.sig=3.55e7）
    sig_neg::Float64 = 0     # 负极耳电导率 [S/m]；0=未配置；tab 产热入口须提供正值（镀镍铜参照 NCC.sig=5.96e7，纯镍耳≈1.43e7）
    thickness::Float64 = 0   # 极耳带厚 [m]；0=未配置；tab 产热入口须提供正值（Li 2021 实测 165e-6）
    power_scale::Float64 = 0 # 点功率转二维载荷：L/H，物理功率还原为 P_ref*(H/L)*sum(F)
end
# param_dim.Tab.width = 0.75 * param_dim.Tab.length  
# param_dim.Tab.area = param_dim.Tab.length * param_dim.Tab.width

@with_kw mutable struct Binder
    rho::Float64 = 0
end

@with_kw mutable struct Scale
    L::Float64 = 1e-6
    r0::Float64 = 1e-6
    a0::Float64 = 1/r0
    t0::Float64 = 3600
    T_ref::Float64 = 298.
    F::Float64 = 96485.33289
    R::Float64 = 8.314
    j::Float64 = 0
    Ds_p::Float64 = 0
    Ds_n::Float64 = 0
    ts_p::Float64 = 0
    ts_n::Float64 = 0
    te::Float64 = 0
    De::Float64 = 0
    phi::Float64 = 0
    sig::Float64 = 0
    kappa::Float64 = 0
    cp_max::Float64 = 0
    cn_max::Float64 = 0
    ce::Float64 = 0
    k_p::Float64 = 0
    k_n::Float64 = 0
    I_typ::Float64 = 0
    R_cell::Float64 = 0
    E_n::Float64 = 0
    E_p::Float64 = 0
    E_coat::Float64 = 0       # 极片模量参考尺度 [Pa]
    # --- Thermal scaling (统一能量尺度) ---
    rho::Float64 = 0          # 密度尺度 = 电池平均密度 [kg/m³]
    P_ref::Float64 = 0
    lambda::Float64 = 0          # 导热率尺度参数 P_ref/(L*T_ref) [W/(m·K)]
    q::Float64 = 0               # 热源尺度参数 P_ref/L^3 [W/m³]
    h::Float64 = 0               # Biot 数 = h_cell*L/lambda_r (边界条件)
    # --- Cohesive zone model scaling ---
    σ_czm::Float64 = 0         # reference cohesive traction [Pa] = PCC.σ_max（PE-PCC 自锚点）
    δ_czm::Float64 = 0         # reference separation [m] = 2·PCC.G_c/PCC.σ_max（锚定界面 δ_c* ≡ 1）
    G_czm::Float64 = 0         # reference fracture energy [J/m²] = σ_czm·δ_czm（锚定界面 G_c* ≡ 1/2）
    K_czm::Float64 = 0         # reference cohesive stiffness [Pa/m] = σ_czm/δ_czm（锚定界面 K_n* = δ_c/δ_0）
end

@with_kw mutable struct Params
    PE::Electrode
    NE::Electrode
    EL::Electrolyte
    SP::Separator
    cell::Cell
    PCC::CurrentCollector
    NCC::CurrentCollector
    tab::Tab
    binder::Binder
    scale::Scale
end

function ChooseCell(CellType::String="LG M50")
"""
    This is a function choose a cell
    Input - CellType::String, including options of 
        1. "LG M50" for the LG M50 cells
        2. "Northrop"  for the Northrop cells from LIONSIMBA
    Output - param_dim::Params for all param_dim parameters
"""
    params_dir = joinpath(@__DIR__, "parameters")
    if CellType == "LG M50"
        include(joinpath(params_dir, "LGM50.jl"))
    elseif CellType == "Northrop"
        include(joinpath(params_dir, "Northrop.jl"))
    elseif CellType == "Enertech"
        include(joinpath(params_dir, "Enertech.jl"))
    elseif CellType == "Jellyroll"
        include(joinpath(params_dir, "Jellyroll.jl"))
    elseif CellType == "Jellyroll_pyecn"
        include(joinpath(params_dir, "Jellyroll_pyecn.jl"))
    elseif CellType == "Ring"
        include(joinpath(params_dir, "Ring.jl"))
    else
        throw(ArgumentError(
            "Unsupported cell type $(repr(CellType)); supported cell types are \"LG M50\", \"Northrop\", \"Enertech\", \"Jellyroll\", \"Jellyroll_pyecn\", and \"Ring\""
        ))
    end
    param_dim.PE.eps_s = 1 - param_dim.PE.eps - param_dim.PE.eps_fi
    param_dim.NE.eps_s = 1 - param_dim.NE.eps - param_dim.NE.eps_fi
    param_dim.PE.as = 3 * param_dim.PE.eps_s / param_dim.PE.rs
    param_dim.NE.as = 3 * param_dim.NE.eps_s / param_dim.NE.rs
    if abs(param_dim.cell.rho) < 1e-8
        param_dim.cell.rho = (
            param_dim.PE.rho * param_dim.PE.thickness + param_dim.NE.rho * param_dim.NE.thickness +
            param_dim.SP.rho * param_dim.SP.thickness + param_dim.NCC.rho * param_dim.NCC.thickness + param_dim.PCC.rho * param_dim.PCC.thickness
        ) / (param_dim.PE.thickness + param_dim.NE.thickness + param_dim.SP.thickness + param_dim.NCC.thickness + param_dim.PCC.thickness)
    else
        param_dim.cell.rho = param_dim.cell.rho
    end
    if abs(param_dim.cell.heat_Q) < 1e-8
        param_dim.cell.heat_Q = (
            param_dim.PE.heat_Q * param_dim.PE.rho * param_dim.PE.thickness + param_dim.NE.heat_Q * param_dim.NE.rho * param_dim.NE.thickness +
            param_dim.SP.heat_Q * param_dim.SP.rho * param_dim.SP.thickness + param_dim.NCC.heat_Q * param_dim.NCC.rho * param_dim.NCC.thickness +
            param_dim.PCC.heat_Q * param_dim.PCC.rho * param_dim.PCC.thickness
        ) / (param_dim.PE.rho * param_dim.PE.thickness + param_dim.NE.rho * param_dim.NE.thickness + param_dim.SP.rho * param_dim.SP.thickness + 
        param_dim.NCC.rho * param_dim.NCC.thickness  + param_dim.PCC.rho * param_dim.PCC.thickness
        ) 
    else
        param_dim.cell.heat_Q = param_dim.cell.heat_Q
    end  
    param_dim.cell.mass = param_dim.cell.rho * param_dim.cell.volume
    param_dim.scale.I_typ = param_dim.cell.I1C
    param_dim.scale.L = param_dim.PE.thickness + param_dim.NE.thickness + param_dim.SP.thickness
    param_dim.scale.j = param_dim.scale.I_typ / param_dim.scale.a0 / param_dim.scale.L / param_dim.cell.area
    param_dim.scale.ts_p = param_dim.scale.F * param_dim.PE.cs_max * param_dim.cell.area * param_dim.scale.L / param_dim.scale.I_typ
    param_dim.scale.ts_n = param_dim.scale.F * param_dim.NE.cs_max * param_dim.cell.area * param_dim.scale.L / param_dim.scale.I_typ 
    param_dim.scale.te = param_dim.scale.F * param_dim.EL.ce0 * param_dim.cell.area * param_dim.scale.L / param_dim.scale.I_typ
    param_dim.scale.Ds_p = param_dim.scale.r0^2 / param_dim.scale.ts_p
    param_dim.scale.Ds_n = param_dim.scale.r0^2 / param_dim.scale.ts_n

    param_dim.scale.De = param_dim.scale.L^2 / param_dim.scale.te
    param_dim.scale.phi = param_dim.scale.T_ref * param_dim.scale.R / param_dim.scale.F
    param_dim.scale.sig = param_dim.scale.L * param_dim.scale.I_typ / param_dim.scale.phi / param_dim.cell.area 
    param_dim.scale.kappa = param_dim.scale.L * param_dim.scale.I_typ / param_dim.scale.phi / param_dim.cell.area 
    param_dim.scale.cp_max = param_dim.PE.cs_max
    param_dim.scale.cn_max = param_dim.NE.cs_max
    param_dim.scale.ce = param_dim.EL.ce0
    param_dim.scale.E_n = param_dim.NE.cs_max * param_dim.scale.R * param_dim.scale.T_ref
    param_dim.scale.E_p = param_dim.PE.cs_max * param_dim.scale.R * param_dim.scale.T_ref
    # --- 极片模量尺度（全叠合厚度加权平均，避开 0/0 = NaN 静默失败）---
    if param_dim.PE.E_coat == 0 || param_dim.NE.E_coat == 0
        @warn "[ChooseCell] PE.E_coat/NE.E_coat 未定义；scale.E_coat 将保持 0，宏观力学分析不可用。请补全 E_coat 字段后再启用 mechanicalmodel=\"full\"。"
        param_dim.scale.E_coat = 0
    else
        param_dim.scale.E_coat = (
            param_dim.PE.E_coat * param_dim.PE.thickness * 2 +
            param_dim.NE.E_coat * param_dim.NE.thickness * 2 +
            param_dim.SP.E      * param_dim.SP.thickness * 2 +
            param_dim.PCC.E     * param_dim.PCC.thickness +
            param_dim.NCC.E     * param_dim.NCC.thickness
        ) / (param_dim.PE.thickness * 2 + param_dim.NE.thickness * 2 +
            param_dim.SP.thickness * 2 + param_dim.PCC.thickness + param_dim.NCC.thickness)
    end
    param_dim.scale.k_p = param_dim.scale.j / param_dim.PE.cs_max / sqrt(param_dim.EL.ce0)
    param_dim.scale.k_n = param_dim.scale.j / param_dim.NE.cs_max / sqrt(param_dim.EL.ce0)
    param_dim.scale.R_cell = param_dim.scale.phi / param_dim.scale.I_typ
    param_dim.scale.rho = param_dim.cell.rho
    param_dim.scale.P_ref = param_dim.scale.phi * param_dim.scale.I_typ
    param_dim.scale.lambda = param_dim.scale.P_ref / (param_dim.scale.L * param_dim.scale.T_ref)
    param_dim.scale.h = param_dim.cell.h * param_dim.scale.L / param_dim.cell.lambda_r  # Biot 数
    param_dim.scale.q = param_dim.scale.P_ref / param_dim.scale.L^3
    if param_dim.PCC.σ_max == 0 || param_dim.PCC.G_c == 0
        @warn "[ChooseCell] PCC.σ_max 或 PCC.G_c = 0; scale.σ_czm/δ_czm/G_czm/K_czm 无法锚定，CZM 归一化会产生 Inf/NaN。请补全集流体界面字段后再启用 opt.czm.enabled=true。"
    end
    param_dim.scale.σ_czm = param_dim.PCC.σ_max  # PE-PCC 界面（=PCC）作为归一化锚点
    # δ 锚点：断裂能定义的临界分离 δ_c = 2G_c/σ_max（双线性），使锚定界面 δ_c* ≡ 1。
    # 见 docs/planning-with-files/14_力学模块修改/宏观力学模块无量纲化重设计.md §2。
    # 界面数据缺失时回退到 scale.L（保持非 CZM 参数集的旧行为，Λ = 1）。
    if param_dim.PCC.σ_max > 0 && param_dim.PCC.G_c > 0
        param_dim.scale.δ_czm = 2 * param_dim.PCC.G_c / param_dim.PCC.σ_max
    else
        param_dim.scale.δ_czm = param_dim.scale.L
    end
    param_dim.scale.G_czm = param_dim.scale.σ_czm * param_dim.scale.δ_czm
    param_dim.scale.K_czm = param_dim.scale.σ_czm / param_dim.scale.δ_czm
    return param_dim
end

function NormaliseParam(param_dim::Params)
    """
        This is a function to normalise the parameters
        Input - param_dim::Params (with units) for a cell
        Output - param::Params (normalised)
    """
    # normalise the parameters, while thermal parameters are not covered, need revisit
    param = deepcopy(param_dim)

    # posotove electrode
    param.PE.theta_100 = param_dim.PE.theta_100
    param.PE.theta_0 = param_dim.PE.theta_0
    param.PE.cs0 = param_dim.PE.cs0 / param_dim.PE.cs_max
    param.PE.thickness = param_dim.PE.thickness / param.scale.L 
    param.PE.Ds = (x, T) -> Base.invokelatest(param_dim.PE.Ds, x, T * param.scale.T_ref) / param.scale.Ds_p
    param.PE.eps = param_dim.PE.eps
    param.PE.eps_fi = param_dim.PE.eps_fi
    param.PE.brugg = param_dim.PE.brugg
    param.PE.k = param_dim.PE.k / param.scale.k_p
    param.PE.rs = param_dim.PE.rs / param.scale.r0
    param.PE.sig = T -> Base.invokelatest(param_dim.PE.sig, T * param.scale.T_ref) / param.scale.sig
    param.PE.E = param_dim.PE.E / param_dim.scale.E_p
    param.PE.E_coat  = param_dim.PE.E_coat  / param.scale.E_coat
    param.PE.nu_coat = param_dim.PE.nu_coat
    param.PE.nu = param_dim.PE.nu
    param.PE.alphaT = param_dim.PE.alphaT* param.scale.T_ref
    param.PE.Omega = param_dim.PE.Omega * param_dim.PE.cs_max
    param.PE.U = x-> Base.invokelatest(param_dim.PE.U, x) / param.scale.phi
    param.PE.dUdT = x-> Base.invokelatest(param_dim.PE.dUdT, x) / param.scale.phi * param.scale.T_ref
    if param_dim.PE.dUdx !== nothing
        param.PE.dUdx = x-> Base.invokelatest(param_dim.PE.dUdx, x) / param.scale.phi
    end
    if param_dim.PE.d2UdxdT !== nothing
        param.PE.d2UdxdT = x-> Base.invokelatest(param_dim.PE.d2UdxdT, x) * param.scale.T_ref / param.scale.phi
    end
    param.PE.as = param_dim.PE.as / param.scale.a0
    param.PE.Eac_D = param_dim.PE.Eac_D / param.scale.R / param.scale.T_ref
    param.PE.Eac_k = param_dim.PE.Eac_k / param.scale.R / param.scale.T_ref
    if param_dim.PE.i0 !== nothing
        param.PE.i0 = (ce, sto, T) -> Base.invokelatest(param_dim.PE.i0, ce * param.scale.ce, sto,
            T * param.scale.T_ref) / param.scale.j
    end
    param.PE.lambda = param_dim.PE.lambda / param.scale.lambda
    param.PE.rho = param_dim.PE.rho / param.scale.rho
    param.PE.heat_Q = param_dim.PE.heat_Q * param.scale.rho * param.scale.L^3 * param.scale.T_ref / (param.scale.t0 * param.scale.phi * param.scale.I_typ)

    # negative electrode
    param.NE.theta_100 = param_dim.NE.theta_100
    param.NE.theta_0 = param_dim.NE.theta_0
    param.NE.cs0 = param_dim.NE.cs0 / param_dim.NE.cs_max
    param.NE.thickness = param_dim.NE.thickness / param.scale.L
    param.NE.Ds = (x, T) -> Base.invokelatest(param_dim.NE.Ds, x, T * param.scale.T_ref) / param.scale.Ds_n
    param.NE.eps = param_dim.NE.eps
    param.NE.eps_fi = param_dim.NE.eps_fi
    param.NE.brugg = param_dim.NE.brugg
    param.NE.k = param_dim.NE.k / param.scale.k_n
    param.NE.rs = param_dim.NE.rs / param.scale.r0
    param.NE.sig = T -> Base.invokelatest(param_dim.NE.sig, T * param.scale.T_ref) / param.scale.sig
    param.NE.E = param_dim.NE.E / param_dim.scale.E_n
    param.NE.E_coat  = param_dim.NE.E_coat  / param.scale.E_coat
    param.NE.nu_coat = param_dim.NE.nu_coat
    param.NE.nu = param_dim.NE.nu
    param.NE.alphaT = param_dim.NE.alphaT * param.scale.T_ref
    param.NE.Omega = param_dim.NE.Omega * param_dim.NE.cs_max
    param.NE.U = x-> Base.invokelatest(param_dim.NE.U, x) / param.scale.phi
    param.NE.dUdT = x-> Base.invokelatest(param_dim.NE.dUdT, x) / param.scale.phi * param.scale.T_ref
    if param_dim.NE.dUdx !== nothing
        param.NE.dUdx = x-> Base.invokelatest(param_dim.NE.dUdx, x) / param.scale.phi
    end
    if param_dim.NE.d2UdxdT !== nothing
        param.NE.d2UdxdT = x-> Base.invokelatest(param_dim.NE.d2UdxdT, x) * param.scale.T_ref / param.scale.phi
    end
    param.NE.as = param_dim.NE.as / param.scale.a0
    param.NE.Eac_D = param_dim.NE.Eac_D / param.scale.R / param.scale.T_ref
    param.NE.Eac_k = param_dim.NE.Eac_k / param.scale.R / param.scale.T_ref
    if param_dim.NE.i0 !== nothing
        param.NE.i0 = (ce, sto, T) -> Base.invokelatest(param_dim.NE.i0, ce * param.scale.ce, sto,
            T * param.scale.T_ref) / param.scale.j
    end
    param.NE.lambda = param_dim.NE.lambda / param.scale.lambda
    param.NE.rho = param_dim.NE.rho / param.scale.rho
    param.NE.heat_Q = param_dim.NE.heat_Q * param.scale.rho * param.scale.L^3 * param.scale.T_ref / (param.scale.t0 * param.scale.phi * param.scale.I_typ)

    # separator
    param.SP.thickness = param_dim.SP.thickness / param.scale.L
    param.SP.eps = param_dim.SP.eps
    param.SP.eps_fi = param_dim.SP.eps_fi
    param.SP.brugg = param_dim.SP.brugg
    param.SP.lambda = param_dim.SP.lambda / param.scale.lambda
    param.SP.rho = param_dim.SP.rho / param.scale.rho
    param.SP.heat_Q = param_dim.SP.heat_Q * param.scale.rho * param.scale.L^3 * param.scale.T_ref / (param.scale.t0 * param.scale.phi * param.scale.I_typ)
    # 力学模量归一化（统一到 scale.E_coat，供 moduli_of/CZM bulk 装配直读）
    if param.scale.E_coat > 0
        param.SP.E = param_dim.SP.E / param.scale.E_coat
    else
        param.SP.E = 0.0
    end
    param.SP.nu = param_dim.SP.nu
    param.SP.alphaT = param_dim.SP.alphaT * param.scale.T_ref

    # positive current colloctor
    param.PCC.thickness = param_dim.PCC.thickness / param.scale.L
    param.PCC.sig =  param_dim.PCC.sig / param.scale.sig
    param.PCC.lambda = param_dim.PCC.lambda / param.scale.lambda
    param.PCC.rho = param_dim.PCC.rho / param.scale.rho
    param.PCC.heat_Q = param_dim.PCC.heat_Q * param.scale.rho * param.scale.L^3 * param.scale.T_ref / (param.scale.t0 * param.scale.phi * param.scale.I_typ)
    if param.scale.E_coat > 0
        param.PCC.E = param_dim.PCC.E / param.scale.E_coat
    else
        param.PCC.E = 0.0
    end
    param.PCC.nu = param_dim.PCC.nu
    param.PCC.alphaT = param_dim.PCC.alphaT * param.scale.T_ref
    param.PCC.sigma_y = param_dim.PCC.sigma_y / param.scale.σ_czm
    param.PCC.H = param_dim.PCC.H / param.scale.σ_czm
    # negative current colloctor
    param.NCC.thickness = param_dim.NCC.thickness / param.scale.L
    param.NCC.sig = param_dim.NCC.sig / param.scale.sig
    param.NCC.lambda = param_dim.NCC.lambda / param.scale.lambda
    param.NCC.rho = param_dim.NCC.rho / param.scale.rho
    param.NCC.heat_Q = param_dim.NCC.heat_Q * param.scale.rho * param.scale.L^3 * param.scale.T_ref / (param.scale.t0 * param.scale.phi * param.scale.I_typ)
    if param.scale.E_coat > 0
        param.NCC.E = param_dim.NCC.E / param.scale.E_coat
    else
        param.NCC.E = 0.0
    end
    param.NCC.nu = param_dim.NCC.nu
    param.NCC.alphaT = param_dim.NCC.alphaT * param.scale.T_ref
    param.NCC.sigma_y = param_dim.NCC.sigma_y / param.scale.σ_czm
    param.NCC.H = param_dim.NCC.H / param.scale.σ_czm

    # electrolyte (wrap with invokelatest to avoid world-age issues for closures from parameters)
    param.EL.De = (x, y=1)-> Base.invokelatest(param_dim.EL.De, x * param.scale.ce, y * param.scale.T_ref) / param.scale.De
    param.EL.kappa = (x, y=1)-> Base.invokelatest(param_dim.EL.kappa, x * param.scale.ce, y * param.scale.T_ref) / param.scale.kappa
    param.EL.dlnf_dlnc = (x, T) -> Base.invokelatest(param_dim.EL.dlnf_dlnc, x * param.scale.ce, T * param.scale.T_ref)
    if !(param_dim.EL.tplus isa Returns)
        param.EL.tplus = (x, T) -> Base.invokelatest(param_dim.EL.tplus, x * param.scale.ce, T * param.scale.T_ref)
    end
    param.EL.ce0 = param_dim.EL.ce0 / param.scale.ce
    param.EL.Eac_D = param_dim.EL.Eac_D / param.scale.R / param.scale.T_ref

    # cell
    param.cell.cooling_surface = param_dim.cell.cooling_surface / param_dim.cell.area
    param.cell.h = param_dim.cell.h * param_dim.cell.area * param.scale.T_ref / param.scale.phi / param.scale.I_typ
    param.cell.mass = param_dim.cell.mass / param_dim.cell.mass
    param.cell.rho = param_dim.cell.rho / param.scale.rho
    param.cell.heat_Q = param_dim.cell.heat_Q * param_dim.cell.mass * param.scale.T_ref / param.scale.t0 / param.scale.phi / param.scale.I_typ
    param.cell.T_amb = param_dim.cell.T_amb / param.scale.T_ref 
    param.cell.T0 = param_dim.cell.T0 / param.scale.T_ref 
    param.cell.area = param_dim.cell.area / param_dim.cell.area
    param.cell.volume = param_dim.cell.volume / param_dim.scale.L^3
    param.cell.layer = param_dim.cell.layer / param.scale.L
    param.cell.lambda_r = param_dim.cell.lambda_r / param.scale.lambda
    param.cell.lambda_t = param_dim.cell.lambda_t / param.scale.lambda
    param.cell.Rin = param_dim.cell.Rin / param.scale.L
    param.cell.winding_T_ne = param_dim.cell.winding_T_ne / param.scale.σ_czm
    param.cell.winding_T_pe = param_dim.cell.winding_T_pe / param.scale.σ_czm
    param.cell.Rout = param_dim.cell.Rout / param.scale.L
    param.cell.width = param_dim.cell.width / param.scale.L

    #tab
    param.tab.length = param_dim.tab.length / param.scale.L
    param.tab.width = param_dim.tab.width / param.scale.L
    param.tab.area = param_dim.tab.area / param.scale.L^2
    param.tab.h = param_dim.tab.h * param_dim.scale.L / param_dim.cell.lambda_r
    # 极耳电阻产热（任务 50）：电阻尺度 R_scale = phi/I_typ ⟹ sig* = σ·L·phi/I_typ
    param.tab.sig_pos = param_dim.tab.sig_pos * param_dim.scale.L * param_dim.scale.phi / param_dim.scale.I_typ
    param.tab.sig_neg = param_dim.tab.sig_neg * param_dim.scale.L * param_dim.scale.phi / param_dim.scale.I_typ
    param.tab.thickness = param_dim.tab.thickness / param.scale.L
    # I*²R* 为 P/P_ref；二维截面载荷除以无量纲高度 H/L。
    param.tab.power_scale = param_dim.scale.L / param_dim.cell.width
    
    # CZM 界面字段归一化（PE-PCC 界面 = PCC，NE-NCC 界面 = NCC；2026-08-30 重构）
    # PCC（PE-PCC 界面）
    param.PCC.σ_max = param_dim.PCC.σ_max / param_dim.scale.σ_czm
    param.PCC.τ_max = param_dim.PCC.τ_max / param_dim.scale.σ_czm
    param.PCC.K_n = param_dim.PCC.K_n / param_dim.scale.K_czm
    param.PCC.K_t = param_dim.PCC.K_t / param_dim.scale.K_czm
    param.PCC.δ_0 = param_dim.PCC.δ_0 / param_dim.scale.δ_czm
    param.PCC.δ_c = param_dim.PCC.δ_c / param_dim.scale.δ_czm
    param.PCC.δ_0_t = param_dim.PCC.δ_0_t / param_dim.scale.δ_czm
    param.PCC.δ_c_t = param_dim.PCC.δ_c_t / param_dim.scale.δ_czm
    param.PCC.G_c = param_dim.PCC.G_c / param_dim.scale.G_czm
    param.PCC.G_c_t = param_dim.PCC.G_c_t / param_dim.scale.G_czm
    param.PCC.eta = param_dim.PCC.eta
    # 以 j_ref=I_typ/A_cell 作单位转换；参考面积不指定真实接触面积或粗化 R_ref。
    if param_dim.PCC.rho_contact !== nothing
        param.PCC.rho_contact = param_dim.PCC.rho_contact / (param_dim.scale.R_cell * param_dim.cell.area)
    end
    param.PCC.h_c0 = param_dim.PCC.h_c0 * param_dim.scale.L / param_dim.scale.lambda
    param.PCC.k_air = param_dim.PCC.k_air / param_dim.scale.lambda
    param.PCC.lambda_m = param_dim.PCC.lambda_m / param_dim.scale.L
    param.PCC.beta = param_dim.PCC.beta
    param.PCC.threshold = param_dim.PCC.threshold / param_dim.scale.L
    # NCC（NE-NCC 界面）
    param.NCC.σ_max = param_dim.NCC.σ_max / param_dim.scale.σ_czm
    param.NCC.τ_max = param_dim.NCC.τ_max / param_dim.scale.σ_czm
    param.NCC.K_n = param_dim.NCC.K_n / param_dim.scale.K_czm
    param.NCC.K_t = param_dim.NCC.K_t / param_dim.scale.K_czm
    param.NCC.δ_0 = param_dim.NCC.δ_0 / param_dim.scale.δ_czm
    param.NCC.δ_c = param_dim.NCC.δ_c / param_dim.scale.δ_czm
    param.NCC.δ_0_t = param_dim.NCC.δ_0_t / param_dim.scale.δ_czm
    param.NCC.δ_c_t = param_dim.NCC.δ_c_t / param_dim.scale.δ_czm
    param.NCC.G_c = param_dim.NCC.G_c / param_dim.scale.G_czm
    param.NCC.G_c_t = param_dim.NCC.G_c_t / param_dim.scale.G_czm
    param.NCC.eta = param_dim.NCC.eta
    if param_dim.NCC.rho_contact !== nothing
        param.NCC.rho_contact = param_dim.NCC.rho_contact / (param_dim.scale.R_cell * param_dim.cell.area)
    end
    param.NCC.h_c0 = param_dim.NCC.h_c0 * param_dim.scale.L / param_dim.scale.lambda
    param.NCC.k_air = param_dim.NCC.k_air / param_dim.scale.lambda
    param.NCC.lambda_m = param_dim.NCC.lambda_m / param_dim.scale.L
    param.NCC.beta = param_dim.NCC.beta
    param.NCC.threshold = param_dim.NCC.threshold / param_dim.scale.L

    # K_0 下界判据（重设计 v2 §6）：δ_0* ≤ 0.1（即 K_0* ≥ 10），否则损伤起始点
    # 贴近临界分离，本构在归一化空间不可分辨。
    if param.PCC.δ_0 > 0.1 || param.NCC.δ_0 > 0.1
        @warn "CZM 初始刚度过软：δ_0* > 0.1（PE-PCC=$(round(param.PCC.δ_0; sigdigits=3)), NE-NCC=$(round(param.NCC.δ_0; sigdigits=3))）。建议 K_0 ≥ 10·σ_max/δ_c。" maxlog=1
    end

    return param
end

"""
compute_cs0_from_soc(param_dim, soc::Float64) -> (cs0_NE, cs0_PE)

根据目标SOC计算正负极的初始锂浓度。

# 参数
- `param_dim`: 包含电极参数的维度参数结构体
- `soc::Float64`: 目标SOC (0~1)

# 返回
- `cs0_NE::Float64`: 负极初始锂浓度 (mol/m³)
- `cs0_PE::Float64`: 正极初始锂浓度 (mol/m³)

# 计算公式
负极：θ_n = θ_0_n + SOC × (θ_100_n - θ_0_n)
      cs_n = θ_n × cs_max_n

正极：θ_p = θ_0_p - SOC × (θ_0_p - θ_100_p)
      cs_p = θ_p × cs_max_p

# 示例
```julia
param_dim = JuBat.ChooseCell("Jellyroll")
cs0_NE, cs0_PE = compute_cs0_from_soc(param_dim, 0.8)  # 80% SOC
param_dim.NE.cs0 = cs0_NE
param_dim.PE.cs0 = cs0_PE
```
"""
function compute_cs0_from_soc(param_dim, soc::Float64)
    # 验证SOC范围
    if soc < 0.0 || soc > 1.0
        error("SOC must be in [0, 1], got $soc")
    end

    # 负极：SOC↑ → θ_n↑ → cs_n↑
    # θ_n = θ_0_n + SOC × (θ_100_n - θ_0_n)
    theta_n = param_dim.NE.theta_0 + soc * (param_dim.NE.theta_100 - param_dim.NE.theta_0)
    cs0_NE = theta_n * param_dim.NE.cs_max

    # 正极：SOC↑ → θ_p↓ → cs_p↓（锂从正极脱出）
    # θ_p = θ_0_p - SOC × (θ_0_p - θ_100_p)
    theta_p = param_dim.PE.theta_0 - soc * (param_dim.PE.theta_0 - param_dim.PE.theta_100)
    cs0_PE = theta_p * param_dim.PE.cs_max

    return cs0_NE, cs0_PE
end

