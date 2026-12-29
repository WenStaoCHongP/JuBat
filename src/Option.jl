using Parameters
"""
    CycleOption - 充放电循环参数
"""
@with_kw mutable struct CycleOption
    n_cycles::Int64 = 50                    # 循环次数
    half_cycle::Bool = false                # n_cycles=1，放电与静置1均为正时长
    charge_first::Bool = false
    save_detailed::Bool = false
    verbose::Bool = true
    # 各阶段时长 (s)
    t_charge::Float64 = 3600.0              # 充电时长
    t_rest1::Float64 = 600.0                # 第一个带载相位后静置
    t_discharge::Float64 = 3600.0           # 放电时长
    t_rest2::Float64 = 600.0                # 第二个带载相位后静置
    # 时间步长
    dt_cycle::Vector{Float64} = [1.0, 10.0] # [dt_min, dt_max]
end

"""
    PhaseType - 循环阶段类型枚举
"""
@enum PhaseType begin
    PHASE_CHARGE = 1      # 充电：I < 0
    PHASE_REST = 2        # 静置：I = 0
    PHASE_DISCHARGE = 3   # 放电：I > 0
end
@with_kw mutable struct CzmOptions
    enabled::Bool = false                # 是否启用CZM损伤模型
    contact_resistance_enabled::Bool = false # 不可逆损伤控制的电子接触电阻反馈
    model::String = "model1"             # "model1" or "mix"
    soh_threshold::Float64 = 0.8         # SOH终止阈值，SOH≤此值时终止循环
    fix_inner::Bool = false              # 固定/释放完整物理内圈（含a）
    outer_bc::Symbol = :fixed_xy         # :fixed_xy | :radial_slide（参考径向固定、切向自由）
    start_bc::Symbol = :none             # :none | :fixed | :fixed_except_a；仅决定起点端面贡献
    end_bc::Symbol = :fixed              # :none | :fixed | :fixed_except_b；仅决定终点端面贡献
    plane_assumption::Symbol = :plane_stress # 二维果冻卷实体（含 bonded）：:plane_stress | :plane_strain
    iter_method::String = "basic"        # "basic" | "gp_basic" | "gp_ptc" (frictional) | "load_substep" | "arc_length"
    max_iter::Int64 = 100                # CZM 牛顿迭代最大步数
    tol::Float64 = 1e-4                  # CZM 收敛容差
    load_steps::Int64 = 2                # 初始载荷子步数（load_substep / arc_length）
    arc_length_alpha::Float64 = 1.0      # 球面弧长（几何非线性或 J2）的载荷权重
    arc_force_form::Symbol = :total      # 线弹性柱面弧长：:total | :incremental
    wall_time_limit_seconds::Float64 = 0.0 # 线弹性柱面弧长单个机械步耗时上限；0=关闭
    snapshot_path::String = ""            # 求解失败时保存机械步输入；空字符串=关闭
    viscous_enabled::Bool = false        # 粘性正则化开关
    viscous_tau::Float64 = 0.0           # 物理松弛时间 [s]，推荐 10~100 s
    geo_nonlinear::Bool = false          # 完全 Green-Lagrange TL 残差 + 标准初应力 K_G（Batch 2）
    winding_prestress::Bool = false      # 卷绕预应力初始应力场 σ₀(r)，缺参即 error（Batch 2'）
    j2_plasticity::Bool = false          # PCC/NCC 一致 J2 返回映射，支持小应变与 Green–Lagrange 应变；须设置 sigma_y
    # continuous_feedback::Bool = false # 未实现的连续电热反馈/界面热阻，暂不提供此选项
    separator_interface::Symbol = :merged # :merged | :frictional
    friction_mu::Union{Nothing,Float64} = nothing # :frictional 必须显式设置 Coulomb 系数
end

is_czm_arc_length(method) = method in ("arc_length", "arclength", "arc-length")

function validate_czm_arc_force_form(options::CzmOptions; active::Bool=true, prestress=nothing)
    form = options.arc_force_form
    form in (:total, :incremental) || throw(ArgumentError(
        "arc_force_form must be :total or :incremental, got $form"))
    if form === :incremental && !(active && is_czm_arc_length(lowercase(options.iter_method)) &&
            !options.geo_nonlinear && !options.j2_plasticity && !options.winding_prestress &&
            prestress === nothing && options.separator_interface === :merged)
        throw(ArgumentError(
            "arc_force_form=:incremental requires active linear-elastic cylindrical arc_length with merged separator interfaces and no prestress"))
    end
    return nothing
end

struct ChargeCurrent
    value::Float64
    is_c_rate::Bool  # true 时 value 为 C 倍率，否则为 A
end

struct ChargeProtocol
    cc_current::Union{Nothing,ChargeCurrent}
    voltage_V::Float64
    cutoff_current::Union{Nothing,ChargeCurrent}
end

@with_kw mutable struct Option
#   option for a lithium-ion battery model
    Np::Int64 = 10
    Ns::Int64 = 10
    Nn::Int64 = 10
    Nrp::Int64 = 10
    Nrn::Int64 = 10
    model::String  = "SPM"
    time::Array{Float64} = [0 3600]
    meshType::String  = "L2"
    gsorder::Int64 = 4
    dimension::Int64 = 1
    #opt.load = {"constant discharge 1C for 1h"}
    Current::Function = x-> 0
    Voltage::Union{Nothing,Function} = nothing  # 独立恒压目标，输入秒、返回 V
    cutoff_current_A::Union{Nothing,Float64} = nothing
    cutoff_voltage_V::Union{Nothing,Float64} = nothing  # 独立恒流的充电截止目标
    charge_protocol::Union{Nothing,ChargeProtocol} = nothing
    coupleMethod:: String  = "fully coupled"
    coupleOrder::Int64 = 0
    y0::Array{Float64} = []
    dt::Array{Float64} = [1, 100]
    dtType::String  = "constant" # auto or manual
    dtThreshold::Float64 = 0.01
    solveType::String  = "Crank-Nicolson" # forward, backward or Crank-Nicolson
    outputType::String  = "auto" # auto or manual
    output_dir::String = ""       # required by Solve for mechanics and selected CSVs
    output_fields::Union{Nothing,Tuple{Vararg{Symbol}}} = nothing
    output_cycles::Union{Nothing,Vector{Int}} = nothing
    output_snapshots::Union{Nothing,AbstractVector{<:NamedTuple}} = nothing
    jacobi::String = "constant" # constant or update
    thermalmodel::String  = "none" # none, lumped, distributed2D
    mechanicalmodel::String = "none" #none or full
    cite::Vector{String} = String[]
    # Thermal module
    thermal_enabled::Bool = false      # whether thermal module is active
    mix::Bool = false                  # particle mixing heat (Gibbs form); distinct from czm.model
    thermal_dim::String = "1D"        # "1D" or "2D" for distributed models
    thermalmeshType::String = "L2"    # 1D: L2/L3; 2D: Q4 (default)
    cool_method::String = "tab"      # "none", "tab" or "surface"
    collector_seeded::Bool = false     # use collector-seeded band mesh semantics (layer_weights)
    foil_collection_enabled::Bool = false # include (s,z) collector foil Joule heat
    foil_collection_nz::Int = 8         # axial intervals across the foil height
    foil_collection_negative_return::Symbol = :tab # :tab or :equipotential (local return with no negative weld)
    per_element_spme::Bool = false     # allow passing per-element I_app and T to SPMe
    czm::CzmOptions = CzmOptions()     # CZM (Cohesive Zone Model) 模块选项（嵌套收敛，2026-08-30 重构）
    cycle::Union{Nothing,CycleOption} = nothing
    debug_coupling::Bool = false       # enable coupling diagnostic checks and detailed logs
    debug_log_path::String = "output/debug.log"  # debug log file path
end
