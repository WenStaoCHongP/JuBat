function ModelInitialisation(case::Case)
    case.opt.per_element_spme && return ModelInitialisation_MultiSPMe(case)
    case.opt.model == "SPMe" && case.opt.thermalmodel == "distributed2D" &&
        throw(ArgumentError("single SPMe with distributed2D is unsupported; set per_element_spme=true and use ModelInitialisation_MultiSPMe"))
    if isempty(case.opt.y0)
        if case.opt.model == "SPM"
            Nrn = case.mesh["negative particle"].nlen
            cs_n_init = fill(case.param.NE.cs0, Nrn, 1)
            Nrp = case.mesh["positive particle"].nlen
            cs_p_init = fill(case.param.PE.cs0, Nrp, 1)
            y0 = [cs_n_init;  cs_p_init]
        elseif case.opt.model == "SPMe"
            Nrn = case.mesh["negative particle"].nlen
            cs_n_init = fill(case.param.NE.cs0, Nrn, 1)
            Nrp = case.mesh["positive particle"].nlen
            cs_p_init = fill(case.param.PE.cs0, Nrp, 1)
            Ne = case.mesh["electrolyte"].nlen
            ce0 = fill(case.param.EL.ce0, Ne, 1)
            y0 = [cs_n_init;  cs_p_init; ce0]
        elseif case.opt.model == "P2D"
            Nrn = case.mesh["negative particle"].nlen
            Nrp = case.mesh["positive particle"].nlen
            Ne = case.mesh["electrolyte"].nlen
            Nn = case.mesh["negative electrode"].nlen
            Np = case.mesh["positive electrode"].nlen
            cs_n_init = fill(case.param.NE.cs0, Nrn, 1)
            cs_p_init = fill(case.param.PE.cs0, Nrp, 1)
            ce0 = fill(case.param.EL.ce0, Ne, 1)
            phie0 = fill(-1.0 * case.param.NE.U(case.param.NE.cs0), Ne, 1)
            phis_p = fill(1.0 * case.param.PE.U(case.param.PE.cs0), Nn, 1) .+ phie0[1] # guessed values are not used
            phis_n = zeros(Float64, Np, 1)
            y0 = [cs_n_init;  cs_p_init; ce0]
        else
            error( "Error: $(case.opt.model) model has not been implemented!\n ")
        end
        if case.opt.thermalmodel == "lumped"
            y0 =[y0; case.param.cell.T0]
        elseif case.opt.thermalmodel == "distributed2D"
            # 将二维分布式热的节点温度自由度追加到主状态向量
            nT = case.mesh["thermal2D"].nlen
            T0_nodes = fill(case.param.cell.T0, nT)
            y0 = [y0; T0_nodes]
        end
        if case.opt.model == "P2D"
            y0 =[y0; phis_n; phis_p; phie0]
        end
    else
        y0 = case.opt.y0 
    end
    return vec(y0)
end
"""
        ModelInitialisation_MultiSPMe(case::Case; initial_soc_distribution=nothing)

为多SPMe并行架构初始化扩展状态向量。
"""
function ModelInitialisation_MultiSPMe(case::Case; initial_soc_distribution::Union{Nothing, Vector{Float64}}=nothing)
    # 1) 获取单元数和网格信息
    ne = size(case.mesh["thermal2D"].element, 1)
    nT = case.mesh["thermal2D"].nlen
    
    # 3) 创建单个单元的电化学初始状态（标准SPMe初始化，不含热场）
    Nrn = case.mesh["negative particle"].nlen
    Nrp = case.mesh["positive particle"].nlen
    Nel = case.mesh["electrolyte"].nlen
    y0_single_chem = if isempty(case.opt.y0)
        vec([
            fill(case.param.NE.cs0, Nrn, 1);
            fill(case.param.PE.cs0, Nrp, 1);
            fill(case.param.EL.ce0, Nel, 1)
        ])
    else
        vec(case.opt.y0)
    end

    n_chem = length(y0_single_chem)
    if initial_soc_distribution !== nothing
        length(initial_soc_distribution) == ne ||
            throw(DimensionMismatch("initial SOC distribution requires one value per thermal element"))
        all(soc -> isfinite(soc) && 0.0 <= soc <= 1.0, initial_soc_distribution) ||
            throw(ArgumentError("initial SOC distribution requires finite fractions in [0, 1]"))
        soc_parameters_n = electrode_soc_parameters(case.param.NE, :negative)
        soc_parameters_p = electrode_soc_parameters(case.param.PE, :positive)
    end

    # 4) 为每个单元创建独立的电化学初始状态
    y0 = Vector{Float64}(undef, ne * n_chem + nT)
    
    for e in 1:ne
        offset = (e - 1) * n_chem
        
        if initial_soc_distribution === nothing
            # 均匀初始化：简单复制
            y0[(offset + 1):(offset + n_chem)] .= y0_single_chem
        else
            soc_e = initial_soc_distribution[e]
            # The particle DOFs store dimensionless stoichiometry, uniform in radius at initialization.
            theta_n_init = electrode_stoichiometry(soc_e, soc_parameters_n...)
            theta_p_init = electrode_stoichiometry(soc_e, soc_parameters_p...)
            y0[(offset + 1):(offset + Nrn)] .= theta_n_init
            y0[(offset + Nrn + 1):(offset + Nrn + Nrp)] .= theta_p_init
            
            # 电解液浓度（假设均匀）
            y0[(offset + Nrn + Nrp + 1):(offset + Nrn + Nrp + Nel)] .= case.param.EL.ce0
        end
    end
    
    # 5) 添加热场初始温度
    y0[(ne * n_chem + 1):end] .= case.param.cell.T0

    return y0
end

"""
    extract_element_state(y, e, case)

从多SPMe全局状态向量中提取单个单元的电化学状态。
"""
function extract_element_state(y::AbstractVector, e::Int, case::Case)
    n_chem = case.index["SPMe chemical block length"]
    offset = (e - 1) * n_chem
    return y[(offset + 1):(offset + n_chem)]
end

"""
    get_thermal_dofs(y, case)

从多SPMe全局状态向量中提取热场节点温度。
"""
function get_thermal_dofs(y::AbstractVector, case::Case)
    return y[case.index["thermal2D temperature"]]
end

"""
    update_state(y, case; element_index, element_state, thermal_nodes)

更新多SPMe全局状态向量（返回新向量）。
"""
function update_state(y::AbstractVector, case::Case;element_index::Union{Nothing,Int}=nothing,element_state::Union{Nothing,Vector{Float64}}=nothing,thermal_nodes::Union{Nothing,Vector{Float64}}=nothing)
    ne = size(case.mesh["thermal2D"].element, 1)
    nT = case.mesh["thermal2D"].nlen
    n_chem = case.index["SPMe chemical block length"]
    y_new = copy(y)
    if element_index !== nothing
        @assert 1 <= element_index <= ne "element_index $element_index out of range [1, $(ne)]"
        @assert length(element_state) == n_chem "element_state length $(length(element_state)) != n_chem $(n_chem)"
        offset = (element_index - 1) * n_chem
        y_new[(offset + 1):(offset + n_chem)] .= element_state
    end
    if thermal_nodes !== nothing
        @assert length(thermal_nodes) == nT "thermal_nodes length $(length(thermal_nodes)) != nT $(nT)"
        y_new[case.index["thermal2D temperature"]] .= thermal_nodes
    end
    return y_new
end
