"""
    Experiment(steps)

Create a charge protocol from one constant-current step, one
constant-voltage step, or a pair of both. Assign it to opt.charge_protocol.

    Experiment(["Charge at 5 A until 4.2 V"])
    Experiment(["Hold at 4.2 V until 10 mA"])
    Experiment([("Charge at 5 A until 4.2 V", "Hold at 4.2 V until 10 mA")])
"""
function Experiment(steps::AbstractVector)
    step = only(steps)
    if step isa AbstractString
        step = strip(step)
        if startswith(step, "Charge")
            current, voltage_V = ParseCCStep(step)
            return ChargeProtocol(current, voltage_V, nothing)
        elseif startswith(step, "Hold")
            voltage_V, cutoff = ParseCVStep(step)
            return ChargeProtocol(nothing, voltage_V, cutoff)
        end
    elseif step isa Tuple{AbstractString,AbstractString}
        current, cc_voltage_V = ParseCCStep(step[1])
        voltage_V, cutoff = ParseCVStep(step[2])
        cc_voltage_V == voltage_V ||
            throw(ArgumentError("CC cutoff voltage and CV hold voltage must match"))
        return ChargeProtocol(current, voltage_V, cutoff)
    end
    throw(ArgumentError("Experiment expects a Charge string, a Hold string, or a (Charge, Hold) tuple"))
end

function ParseCCStep(step::AbstractString)
    matched = match(r"\ACharge\s+at\s+(.+?)\s+until\s+(\S+)\s*V\z", strip(step))
    if matched === nothing
        throw(ArgumentError("expected a charge step like \"Charge at 5 A until 4.2 V\", got: $step"))
    end
    current_text, voltage_text = matched.captures
    return ParseChargeCurrent(current_text), ParseChargeValue(voltage_text, "CC cutoff voltage")
end

function ParseCVStep(step::AbstractString)
    matched = match(r"\AHold\s+at\s+(\S+)\s*V\s+until\s+(.+)\z", strip(step))
    if matched === nothing
        throw(ArgumentError("expected a hold step like \"Hold at 4.2 V until 10 mA\", got: $step"))
    end
    voltage_text, cutoff_text = matched.captures
    return ParseChargeValue(voltage_text, "CV hold voltage"), ParseChargeCurrent(cutoff_text)
end

function ParseChargeCurrent(text::AbstractString)
    current_text = strip(text)
    fraction = match(r"\AC\s*/\s*(\S+)\z", current_text)
    if fraction !== nothing
        divisor = ParseChargeValue(only(fraction.captures), "C-rate divisor")
        return ChargeCurrent(1 / divisor, true)
    end

    current_match = match(r"\A(\S+?)\s*(mA|A|C)\z", current_text)
    if current_match === nothing
        throw(ArgumentError("expected a positive charge current in A, mA, or C (for example C/50), got: $text"))
    end
    magnitude_text, unit = current_match.captures
    magnitude = ParseChargeValue(magnitude_text, "charge current")
    if unit == "mA"
        magnitude /= 1000
    end
    return ChargeCurrent(magnitude, unit == "C")
end

function ParseChargeValue(text::AbstractString, name::AbstractString)
    value = tryparse(Float64, text)
    if value === nothing || !isfinite(value) || value <= 0
        throw(ArgumentError("$name must be positive and finite, got: $text"))
    end
    return value
end

function has_charge_control(opt::Option)
    return opt.charge_protocol !== nothing || opt.cutoff_voltage_V !== nothing ||
        opt.Voltage !== nothing || opt.cutoff_current_A !== nothing
end

function SetChargeProtocol(case::Case, t_start_s::Float64; cycling::Bool=false)
    opt = case.opt
    has_charge_control(opt) || return nothing
    CheckChargeModel(opt)
    (; charge_protocol, Voltage, cutoff_current_A, cutoff_voltage_V) = opt
    standalone_cv = Voltage !== nothing || cutoff_current_A !== nothing

    cell = case.param_dim.cell
    input_at = nothing
    input_value = nothing
    if charge_protocol !== nothing
        !standalone_cv && cutoff_voltage_V === nothing ||
            throw(ArgumentError("opt.charge_protocol cannot be combined with opt.Voltage, opt.cutoff_current_A or opt.cutoff_voltage_V"))
        (; cc_current, voltage_V, cutoff_current) = charge_protocol
        cc_current !== nothing || cutoff_current !== nothing ||
            throw(ArgumentError("charge protocol requires a CC current or a CV cutoff current"))
        cc_current_A = cc_current === nothing ? nothing : ChargeAmperes(cc_current, cell.I1C)
        cutoff_current_A = cutoff_current === nothing ? nothing : ChargeAmperes(cutoff_current, cell.I1C)
        if cc_current_A !== nothing && cutoff_current_A !== nothing && cutoff_current_A >= cc_current_A
            throw(ArgumentError("CV cutoff current must be smaller than CC charge current"))
        end
    elseif cutoff_voltage_V !== nothing
        !standalone_cv ||
            throw(ArgumentError("opt.cutoff_voltage_V cannot be combined with opt.Voltage or opt.cutoff_current_A"))
        input_at = opt.Current
        current = input_at(t_start_s)
        current isa Real || throw(ArgumentError("opt.Current must return a current in A"))
        input_value = Float64(current)
        cc_current_A = cycling ? input_value : -input_value
        isfinite(cc_current_A) && cc_current_A > 0 ||
            throw(ArgumentError("standalone CC requires finite opt.Current, positive for cycling and negative for a single charge"))
        voltage_V = cutoff_voltage_V
    else
        Voltage !== nothing && cutoff_current_A !== nothing ||
            throw(ArgumentError("standalone CV requires both opt.Voltage and opt.cutoff_current_A"))
        isfinite(cutoff_current_A) && cutoff_current_A > 0 ||
            throw(ArgumentError("opt.cutoff_current_A must be positive and finite"))
        input_at = Voltage
        target = input_at(t_start_s)
        target isa Real || throw(ArgumentError("opt.Voltage must return a voltage in V"))
        input_value = Float64(target)
        voltage_V = input_value
        cc_current_A = nothing
    end

    if !isfinite(voltage_V) || voltage_V <= 0 || !(cell.v_l <= voltage_V <= cell.v_h)
        throw(ArgumentError("charge voltage must be positive, finite and within the cell window [$(cell.v_l), $(cell.v_h)] V, got: $voltage_V V"))
    end
    return (; cc_current_A, voltage_V, cutoff_current_A, input_at, input_value)
end

function CheckChargeModel(opt::Option)
    opt.model in ("SPM", "SPMe", "P2D") ||
        throw(ArgumentError("charge control requires SPM, SPMe or P2D"))
    if opt.per_element_spme
        opt.model == "SPMe" && opt.thermalmodel == "distributed2D" ||
            throw(ArgumentError("per-element charge control requires SPMe and distributed2D thermal"))
    else
        opt.thermalmodel in ("none", "lumped") ||
            throw(ArgumentError("single-model charge control requires no thermal evolution or lumped thermal"))
    end
    return nothing
end

function ChargeAmperes(current::ChargeCurrent, nominal_current_A::Float64)
    if current.is_c_rate
        if !isfinite(nominal_current_A) || nominal_current_A <= 0
            throw(ArgumentError("C-rate charge current requires a positive finite cell.I1C"))
        end
        current_A = current.value * nominal_current_A
    else
        current_A = current.value
    end
    if !isfinite(current_A) || current_A <= 0
        throw(ArgumentError("charge protocol current must convert to positive finite amperes"))
    end
    return current_A
end

@with_kw mutable struct ChargeState
    stage::Symbol
    start_time_s::Float64
    left_operator_A::Float64     # 下一步左端装配用于计量的电流
    accepted_current_A::Float64  # 已接受状态回算的端点电流，用于定位尾流
    switch_time_s::Union{Nothing,Float64} = nothing
    voltage_bracket::Union{Nothing,NamedTuple} = nothing
    current_bracket::Union{Nothing,NamedTuple} = nothing
    cc_Ah::Float64 = 0.0
    cv_Ah::Float64 = 0.0
end

function GetCellCurrent(case::Case, variables::AbstractDict)
    # 装配以 C 倍率保存整芯电流，返回值为安培。
    return variables["cell current"] * case.param_dim.cell.I1C
end

function CVStartAtCutoff(current_A::Float64, cutoff_current_A::Float64)
    if current_A <= 0
        return -current_A <= cutoff_current_A
    end
    throw(DomainError(current_A, "holding the charging voltage would require discharge"))
end

const CHARGE_VOLTAGE_TOL_V = 1e-5

function ChargeEvent(charge::NamedTuple, state::ChargeState, previous::NamedTuple,
        endpoint::NamedTuple, step_s::Float64, connectivity_changed::Bool)
    tol_t = 0.01  # s
    if state.stage === :cc && endpoint.voltage_V >= charge.voltage_V
        overshoot_V = endpoint.voltage_V - charge.voltage_V
        if step_s <= tol_t && (overshoot_V <= CHARGE_VOLTAGE_TOL_V || connectivity_changed)
            bracket = (before_s=previous.time_s, before_V=previous.voltage_V,
                after_s=endpoint.time_s, after_V=endpoint.voltage_V)
            event = charge.cutoff_current_A === nothing ? :voltage_cutoff : :switch
            return event, connectivity_changed ? (; bracket..., reason=:electronic_connectivity_change) : bracket
        end
    elseif state.stage === :cv && -endpoint.current_A <= charge.cutoff_current_A
        tol_I = min(1e-5, 1e-3 * charge.cutoff_current_A)  # A
        overshoot_A = charge.cutoff_current_A + endpoint.current_A
        if step_s <= tol_t && (overshoot_A <= tol_I || connectivity_changed)
            bracket = (before_s=previous.time_s, before_A=state.accepted_current_A,
                after_s=endpoint.time_s, after_A=endpoint.current_A)
            return :cutoff, connectivity_changed ? (; bracket..., reason=:electronic_connectivity_change) : bracket
        end
    else
        return :none, nothing
    end
    return :retry, nothing
end

function ChargeIncrementAh(state::ChargeState, right_operator_A::Float64, theta::Real, step_s::Float64)
    # 电量用推进该区间的左右装配电流，由 A·s 换算为 Ah。
    increment_Ah = -((1 - theta) * state.left_operator_A + theta * right_operator_A) * step_s / 3600.0
    if !isfinite(increment_Ah) || increment_Ah < 0
        error("invalid accepted charge increment")
    end
    return increment_Ah
end

function UpdateCharge!(state::ChargeState, event::Symbol, bracket::Union{Nothing,NamedTuple},
        step_Ah::Float64, right_operator_A::Float64, endpoint_current_A::Float64)
    if state.stage === :cc
        state.cc_Ah += step_Ah
    else
        state.cv_Ah += step_Ah
    end

    next_left_A = right_operator_A
    if event === :switch
        state.stage = :cv
        state.switch_time_s = bracket.after_s
        state.voltage_bracket = bracket
        next_left_A = endpoint_current_A
    elseif event === :voltage_cutoff
        state.voltage_bracket = bracket
    elseif event === :cutoff
        state.current_bracket = bracket
    end
    state.left_operator_A = next_left_A
    state.accepted_current_A = endpoint_current_A
    return nothing
end

function ChargeSummary(state::ChargeState, end_time_s::Float64)
    cc_duration_s = if state.stage === :cc
        end_time_s - state.start_time_s
    elseif state.switch_time_s !== nothing
        state.switch_time_s - state.start_time_s
    else
        0.0
    end
    cv_duration_s = state.stage === :cv ? end_time_s - state.start_time_s - cc_duration_s : 0.0
    return (; stage=state.stage, switch_time_s=state.switch_time_s,
        cc_duration_s, cv_duration_s, cc_Ah=state.cc_Ah, cv_Ah=state.cv_Ah,
        total_Ah=state.cc_Ah + state.cv_Ah,
        voltage_bracket=state.voltage_bracket, current_bracket=state.current_bracket)
end
