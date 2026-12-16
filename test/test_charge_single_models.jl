using Test, LinearAlgebra, SparseArrays
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))

function single_charge_case(model, thermal, mechanics; nn=3, np=6, dt=0.05, duration=4.0, mesh_type="L2", gsorder=2)
    param = JuBat.ChooseCell("Jellyroll")
    param.NE.cs0, param.PE.cs0, param.EL.ce0 = 19500.0, 30000.0, 1000.0
    param.cell.T0 = param.cell.T_amb = 298.15
    opt = JuBat.Option(; model, thermalmodel=thermal, mechanicalmodel=mechanics,
        Nn=nn, Ns=2, Np=np, Nrn=4, Nrp=5, meshType=mesh_type, gsorder=gsorder,
        dt=[dt, dt], time=[0.0 duration], Current=t -> -1.0)
    return JuBat.SetCase(param, opt)
end

function p2d_electrical_residual(case, phi, amps, data)
    param = case.param
    ne = case.mesh["negative electrode"]
    pe = case.mesh["positive electrode"]
    el = case.mesh["electrolyte"]
    _, K_n = JuBat.ElectrodePotential(param.NE, ne, ne.nlen, data["temperature"])
    _, K_p = JuBat.ElectrodePotential(param.PE, pe, pe.nlen, data["temperature"])
    _, K_e = JuBat.ElectrolytePotential(param, el, el.nlen, data)
    F_n, F_p, F_e = JuBat.P2D_charge_BC(case, data, amps / param.scale.I_typ)
    K = blockdiag(K_n, K_p, K_e)
    residual = norm(K * phi + vec(vcat(F_n, F_p, F_e)), Inf)
    n_A = JuBat.IntV(param.NE.as .* data["negative electrode interfacial current at Gauss point"], ne) * param.scale.I_typ
    p_A = JuBat.IntV(param.PE.as .* data["positive electrode interfacial current at Gauss point"], pe) * param.scale.I_typ
    @test residual <= 5e-9
    @test isapprox(n_A, amps; atol=2e-12, rtol=1e-9)
    @test isapprox(p_A, -amps; atol=2e-12, rtol=1e-9)
    @test data["cell voltage"] == phi[ne.nlen + pe.nlen] - phi[1]
    return residual, n_A - amps, p_A + amps
end

@testset "Single-model current and voltage ports" begin
    for model in ("SPM", "SPMe", "P2D"), thermal in ("none", "lumped"), mechanics in ("none", "full")
        case = single_charge_case(model, thermal, mechanics)
        y = JuBat.ModelInitialisation(case)
        if thermal == "lumped"
            y[case.index["temperature"]] .+= 1.0 / case.param.scale.T_ref
        end
        case.opt.Current = _ -> error("explicit electrical control read the default current waveform")
        _, _, source, data, phi = JuBat.CallModel(case, y, 0.0; jacobi="update", charge_current_A=-1.0)
        target = data["cell voltage"] * case.param.scale.phi
        _, _, source_cv, data_cv, phi_cv = JuBat.CallModel(case, y, 0.0; jacobi="update", hold_voltage_V=target)
        current = data_cv["cell current"] * case.param_dim.cell.I1C
        @test isapprox(data_cv["cell voltage"] * case.param.scale.phi, target; atol=3e-10, rtol=0)
        @test isapprox(current, -1.0; atol=1e-6, rtol=0)
        @test source_cv ≈ source rtol=2e-6 atol=1e-12
        @test data["temperature"] == (thermal == "none" ? case.param.cell.T0 : only(y[case.index["temperature"]]))
        if thermal == "lumped"
            @test data_cv["thermal lumped internal heat"] ≈ data["thermal lumped internal heat"] rtol=2e-6 atol=1e-12
        end
        if model == "P2D"
            r = p2d_electrical_residual(case, phi, -1.0, data)
            rc = p2d_electrical_residual(case, phi_cv, current, data_cv)
            println((; model, thermal, mechanics, current, voltage_residual_V=data_cv["cell voltage"] * case.param.scale.phi - target,
                cc_residuals=r, cv_residuals=rc))
        else
            for (electrode, layer, signed_current) in (("negative", case.param.NE, current), ("positive", case.param.PE, -current))
                j = data_cv["$electrode electrode interfacial current density"]
                @test j * layer.as * layer.thickness * case.param.scale.I_typ ≈ signed_current atol=2e-14
            end
        end
    end
end

@testset "P2D near-zero current, asymmetric grids and real equilibrium" begin
    for (nn, np) in ((3, 6), (6, 3)), mechanics in ("none", "full")
        case = single_charge_case("P2D", "lumped", mechanics; nn, np)
        initial = JuBat.ModelInitialisation(case)
        @test all(iszero, initial[case.index["negative electrode potential"]])
        p = case.param
        expected = p.PE.U(p.PE.cs0) - p.NE.U(p.NE.cs0)
        @test all(==(expected), initial[case.index["positive electrode potential"]])
        for amps in (0.0, -1e-10)
            case.opt.Current = _ -> amps
            _, _, _, data, phi = JuBat.CallModel(case, initial, 0.0; jacobi="update")
            r = p2d_electrical_residual(case, phi, amps, data)
            @test data["cell current"] == amps / case.param_dim.cell.I1C
            @test abs(data["cell current"] * case.param_dim.cell.I1C - amps) <= eps(amps)
            println((; nn, np, mechanics, amps, residuals=r))
        end
    end
    quadratic = single_charge_case("P2D", "lumped", "full"; mesh_type="L3", gsorder=3)
    y_l3 = JuBat.ModelInitialisation(quadratic)
    _, _, source, data, phi = JuBat.CallModel(quadratic, y_l3, 0.0; jacobi="update", charge_current_A=-1.0)
    voltage = data["cell voltage"] * quadratic.param.scale.phi
    _, _, source_cv, data_cv, phi_cv = JuBat.CallModel(quadratic, y_l3, 0.0; jacobi="update", hold_voltage_V=voltage)
    amps_cv = data_cv["cell current"] * quadratic.param_dim.cell.I1C
    @test isapprox(amps_cv, -1.0; atol=1e-6, rtol=0)
    @test isapprox(data_cv["cell voltage"] * quadratic.param.scale.phi, voltage; atol=3e-10, rtol=0)
    @test source isa Vector{Float64}
    @test source_cv ≈ source rtol=2e-6 atol=1e-12
    p2d_electrical_residual(quadratic, phi, -1.0, data)
    p2d_electrical_residual(quadratic, phi_cv, amps_cv, data_cv)

    case = single_charge_case("P2D", "lumped", "none"; duration=1.0)
    y = JuBat.Solve(case; return_final_state=true)["final_state"].y
    case.opt.Current = _ -> 0.0
    _, _, _, zero_data, phi = JuBat.CallModel(case, y, 0.0; jacobi="update")
    _, _, _, held, phi_held = JuBat.CallModel(case, y, 0.0; jacobi="update",
        hold_voltage_V=zero_data["cell voltage"] * case.param.scale.phi)
    j_n = zero_data["negative electrode interfacial current at Gauss point"]
    j_p = zero_data["positive electrode interfacial current at Gauss point"]
    @test maximum(abs, j_n) > 1e-5 && maximum(abs, j_p) > 1e-5
    @test minimum(j_n) < 0 < maximum(j_n) && minimum(j_p) < 0 < maximum(j_p)
    @test iszero(held["cell current"]) && phi_held == phi
    r = p2d_electrical_residual(case, phi, 0.0, zero_data)
    println((; equilibrium="nonuniform", local_j_max=(maximum(abs, j_n), maximum(abs, j_p)), residuals=r))
end

function voltage_target(model, thermal, mechanics)
    reference = single_charge_case(model, thermal, mechanics; duration=1.0)
    y = JuBat.ModelInitialisation(reference)
    start = JuBat.CallModel(reference, y, 0.0; jacobi="update", charge_current_A=-1.0)[4]["cell voltage"]
    ending = JuBat.Solve(reference; return_final_state=true)["final_state"].y
    finish = JuBat.CallModel(reference, ending, 1.0 / reference.param.scale.t0; jacobi="update", charge_current_A=-1.0)[4]["cell voltage"]
    @test start < finish
    return (start + finish) / 2 * reference.param.scale.phi
end

function check_charge_run(cc, cv, duo, target, tail)
    cc_info, cv_info, duo_info = (r["charge protocol"] for r in (cc, cv, duo))
    times = duo["time [s]"]
    first_cv = only(findall(==(duo_info.switch_time_s), times))
    @test cc["termination_reason"] == "phase_target_high"
    @test cc_info.stage === :cc && cc_info.switch_time_s === nothing && iszero(cc_info.cv_Ah)
    @test all(==(-1.0), cc["cell current [A]"])
    @test cc["time [s]"][end] == duo_info.switch_time_s
    @test cc_info.cc_Ah == duo_info.cc_Ah
    @test cc_info.voltage_bracket == duo_info.voltage_bracket
    v = duo_info.voltage_bracket
    @test v.before_V < target <= v.after_V
    @test 0 < v.after_s - v.before_s <= 0.01
    @test 0 <= v.after_V - target <= 1e-5
    @test isapprox(cc_info.cc_Ah, cc["time [s]"][end] / 3600; atol=1e-13, rtol=0)
    @test cv_info.switch_time_s === nothing && iszero(cv_info.cc_Ah)
    for (result, stage_start) in ((cv, 1), (duo, first_cv))
        info = result["charge protocol"]
        @test result["termination_reason"] == "current_cutoff"
        @test result["final_state"].t_global == result["time [s]"][end]
        @test maximum(abs.(result["cell voltage [V]"][stage_start:end] .- target)) <= 3e-10
        @test -info.current_bracket.before_A > tail >= -info.current_bracket.after_A > 0
        @test 0 < info.current_bracket.after_s - info.current_bracket.before_s <= 0.01
        @test info.cv_Ah > 0 && info.total_Ah == info.cc_Ah + info.cv_Ah
    end
end

@testset "Single-model protocol events, two step sizes and continuation" begin
    tail = 0.99
    for model in ("SPM", "SPMe", "P2D"), (thermal, mechanics) in (("none", "none"), ("lumped", "full"))
        target = voltage_target(model, thermal, mechanics)
        fixed = "Charge at 1 A until $target V"
        held = "Hold at $target V until $tail A"
        results = map((0.05, 0.025)) do dt
            case = single_charge_case(model, thermal, mechanics; dt)
            case.opt.charge_protocol = JuBat.Experiment([fixed])
            cc = JuBat.Solve(case; return_final_state=true)
            case.opt.charge_protocol = JuBat.Experiment([held])
            cv = JuBat.Solve(case; return_final_state=true)
            case.opt.charge_protocol = JuBat.Experiment([(fixed, held)])
            duo = JuBat.Solve(case; return_final_state=true)
            check_charge_run(cc, cv, duo, target, tail)
            info = duo["charge protocol"]
            if model == "P2D"
                y = duo["final_state"].y
                t = duo["time [s]"][end] / case.param.scale.t0
                amps = duo["cell current [A]"][end]
                data = JuBat.P2D_variables(case, y, t, amps)
                phi = y[first(case.index["negative electrode potential"]):last(case.index["electrolyte potential"])]
                if mechanics == "full"
                    JuBat.Mechanical(case, data)
                end
                p2d_electrical_residual(case, phi, amps, data)
                @test data["cell voltage"] * case.param.scale.phi == duo["cell voltage [V]"][end]
            end
            metrics = (; switch_s=info.switch_time_s, tail_s=duo["time [s]"][end], info.cc_Ah, info.cv_Ah,
                final_K=duo["temperature [K]"][end])
            println((; model, thermal, mechanics, dt, target, metrics...))
            return metrics
        end
        coarse, fine = results
        # Allow two coarse steps and one 0.01 s event interval. At up to about
        # 1 A, a 0.11 s change accounts for about 3e-5 Ah, with the remainder
        # of the 5e-5 Ah bound covering variation in CV current between grids.
        @test abs(fine.switch_s - coarse.switch_s) <= 0.11
        @test abs(fine.tail_s - coarse.tail_s) <= 0.11
        @test abs(fine.cc_Ah - coarse.cc_Ah) <= 5e-5
        @test abs(fine.cv_Ah - coarse.cv_Ah) <= 5e-5
        @test abs(fine.final_K - coarse.final_K) <= 1e-3
        if thermal == "lumped"
            case = single_charge_case(model, thermal, mechanics)
            case.opt.charge_protocol = JuBat.Experiment([(fixed, held)])
            waveform = _ -> 1.0
            case.opt.Current = waveform
            for charge_first in (false, true)
                case.opt.cycle = JuBat.CycleOption(n_cycles=1, charge_first=charge_first,
                    t_discharge=0.10, t_rest1=0.10, t_charge=4.0, t_rest2=0.10,
                    dt_cycle=[0.05, 0.05], verbose=false, save_detailed=true)
                cycle = only(JuBat.Solve(case).cycle_results)
                @test cycle.charge.terminated_by === :current_cutoff
                @test cycle.charge.capacity == cycle.charge.charge_protocol.total_Ah
                @test isapprox(cycle.discharge.capacity, 0.10 / 3600; atol=1e-13, rtol=0)
                rest = charge_first ? cycle.rest1 : cycle.rest2
                @test cycle.charge.final_state.t_global == rest.t_start
                @test rest.solve_result["temperature [K]"][1] ==
                    only(cycle.charge.final_state.y[case.index["temperature"]]) * case.param.scale.T_ref
                @test case.opt.Current === waveform
            end
        end
    end
end

@testset "Charge entry errors" begin
    for model in ("SPM", "SPMe", "P2D")
        case = single_charge_case(model, "lumped", "none")
        case.opt.Current = _ -> 0.0
        _, _, _, open_circuit, _ = JuBat.CallModel(case, JuBat.ModelInitialisation(case), 0.0; jacobi="update")
        target = open_circuit["cell voltage"] * case.param.scale.phi - 0.001
        case.opt.charge_protocol = JuBat.Experiment(["Hold at $target V until 10 mA"])
        @test_throws DomainError JuBat.Solve(case)
    end
    opt = JuBat.Option(model="thermal", thermalmodel="lumped",
        charge_protocol=JuBat.Experiment(["Hold at 4.2 V until 10 mA"]))
    thermal = JuBat.SetCase(JuBat.ChooseCell("Jellyroll"), opt)
    @test_throws "no electrochemical charge port" JuBat.solve_thermal(thermal; thermal_variables=Dict{String,Any}())
end

