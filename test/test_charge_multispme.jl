using Test, LinearAlgebra, Statistics
using Serialization: serialize
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

function multispme_case(; mechanics=:none, contact=false, foil=false, cooling="surface",
        mix=false, dt=0.05, duration=1.0)
    p = JuBat.ChooseCell(mix ? "Jellyroll_pyecn" : "Jellyroll")
    p.NE.cs0, p.PE.cs0 = JuBat.compute_cs0_from_soc(p, 0.65)
    p.tab.theta_neg = [42π]
    if contact
        # Synthetic interface values for a numerical regression.
        p.PCC.rho_contact, p.NCC.rho_contact = 2e-5, 3e-5
    end
    o = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=5,
        thermalmodel="distributed2D", thermal_enabled=true, per_element_spme=true,
        mechanicalmodel=mechanics === :none ? "none" : "full",
        foil_collection_enabled=foil, foil_collection_nz=4, cool_method=cooling, mix=mix,
        jacobi="update", time=[0.0, duration], dt=[dt, dt], dtType="constant")
    o.czm.enabled = mechanics === :czm
    o.czm.contact_resistance_enabled = contact
    if mechanics in (:bonded, :czm)
        o.output_dir = mktempdir()
    end
    if mechanics === :czm
        o.czm.iter_method = "gp_basic"
        o.czm.viscous_enabled = true
        o.czm.viscous_tau = 5.0
    end
    c = JuBat.SetCase(p, o)
    mechanical_mesh = mechanics in (:bonded, :czm)
    seed = JuBat.jellyroll_collector_seed_mesh(c.param; nθ=8, gsorder=2, czm_enabled=mechanical_mesh)
    c = JuBat.setup_thermal2D_mesh(c, seed)
    if mechanical_mesh
        submesh = seed.czm_submesh
        m = JuBat.create_czm_mesh(submesh, c.mesh["thermal2D"], o.czm)
        bonded = submesh.mesh_bonded
        c.mesh["czm"] = m
        c.mesh["mechanical boundary nodes"] = (
            bonded=JuBat.mechanical_boundary_nodes(bonded, bonded.element, submesh, c.param),
            czm=JuBat.mechanical_boundary_nodes(m, m.bulk_element, submesh, c.param),
        )
    end
    return c
end

function nonuniform!(c, y)
    n = c.index["SPMe chemical block length"]
    ne = size(c.mesh["thermal2D"].element, 1)
    for e in 1:ne
        z = (e - 1) / (ne - 1) - 0.5
        y[(e-1)*n .+ c.index["negative particle lithium concentration"]] .*= 1 + 0.1z
        y[(e-1)*n .+ c.index["positive particle lithium concentration"]] .*= 1 - 0.1z
    end
    ti = c.index["thermal2D temperature"]
    y[ti] .+= range(0.0, 0.006; length=length(ti))
    return y
end

function contact_state(c, damage)
    m = c.mesh["czm"]
    ms = JuBat.MechState(m)
    for (i, face) in enumerate(m.cohesive_elements)
        e = m.czm_submesh.thermal_elem_map[face.host_outer_elem]
        ms.damage_states[i].D = damage(e)
    end
    return ms
end

for (mechanics, cooling, foil, contact) in (
        (:none, "none", false, false), (:particle, "surface", false, false),
        (:none, "tab", false, false), (:czm, "tab", true, true))
    @testset "Frozen MultiSPMe state: $mechanics, $cooling, foil=$foil, contact=$contact" begin
        c = multispme_case(; mechanics, cooling, foil, contact, mix=foil)
        initial = JuBat.ModelInitialisation_MultiSPMe(c)
        y = mechanics === :none && cooling == "none" ? initial : nonuniform!(c, initial)
        ms = contact ? contact_state(c, e -> e == 1 ? 1.0 : e == 2 ? prevfloat(1.0) : 0.3) : nothing
        c.opt.Current = _ -> -0.5
        M_legacy, K_legacy, F_legacy, legacy, _ = JuBat.CallModel(c, y, 0.0; jacobi="update", mech=ms)
        c.opt.Current = _ -> error("explicit charge control unexpectedly read the waveform")
        M_cc, K_cc, F_cc, cc, _ = JuBat.CallModel(c, y, 0.0; jacobi="update", mech=ms,
            charge_current_A=-0.5)
        @test M_cc == M_legacy && K_cc == K_legacy && F_cc == F_legacy
        @test cc["cell voltage"] == legacy["cell voltage"]
        scale = c.param.scale
        V_hold = cc["cell voltage"] * scale.phi
        M_cv, K_cv, F_cv, cv, _ = JuBat.CallModel(c, y, 0.0; jacobi="update", mech=ms,
            hold_voltage_V=V_hold)

        β = cv["thermal2D branch material fraction"]
        q = cv["thermal2D element normalized full-material current"]
        I_branch = cv["thermal2D element branch current"] * scale.I_typ
        I_cell = cv["cell current"] * c.param_dim.cell.I1C
        conducting = cv["thermal2D branch terminal voltage valid"] .== 1.0
        V_res_V = maximum(abs.(cv["thermal2D branch terminal voltage"][conducting] * scale.phi .- V_hold))
        @test V_res_V <= 1e-8 * scale.phi
        @test isapprox(I_cell, -0.5; atol=1e-7, rtol=0)
        @test isapprox(sum(cc["thermal2D element branch current"]) * scale.I_typ, -0.5; atol=1e-10*scale.I_typ, rtol=0)
        @test I_branch ≈ scale.I_typ .* β .* q rtol=16eps(Float64)
        @test sum(I_branch) ≈ I_cell rtol=64eps(Float64)
        @test M_cv == M_cc && K_cv == K_cc
        @test F_cv ≈ F_cc rtol=2e-7
        @test cv["heat_source_fields"] ≈ cc["heat_source_fields"] rtol=2e-7
        println("Frozen check: V_hold [V]=", V_hold, ", max terminal residual [V]=", V_res_V,
            ", I [A]=", I_cell, ", branch range [A]=", extrema(I_branch))

        if y === initial && cooling == "none"
            single = JuBat.SetCase(c.param_dim, JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=5))
            ys = JuBat.ModelInitialisation(single)
            _, _, Fs, vs, _ = JuBat.CallModel(single, ys, 0.0; jacobi="update", hold_voltage_V=V_hold)
            @test isapprox(vs["cell current"] * single.param_dim.cell.I1C, I_cell; atol=1e-7, rtol=0)
            n = c.index["SPMe chemical block length"]
            @test all(e -> isapprox(F_cv[(e-1)*n .+ (1:n)], Fs; rtol=2e-7), eachindex(q))
        else
            @test minimum(I_branch) < 0 < maximum(I_branch)
        end

        if contact
            @test !conducting[1] && conducting[2] && I_branch[1] == 0.0
            @test isfinite(cv["thermal2D contact voltage drop"][2])
            @test iszero(cv["thermal2D contact power"][1])
            ΔV_contact = cv["thermal2D contact voltage drop"][conducting] * scale.phi
            @test cv["thermal2D contact power"][conducting] * scale.P_ref ≈ I_branch[conducting] .* ΔV_contact
            @test all(>=(0.0), cv["thermal2D contact power"])
            opened = contact_state(c, _ -> 1.0)
            @test_throws "disconnected under voltage control" JuBat.CallModel(c, y, 0.0;
                jacobi="update", mech=opened, hold_voltage_V=V_hold)
            @test_throws "disconnected under nonzero applied current" JuBat.CallModel(c, y, 0.0;
                jacobi="update", mech=opened, charge_current_A=-0.5)
            c.opt.Current = _ -> 0.0
            _, _, _, rest, _ = JuBat.CallModel(c, y, 0.0; jacobi="update", mech=opened)
            @test iszero(rest["cell current"]) && isnan(rest["cell voltage"])
            @test rest["thermal2D terminal voltage valid"] == 0.0
        end

        if foil
            @test sum(cv["thermal2D positive tab currents"]) * scale.I_typ ≈ I_cell
            @test sum(cv["thermal2D negative tab currents"]) * scale.I_typ ≈ -I_cell
            @test all(>=(0.0), cv["thermal2D q_foil_collection"])
            @test all(>(0.0), cv["thermal2D collector power"][conducting])
        elseif cooling == "tab"
            thermal = c.index["thermal2D temperature"]
            _, K_heat, F_heat = JuBat.ThermalDistributed2D(c, cv)
            c.param.tab.power_scale = 0.0
            _, Ft_no_ear = JuBat.ThermalDistributed2D_BC(K_heat, F_heat, c, 0.0; I_total=I_cell/scale.I_typ)
            tab = c.param_dim.tab
            watts = I_cell^2 * tab.length / (tab.width * tab.thickness) *
                (inv(tab.sig_pos) + inv(tab.sig_neg))
            @test isapprox(sum(F_cv[thermal] .- Ft_no_ear) * scale.P_ref * c.param.cell.width,
                watts; atol=1e-12, rtol=1e-9)
        end
    end
end


function charge_settings(c, amps, dt)
    c.opt.Current = _ -> -amps
    c.opt.time = [0.0, 0.2]
    ref = JuBat.Solve(c; return_final_state=true)
    V_init, V_end = first(ref["cell voltage [V]"]), last(ref["cell voltage [V]"])
    # The target lies within the ordinary CC trajectory. Set a tail current
    # strictly between commanded CC and its inverse at the CC reference end.
    V_target = (V_init + V_end) / 2
    @test c.param_dim.cell.v_l < V_init < V_target < V_end < c.param_dim.cell.v_h
    final = ref["final_state"]
    _, _, _, held, _ = JuBat.CallModel(c, final.y, 0.2 / c.param.scale.t0;
        jacobi="update", mech=final.mech, hold_voltage_V=V_target)
    I_held_A = -held["cell current"] * c.param_dim.cell.I1C
    @test 0 < I_held_A < amps
    I_tail = (amps + I_held_A) / 2
    c.opt.time = [0.0, 0.75]
    c.opt.dt = [dt, dt]
    return V_target, I_tail
end

function check_charge_trajectory(result, V_target, I_tail, amps)
    summary = result["charge protocol"]
    times = result["time [s]"]
    @test result["termination_reason"] == "current_cutoff"
    @test summary.stage === :cv && 0 < summary.switch_time_s < last(times)
    @test summary.cc_Ah ≈ amps * summary.switch_time_s / 3600 atol=1e-10 rtol=0
    @test summary.cv_Ah > 0
    voltage = summary.voltage_bracket
    @test voltage.before_V < V_target <= voltage.after_V <= V_target + 1e-5
    @test 0 < voltage.after_s - voltage.before_s <= 0.01
    tail = summary.current_bracket
    @test tail.before_A < -I_tail <= tail.after_A <= -I_tail + min(1e-5, 1e-3*I_tail)
    @test 0 < tail.after_s - tail.before_s <= 0.01
    V_cv = result["cell voltage [V]"][times .>= summary.switch_time_s]
    @test maximum(abs.(V_cv .- V_target)) <= 1e-9
    Q = view(result["thermal2D transferred charge [C]"], :, length(times))
    @test -sum(Q) / 3600 ≈ summary.total_Ah atol=1e-10 rtol=0
    @test last(result["time [s]"]) == result["final_state"].t_global
    println("Trajectory: CC switch [s]=", summary.switch_time_s, ", CV cutoff [s]=", last(times),
        ", CC/CV [Ah]=", (summary.cc_Ah, summary.cv_Ah), ", T_end [K]=", last(result["temperature [K]"]),
        ", voltage bracket=", voltage, ", current bracket=", tail,
        ", summed branch charge [C]=", sum(Q))
    return summary
end

@testset "Distributed model charge trajectories" begin
    amps, step = 5.0, 0.05
    for mechanics in (:none, :particle, :bonded, :czm)
        @testset "$mechanics with existing thermal configuration" begin
            contact = mechanics === :czm
            c = multispme_case(; mechanics, dt=step, contact, foil=contact,
                cooling=contact ? "tab" : "surface", mix=contact)
            V_target, I_tail = charge_settings(c, amps, step)
            cc = "Charge at $amps A until $V_target V"
            cv = "Hold at $V_target V until $I_tail A"
            c.opt.Current = _ -> error("explicit charge trajectory read the waveform")
            c.opt.charge_protocol = JuBat.Experiment([(cc, cv)])
            admitted = Float64[]
            peak_stress = Float64[]
            function observe(case, state, vars; initial)
                push!(admitted, state.t_global)
                if !initial && contact
                    push!(peak_stress, vars["czm bulk_max_von_Mises [Pa]"])
                end
            end
            coarse = JuBat.Solve(c; return_final_state=true, accepted_step_callback=observe)
            coarse_summary = check_charge_trajectory(coarse, V_target, I_tail, amps)
            @test admitted == coarse["time [s]"]

            if mechanics in (:bonded, :czm)
                @test coarse["final_state"].mech.mechanics_initialized
                rows = split.(readlines(joinpath(c.opt.output_dir, "mechanical_steps.csv"))[2:end], ',')
                @test parse.(Int, getindex.(rows, 3)) == collect(0:length(admitted)-1)
                @test parse.(Float64, getindex.(rows, 4)) == admitted
            end
            if contact
                @test !isempty(peak_stress) && all(isfinite, peak_stress)
                @test any(>(0.0), coarse["thermal2D collector dissipated energy [J]"][:, end])
                @test any(>(0.0), coarse["thermal2D contact dissipated energy [J]"][:, end])
                coarse_peak = maximum(peak_stress)
                empty!(peak_stress)
                empty!(admitted)
                c.opt.dt = [step/2, step/2]
                fine = JuBat.Solve(c; return_final_state=true, accepted_step_callback=observe)
                fine_summary = check_charge_trajectory(fine, V_target, I_tail, amps)
                @test abs(coarse_summary.switch_time_s - fine_summary.switch_time_s) <= step
                @test abs(last(coarse["time [s]"]) - last(fine["time [s]"])) <= step
                @test abs(coarse_summary.cc_Ah - fine_summary.cc_Ah) <= amps * step / 3600
                @test abs(coarse_summary.cv_Ah - fine_summary.cv_Ah) <= amps * step / 3600
                @test abs(last(coarse["temperature [K]"]) - last(fine["temperature [K]"])) <= 1e-3
                @test abs(coarse_peak - maximum(peak_stress)) <= 0.1e6
                println("Contact case peak stress [Pa] at dt=", (step, step/2), ": ",
                    (coarse_peak, maximum(peak_stress)))

                selected = JuBat.Solve(c; output=:collector_hoop)
                @test selected.charge_protocol == fine_summary
                @test selected.time_s == last(fine["time [s]"])

                c.opt.Current = _ -> amps
                c.opt.cycle = JuBat.CycleOption(n_cycles=1, charge_first=false,
                    dt_cycle=[step, step], t_charge=0.75, t_discharge=0.05,
                    t_rest1=0.05, t_rest2=0.05, save_detailed=true, verbose=false)
                for charge_first in (false, true)
                    c.opt.cycle.charge_first = charge_first
                    original = (c.opt.Current, c.opt.time, c.opt.dt)
                    cycle = only(JuBat.Solve(c).cycle_results)
                    rest = charge_first ? cycle.rest1 : cycle.rest2
                    @test cycle.charge.terminated_by === :current_cutoff
                    @test cycle.capacity_charge == cycle.charge.charge_protocol.total_Ah > 0
                    @test cycle.charge.t_end == rest.t_start
                    @test all(iszero, rest.solve_result["cell current [A]"])
                    @test (c.opt.Current, c.opt.time, c.opt.dt) === original
                end
                c.opt.cycle = nothing
                c.opt.Current = _ -> error("explicit charge trajectory read the waveform")
            end
            c.opt.charge_protocol = JuBat.Experiment([cc])
            cc_only = JuBat.Solve(c)
            @test cc_only["termination_reason"] == "phase_target_high"
            @test cc_only["charge protocol"].cv_Ah == 0.0
            c.opt.charge_protocol = JuBat.Experiment([cv])
            # Start CV from the same initial state. This tail threshold is
            # below the initial CV current because the target exceeds V_init.
            cv_only = JuBat.Solve(c)
            @test cv_only["termination_reason"] == "current_cutoff"
            @test cv_only["charge protocol"].cc_Ah == 0.0
        end
    end
end


@testset "Failed CV trial retains the last published mechanical state" begin
    c = multispme_case(; mechanics=:czm, contact=true, dt=0.025, duration=0.1)
    y = JuBat.ModelInitialisation_MultiSPMe(c)
    mech = JuBat.MechState(c.mesh["czm"])
    _, _, _, cc, _ = JuBat.CallModel(c, y, 0.0; jacobi="update", mech, charge_current_A=-0.5)
    V_target = cc["cell voltage"] * c.param.scale.phi
    voltage_calls = Float64[]
    c.opt.Current = _ -> error("explicit charge trajectory read the waveform")
    c.opt.cutoff_current_A = 0.01
    c.opt.Voltage = t -> begin
        push!(voltage_calls, t)
        t < 0.001 ? V_target : V_target + 0.001
    end
    state_bytes(accepted) = begin
        io = IOBuffer()
        serialize(io, accepted)
        take!(io)
    end
    published_times = Float64[]
    published_state = Ref{Vector{UInt8}}()
    function record(case, accepted, outputs; initial)
        push!(published_times, accepted.t_global)
        published_state[] = state_bytes(accepted)
    end
    runtime = Dict{String,Any}()
    @test_throws "opt.Voltage must stay at" JuBat.Solve(c; variables=runtime, accepted_step_callback=record)
    @test length(published_times) == 2
    @test first(published_times) == 0 < last(published_times) < 0.001 <= last(voltage_calls)
    @test runtime["accepted"].mech.mechanics_initialized
    @test runtime["accepted"].t_global == last(published_times)
    @test state_bytes(runtime["accepted"]) == published_state[]
    for name in ("mechanical_steps", "displacement", "bulk_stress", "cohesive_damage",
            "cohesive_gp_history", "bulk_plastic_history")
        rows = split.(readlines(joinpath(c.opt.output_dir, name * ".csv"))[2:end], ',')
        steps = parse.(Int, getindex.(rows, 3))
        times = parse.(Float64, getindex.(rows, 4))
        @test all(step -> 0 <= step <= 1, steps)
        @test times == published_times[steps .+ 1]
        if name == "mechanical_steps"
            @test steps == [0, 1]
        end
    end
    println("Failed CV trial: retained ", last(published_times), " s after failure at ",
        last(voltage_calls), " s; callbacks and mechanical steps: ", published_times)
end
