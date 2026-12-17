using Test, CSV

include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

function near_limit_discharge_case(output_dir)
    param = JuBat.ChooseCell("Jellyroll")
    # At 0.5 A on this mesh, a 1 s trial takes the negative surface below zero.
    # The loaded voltage crosses 1.71 V while the surface is still admissible.
    param.NE.cs0 = 1e-4 * param.NE.cs_max
    param.cell.v_l = 1.71
    param.cell.v_h = 4.5
    opt = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=4,
        thermalmodel="distributed2D", thermal_enabled=true, per_element_spme=true,
        mechanicalmodel="none", Current=_ -> 0.5, dt=[1.0, 1.0], dtType="auto",
        solveType="Crank-Nicolson", output_dir=output_dir,
        czm=JuBat.CzmOptions(enabled=true, model="mix", iter_method="gp_basic", fix_inner=true,
            start_bc=:fixed, end_bc=:fixed, tol=1e-8, viscous_enabled=true, viscous_tau=5.0))
    case = JuBat.SetCase(param, opt)
    seed = JuBat.jellyroll_collector_seed_mesh(case.param; nθ=8, gsorder=2, czm_enabled=true)
    case = JuBat.setup_thermal2D_mesh(case, seed)
    submesh = seed.czm_submesh
    mesh = JuBat.create_czm_mesh(submesh, case.mesh["thermal2D"], opt.czm)
    case.mesh["czm"] = mesh
    bonded = submesh.mesh_bonded
    case.mesh["mechanical boundary nodes"] = (
        bonded=JuBat.mechanical_boundary_nodes(bonded, bonded.element, submesh, case.param),
        czm=JuBat.mechanical_boundary_nodes(mesh, mesh.bulk_element, submesh, case.param))
    return case
end

cutoff_read_rows(directory, basename) = collect(CSV.File(joinpath(directory, basename * ".csv");
    stringtype=String, strict=true))

@testset "Default distributed discharge retries before publishing its cutoff" begin
    mktempdir() do directory
        cycle_dir = joinpath(directory, "cycle")
        case = near_limit_discharge_case(cycle_dir)
        case.opt.cycle = JuBat.CycleOption(n_cycles=1, half_cycle=true, t_discharge=1.0,
            t_rest1=0.1, dt_cycle=[1.0, 1.0], verbose=false)
        case.opt.output_fields = (:voltage, :mechanical_steps, :cohesive_gp_history)
        rest_start = Ref{Any}()
        function record_rest_start(_, phase, state)
            phase === :rest1 && (rest_start[] = deepcopy(state))
            return nothing
        end
        discharge, rest = JuBat.Solve(case; phase_started=record_rest_start).half_cycle
        @test discharge.terminated_by === :voltage
        @test rest.terminated_by === :time
        history = discharge.solve_result
        times = vec(history["time [s]"])
        bracket = history["voltage_cutoff_bracket"]
        lower = case.param_dim.cell.v_l
        @test 0.25 < discharge.t_end < 0.5
        @test history["termination_reason"] == "phase_target_low"
        @test bracket.before_s == times[end-1] < bracket.after_s == times[end]
        @test bracket.after_s - bracket.before_s <= 1e-3
        @test bracket.before_V > lower >= bracket.after_V
        @test lower - bracket.after_V <= 1e-5
        @test rest.t_start == discharge.t_end == discharge.final_state.t_global
        @test discharge.capacity ≈ 0.5 * discharge.duration / 3600

        final = discharge.final_state
        block_length = case.index["SPMe chemical block length"]
        n_elements = size(case.mesh["thermal2D"].element, 1)
        for electrode in ("negative", "positive")
            surface = case.index[electrode * " particle surface lithium concentration"]
            @test all(e -> 0 < final.y[(e-1)*block_length + surface] < 1, 1:n_elements)
        end
        _, _, _, endpoint, _ = JuBat.CallModel(case, final.y, final.t_global / case.param.scale.t0;
            jacobi="update", mech=final.mech)
        V_right = endpoint["cell voltage"] * case.param.scale.phi
        @test history["accepted end voltage [V]"] ≈ V_right atol=1e-12 rtol=0
        @test discharge.V_end ≈ V_right atol=1e-12 rtol=0
        @test bracket.after_V ≈ V_right atol=1e-12 rtol=0
        @test last(history["cell voltage [V]"]) > lower

        # Replay solely the accepted clock from the original initial state. A
        # clipped surface value or accidental commitment of a discarded trial's
        # chemistry or history would give a different result on this partition.
        reference = near_limit_discharge_case(joinpath(directory, "reference"))
        reference.opt.time = collect(times)
        replay = JuBat.Solve(reference; return_final_state=true)
        @test replay["time [s]"] ≈ times atol=1e-14 rtol=0
        replay_final = replay["final_state"]
        @test final.y ≈ replay_final.y atol=2e-12 rtol=0
        @test final.mech.u_prev ≈ replay_final.mech.u_prev rtol=1e-9
        @test final.mech.last_eigenstrain.Δsn ≈ replay_final.mech.last_eigenstrain.Δsn atol=2e-12 rtol=0
        @test final.mech.last_eigenstrain.Δsp ≈ replay_final.mech.last_eigenstrain.Δsp atol=2e-12 rtol=0
        for key in (:D, :D_visc, :δ_max_n, :δ_max_t, :δ_max_eff)
            @test getproperty.(final.mech.gp_damage_states, key) ≈
                getproperty.(replay_final.mech.gp_damage_states, key) rtol=1e-9
        end
        @test final.mech.mechanics_initialized
        @test rest_start[].y == final.y
        @test rest_start[].mech.u_prev == final.mech.u_prev
        @test rest_start[].mech.last_eigenstrain == final.mech.last_eigenstrain

        tables = joinpath(cycle_dir, "cycle_0001")
        steps = filter(r -> r.phase == "discharge", cutoff_read_rows(tables, "mechanical_steps"))
        @test getproperty.(steps, :time_s) == times
        @test getproperty.(steps, :step) == 0:length(times)-1
        @test getproperty.(steps[2:end], :mechanical_dt_s) ≈ diff(times) atol=1e-14 rtol=0
        voltage = filter(r -> r.phase == "discharge", cutoff_read_rows(tables, "voltage"))
        @test getproperty.(voltage, :time_s) == times
        @test getproperty.(voltage, :assembled_voltage_V) ≈ history["cell voltage [V]"] rtol=2e-15
        gp = filter(r -> r.phase == "discharge", cutoff_read_rows(tables, "cohesive_gp_history"))
        @test unique(getproperty.(gp, :step)) == 1:length(times)-1
        @test count(r -> r.step == last(steps).step, gp) == length(final.mech.gp_damage_states)
        summary = only(r for r in cutoff_read_rows(cycle_dir, "phase_summary") if r.phase == "discharge")
        @test summary.terminated_by == "voltage"
        @test summary.t_end_s == discharge.t_end
        @test summary.V_end_V ≈ V_right atol=1e-12 rtol=0
        println((cutoff_bracket=bracket, accepted_times_s=times, endpoint_V=V_right,
            assembled_V=last(voltage).assembled_voltage_V, capacity_Ah=discharge.capacity))
    end
end
