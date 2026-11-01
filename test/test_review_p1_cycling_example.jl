using Test, SHA, TOML

const ROOT_EXAMPLE = normpath(joinpath(@__DIR__, ".."))
const OUT_EXAMPLE = joinpath(ROOT_EXAMPLE, "output", "test_review_p1_cycling_example")
include(joinpath(ROOT_EXAMPLE, "example", "verification", "cycling_electrochem_thermal.jl"))

function example_image_hashes()
    isdir(OUTPUT_DIR) || return Dict{String,String}()
    Dict(name => bytes2hex(sha256(read(joinpath(OUTPUT_DIR, name))))
        for name in readdir(OUTPUT_DIR) if endswith(lowercase(name), ".png"))
end

mode = only(ARGS)
mode in ("failure", "success") || error("expected failure or success")
short_cycle = JuBat.CycleOption(n_cycles=1,
    t_discharge=0.01, t_rest1=0.01, t_charge=0.01, t_rest2=0.01,
    dt_cycle=[0.01, 0.01])

if mode == "failure"
    # Invalid SOC now fails during parameter setup, before main or solve_cycling.
    p = JuBat.ChooseCell("Jellyroll")
    p.NE.cs0, p.PE.cs0 = JuBat.compute_cs0_from_soc(p, 1.1)
    actual = main(; param_dim=p, cycle_opt=short_cycle, plot_results=false)
    println("T05E_RETURN_TYPE=", typeof(actual))
else
    @testset "cycling example real short four-phase path" begin
        @test !isdefined(Main, :result) # include must not launch default main
        images_before = example_image_hashes()
        actual = main(; param_dim=verification_parameters(), cycle_opt=short_cycle, plot_results=false)
        @test actual isa JuBat.CyclingResult
        @test actual.n_cycles == 1
        @test actual.cycle_idx == [1]
        @test length(actual.cycle_results) == 1
        @test only(actual.capacity_discharge) > 0
        @test only(actual.capacity_charge) > 0
        cycle = only(actual.cycle_results)
        phase_metrics = Dict{String,Any}()
        for (index, name) in enumerate((:discharge, :rest1, :charge, :rest2))
            phase = getproperty(cycle, name)
            @test phase isa JuBat.PhaseResult
            @test phase.duration ≈ 0.01 atol=1e-14 rtol=0
            @test phase.t_end ≈ index * 0.01 atol=1e-14 rtol=0
            @test phase.terminated_by == :time
            @test all(isfinite, (phase.V_start, phase.V_end, phase.T_max, phase.capacity))
            @test phase.final_state.t_global ≈ phase.t_end atol=1e-14 rtol=0
            @test all(isfinite, phase.final_state.y)
            raw = phase.solve_result
            branches = raw["thermal2D element branch current [A]"]
            temperatures = raw["thermal2D final temperature at nodes [K]"]
            @test size(branches, 1) > 1 # actual per-element SPMe output
            @test size(branches) == size(raw["thermal2D temperature [K]"])
            @test length(temperatures) == size(raw["thermal2D nodes xy [m]"], 1)
            @test all(isfinite, branches) && all(isfinite, temperatures)
            phase_metrics[string(name)] = Dict(
                "duration_s" => phase.duration, "t_end_s" => phase.t_end,
                "V_start" => phase.V_start, "V_end" => phase.V_end,
                "capacity_Ah" => phase.capacity, "T_max_K" => phase.T_max,
                "branch_rows" => size(branches, 1), "thermal_nodes" => length(temperatures))
            println("T05E_PHASE ", name, " duration_s=", phase.duration,
                " t_end_s=", phase.t_end, " branches=", size(branches, 1),
                " thermal_nodes=", length(temperatures))
        end
        @test example_image_hashes() == images_before
        mkpath(OUT_EXAMPLE)
        open(joinpath(OUT_EXAMPLE, "success_metrics.toml"), "w") do io
            TOML.print(io, Dict("completed_cycles" => actual.n_cycles,
                "plot_results" => false, "phases" => phase_metrics))
        end
    end
end
