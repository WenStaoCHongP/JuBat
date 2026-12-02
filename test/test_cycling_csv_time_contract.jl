using Test, JuBat
include(joinpath(@__DIR__, "..", "example", "cycling_csv_time.jl"))

@testset "CSV step identity across local resets and partial writes" begin
    mktempdir() do directory
        steps_path = joinpath(directory, "mechanical_steps.csv")
        # Equal local times and a skipped rest still have distinct complete keys.
        write(steps_path, """cycle,phase,step,time_s,phase_time_s,mechanical_dt_s
            1,discharge,0,0.0,0.0,0.0
            1,discharge,1,1.0,1.0,1.0
            1,rest2,2,2.0,1.0,1.0
            2,discharge,3,3.0,1.0,1.0
            2,charge,4,4.0,1.0,1.0
            """ * "2,rest2,5,5.0")
        steps = completed_mechanical_steps(directory)
        @test [row.step for row in steps] == 0:4
        @test [(row.cycle, row.phase) for row in steps] == [(1,"discharge"), (1,"discharge"),
            (1,"rest2"), (2,"discharge"), (2,"charge")]
        @test [row.time_s for row in steps] == [0,1,2,3,4]
        @test [row.phase_time_s for row in steps] == [0,1,1,1,1]

        filename = "cohesive_damage.csv"
        path = joinpath(directory, filename)
        header = "cycle,phase,step,element,D\n"
        committed = "1,discharge,0,1,0.1\n1,discharge,1,1,0.2\n1,rest2,2,1,0.25\n" *
                    "2,discharge,3,1,0.3\n2,charge,4,1,0.4\n"
        write(path, header * committed * "2,rest2,5,1,0.5\n2,rest2,5,2,")
        getrows(file) = collect(completed_mechanical_rows(directory, file, steps; fields=(:element => Int, :D => Float64)))
        @test [r.D for r in getrows(filename)] == [0.1,0.2,0.25,0.3,0.4]
        for (i, replacement) in enumerate(("1,rest2,2" => "2,rest2,2",
                "1,rest2,2" => "1,rest1,2", "0.25" => "NaN"))
            invalid = "invalid_$i.csv"
            write(joinpath(directory, invalid), header * replace(committed, replacement))
            @test_throws ErrorException getrows(invalid)
        end
        write(steps_path, "cycle,phase,step,time_s\n1,discharge,0,0.0\n1,charge,2,2.0\n")
        @test_throws ErrorException completed_mechanical_steps(directory)
        GC.gc() # Release Windows memory maps before mktempdir removes CSV files.
    end

    phase = (t_start=5.0, solve_result=Dict("time [s]" => [0.0,1.0]))
    @test cycling_csv_times(phase,2) == [5.0,6.0]
    @test_throws DimensionMismatch cycling_csv_times(phase,3)
    @test_throws KeyError cycling_csv_times((t_start=0.0,solve_result=Dict()),2)
end
