using Test
using LinearAlgebra: diag, dot
using SparseArrays: spzeros
include(joinpath(@__DIR__, "..", "example", "czm_tab_discharge_n20.jl"))

function cooling_csv(path)
    lines = readlines(path)
    columns = Symbol.(split(first(lines), ','))
    return [NamedTuple{Tuple(columns)}(Tuple(split(line, ','; keepempty=true)))
        for line in lines[2:end]]
end

function cooling_layout_assembly(case)
    mesh = case.mesh["thermal2D"]
    theta = case.mesh["thermal2D seed theta"]
    positive, negative = JuBat.jellyroll_tab_node_groups(mesh, case.param, theta)
    groups = [positive; negative]
    weights = JuBat.tab_cooling_group_shares(mesh, [groups; [Int[]]])
    @test isempty(last(weights))
    for (group, share) in zip(groups, weights)
        @test !isempty(group)
        @test length(share) == length(group)
        @test all(>(0), share)
        @test sum(share) ≈ 1
    end
    K, F = JuBat.apply_cool_method(spzeros(mesh.nlen, mesh.nlen), zeros(mesh.nlen),
        mesh, case, 0.0)
    scale = case.param.scale
    # The 2D operator integrates per unit axial thickness. Undo the power,
    # reference-temperature and thickness scales to recover W/K.
    conductance_scale = scale.P_ref * case.param_dim.cell.width / (scale.T_ref * scale.L)
    node_hA = -diag(K) .* conductance_scale
    @test F ≈ -diag(K) .* case.param.cell.T_amb
    @test all(iszero, node_hA[setdiff(1:mesh.nlen, reduce(vcat, groups))])
    p = case.param_dim.tab
    @test sum(node_hA) ≈ length(groups) * p.h * p.area
    return node_hA, positive, negative
end

@testset "JuBat example tab areas and cooling layouts" begin
    mktempdir() do outdir
        parameter_set = "Jellyroll_pyecn"
        param = JuBat.ChooseCell(parameter_set)
        n_theta = 20
        seed = JuBat.jellyroll_collector_seed_mesh(JuBat.NormaliseParam(param);
            nθ=n_theta, gsorder=2, czm_enabled=true)
        t_end = 0.02
        phase_times = (discharge=t_end, rest1=0.0, charge=0.0, rest2=0.0)
        dt_range = [0.01, 0.01]
        catalog = [TAB_STUDY_LEGACY_LAYOUTS; TAB_COUNT_LAYOUTS]
        names = ("middle", "split3", "full5", "count_1_start", "count_6")
        for (id, name) in enumerate(names)
            @testset "$name" begin
                layout = only(filter(item -> item.name == name, catalog))
                layout_param = deepcopy(param)
                name == "full5" && (layout_param.tab.h = 19.0)
                setup = build_tab_halfcycle_case(id, layout, layout_param, seed, outdir;
                    n_theta, phase_times, initial_soc=0.65, dt_range,
                    mixing_heat=true, contact_resistance=false, parameter_set)
                (; case, casedir) = setup
                p = case.param_dim.tab
                n = length(p.theta_pos)
                @test isempty(p.theta_neg)
                @test p.h == layout_param.tab.h
                expected_width = name == "split3" ? 4e-3 / 3 : name in ("middle", "full5") ?
                    4e-3 : 24e-3 / n
                expected_length = name == "full5" ? L_BASE / 5 : L_BASE
                expected_total_area = 2 * (startswith(name, "count") ? 24e-3 : 4e-3) * L_BASE
                @test p.width ≈ expected_width
                @test p.length ≈ expected_length
                @test p.area ≈ 2 * expected_width * expected_length
                @test n * p.area ≈ expected_total_area

                hA, positive, negative = cooling_layout_assembly(case)
                @test isempty(negative)
                @test all(group -> sum(hA[group]) ≈ p.h * p.area, positive)
                if name == "split3"
                    @test any(group -> length(group) == 1, positive)
                end

                write_result_csv(case, seed.theta, casedir)
                windows = cooling_csv(joinpath(casedir, "tab_windows.csv"))
                nodes = cooling_csv(joinpath(casedir, "tab_nodes.csv"))
                @test length(windows) == n
                @test all(row -> parse(Float64, row.hA_W_K) ≈ p.h * p.area, windows)
                @test sort(parse.(Int, getproperty.(nodes, :node))) == sort(reduce(vcat, positive))
                @test all(row -> parse(Float64, row.hA_W_K) ≈ hA[parse(Int, row.node)], nodes)

                if name == "split3"
                    case.opt.time = [0.0 t_end]
                    case.opt.dt = dt_range
                    result = write_result_csv(case, casedir) do callback
                        JuBat.Solve(case; return_final_state=true, phase_type=JuBat.PHASE_DISCHARGE,
                            accepted_step_callback=callback, retain_history=false)
                    end
                    @test result["termination_reason"] == "time_limit"
                    temperatures = cooling_csv(joinpath(casedir, "temperature.csv"))
                    final_step = last(temperatures).step
                    @test parse(Float64, last(temperatures).time_s) ≈ t_end
                    final_T = [parse(Float64, row.T_K) for row in temperatures if row.step == final_step]
                    history = cooling_csv(joinpath(casedir, "discharge_history.csv"))
                    @test last(history).step == final_step
                    delta_T = final_T .- case.param_dim.cell.T_amb
                    reported = parse(Float64, last(history).tab_cooling_W)
                    @test reported > 0
                    @test reported ≈ dot(hA, delta_T)
                    ears = filter(row -> row.step == final_step,
                        cooling_csv(joinpath(casedir, "tab_heat_current.csv")))
                    @test length(ears) == n
                    for row in ears
                        group = positive[parse(Int, row.tab)]
                        @test parse(Float64, row.cooling_W) ≈ dot(hA[group], delta_T[group])
                    end
                end
            end
        end

        cycling_param = JuBat.ChooseCell("Jellyroll")
        rng = spiral_theta_range(cycling_param)
        for tc in TAB_CASES
            angles = theta_pos_for(tc.theta_kind, rng)
            apply_tab_design!(cycling_param, tc, angles, 19.0)
            p = cycling_param.tab
            @test length(p.theta_pos) == tc.n_pos
            @test length(p.theta_neg) == 1
            if tc.id in (2, 5, 6)
                @test p.width ≈ 4e-3
                @test p.length ≈ 2 * L_BASE / (tc.n_pos + 1)
            end
            @test p.area ≈ 2 * p.width * p.length
            @test (tc.n_pos + 1) * p.area ≈ 4 * 4e-3 * L_BASE
            @test (tc.n_pos + 1) * p.area * p.h ≈ 19 * 4 * 4e-3 * L_BASE
        end
    end
end
