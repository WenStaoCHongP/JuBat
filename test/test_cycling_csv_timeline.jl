using Test, CSV, Serialization

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUT = abspath(get(ENV, "JUBAT_CSV_TIMELINE_OUTDIR", joinpath(ROOT, "output", "test_cycling_csv_timeline")))
mkpath(OUT)
mode = ARGS[1]
mode in ("czm_cycling", "czm_cycling_n20") || error("unknown example: $mode")
tag = length(ARGS) > 1 ? ARGS[2] : "candidate"
include(joinpath(ROOT, "example", mode * ".jl"))

times = (discharge=0.5, rest1=0.5, charge=0.5, rest2=0.5)
if "unequal" in ARGS
    times = (discharge=1.0, rest1=0.5, charge=1.5, rest2=1.0)
end
phases = ("discharge", "rest1", "charge", "rest2")
evidence = joinpath(OUT, mode * "_stream_" * tag * "_source.bin")
if "--reuse" in ARGS
    (; dir, phase_results, cycle_result, mesh, scale) = deserialize(evidence)
else
    if mode == "czm_cycling"
        ENV["JUBAT_CYCLES"] = "1"
        ENV["JUBAT_EXPORT_FIELD_DATA"] = "1"
        run = main(; n_theta=20, phase_times=times, dt_cycle=[0.5, 0.5],
            outdir=joinpath(OUT, mode, "stream_" * tag))
        result, case, dir = run.result, run.case, run.outdir
    else
        p = JuBat.ChooseCell("Jellyroll")
        tc = TAB_CASES[1]
        thetas = theta_pos_for(tc.theta_kind, spiral_theta_range(p))
        run = run_tab_case(tc, thetas, 1000.0, joinpath(OUT, mode, "stream_" * tag), nothing;
            n_theta=20, n_cycles=1, iter_method="gp_basic", tau_seconds="5",
            phase_times=times, dt_cycle=[0.5, 0.5])
        @test run.summary.status == "OK"
        result, case, dir = run.result, run.case, run.casedir
    end
    cr = only(result.cycle_results)
    phase_results = [getproperty(cr, Symbol(p)) for p in phases]
    cycle_result = (capacity=only(result.capacity_discharge), damage=only(result.D_max), temperature=only(result.T_max),
        efficiency_pct=only(result.coulombic_efficiency), soh_fraction=only(result.soh))
    mesh = (mechanical=case.mesh["czm"], thermal=case.mesh["thermal2D"])
    scale = case.param.scale
    serialize(evidence, (; dir, phase_results, cycle_result, mesh, scale))
end

rows(name) = collect(CSV.File(joinpath(dir, name); stringtype=String, strict=true))
near(a, b) = isapprox(a, b; rtol=2e-14, atol=1e-14)
function rows_by_step(name)
    data = rows(name)
    grouped = Dict{Int,typeof(data)}()
    issorted((r.step for r in data)) || error("unordered step in $name")
    for row in data
        bucket = get!(grouped, row.step) do
            empty(data)
        end
        push!(bucket, row)
    end
    return grouped
end

@testset failfast=true "Real four-phase CSV timeline and values: $mode / $tag" begin
    @test readline(joinpath(dir, "mechanical_steps.csv")) ==
        "cycle,phase,step,time_s,phase_time_s,mechanical_dt_s,method,czm_model,plasticity_enabled,converged,iterations,residual_norm,mechanics_initialized,D_max,D_max_GP,D_visc_GP_max,bulk_element_max_von_Mises_Pa"
    @test readline(joinpath(dir, "phase_summary.csv")) ==
        "cycle_idx,phase,t_start_s,t_end_s,duration_s,V_start_V,V_end_V,V_start_valid,V_end_valid,capacity_Ah,terminated_by,T_max_K,T_mean_end_K,D_max,D_mean,dD_max"
    @test readline(joinpath(dir, "cycle_summary.csv")) ==
        "cycle_idx,capacity_charge_Ah,capacity_discharge_Ah,coulombic_efficiency_pct,D_max,D_mean,n_fractured,T_max_K,soh_fraction"
    steps = rows("mechanical_steps.csv")
    @test getproperty.(steps, :step) == 0:length(steps)-1
    @test first(steps).phase == first(phases)
    @test first(steps).time_s == first(steps).phase_time_s == first(steps).mechanical_dt_s == 0.0
    @test ismissing(first(steps).converged)
    ps = rows("phase_summary.csv")
    @test getproperty.(ps, :phase) == collect(phases)
    @test all(near(p.t_start_s, q.t_start) && near(p.t_end_s, q.t_end) for (p,q) in zip(ps,phase_results))
    @test getproperty.(ps, :t_start_s)[2:end] == getproperty.(ps, :t_end_s)[1:end-1]
    cs = only(rows("cycle_summary.csv"))
    @test near(cs.capacity_discharge_Ah, cycle_result.capacity)
    @test near(cs.coulombic_efficiency_pct, cycle_result.efficiency_pct)
    @test near(cs.soh_fraction, cycle_result.soh_fraction)
    @test near(cs.D_max, cycle_result.damage)
    @test near(cs.T_max_K, cycle_result.temperature)

    damage, displacement = rows_by_step("cohesive_damage.csv"), rows_by_step("displacement.csv")
    stress, gp = rows_by_step("bulk_stress.csv"), rows_by_step("cohesive_gp_history.csv")
    @test all(ismissing(r.separation_n_m) && r.D == r.D_visc == 0.0 && !r.fractured for r in damage[0])
    @test all(r.ux_m == r.uy_m == 0.0 for r in displacement[0])
    @test !haskey(gp, 0) && !haskey(stress, 0)
    expected_step = 1
    for (label, ph) in zip(phases, phase_results)
        @test ph.duration == getproperty(times, Symbol(label))
        sr = ph.solve_result
        local_times = vec(sr["time [s]"])
        for k in 2:length(local_times)
            step = steps[expected_step+1]
            t = local_times[k]
            @test (step.cycle, step.phase) == (1, label)
            @test step.converged && step.mechanics_initialized
            @test near(step.phase_time_s, t) && near(step.time_s, ph.t_start+t)
            @test step.mechanical_dt_s > 0 && near(step.mechanical_dt_s, t-local_times[k-1])
            for (table, id, mappings) in (
                    (damage, :element, ((:D,"czm damage [0-1]"),
                        (:separation_n_m,"czm separation normal [m]"), (:separation_t_m,"czm separation tangent [m]"),
                        (:traction_n_Pa,"czm traction normal [Pa]"), (:traction_t_Pa,"czm traction tangent [Pa]"))),
                    (displacement, :node, ((:ux_m,"czm displacement x [m]"), (:uy_m,"czm displacement y [m]"))),
                    (stress, :element, ((:sigma_xx_Pa,"diffusion stress xx [Pa]"), (:sigma_yy_Pa,"diffusion stress yy [Pa]"),
                        (:sigma_xy_Pa,"diffusion stress xy [Pa]"), (:von_Mises_Pa,"diffusion stress vonMises [Pa]"))))
                if table === stress && !haskey(sr, "diffusion stress xx [Pa]")
                    @test !haskey(stress, step.step)
                    continue
                end
                field = table[step.step]
                @test length(field) == size(sr[last(first(mappings))],1)
                for (i,r) in enumerate(field)
                    @test (r.cycle,r.phase,r.step,r.time_s) == (1,label,step.step,step.time_s)
                    @test getproperty(r,id) == i
                    @test all(near(getproperty(r,col), sr[key][i,k]) for (col,key) in mappings)
                end
            end
            @test near(step.D_max, maximum(sr["czm damage [0-1]"][:,k]))
            expected_step += 1
        end
        mech = ph.final_state.mech
        final_step = expected_step-1
        @test [(r.element, r.gp) for r in gp[final_step]] ==
            [(e,g) for e in axes(mech.gp_damage_states,1) for g in axes(mech.gp_damage_states,2)]
        for r in gp[final_step]
            state = mech.gp_damage_states[r.element,r.gp]
            @test (r.D,r.D_visc,r.fractured,r.accumulated_damage) ==
                (state.D,state.D_visc,state.fractured,state.accumulated_damage)
            @test near(r.delta_max_n_m,state.δ_max_n*scale.δ_czm)
            @test near(r.delta_max_t_m,state.δ_max_t*scale.δ_czm)
            @test near(r.delta_max_eff_m,state.δ_max_eff*scale.δ_czm)
        end
    end
    @test expected_step == length(steps)
    @test sort!(collect(keys(damage))) == 0:expected_step-1
    @test sort!(collect(keys(displacement))) == 0:expected_step-1
    @test sort!(collect(keys(gp))) == 1:expected_step-1
    @test length(rows("element_map.csv")) == length(mesh.mechanical.cohesive_elements)

    if mode == "czm_cycling"
        @test readline(joinpath(dir, "element_currents.csv")) == "cycle,phase,time_s,elem_id,normalized_full_material_current"
        for (filename,key,id,value) in (("node_temperature.csv","thermal2D temperature at nodes [K]",:node_id,:T_K),
                                        ("element_currents.csv","thermal2D element normalized full-material current",:elem_id,:normalized_full_material_current))
            actual = rows(filename)
            offset = 0
            for (label,ph) in zip(phases,phase_results)
                raw = ph.solve_result[key]
                ts = vec(ph.solve_result["time [s]"])
                for k in axes(raw,2), j in axes(raw,1)
                    offset += 1
                    row = actual[offset]
                    @test row.cycle == 1 && row.phase == label && getproperty(row,id) == j
                    @test near(row.time_s, ph.t_start+ts[k]) && near(getproperty(row,value),raw[j,k])
                end
            end
            @test offset == length(actual)
        end
        strain = rows_by_step("element_strain.csv")
        cm = mesh.mechanical
        @test sort!(collect(keys(strain))) == 0:expected_step-1
        for step in steps
            u = reduce(vcat, ([r.ux_m/scale.L,r.uy_m/scale.L] for r in displacement[step.step]))
            eps_xx, eps_yy, gam_xy = JuBat.recover_bulk_strain(cm.node, cm.bulk_element, u)
            @test length(strain[step.step]) == length(eps_xx)
            for (j,r) in enumerate(strain[step.step])
                @test (r.cycle,r.phase,r.step,r.time_s,r.elem_id) == (1,step.phase,step.step,step.time_s,j)
                @test near(r.eps_xx,eps_xx[j]) && near(r.eps_yy,eps_yy[j]) && near(r.gam_xy,gam_xy[j])
            end
        end
    else
        manifest = Dict(r.key => string(r.value) for r in rows("case_manifest.csv"))
        max_damage = maximum(r.D_max for r in steps[2:end])
        selected = first(r for r in steps[2:end] if r.D_max >= 0.999*max_damage)
        @test near(parse(Float64,manifest["t_sel_s"]), selected.time_s)
        @test manifest["phase_sel"] == selected.phase
        @test getproperty.(rows("cloud_damage.csv"), :D) == getproperty.(damage[selected.step], :D)
        ph = phase_results[findfirst(==(selected.phase),collect(phases))]
        ts = ph.t_start .+ vec(ph.solve_result["time [s]"])
        k = only(findall(==(selected.time_s), ts))
        @test all(near.(getproperty.(rows("cloud_temperature.csv"), :T_K), ph.solve_result["thermal2D temperature at nodes [K]"][:,k]))
        @test readline(joinpath(dir, "cloud_current.csv")) == "elem_id,normalized_full_material_current"
        @test all(near.(getproperty.(rows("cloud_current.csv"), :normalized_full_material_current), ph.solve_result["thermal2D element normalized full-material current"][:,k]))
        @test length(rows("mesh_nodes.csv")) == mesh.thermal.nlen
        @test length(rows("mesh_elements.csv")) == size(mesh.thermal.element,1)
        @test !isempty(rows("tab_nodes.csv"))
    end
    common_tables = ("mechanical_steps.csv", "displacement.csv", "bulk_stress.csv", "cohesive_damage.csv",
        "bulk_plastic_history.csv", "cohesive_gp_history.csv", "cycle_summary.csv", "element_map.csv", "phase_summary.csv")
    example_tables = if mode == "czm_cycling"
        ("element_currents.csv", "element_strain.csv", "mechanical_boundary.csv", "node_temperature.csv", "thermal_parameters.csv")
    else
        ("case_manifest.csv", "cloud_current.csv", "cloud_damage.csv", "cloud_temperature.csv",
            "mesh_elements.csv", "mesh_nodes.csv", "tab_nodes.csv")
    end
    @test Set(filter(endswith(".csv"), readdir(dir))) == Set((common_tables..., example_tables...))
end
println("CSV_TIMELINE_VALIDATED ", dir)
