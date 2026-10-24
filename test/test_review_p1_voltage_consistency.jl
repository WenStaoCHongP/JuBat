# Capture the real first-phase failure and compare public functions at that state.
using Test, LinearAlgebra, Statistics, Serialization, TOML, Printf
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))

const OUT_VOLTAGE = normpath(joinpath(@__DIR__, "..", "output", "test_review_p1_voltage_consistency"))
const VOLTAGE_FIXTURE = joinpath(@__DIR__, "fixtures", "review_p1_voltage_consistency", "state.jls")
onevalue(x::Number) = Float64(x)
onevalue(x::AbstractArray) = Float64(only(x))

function voltage_example_case()
    # Exact physical configuration of cycling_electrochem_thermal.main; use
    # its production setup functions, not a substitute model or solver.
    p = JuBat.ChooseCell("Jellyroll")
    p.cell.v_l = 2.5; p.cell.v_h = 4.2
    o = JuBat.Option()
    o.model = "SPMe"; o.Nn = 10; o.Ns = 5; o.Np = 10
    o.Nrn = 10; o.Nrp = 10; o.gsorder = 2; o.dimension = 1
    o.mechanicalmodel = "full"; o.dtType = "auto"; o.jacobi = "update"
    o.solveType = "Crank-Nicolson"; o.thermal_enabled = true
    o.thermalmodel = "distributed2D"; o.thermal_dim = "2D"
    o.cool_method = "tab"; o.czm.enabled = false; o.per_element_spme = true
    o.Current = _ -> 5.0
    c = JuBat.SetCase(p, o)
    md = JuBat.jellyroll_collector_seed_mesh(c.param; nθ=40, gsorder=2)
    JuBat.setup_thermal2D_mesh(c, md)
end

function capture_voltage_failure()
    c = voltage_example_case()
    JuBat.apply_initial_soc!(c, c.param_dim, 0.65)
    initial = (y=copy(JuBat.ModelInitialisation_MultiSPMe(c)), mech=nothing, t_global=0.0)
    # solve_cycling publishes this actual initial continuation record before
    # calling its first phase; preserve that caller contract for observation.
    variables = Dict{String,Any}("accepted" => deepcopy(initial))
    attempt = Ref{Any}(nothing)
    consumed = Ref{Any}(nothing)
    failure = ""
    observer = function(event)
        if event.kind == :attempt_begin
            attempt[] = event
        end
    end
    old_observer = JuBat.branch_consumption_observer[]
    try
        JuBat.branch_consumption_observer[] = event -> begin
            consumed[] = (event=deepcopy(event), accepted=deepcopy(variables["accepted"]),
                          attempt=deepcopy(attempt[]))
        end
        # This is solve_cycling's exact first-phase call with the existing
        # observation keyword. It neither bypasses CallModel's guard nor
        # changes phase, material, initial state, tolerance or budget.
        JuBat.solve_phase(c, JuBat.PHASE_DISCHARGE, 0.01, initial;
            dt_range=[0.01, 0.01], variables=variables, czm_snapshots=nothing,
            czm_cycle=1, czm_phase="discharge", chemical_step_observer=observer)
    catch err
        failure = sprint(showerror, err)
        println("VOLTAGE_CAPTURE_FAILURE=", failure)
        occursin("MultiSPMe local voltage mismatch", failure) || rethrow()
    finally
        JuBat.branch_consumption_observer[] = old_observer
    end
    isempty(failure) && error("specified project environment did not reproduce the voltage failure")
    consumed[] === nothing && error("failure occurred before branch consumption was observed")
    record = (case=c, initial=initial, consumed=consumed[], failure=failure,
              active_project=Base.active_project(), version=string(VERSION))
    serialize(joinpath(OUT_VOLTAGE, "failure_state.bin"), record)
    record
end

function compare_voltage_state(record)
    c = record.case; saved = record.consumed; event = saved.event
    t = event.t; y = saved.accepted.y
    ne = size(c.mesh["thermal2D"].element, 1)
    nchem = c.index["SPMe chemical block length"]
    local_y = [copy(y[(e - 1) * nchem + 1:e * nchem]) for e in 1:ne]
    variables = JuBat.StandardVariables(c, 1)
    vars, currents, vc = JuBat.solve_branch_currents(c, variables, mean(local_y),
        t, event.I_total, event.areas, event.Te_prev, nothing;
        D_elem=event.D_elem, yt_chem=local_y)
    # Replayed diagnostics are explicitly distinguished from the actual event.
    @test vc == event.Vc
    @test currents == event.I_e
    rows = Vector{NamedTuple}(undef, ne)
    for e in 1:ne
        yt = local_y[e]; temperature = event.Te_prev[e]; current = currents[e]
        ws = JuBat.create_element_workspace(c)
        base = JuBat.SPMe_variables(c, yt, t; I_app=current, T_e=temperature, workspace=ws)
        vbase = base["cell voltage"]
        pref = JuBat.compute_prefactors(base, c.param, c.mesh["negative electrode"],
            c.mesh["positive electrode"], c.mesh["separator"])
        coeff = JuBat.compute_element_coefficients(temperature, c.param, pref, c.param.cell.T0)
        vb = JuBat.branch_voltage(coeff, current)
        sn = onevalue(JuBat.Calstressdisp(c.param.NE, c.mesh["negative particle"],
            base["negative particle lithium concentration"], temperature)[2])
        sp = onevalue(JuBat.Calstressdisp(c.param.PE, c.mesh["positive particle"],
            base["positive particle lithium concentration"], temperature)[2])
        delta = (2 / 3) * (sn * c.param.NE.Omega - sp * c.param.PE.Omega)
        stressed = JuBat.Mechanicaloutput(c, base)
        vm = stressed["cell voltage"]
        _, _, _, actual = JuBat.SPMe_element(c, yt, t, e;
            I_e=current, T_e=temperature, jacobi="update",
            workspace=JuBat.create_element_workspace(c))
        rows[e] = (branch=e, active=event.active_mask[e] == 1.0,
            I_density=current, I_branch_A=event.I_branch[e], T=temperature,
            C1=onevalue(coeff.C1), C2=onevalue(coeff.C2),
            alpha_p=onevalue(coeff.alpha_p), alpha_n=onevalue(coeff.alpha_n), C5=onevalue(coeff.C5),
            Vc=vc, Vbranch=vb, Vbase=vbase, Vmechanical=vm, Velement=actual["cell voltage"],
            sigma_n=sn, sigma_p=sp, Omega_n=c.param.NE.Omega, Omega_p=c.param.PE.Omega,
            stress_delta=delta, base_minus_branch=vbase-vb,
            mechanical_minus_base=vm-vbase, element_minus_mechanical=actual["cell voltage"]-vm,
            stress_identity_error=(vm-vbase)-delta,
            branch_residual=vb-vc, local_residual=actual["cell voltage"]-vc)
    end
    open(joinpath(OUT_VOLTAGE, "branch_components.csv"), "w") do io
        println(io, join(string.(keys(first(rows))), ","))
        for row in rows
            println(io, join(values(row), ","))
        end
    end
    active = filter(r -> r.active, rows)
    worst = active[argmax(abs.([r.local_residual for r in active]))]
    attempt = saved.attempt
    summary = Dict{String,Any}(
        "active_project" => record.active_project, "julia_version" => record.version,
        "failure" => record.failure, "t_normalized" => t, "t_eval_s" => t*c.param.scale.t0,
        "accepted_t_global_s" => saved.accepted.t_global,
        "attempt_trial_idx" => attempt.trial_idx,
        "attempt_t_start_s" => attempt.t_start*c.param.scale.t0,
        "attempt_t_candidate_s" => attempt.t_end*c.param.scale.t0,
        "elements" => ne, "nodes" => c.mesh["thermal2D"].nlen,
        "chemical_block_length" => nchem, "state_length" => length(y),
        "separator_indices" => c.index["electrolyte lithium concentration in separator"],
        "replay_diagnostics" => Dict("status" => vars["thermal2D Vsolve status"],
            "converged" => vars["thermal2D Vsolve converged"],
            "iterations" => vars["thermal2D Vsolve iters"],
            "active_elements" => vars["thermal2D n_active_elements"],
            "Vc_actual_equal" => vc == event.Vc, "I_actual_equal" => currents == event.I_e,
            "current_residual" => sum(vars["thermal2D branch area factor"] .* currents) - event.I_total,
            "max_branch_residual" => maximum(abs(r.branch_residual) for r in active)),
        "component_errors" => Dict(
            "max_base_minus_branch" => maximum(abs(r.base_minus_branch) for r in active),
            "max_element_minus_mechanical" => maximum(abs(r.element_minus_mechanical) for r in active),
            "max_stress_identity_error" => maximum(abs(r.stress_identity_error) for r in active),
            "max_stress_delta" => maximum(abs(r.stress_delta) for r in active),
            "max_local_residual" => maximum(abs(r.local_residual) for r in active)),
        "worst_branch" => Dict(string(k) => v for (k,v) in pairs(worst)))
    open(joinpath(OUT_VOLTAGE, "diagnosis.toml"), "w") do io
        TOML.print(io, summary)
    end
    println("VOLTAGE_DIAGNOSIS ", summary)
    @testset "same-state omitted particle-stress voltage diagnosis" begin
        @test maximum(abs(r.base_minus_branch) for r in active) <= 2e-12
        @test all(r -> r.Velement == r.Vmechanical, rows)
        # The comparison tolerance here is an arithmetic identity bound;
        # it does not alter the production 1e-8 voltage guard or Newton limits.
        @test all(r -> abs(r.stress_identity_error) <= 64eps(max(abs(r.Vbase), abs(r.Vmechanical))), rows)
        @test maximum(abs(r.branch_residual) for r in active) <= 1e-8
        @test maximum(abs(r.local_residual) for r in active) > 1e-8
        @test ne == 841 && c.mesh["thermal2D"].nlen == 882
        @test length(y) == ne*nchem + c.mesh["thermal2D"].nlen
    end
end

function instant_voltage_check(c, y, t, label)
    mesh = c.mesh["thermal2D"]
    ne = size(mesh.element, 1); nchem = c.index["SPMe chemical block length"]
    local_y = [copy(y[(e-1)*nchem+1:e*nchem]) for e in 1:ne]
    temperatures = JuBat.get_thermal_dofs(y, c)
    te = [mean(temperatures[mesh.element[e,:]]) for e in 1:ne]
    areas = c.mesh["thermal2D element area"]
    total = c.opt.Current(t*c.param.scale.t0)/c.param.scale.I_typ
    vars, currents, vc = JuBat.solve_branch_currents(c, JuBat.StandardVariables(c,1),
        mean(local_y), t, total, areas, te, nothing; D_elem=nothing, yt_chem=local_y)
    local_v = zeros(ne); zero_v = zeros(ne); delta = zeros(ne); derivative = zeros(ne)
    stress_types = Set{String}()
    for e in 1:ne
        _, _, _, v = JuBat.SPMe_element(c, local_y[e], t, e;
            I_e=currents[e], T_e=te[e], jacobi="update",
            workspace=JuBat.create_element_workspace(c))
        local_v[e] = v["cell voltage"]
        pref = JuBat.compute_prefactors(v, c.param, c.mesh["negative electrode"],
            c.mesh["positive electrode"], c.mesh["separator"])
        coeff = JuBat.compute_element_coefficients(te[e], c.param, pref, c.param.cell.T0)
        derivative[e] = JuBat.branch_dVdI(coeff, currents[e])
        _, _, _, z = JuBat.SPMe_element(c, local_y[e], t, e;
            I_e=0.0, T_e=te[e], jacobi="update",
            workspace=JuBat.create_element_workspace(c))
        zero_v[e] = z["cell voltage"]
        if c.opt.mechanicalmodel == "full"
            sn = v["negative particle surface tangential stress"]
            sp = v["positive particle surface tangential stress"]
            push!(stress_types, string(typeof(sn))); push!(stress_types, string(typeof(sp)))
            delta[e] = (2/3)*(onevalue(sn)*c.param.NE.Omega-onevalue(sp)*c.param.PE.Omega)
        end
    end
    active = vars["thermal2D active_mask"] .== 1.0
    metrics = Dict{String,Any}("mode" => c.opt.mechanicalmodel,
        "max_local_residual" => maximum(abs.(local_v[active].-vc)),
        "current_residual" => sum(vars["thermal2D branch area factor"].*currents)-total,
        "max_zero_current_C1_error" => maximum(abs.(zero_v.-vars["thermal2D element OCV"]./c.param.scale.phi)),
        "stress_delta_range" => maximum(delta)-minimum(delta),
        "first_stress_delta" => first(delta), "other_stress_delta_max" => maximum(delta[2:end]),
        "max_dVdI" => maximum(derivative),
        "max_stress_delta" => maximum(abs.(delta)), "stress_types" => sort!(collect(stress_types)),
        "current_density_range" => maximum(currents)-minimum(currents),
        "status" => vars["thermal2D Vsolve status"], "converged" => vars["thermal2D Vsolve converged"],
        "iterations" => vars["thermal2D Vsolve iters"], "Vc" => vc)
    println("VOLTAGE_SCENARIO ", label, " ", metrics)
    (; metrics, currents, vc)
end

function voltage_regressions(record)
    full = record.case; none = deepcopy(full); none.opt.mechanicalmodel = "none"
    saved = record.consumed; t = saved.event.t
    frozen_full = instant_voltage_check(full, saved.accepted.y, t, "frozen_full")
    frozen_none = instant_voltage_check(none, saved.accepted.y, t, "frozen_none")
    uniform_full = instant_voltage_check(full, record.initial.y, 0.0, "uniform_full")
    uniform_none = instant_voltage_check(none, record.initial.y, 0.0, "uniform_none")
    heterogeneous = copy(record.initial.y)
    indices = full.index["negative particle lithium concentration"]
    radial = vec(full.mesh["negative particle"].node)
    # Explicit valid interior perturbation of branch 1 only. Surface value,
    # electrolyte, temperature and actual mesh/area weights remain unchanged.
    # This fixture changes that branch's inventory; it is not a cycle update.
    bump = 1e-6 .* (1 .- (radial./maximum(radial)).^2)
    heterogeneous[indices] .+= bump
    hetero_full = instant_voltage_check(full, heterogeneous, 0.0, "heterogeneous_full")
    hetero_none = instant_voltage_check(none, heterogeneous, 0.0, "heterogeneous_none")
    cases = (frozen_full=frozen_full, frozen_none=frozen_none,
        uniform_full=uniform_full, uniform_none=uniform_none,
        heterogeneous_full=hetero_full, heterogeneous_none=hetero_none)
    open(joinpath(OUT_VOLTAGE, "regression_metrics.toml"), "w") do io
        TOML.print(io, Dict(string(k)=>v.metrics for (k,v) in pairs(cases)))
    end
    @testset "particle stress and branch voltage use the same physical state" begin
        @test heterogeneous[indices[end]] == record.initial.y[indices[end]]
        @test all(x -> isfinite(x) && 0 < x < 1, heterogeneous[indices])
        @test frozen_none.vc == saved.event.Vc
        @test frozen_none.currents == saved.event.I_e
        for (name, result) in pairs(cases)
            @test result.metrics["max_local_residual"] <= 1e-8
            @test abs(result.metrics["current_residual"]) <= 1e-10
            @test result.metrics["max_zero_current_C1_error"] <= 2e-12
            @test result.metrics["status"] == 3.0 && result.metrics["converged"] == 1.0
            if endswith(string(name), "full")
                @test result.metrics["stress_types"] == ["Float64"]
            end
        end
        @test uniform_full.metrics["max_stress_delta"] <= 2e-12
        @test abs(uniform_full.vc-uniform_none.vc) <= 2e-12
        @test hetero_full.metrics["stress_delta_range"] > 1e-8
        @test hetero_full.metrics["first_stress_delta"] > hetero_full.metrics["other_stress_delta_max"]
        @test hetero_full.metrics["max_dVdI"] < 0
        @test hetero_full.metrics["current_density_range"] > 1e-10
        @test first(hetero_full.currents) > maximum(hetero_full.currents[2:end])
        @test all(==(1.0), hetero_none.currents)
    end
end

mkpath(OUT_VOLTAGE)
mode = only(ARGS)
if mode == "capture"
    compare_voltage_state(capture_voltage_failure())
elseif mode == "replay"
    compare_voltage_state(deserialize(joinpath(OUT_VOLTAGE, "failure_state.bin")))
elseif mode == "regression"
    c = voltage_example_case()
    JuBat.apply_initial_soc!(c, c.param_dim, 0.65)
    data = deserialize(VOLTAGE_FIXTURE)
    voltage_regressions(merge(data, (case=c,)))
elseif mode == "prepare-fixture"
    # One-time extraction from the immutable historical capture. Prime the
    # real parameter definitions so Julia can decode its old Case closures;
    # the reusable fixture itself contains only arrays/scalars/NamedTuples.
    voltage_example_case()
    historical = deserialize(joinpath(OUT_VOLTAGE, "failure_state.bin"))
    data = (initial=historical.initial, consumed=historical.consumed,
        failure=historical.failure, active_project=historical.active_project, version=historical.version)
    mkpath(dirname(VOLTAGE_FIXTURE))
    isfile(VOLTAGE_FIXTURE) && error("fixture exists; do not overwrite frozen input")
    serialize(VOLTAGE_FIXTURE, data)
    println("VOLTAGE_FIXTURE_PREPARED=", VOLTAGE_FIXTURE)
else
    error("expected capture, replay, regression or prepare-fixture")
end
