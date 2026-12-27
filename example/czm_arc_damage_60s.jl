# 60 s 柱面弧长起损算例。传入 --control 使用原始强度。
include(joinpath(@__DIR__, "../src/JuBat.jl"))
using .JuBat
using CSV, LinearAlgebra

function run_case(control, outdir)
    p = JuBat.ChooseCell("Jellyroll")
    p.cell.v_l, p.cell.v_h = 2.5, 4.2
    ncc = p.NCC
    if !control
        # 为在 60 s 内触发起损而设置的数值参数。保留 PCC 及其参考尺度。
        ncc.σ_max = ncc.τ_max = 202620.0
        ncc.δ_0 = ncc.σ_max / ncc.K_n
        ncc.δ_0_t = ncc.τ_max / ncc.K_t
        ncc.δ_c = 2 * ncc.G_c / ncc.σ_max
        ncc.δ_c_t = 2 * ncc.G_c_t / ncc.τ_max
    end
    opt = JuBat.Option()
    opt.Current = t -> 5.0
    opt.model = "SPMe"
    opt.Nn, opt.Ns, opt.Np = 10, 5, 10
    opt.Nrn, opt.Nrp = 10, 10
    opt.gsorder, opt.dimension = 2, 1
    opt.mechanicalmodel = "none"
    opt.time, opt.dt = [0.0, 60.0], [0.5, 10.0]
    opt.dtType, opt.jacobi, opt.solveType = "auto", "update", "Crank-Nicolson"
    opt.thermal_enabled = true
    opt.thermalmodel, opt.thermal_dim, opt.cool_method = "distributed2D", "2D", "surface"
    opt.per_element_spme = true
    opt.debug_coupling = true
    opt.debug_log_path = joinpath(outdir, "simple_coupling_debug.log")
    opt.output_dir = outdir
    z = opt.czm
    z.enabled, z.model, z.iter_method = true, "mix", "arc_length"
    z.fix_inner, z.geo_nonlinear, z.j2_plasticity, z.viscous_enabled = false, false, false, false
    z.load_steps, z.max_iter, z.tol = 10, 100, 1e-3
    println("output=", outdir, " Julia=", VERSION, " threads=", Threads.nthreads(),
        " BLAS=", BLAS.get_num_threads(), " corrector=", ENV["JUBAT_ARC_CORRECTOR"])
    println("NCC [Pa, Pa/m, J/m², m, m] ", (ncc.σ_max, ncc.K_n, ncc.G_c, ncc.δ_0, ncc.δ_c))
    case = JuBat.SetCase(p, opt)
    seed = JuBat.jellyroll_collector_seed_mesh(case.param; nθ=20, czm_enabled=true, gsorder=2)
    case = JuBat.setup_thermal2D_mesh(case, seed)
    sub = seed.czm_submesh
    mesh = JuBat.create_czm_mesh(sub, case.mesh["thermal2D"]; separator_interface=z.separator_interface)
    case.mesh["czm"] = mesh
    case.mesh["mechanical boundary nodes"] = (
        bonded=JuBat.mechanical_boundary_nodes(sub.mesh_bonded, sub.mesh_bonded.element, sub, case.param),
        czm=JuBat.mechanical_boundary_nodes(mesh, mesh.bulk_element, sub, case.param))
    start = time_ns()
    result = JuBat.Solve(case)
    elapsed = (time_ns() - start) * 1e-9
    @assert result["termination_reason"] == "time_limit" && last(result["time [s]"]) == 60
    println("time_limit 60 s, V=", extrema(result["cell voltage [V]"]),
        " end_V=", last(result["cell voltage [V]"]), " peak_K=", maximum(result["temperature [K]"]),
        " Solve_s=", elapsed, " CZM_s=", result["timing CZM model total [s]"])
    steps = CSV.File(joinpath(outdir, "mechanical_steps.csv"))
    @assert first(steps).step == 0 && last(steps).time_s == 60
    @assert all(s -> s.converged && s.mechanics_initialized && s.method == "arc_length", steps[2:end])
    println("steps=", length(steps)-1, " iterations=", sum(s.iterations for s in steps[2:end]),
        " final_element_D=", last(steps).D_max, " final_GP_D=", last(steps).D_max_GP,
        " fractured_elements=", last(result["czm n_fractured"]))
    gp = CSV.File(joinpath(outdir, "cohesive_gp_history.csv"))
    rows = filter(r -> mesh.cohesive_elements[r.element].interface_type == :NE_NCC, gp)
    peak = maximum(r.delta_max_eff_m for r in rows)
    println("NCC_peak_m=", peak)
    if control
        @assert all(r -> iszero(r.D), gp)
        println("elastic_equivalent_Pa=", peak * ncc.K_n)
        for step in steps[2:end]
            opening = maximum(r.delta_max_eff_m for r in rows if r.step == step.step)
            println("t=", step.time_s, " NCC_elastic_Pa=", opening * ncc.K_n)
        end
        return
    end
    onset = findfirst(s -> !ismissing(s.D_max_GP) && s.D_max_GP > 0, steps)
    onset === nothing && error("60 s 内未观察到接受态积分点损伤")
    @assert onset > 2 && onset < length(steps) && iszero(steps[onset-1].D_max_GP)
    previous = zeros(length(mesh.cohesive_elements), 2)
    for r in gp
        @assert previous[r.element, r.gp] <= r.D == r.D_visc <= 1
        previous[r.element, r.gp] = r.D
    end
    for step in (steps[onset], last(steps))
        hit = argmax(r -> r.D, (r for r in gp if r.step == step.step))
        element = mesh.cohesive_elements[hit.element]
        @assert element.interface_type == :NE_NCC
        println("step=", step.step, " t=", step.time_s, " interface=", element.interface_type,
            " element=", hit.element, " gp=", hit.gp, " nodes=", element.nodes_bottom,
            " GP_D=", hit.D, " element_D_max=", step.D_max)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) || ARGS == ["--control"] || error("expected --control or no arguments")
    ENV["JUBAT_ARC_CORRECTOR"] = "split"
    root = joinpath(@__DIR__, "..", "output", "czm_arc_damage_60s")
    mkpath(root)
    run_case(!isempty(ARGS), mktempdir(root; cleanup=false))
end
