# 十布局单次放电 + 静置。只走原生 Solve 半循环。必须指定一个不存在的批次目录。
# julia -t1 --startup-file=no --project=. example/czm_tab_halfcycle.jl --out=D:/.../short --layouts=B2,C6 --discharge-s=60 --rest-s=20
# --layouts=all --assemble-only 只装配十组。省略时长的积分工况为 1800 + 600 s。
using LinearAlgebra, Serialization, SHA, SparseArrays
const HC_ROOT = dirname(Base.active_project())
include(joinpath(HC_ROOT, "example", "czm_tab_discharge_n20.jl"))
const HC_LAYOUTS = (A1="count_1_start", A2="count_1", A3="count_1_end",
    B1="count_2", B2="count_2_start_end", B3="count_2_mid_end",
    C3="count_3", C4="count_4", C5="count_5", C6="count_6")
const HC_KEYS = "layout,cycle,phase,step,time_s"
hc_row(io, prefix, args...) = JuBat.write_mechanical_csv_row(io, prefix, args)
function hc_digest(x)
    buf = IOBuffer()
    serialize(buf, x)
    bytes2hex(sha256(take!(buf)))
end
include(joinpath(@__DIR__, "czm_tab_halfcycle_fields.jl"))
include(joinpath(@__DIR__, "czm_tab_halfcycle_interfaces.jl"))

function hc_options(args)
    opts = Dict("n-theta"=>"80", "dt"=>"1,10", "discharge-s"=>"1800", "rest-s"=>"600",
        "interface"=>"research", "initial"=>"soc65", "out"=>"", "layouts"=>"")
    seen = Set{String}()
    for a in args
        key, val = a == "--assemble-only" ? ("assemble-only", "") : begin
            startswith(a, "--") && occursin('=', a) || error("expected --key=value, got $a")
            k, v = split(a[3:end], '='; limit=2)
            haskey(opts, k) && !isempty(v) || error("invalid option $a")
            k, v
        end
        key in seen && error("repeated option --$key")
        push!(seen, key)
        opts[key] = val
    end
    all(k -> !isempty(opts[k]), ("layouts","out")) || error("--layouts=all or --layouts=B2,C6 and --out=<new directory> required")
    ids = opts["layouts"] == "all" ? collect(keys(HC_LAYOUTS)) : Symbol.(split(opts["layouts"], ','))
    allunique(ids) && all(k -> haskey(HC_LAYOUTS,k), ids) || error("invalid/duplicate layout $ids")
    n = parse(Int, opts["n-theta"])
    dt = parse.(Float64, split(opts["dt"], ','))
    phase = (discharge=parse(Float64,opts["discharge-s"]), rest1=parse(Float64,opts["rest-s"]), charge=0., rest2=0.)
    length(dt)==2 && 0 < dt[1] <= dt[2] && isfinite(dt[2]) || error("--dt=min_s,max_s must be positive and ordered")
    n > 0 && all(x -> isfinite(x) && x>0, (phase.discharge,phase.rest1)) || error("invalid n-theta or phase duration")
    initial, interface = opts["initial"], opts["interface"]
    initial in ("soc65","ocv42") || error("initial must be soc65 or ocv42")
    interface in ("research","material") || error("interface must be research or material")
    return (; ids, n, dt, phase, initial, interface, root=abspath(opts["out"]), assemble=haskey(opts,"assemble-only"))
end

function hc_template(cfg)
    p = JuBat.ChooseCell("Jellyroll_pyecn")
    soc = cfg.initial == "soc65" ? 0.65 : first(tab_discharge_initial_soc(p,4.2))
    seed = JuBat.jellyroll_collector_seed_mesh(JuBat.NormaliseParam(deepcopy(p)); nθ=cfg.n, gsorder=2, czm_enabled=true)
    return (; p, soc, seed)
end

function hc_setup(cfg, tpl, id)
    (; p, seed, soc) = tpl
    idx = findfirst(==(id), keys(HC_LAYOUTS))
    layout = only(filter(x -> x.name == HC_LAYOUTS[id], TAB_COUNT_LAYOUTS))
    count = length(layout.arc_fractions)
    width = TAB_COUNT_WIDTH/count
    pos = tab_count_welds(layout.arc_fractions, seed.theta, p, width).anchors
    tc = TabCase(idx, "halfcycle", count, width, L_BASE, :t50, nothing, layout.name)
    # Same per-property ratios as build_tab_study_case. Material uses the untouched dimensional triplets.
    pcc = (6.670e6,2.4e16,2.50)
    ncc = (92e6*(pcc[1]/82e6),1.2e17*(pcc[2]/2.4e17),6.2*(pcc[3]/25.3))
    research = cfg.interface == "research"
    h = p.cell.h*p.cell.cooling_surface/(count*width*L_BASE)
    setup = build_tab_case(tc, pos, h, cfg.root, seed; n_theta=cfg.n, n_cycles=1, iter_method="gp_basic",
        tau_seconds="5", mixing_heat=true, cell_type="Jellyroll_pyecn", param_dim=deepcopy(p),
        pcc_interface=research ? pcc : nothing, ncc_interface=research ? ncc : nothing,
        negative_angles=Float64[], contact_resistance=true, foil_collection=true,
        foil_negative_return=:equipotential, initial_soc=soc, casedir=joinpath(cfg.root,string(id)),
        phase_times=cfg.phase, dt_cycle=copy(cfg.dt))
    (; case, cycle_opt) = setup
    cycle_opt.half_cycle = true
    cycle_opt.charge_first = cycle_opt.verbose = false
    opt = case.opt
    opt.cycle = cycle_opt
    opt.output_fields = JuBat.available_result_fields(case)
    opt.output_cycles = [1]
    opt.output_snapshots = [(cycle=1, phase=:rest1, times=[0.0,:end]),(cycle=1, phase=:discharge, times=[:end])]
    z = opt.czm
    @assert opt.Current(0.) == 5 && opt.cool_method=="tab" && opt.mix && opt.foil_collection_enabled
    @assert opt.foil_collection_negative_return===:equipotential && isempty(case.param_dim.tab.theta_neg)
    @assert opt.dtType=="auto" && opt.outputType=="auto" && opt.solveType=="Crank-Nicolson"
    @assert z.contact_resistance_enabled && z.model=="mix" && z.iter_method=="gp_basic" && z.viscous_tau==5 && z.viscous_enabled
    @assert z.plane_assumption===:plane_stress && z.separator_interface===:merged && z.outer_bc===:fixed_xy
    @assert !z.fix_inner && z.start_bc===:none && z.end_bc===:fixed && !z.winding_prestress && !z.j2_plasticity && !z.geo_nonlinear
    @assert !setup.mechanical_seed.mechanics_initialized
    return (; setup..., id, layout)
end

function hc_sources(cfg, args)
    root = cfg.root
    open(joinpath(root,"run.txt"),"w") do io
        println(io, "Julia ", VERSION, " threads=", Threads.nthreads(), " BLAS=",BLAS.get_num_threads())
        println(io, "project=", Base.active_project(), "\nentry=",@__FILE__)
        println(io, "args=",repr(args), "\nconfig=",cfg)
        println(io, "JUBAT_CZM_MAX_ITER=",get(ENV,"JUBAT_CZM_MAX_ITER",""))
        if ispath(joinpath(HC_ROOT,".git"))
            println(io, read(Cmd(["git","-C",HC_ROOT,"rev-parse","HEAD"]),String))
            println(io, read(Cmd(["git","-C",HC_ROOT,"status","--short","--branch","--","src","example","Project.toml","Manifest.toml"]),String))
        end
    end
    files = [joinpath(HC_ROOT,"Project.toml"),joinpath(HC_ROOT,"Manifest.toml")]
    for (dir,_,names) in walkdir(joinpath(HC_ROOT,"src")), f in names
        endswith(f,".jl") && push!(files, joinpath(dir,f))
    end
    for file in ("czm_tab_discharge_n20.jl","czm_tab_halfcycle_common.jl","czm_tab_discharge_csv.jl",
            "czm_tab_study_n20.jl","czm_cycling_n20.jl","cycling_csv_time.jl","tab_count_layouts.jl")
        push!(files,joinpath(HC_ROOT,"example",file))
    end
    append!(files, [@__FILE__, joinpath(@__DIR__,"czm_tab_halfcycle_fields.jl"),joinpath(@__DIR__,"czm_tab_halfcycle_interfaces.jl")])
    open(joinpath(root,"inputs.sha256"),"w") do io
        for file in files
            println(io,bytes2hex(open(sha256,file)), "  ",relpath(file,HC_ROOT))
        end
    end
end

function hc_solve(setup, geo)
    (; case, casedir, id, mechanical_seed) = setup
    vars = Dict{String,Any}()
    offset = 0
    endpoint = nothing
    carry = zeros(length(geo.vol))
    open(joinpath(casedir,"phase_trace.csv"),"w") do io
        println(io,"layout,cycle,phase,event,step,time_s,initialized,y_sha256,mech_sha256,load_sha256,termination_reason")
        function mark(name,event,state,reason)
            hc_row(io,id,1,name,event,offset,state.t_global,state.mech.mechanics_initialized,
                hc_digest(state.y),hc_digest(state.mech),hc_digest(state.mech.last_eigenstrain),reason)
            flush(io)
        end
        function start(cycle, name, state)
            @assert cycle==1
            if name === :rest1
                @assert state.t_global==endpoint.t_global && state.y==endpoint.y && hc_digest(state.mech)==hc_digest(endpoint.mech)
            else
                @assert name===:discharge && state.t_global==0 && !state.mech.mechanics_initialized
            end
            mark(name,"start",state,"")
        end
        function finish(cycle, name, res)
            r = res.solve_result
            serialize(joinpath(casedir,"$(name)_end.jls"),res.final_state)
            if name === :discharge
                write(joinpath(casedir,"cutoff.txt"), repr(r["voltage_cutoff_bracket"])*"\n")
            end
            hc_export_phase(setup,geo,name,res,vars["history"],offset,carry,endpoint)
            offset += length(r["time [s]"])-1
            carry .+= r["thermal2D transferred charge [C]"][:,end]
            endpoint = res.final_state
            mark(name,"end",endpoint,r["termination_reason"])
        end
        result = JuBat.Solve(case; mechanical_seed, variables=vars, phase_started=start, phase_completed=finish)
        @assert result.half_cycle.rest1.final_state.t_global == endpoint.t_global
    end
    hc_interfaces(setup,geo)
end

function hc_main(args)
    cfg = hc_options(args)
    BLAS.set_num_threads(1)
    ispath(cfg.root) && error("refusing to reuse $(cfg.root)")
    mkpath(dirname(cfg.root))
    mkdir(cfg.root)
    hc_sources(cfg,args)
    tpl = hc_template(cfg)
    mesh_id = nothing
    failed = Symbol[]
    open(joinpath(cfg.root,"layouts.csv"),"w") do summary
        println(summary,"layout,name,interface,initial,n_theta,n_positive,reference_width_mm,foil_span_mm,G_outer_W_K,G_tab_W_K,initial_soc,OCV_V,y_sha256,mesh_sha256,status")
        for id in cfg.ids
            dir = joinpath(cfg.root,string(id))
            try
                setup = hc_setup(cfg,tpl,id)
                write(joinpath(dir,"status.txt"),"assembling\n")
                geo = hc_geometry(setup,cfg,isnothing(mesh_id))
                if isnothing(mesh_id)
                    mesh_id = geo.mesh_id
                else
                    mesh_id == geo.mesh_id || error("physical mesh changed across layouts")
                end
                if cfg.assemble
                    hc_regions(setup,geo,mkdir(joinpath(dir,"interfaces")))
                else
                    write(joinpath(dir,"status.txt"),"incomplete\n")
                    hc_solve(setup,geo)
                end
                status = cfg.assemble ? "assembled_only" : "exported"
                write(joinpath(dir,"status.txt"),status*"\n")
                hc_row(summary,id,setup.layout.name,cfg.interface,cfg.initial,cfg.n,length(setup.layout.arc_fractions),
                    TAB_COUNT_WIDTH*1e3,geo.span*1e3,sum(geo.outer),sum(geo.tab),tpl.soc,geo.ocv,
                    hc_digest(JuBat.ModelInitialisation(setup.case)),mesh_id,status)
            catch err
                bt = catch_backtrace()
                mkpath(dir)
                write(joinpath(dir,"status.txt"),"failed_or_incomplete\n")
                open(joinpath(dir,"failure.txt"),"w") do io
                    showerror(io,err,bt)
                    steps = joinpath(dir,"cycle_0001","mechanical_steps.csv")
                    if isfile(steps)
                        records = readlines(steps)
                        length(records)>1 && println(io,"\nLast native marker (verify field row counts before use): ",last(records))
                    end
                end
                showerror(stderr,err,bt)
                println(stderr)
                push!(failed,id)
                (err isa InterruptException || err isa OutOfMemoryError) && rethrow()
            end
            flush(summary)
            GC.gc()
        end
    end
    isempty(failed) || error("incomplete layouts: $(join(failed,','))")
    println("Completed ",cfg.ids," in ",cfg.root)
end
if abspath(PROGRAM_FILE) == @__FILE__
    hc_main(ARGS)
end
