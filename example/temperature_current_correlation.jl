# One damage-free discharge, with matched-state current/temperature diagnostics.
using Printf, Dates, SHA, TOML, Serialization, Statistics, LinearAlgebra
include(joinpath(@__DIR__, "../src/JuBat.jl"))
using .JuBat

csvrow(io, xs) = println(io, join(xs, ','))
function tomlwrite(path, data)
    open(path,"w") do io
        TOML.print(io,data)
    end
end

function source_identity()
    root=normpath(joinpath(@__DIR__,".."))
    files=[joinpath(dir,f) for (dir,_,names) in walkdir(joinpath(root,"src")) for f in names if endswith(f,".jl")]
    append!(files,[joinpath(root,"Project.toml"),joinpath(root,"Manifest.toml"),@__FILE__])
    return Dict(relpath(f,root)=>bytes2hex(sha256(read(f))) for f in files)
end

function spatial_stats(T,j,a)
    all(isfinite,T) && all(isfinite,j) || error("nonfinite spatial field")
    x=T.-dot(a,T); y=j.-dot(a,j)
    vt=dot(a,x.^2); vj=dot(a,y.^2); cov=dot(a,x.*y)
    uniform_T=maximum(T)-minimum(T)<=32eps(Float64)*maximum(abs,T)
    uniform_j=maximum(j)-minimum(j)<=32eps(Float64)*maximum(abs,j)
    defined=!(uniform_T || uniform_j)
    return (r=defined ? cov/sqrt(vt*vj) : NaN,
        r_unweighted=defined ? cor(T,j) : NaN,
        slope=uniform_T ? NaN : cov/vt,
        j_std=sqrt(vj),j_cv_pct=100sqrt(vj)/abs(dot(a,j)),
        T_range=maximum(T)-minimum(T),j_range=maximum(j)-minimum(j),
        status=defined ? "defined" : "uniform_or_roundoff")
end

function sign_changes(records)
    valid=findall(r->isfinite(r.stats.r) && r.stats.r!=0,records)
    return [(a,b) for (a,b) in zip(valid[1:end-1],valid[2:end]) if sign(records[a].stats.r)!=sign(records[b].stats.r)]
end

function select_records(records)
    n=length(records); times=[r.t_output_s for r in records]
    nearest(f)=argmin(abs.(times.-f*last(times)))
    changes=sign_changes(records)
    downward=filter(p->records[p[1]].stats.r>0,changes)
    candidates=if isempty(downward)
        [nearest(f) for f in (0.25,0.5,0.75,1.0)]
    else
        a,b=first(downward)
        [nearest(0.25),a,b,n]
    end
    chosen=unique(candidates)
    for k in [nearest(0.5),nearest(0.75),nearest(0.125),collect(1:n)...]
        length(chosen)>=min(4,n) && break
        k in chosen || push!(chosen,k)
    end
    return sort(chosen),changes
end

function selection_selfcheck()
    fake(rs,ts)=[(stats=(r=r,),t_output_s=t) for (r,t) in zip(rs,ts)]
    @assert isempty(sign_changes(fake([NaN,0.4,0.7],[0.,1.,2.])))
    @assert sign_changes(fake([NaN,0.4,-0.3,0.5,-0.1],[0.,1.,2.,3.,4.]))==[(2,3),(3,4),(4,5)]
    @assert length(select_records(fake([NaN,0.2,-0.3],[0.,2.,7.]))[1])==3
    @assert isnan(spatial_stats(fill(298.,3),fill(50.,3),fill(1/3,3)).r)
    @assert spatial_stats([298.,299.,300.],[3.,2.,1.],fill(1/3,3)).r < -0.999
end

function make_case()
    p=JuBat.ChooseCell("Jellyroll")
    p.cell.v_l=2.5; p.cell.v_h=4.2
    p.cell.h=30.0
    p.scale.h=p.cell.h*p.scale.L/p.cell.lambda_r
    o=JuBat.Option()
    o.Current=t->5.0
    o.model="SPMe"; o.Nn=10; o.Ns=5; o.Np=10; o.Nrn=10; o.Nrp=10
    o.gsorder=2; o.dimension=1; o.mechanicalmodel="none"
    o.time=[0.0,3600.0]; o.dt=[0.5,10.0]; o.dtType="auto"
    o.jacobi="update"; o.solveType="Crank-Nicolson"
    o.thermal_enabled=true; o.thermalmodel="distributed2D"; o.thermal_dim="2D"
    o.cool_method="surface"; o.per_element_spme=true; o.debug_coupling=false
    o.czm.enabled=false; o.czm.area_loss_enabled=false
    o.czm.j2_plasticity=false; o.czm.geo_nonlinear=false
    case=JuBat.SetCase(p,o)
    mesh=JuBat.jellyroll_collector_seed_mesh(case.param;nθ=80,czm_enabled=false,gsorder=2)
    case=JuBat.setup_thermal2D_mesh(case,mesh)
    @assert !haskey(case.mesh,"czm")
    @assert isapprox(case.param_dim.scale.h*p.cell.lambda_r/p.scale.L,30.0;rtol=1e-14)
    return case
end

function coefficients(case,chem,T)
    mn,mp,ms=(case.mesh[k] for k in ("negative electrode","positive electrode","separator"))
    cs,ps=NamedTuple[],NamedTuple[]
    for (y,temp) in zip(chem,T)
        v=Dict{String,Union{Array{Float64},Float64}}()
        for side in ("negative","positive")
            key="$side particle surface lithium concentration"
            v[key]=y[case.index[key]]
        end
        for (region,m) in (("negative electrode",mn),("positive electrode",mp),("separator",ms))
            ce=y[case.index["electrolyte lithium concentration in $region"]]
            v["electrolyte lithium concentration at $region Gauss point"]=sum(m.gs.Ni.*ce[m.element[m.gs.ele,:]],dims=2)
        end
        pf=JuBat.compute_prefactors(v,case.param,mn,mp,ms)
        push!(ps,pf); push!(cs,JuBat.compute_element_coefficients(temp,case.param,pf,case.param.cell.T0))
    end
    return cs,ps
end

function solve_coefficients(case,cs,a)
    ne=length(a); phi=case.param.scale.phi
    ci=JuBat.detect_cutoff_elements(cs,ne,case.param.cell.v_l/phi,case.param.cell.v_h/phi,1.0,phi)
    any(ci.active_mask) || error("counterfactual has no voltage-active branch")
    I=JuBat.initialize_currents(ne,a,1.0,nothing;active_mask=ci.active_mask)
    V=mean(JuBat.branch_voltage(cs[e],I[e]) for e in findall(ci.active_mask))
    V,ok,_=JuBat.newton_iteration(I,V,ne,a,1.0,cs;active_mask=ci.active_mask)
    @assert ok && abs(dot(a,I)-1)<1e-10
    return I,V
end

function export_diagnostics(case,records,selected,outdir)
    p=case.param; phi=p.scale.phi; scale=p.scale.I_typ/case.param_dim.cell.area
    a=case.mesh["thermal2D element area"]; a=a/sum(a)
    n=case.index["SPMe chemical block length"]
    max_recompute=0.0; max_derivative_error=0.0; max_voltage_error=0.0
    open(joinpath(outdir,"counterfactuals.csv"),"w") do io
        csvrow(io,("record_id","t_input_s","t_output_s","mode","r_vs_original_T","hot_minus_cold_j_A_m2","j_min_A_m2","j_max_A_m2","voltage_V"))
        open(joinpath(outdir,"voltage_components.csv"),"w") do detail
            csvrow(detail,("record_id","t_input_s","t_output_s","elem_id","T_input_K","j_A_m2","U_n_V","U_p_V","kinetic_n_V","kinetic_p_V","electrolyte_V","ohmic_V","equal_j_voltage_V","actual_j_voltage_V","dV_dT_V_K","dV_dT_halfstep_V_K","dV_dI_V","dUn_dcsn_V","csn_surface","csp_surface"))
            for k in selected
                r=records[k]; chem=[r.y[(e-1)*n+1:e*n] for e in eachindex(a)]
                cs,ps=coefficients(case,chem,r.T)
                un=[x.u_n_ref_val for x in ps]; up=[x.u_p_ref_val for x in ps]
                uniform_chem=sum(a[e]*chem[e] for e in eachindex(a))
                modes=[("original",cs),
                    ("uniform_temperature",coefficients(case,chem,fill(dot(a,r.T),length(a)))[1]),
                    ("uniform_chemistry",coefficients(case,fill(uniform_chem,length(a)),r.T)[1]),
                    ("uniform_negative_ocp",[merge(c,(C1=c.C1+un[e]-dot(a,un),)) for (e,c) in enumerate(cs)]),
                    ("uniform_positive_ocp",[merge(c,(C1=c.C1-up[e]+dot(a,up),)) for (e,c) in enumerate(cs)])]
                hot,cold=argmax(r.T),argmin(r.T)
                for (mode,c) in modes
                    current,V=solve_coefficients(case,c,a)
                    mode=="original" && (max_recompute=max(max_recompute,maximum(abs.(current-r.I))*scale))
                    stat=spatial_stats(r.T*p.scale.T_ref,current*scale,a)
                    csvrow(io,(k,r.t_input_s,r.t_output_s,mode,stat.r,(current[hot]-current[cold])*scale,minimum(current)*scale,maximum(current)*scale,V*phi))
                end
                for e in eachindex(a)
                    c,pf=cs[e],ps[e]
                    kn=-c.C2*asinh(c.alpha_n)*phi; kp=c.C2*asinh(c.alpha_p)*phi
                    el=(c.C1-(up[e]-un[e]))*phi; ohm=-c.C5*phi
                    vref=JuBat.branch_voltage(c,1.0)*phi
                    max_voltage_error=max(max_voltage_error,abs(up[e]*phi-un[e]*phi+kn+kp+el+ohm-vref))
                    derivs=[begin
                        delta=h/p.scale.T_ref
                        plus=JuBat.compute_element_coefficients(r.T[e]+delta,p,pf,p.cell.T0)
                        minus=JuBat.compute_element_coefficients(r.T[e]-delta,p,pf,p.cell.T0)
                        (JuBat.branch_voltage(plus,1.0)-JuBat.branch_voltage(minus,1.0))*phi/(2h)
                    end for h in (0.01,0.005)]
                    max_derivative_error=max(max_derivative_error,abs(derivs[1]-derivs[2]))
                    cn=JuBat.scalarize(pf.cn_surf); cp=JuBat.scalarize(pf.cp_surf)
                    slope=(p.NE.U(cn+1e-6)-p.NE.U(cn-1e-6))*phi/2e-6
                    csvrow(detail,(k,r.t_input_s,r.t_output_s,e,r.T[e]*p.scale.T_ref,r.I[e]*scale,un[e]*phi,up[e]*phi,kn,kp,el,ohm,vref,
                        JuBat.branch_voltage(c,r.I[e])*phi,derivs...,JuBat.branch_dVdI(c,1.0)*phi,slope,cn,cp))
                end
            end
        end
    end
    @assert max_recompute<1e-8 && max_voltage_error<1e-12 && max_derivative_error<1e-8
    serialize(joinpath(outdir,"selected_states.bin"),records[selected])
    return Dict("max_recomputed_j_error_A_m2"=>max_recompute,"max_voltage_decomposition_error_V"=>max_voltage_error,"max_thermal_derivative_step_error_V_K"=>max_derivative_error)
end

function export_fields(case,records,outdir)
    p=case.param; m=case.mesh["thermal2D"]; a=case.mesh["thermal2D element area"]; a=a/sum(a)
    n=case.index["SPMe chemical block length"]; S=case.param_dim.cell.area
    open(joinpath(outdir,"soc_reference.csv"),"w") do io
        csvrow(io,("electrode","theta_0","theta_100","source","source_sha256"))
        for (name,electrode) in (("NE",p.NE),("PE",p.PE))
            csvrow(io,(name,electrode.theta_0,electrode.theta_100,"simulation_script.jl",bytes2hex(sha256(read(@__FILE__)))))
        end
    end
    open(joinpath(outdir,"mesh_nodes.csv"),"w") do io
        csvrow(io,("node_id","x_m","y_m"))
        for k in 1:m.nlen; csvrow(io,(k,m.node[k,1]*p.scale.L,m.node[k,2]*p.scale.L)); end
    end
    open(joinpath(outdir,"mesh_elements.csv"),"w") do io
        csvrow(io,("elem_id","n1","n2","n3","n4","x_m","y_m","thermal_area_m2","a_reference","electrochemical_area_m2"))
        for e in eachindex(a)
            ids=m.element[e,:]; xy=vec(mean(m.node[ids,:],dims=1))*p.scale.L
            csvrow(io,(e,ids...,xy[1],xy[2],case.mesh["thermal2D element area"][e]*p.scale.L^2,a[e],S*a[e]))
        end
    end
    open(joinpath(outdir,"element_fields.csv"),"w") do io
        csvrow(io,("record_id","t_input_s","t_output_s","elem_id","T_input_K","T_end_K","I_e","I_branch_A","a_reference","j_A_m2","csn_surface","csp_surface","csn_volume_mean","csp_volume_mean","active"))
        for (k,r) in enumerate(records), e in eachindex(a)
            y=view(r.y,(e-1)*n+1:e*n)
            cn=y[case.index["negative particle lithium concentration"]]; cp=y[case.index["positive particle lithium concentration"]]
            T_end=mean(r.T_end_nodes[m.element[e,:]])*p.scale.T_ref
            csvrow(io,(k,r.t_input_s,r.t_output_s,e,r.T[e]*p.scale.T_ref,T_end,r.I[e],r.branch[e],a[e],r.I[e]*p.scale.I_typ/S,
                JuBat.scalarize(y[case.index["negative particle surface lithium concentration"]]),JuBat.scalarize(y[case.index["positive particle surface lithium concentration"]]),
                JuBat.particle_volume_average(cn,case.mesh["negative particle"]),JuBat.particle_volume_average(cp,case.mesh["positive particle"]),r.active[e]))
        end
    end
    open(joinpath(outdir,"node_temperature_end.csv"),"w") do io
        csvrow(io,("record_id","t_output_s","node_id","T_end_K"))
        for (k,r) in enumerate(records), e in eachindex(r.T_end_nodes)
            csvrow(io,(k,r.t_output_s,e,r.T_end_nodes[e]*p.scale.T_ref))
        end
    end
    open(joinpath(outdir,"time_summary.csv"),"w") do io
        csvrow(io,("record_id","t_input_s","t_output_s","voltage_V","I_applied_A","sum_I_branch_A","current_residual_A","T_input_min_K","T_input_mean_K","T_input_max_K","T_end_min_K","T_end_max_K","j_mean_A_m2","j_std_A_m2","j_cv_pct","j_range_A_m2","r_area_weighted","r_unweighted","slope_A_m2_K","T_range_K","correlation_status"))
        for (k,r) in enumerate(records)
            s=r.stats
            csvrow(io,(k,r.t_input_s,r.t_output_s,r.V*p.scale.phi,5.0,sum(r.branch),sum(r.branch)-5,
                minimum(r.T)*p.scale.T_ref,dot(a,r.T)*p.scale.T_ref,maximum(r.T)*p.scale.T_ref,minimum(r.T_end_nodes)*p.scale.T_ref,maximum(r.T_end_nodes)*p.scale.T_ref,
                dot(a,r.I)*p.scale.I_typ/S,s.j_std,s.j_cv_pct,s.j_range,s.r,s.r_unweighted,s.slope,s.T_range,s.status))
        end
    end
end

function main()
    selection_selfcheck()
    tag=isempty(ARGS) ? Dates.format(now(),"yyyymmdd_HHMMSS") : only(ARGS)
    occursin(r"^[A-Za-z0-9_-]+$",tag) || error("run tag must be a directory name")
    outdir=normpath(joinpath(@__DIR__,"..","output","temperature_current_correlation",tag))
    ispath(outdir) && error("refusing to overwrite existing run: $outdir")
    mkpath(outdir); println("RUN_DIR=",outdir); flush(stdout)
    identity=source_identity(); tomlwrite(joinpath(outdir,"source_before.toml"),identity)
    cp(@__FILE__,joinpath(outdir,"simulation_script.jl"))
    case=make_case(); p=case.param_dim; a=case.mesh["thermal2D element area"]; a=a/sum(a)
    config=Dict("h_configured_W_m2_K"=>p.cell.h,"h_used_W_m2_K"=>p.scale.h*p.cell.lambda_r/p.scale.L,"Bi"=>p.scale.h,
        "n_theta"=>80,"ne"=>length(a),"n_nodes"=>case.mesh["thermal2D"].nlen,"current_A"=>5.0,"time_limit_s"=>3600.0,
        "voltage_cutoff_V"=>2.5,"czm_enabled"=>false,"area_loss_enabled"=>false,"plasticity"=>false,"geometric_nonlinearity"=>false,
        "reference_area_m2"=>p.cell.area,"initial_csn_mol_m3"=>p.NE.cs0,"initial_csp_mol_m3"=>p.PE.cs0,"initial_T_K"=>p.cell.T0,
        "cool_method"=>case.opt.cool_method,"julia_version"=>string(VERSION),"threads"=>Threads.nthreads(),"head"=>strip(read(`git -C $(@__DIR__) rev-parse HEAD`,String)))
    tomlwrite(joinpath(outdir,"run_config.toml"),config)
    records=NamedTuple[]; latest=Ref{Any}(nothing); old=JuBat.branch_consumption_observer[]
    JuBat.branch_consumption_observer[]=e->(latest[]=e)
    function capture(y,Tend,ti,to)
        b=latest[]
        @assert b.I_total==1.0 && all(isfinite,y) && all(isfinite,b.I_e)
        @assert maximum(abs.(b.a-a))<1e-14 && abs(sum(b.I_branch)-5)<1e-9
        @assert maximum(abs.(b.I_branch-case.param.scale.I_typ*a.*b.I_e))<1e-12
        @assert maximum(abs.(JuBat.element_nodal_mean(case.mesh["thermal2D"],JuBat.get_thermal_dofs(y,case))-b.Te_prev))<1e-14
        j=b.I_e*case.param.scale.I_typ/p.cell.area
        push!(records,(t_input_s=ti,t_output_s=to,y=copy(y),T=copy(b.Te_prev),I=copy(b.I_e),branch=copy(b.I_branch),V=b.Vc,
            active=copy(b.active_mask),T_end_nodes=copy(Tend),stats=spatial_stats(b.Te_prev*p.scale.T_ref,j,a)))
    end
    observer=function(e)
        if e.kind==:init_BE
            capture(e.y_before,JuBat.get_thermal_dofs(e.y_before,case),0.,0.)
        elseif e.kind==:accepted_commit
            @assert isapprox(latest[].t,e.t_eval;atol=1e-14)
            capture(e.y_before,JuBat.get_thermal_dofs(e.y_after,case),e.t_start*p.scale.t0,e.t_end*p.scale.t0)
            if length(records)%50==0
                @printf("ACCEPTED t=%.6f s V=%.6f T_max=%.4f K\n",last(records).t_output_s,e.voltage,maximum(last(records).T_end_nodes)*p.scale.T_ref); flush(stdout)
            end
        end
    end
    started=time()
    result=try
        JuBat.Solve(case;return_final_state=true,chemical_step_observer=observer)
    finally
        JuBat.branch_consumption_observer[]=old
    end
    solve_seconds=time()-started
    @assert length(records)==length(result["time [s]"])
    @assert maximum(abs.([r.t_output_s for r in records]-vec(result["time [s]"])))<1e-8
    @assert result["timing CZM model total [s]"]==0.0
    selected,changes=select_records(records)
    println("SOLVE_COMPLETE records=",length(records)," end=",last(records).t_output_s," reason=",result["termination_reason"]); flush(stdout)
    export_fields(case,records,outdir)
    diag=export_diagnostics(case,records,selected,outdir)
    open(joinpath(outdir,"selected_records.csv"),"w") do io
        csvrow(io,("panel","record_id","t_input_s","t_output_s"))
        for (panel,k) in enumerate(selected); csvrow(io,(panel,k,records[k].t_input_s,records[k].t_output_s)); end
    end
    open(joinpath(outdir,"sign_changes.csv"),"w") do io
        csvrow(io,("before_record","after_record","before_input_s","after_input_s","before_output_s","after_output_s","r_before","r_after"))
        for (u,v) in changes; csvrow(io,(u,v,records[u].t_input_s,records[v].t_input_s,records[u].t_output_s,records[v].t_output_s,records[u].stats.r,records[v].stats.r)); end
    end
    after=source_identity(); @assert identity==after
    tomlwrite(joinpath(outdir,"source_after.toml"),after)
    report=merge(diag,Dict("actual_end_s"=>last(records).t_output_s,"termination_reason"=>result["termination_reason"],"full_3600_s"=>abs(last(records).t_output_s-3600)<1e-8,
        "records"=>length(records),"sign_changes"=>length(changes),"max_current_error_A"=>maximum(abs(sum(r.branch)-5) for r in records),
        "solve_seconds"=>solve_seconds,"total_seconds"=>time()-started,"source_unchanged"=>true,"selected_records"=>selected))
    tomlwrite(joinpath(outdir,"run_report.toml"),report)
    println("TEMPERATURE_CURRENT_ANALYSIS_COMPLETE ",outdir)
end

if abspath(PROGRAM_FILE)==@__FILE__
    main()
end
