# 静态网格、原生装配和接受态的补充字段。坐标、热容及积分权重只需每批写一次。
const HC_HEAT = (JuBat.SELECTED_HEAT_COMPONENTS..., "foil_collection")
const HC_VOL_N = "thermal2D element theta_n_vol"
const HC_VOL_P = "thermal2D element theta_p_vol"
const HC_BRANCH = "thermal2D element branch current"
const HC_DP = "thermal2D positive contact damage used"
const HC_DN = "thermal2D negative contact damage used"
const HC_T = "thermal2D temperature at nodes"

function hc_geometry(setup,cfg,first_mesh)
    (; case, casedir, layout, id) = setup
    p, sc, mx = case.param_dim, case.param.scale, case.mesh
    th, cz, θ = mx["thermal2D"], mx["czm"], mx["thermal2D seed theta"]
    areas = mx["thermal2D element area"]
    vol = areas .* (sc.L^2*p.cell.width)
    ref = areas ./ sum(areas) .* p.cell.area
    cap = vec(sum(mx["thermal2D MT"];dims=1)) .* (sc.lambda*p.cell.width*sc.t0)
    rhoc = mx["thermal2D layer weights"] * [getproperty(p,k).rho*getproperty(p,k).heat_Q for k in (:NE,:SP,:PE,:PCC,:NCC)]
    @assert sum(cap) ≈ dot(vol,rhoc)
    mesh_id = hc_digest((θ,th.node,th.element,cz.node,cz.bulk_element,cz.czm_submesh.thermal_elem_map,vol,ref,cap))
    if first_mesh
        open(joinpath(cfg.root,"volumes.csv"),"w") do io
            println(io,"element,volume_m3,fraction,reference_area_m2,rho_cp_J_m3K")
            for e in eachindex(vol)
                hc_row(io,e,vol[e],ref[e]/p.cell.area,ref[e],rhoc[e])
            end
        end
        open(joinpath(cfg.root,"capacity.csv"),"w") do io
            println(io,"node,C_J_K,x_m,y_m")
            for k in eachindex(cap)
                hc_row(io,k,cap[k],th.node[k,1]*sc.L,th.node[k,2]*sc.L)
            end
        end
        open(joinpath(cfg.root,"profile_mesh.csv"),"w") do io
            println(io,"field,node,fraction,x_or_r_m")
            for (field,key,len) in (("csn","negative particle",p.NE.rs),("csp","positive particle",p.PE.rs),
                    ("ce","electrolyte",p.NE.thickness+p.SP.thickness+p.PE.thickness))
                x = vec(mx[key].node)
                @assert length(x)==mx[key].nlen && first(x)==0 && last(x)>0
                for k in eachindex(x)
                    hc_row(io,field,k,x[k]/last(x),len*x[k]/last(x))
                end
            end
        end
    end
    T0 = p.cell.T0
    @assert T0==p.cell.T_amb==298.15 && p.cell.v_l==2.5 && p.cell.v_h==4.2
    ocv = Base.invokelatest(p.PE.U,p.PE.cs0/p.PE.cs_max)-Base.invokelatest(p.NE.U,p.NE.cs0/p.NE.cs_max)
    open(joinpath(casedir,"config.txt"),"w") do io
        println(io,"layout=$id\nnative_name=$(layout.name)\nwidth_basis=reference spiral 0.024 m, actual foil spans in welds.csv")
        println(io,"case_id=$(cfg.interface)_$(cfg.initial)_n$(cfg.n)_$id\nSOC=$(setup.initial_soc)\nOCV_V=$ocv")
        println(io,"I_discharge_A=5\nI_rest_A=0\ncurrent_collector=positive foil, negative equipotential\nmetal_can=false")
        for (label,obj) in (("options",case.opt),("cycle",case.opt.cycle),("czm",case.opt.czm),
                ("PE",p.PE),("NE",p.NE),("SP",p.SP),("PCC",p.PCC),("NCC",p.NCC),("tab",p.tab),("cell",p.cell),("scale",sc))
            for k in fieldnames(typeof(obj))
                println(io,label,".",k,"=",repr(getproperty(obj,k)))
            end
        end
    end
    open(joinpath(casedir,"interfaces.csv"),"w") do io
        println(io,"interface,parameter_set,strength_Pa,K_Pa_m,Gc_J_m2,delta0_m,deltac_m,rho_contact_ohm_m2")
        for (name,ip) in ((:PE_PCC,p.PCC),(:NE_NCC,p.NCC))
            @assert ip.δ_0==ip.δ_0_t && 0<ip.δ_0<ip.δ_c
            hc_row(io,name,cfg.interface,ip.σ_max,ip.K_n,ip.G_c,ip.δ_0,ip.δ_c,ip.rho_contact)
        end
    end
    write_result_csv(case,θ,casedir)
    cal = JuBat.tab_result_calibration(case)
    nx = th.nlen
    Ko,_ = JuBat.apply_convection_bc(spzeros(nx,nx),zeros(nx),th,nothing,case; edge_cache=mx["thermal2D boundary edges"])
    Kt,_ = JuBat.apply_cool_method(spzeros(nx,nx),zeros(nx),th,case,0.; I_total=0.)
    outer, tab = (-vec(sum(K;dims=2)) .* (sc.lambda*p.cell.width) for K in (Ko,Kt))
    @assert p.tab.area ≈ 2*p.tab.width*p.tab.length
    @assert sum(tab) ≈ length(cal.positive)*p.tab.h*p.tab.area ≈ p.tab.h*2*TAB_COUNT_WIDTH*L_BASE
    fs = mx["thermal2D foil sheets"].positive
    @assert isnothing(mx["thermal2D foil sheets"].negative)
    ns = length(fs.s_lengths)+1
    ground = fs.grounded .- ns*case.opt.foil_collection_nz
    s = vcat(0.,cumsum(fs.s_lengths)).*sc.L
    b = p.cell.layer/(2π)
    welds = JuBat.foil_tab_windows(θ,p.tab.theta_pos,p.cell.Rin,b,p.tab.width,"positive")
    groups,neg = validate_tab_study_layout(welds,case)
    @assert isempty(neg) && allunique(reduce(vcat,groups)) && groups==cal.positive
    @assert length(welds)*p.tab.width ≈ TAB_COUNT_WIDTH
    open(joinpath(casedir,"boundary.csv"),"w") do io
        println(io,"node,outer_W_K,tab_W_K,",join(("ear$(i)_heat_fraction" for i in eachindex(welds)),','))
        for k in 1:nx
            hc_row(io,k,outer[k],tab[k],Array(fs.tab_heat_weights[k,:])...)
        end
    end
    span = 0.
    open(joinpath(casedir,"welds.csv"),"w") do io
        println(io,"ear,design_fraction,left_rad,right_rad,reference_m,ground_start,ground_end,s0_m,s1_m,foil_span_m,cooling_nodes,G_W_K,source_outside_group_fraction")
        for (j,(lo,hi)) in enumerate(welds)
            ids = ground[fs.weld_ranges[j]]
            w = s[last(ids)]-s[first(ids)]
            refw = JuBat.spiral_arc_length(p.cell.Rin,b,lo,hi)
            heat = fs.tab_heat_weights[:,j]
            g = sum(tab[groups[j]])
            @assert w>0 && all(diff(ids).==1) && refw ≈ p.tab.width && sum(heat) ≈ 1 && g ≈ p.tab.h*p.tab.area
            span += w
            hc_row(io,j,layout.arc_fractions[j],lo,hi,refw,first(ids),last(ids),s[first(ids)],s[last(ids)],w,
                length(groups[j]),g,1-sum(heat[groups[j]]))
        end
    end
    open(joinpath(casedir,"foil_mesh.csv"),"w") do io
        println(io,"segment,thermal_element,s0_m,s1_m,dz_m,nz,sheet_conductance_S")
        for k in eachindex(fs.s_lengths)
            hc_row(io,k,fs.parent_elements[k],s[k],s[k+1],fs.dz*sc.L,case.opt.foil_collection_nz,fs.conductivity*sc.I_typ/sc.phi)
        end
    end
    return (; vol,ref,cap,outer,tab,cal,fs,welds,span,ocv,mesh_id,n=cfg.n)
end

const HC_PROFILES = ("negative particle lithium concentration","positive particle lithium concentration","electrolyte lithium concentration")
const HC_COLS = ("cell current","cell voltage","thermal2D terminal voltage valid","thermal2D Vsolve converged",
    "thermal2D Vsolve status","thermal2D Vsolve iters",HC_BRANCH,HC_DP,HC_DN,HC_VOL_N,HC_VOL_P,
    "thermal2D element soc_n","thermal2D element soc_p","thermal2D branch material fraction",
    "thermal2D collector power","thermal2D contact power","thermal2D contact voltage drop",
    "thermal2D contact voltage drop valid","thermal2D collector voltage drop","thermal2D active_mask",
    "thermal2D electronic connected mask","thermal2D electrochemical voltage",
    "negative electrode overpotential","positive electrode overpotential",
    "negative electrode interfacial current density","positive electrode interfacial current density",
    "negative particle surface lithium concentration","positive particle surface lithium concentration",
    HC_PROFILES...,("thermal2D q_"*x for x in HC_HEAT)...)

# History stores matrices, endpoint CallModel can also return vectors and scalars.
function hc_column(h,k)
    a = Dict{String,Vector{Float64}}()
    for key in HC_COLS
        x = h[key]
        a[key] = x isa Real ? [x] : x[:,k]
    end
    only(a["thermal2D Vsolve converged"])==1 || error("nonconverged current distribution in column $k")
    return a
end

# Match the exact accepted y ordering without creating or advancing a mechanical state.
function hc_state_hash(case,a,T)
    n = case.index["SPMe chemical block length"]
    blocks = [reshape(a[key],:,length(a[HC_BRANCH])) for key in HC_PROFILES]
    @assert reduce(vcat,[case.index[key] for key in HC_PROFILES]) == collect(1:n)
    hc_digest(vcat(vec(vcat(blocks...)),T))
end
hc_field_hash(a) = hc_digest([a[key] for key in HC_COLS])

function hc_phase_tables(f,dir,case)
    profiles = join(("$(label)_$(i)_mol_m3" for (label,key) in (("csn","negative particle"),
        ("csp","positive particle"),("ce","electrolyte")) for i in 1:case.mesh[key].nlen),',')
    qnames = join(("q_$(key)_W_m3" for key in HC_HEAT),',')
    pnames = join(("$(key)_W" for key in HC_HEAT),',')
    cols = (
        clock="phase_time_s,mechanical_dt_s,assembly_state_s,operator_eval_s,assembly_state_step,aligned_source,aligned_source_step,load_source,scheme,left_refreshed,current_A,V_assembled_V,V_assembled_valid,V_accepted_V,V_accepted_valid,Vsolve_status,Vsolve_iterations,termination_reason,y_sha256,fields_sha256,load_sha256",
        branches="thermal_element,I_A,j_macro_A_m2,j_n_A_m2,j_p_A_m2,theta_n_surface,theta_p_surface,theta_n_vol,theta_p_vol,SOC_n,SOC_p,eta_n_V,eta_p_V,V_ec_V,V_collector_drop_V,V_contact_drop_V,connected,active,Dp_used,Dn_used,N_n_mol,N_p_mol,Q_phase_C,Q_cumulative_C,E_collector_phase_J,E_contact_phase_J,inventory_n_error_C,inventory_p_error_C",
        assembly="thermal_element,Dp_used,Dn_used,eta_n_V,eta_p_V,P_collector_W,P_contact_W",
        profiles="thermal_element,"*profiles,
        exceptions="thermal_element,field,index,value,criterion",
        heat_sources="thermal_element,"*qnames*",foil_s_W,foil_z_W",
        heat="basis,"*pnames*",tab_Joule_W,total_generated_W,outer_out_W,tab_out_W",
        tabs="ear,I_A,share,Joule_W,cooling_W",
        foil="segment,strip,phi_center_V,I_s_A,I_z_A",
        temperature="thermal_element,T_K,dTdx_K_m,dTdy_K_m,dTdr_K_m,dTds_K_m",
        radial="ray,inner_node,outer_node,inner_minus_outer_K",
        thermal_stats="node_peak_K,peak_node,node_min_K,element_peak_K,T_vol_K,sd_vol_K,max_gradient_K_m",
        load="thermal_element,delta_T_K,delta_theta_n,delta_theta_p,eps_chem_NE,eps_chem_PE,eps_th_NE,eps_th_PE,eps_th_NCC,eps_th_PCC,mismatch_NE_NCC,mismatch_PE_PCC",
        polar="bulk_element,sigma_rr_Pa,sigma_tt_Pa,sigma_rt_Pa",
        balance="branch_sum_A,weld_sum_A,abs_branch_sum_A,abs_weld_sum_A,throughput_C,gen_J,out_J,stored_J,heat_error_J,max_Q_error_C,max_E_collector_error_J,max_E_contact_error_J,max_inventory_n_error_C,max_inventory_p_error_C,max_foil_error_W,phase_abs_Q_C")
    files = Dict{Symbol,IOStream}()
    try
        for (key,header) in pairs(cols)
            files[key] = open(joinpath(dir,"$key.csv"),"w")
            println(files[key],HC_KEYS,",",header)
        end
        f(files)
    finally
        foreach(close,values(files))
    end
end

function hc_foil(io,prefix,geo,a,case,T,applied; aligned)
    sc,fs = case.param.scale,geo.fs
    power = JuBat.foil_sheet_power(fs,a[HC_BRANCH])
    ear = Dict("thermal2D positive tab currents"=>power.tab_currents,"thermal2D negative tab currents"=>Float64[])
    tabs = JuBat.tab_result_rows(case,T,applied,ear;calibration=geo.cal)
    losses = (power.along_s .+ power.along_z).*sc.P_ref
    err = maximum(abs,losses .- a["thermal2D q_foil_collection"].*sc.q.*geo.vol)
    err < 1e-10 || error("foil power does not close: $err W")
    if aligned
        for (_,j,I,P,H) in tabs.rows
            hc_row(io[:tabs],prefix,j,I,iszero(applied) ? missing : I/applied,P,H)
        end
        # Q1 center potential, signed section currents integrated over one dz or ds.
        v = JuBat.foil_sheet_potential(fs,a[HC_BRANCH]).potential
        for k in eachindex(fs.s_lengths), j in 1:size(v,2)-1
            u00,u10,u01,u11 = v[k,j],v[k+1,j],v[k,j+1],v[k+1,j+1]
            ds,dz = fs.s_lengths[k],fs.dz
            fac = 0.5*fs.conductivity*sc.I_typ
            Is = fac*dz/ds*((u00-u10)+(u01-u11))
            Iz = fac*ds/dz*((u00-u01)+(u10-u11))
            hc_row(io[:foil],prefix,k,j,(u00+u10+u01+u11)*sc.phi/4,Is,Iz)
        end
    end
    q = map(key -> a["thermal2D q_"*key].*sc.q,HC_HEAT)
    P = map(x -> dot(x,geo.vol),q)
    if aligned
        for e in eachindex(geo.vol)
            hc_row(io[:heat_sources],prefix,e,map(x->x[e],q)...,power.along_s[e]*sc.P_ref,power.along_z[e]*sc.P_ref)
        end
    end
    gen = sum(P)+tabs.P_tabs_W
    outer = dot(geo.outer,T .- case.param_dim.cell.T_amb)
    out = outer+tabs.P_tabs_cooling_W
    hc_row(io[:heat],prefix,aligned ? "accepted" : "assembly",P...,tabs.P_tabs_W,gen,outer,tabs.P_tabs_cooling_W)
    return (; gen,out,err,weld=power.tab_currents.*sc.I_typ)
end

function hc_temperature(io,prefix,c,geo,T)
    m = c.mesh["thermal2D"]
    Te = JuBat.ElementNodalMean(m,T)
    xy = m.node .* c.param.scale.L
    gmax = 0.
    for (e,nodes) in enumerate(eachrow(m.element))
        # Q1 at xi=eta=0. Opposite-corner differences span both center derivatives.
        a,b,d,f = nodes
        x1,y1 = xy[d,1]-xy[a,1],xy[d,2]-xy[a,2]
        x2,y2 = xy[f,1]-xy[b,1],xy[f,2]-xy[b,2]
        det = x1*y2-y1*x2
        tx = ((T[d]-T[a])*y2-(T[f]-T[b])*y1)/det
        ty = ((T[f]-T[b])*x1-(T[d]-T[a])*x2)/det
        x,y = sum(xy[nodes,1]),sum(xy[nodes,2])
        gmax = max(gmax,hypot(tx,ty))
        hc_row(io[:temperature],prefix,e,Te[e],tx,ty,(x*tx+y*ty)/hypot(x,y),(x*ty-y*tx)/hypot(x,y))
    end
    for k in 1:geo.n
        lastnode = k+geo.n*div(length(T)-k,geo.n)
        # In the spiral grid the outermost node on this ray is an integer number of turns away.
        @assert dot(xy[lastnode,:],xy[k,:]) > 0 && abs(xy[lastnode,1]*xy[k,2]-xy[lastnode,2]*xy[k,1]) < 1e-16
        hc_row(io[:radial],prefix,k,k,lastnode,T[k]-T[lastnode])
    end
    μ = dot(Te,geo.vol)/sum(geo.vol)
    sd = sqrt(dot((Te .- μ).^2,geo.vol)/sum(geo.vol))
    hc_row(io[:thermal_stats],prefix,maximum(T),argmax(T),minimum(T),maximum(Te),μ,sd,gmax)
end


function hc_chemistry(io,prefix,c,geo,a,raw,budget,carry,start_n,start_p)
    p,sc = c.param_dim,c.param.scale
    ne = length(geo.vol)
    part = map(key -> reshape(a[key],:,ne),HC_PROFILES)
    cn,cp,ce = part[1].*sc.cn_max,part[2].*sc.cp_max,part[3].*sc.ce
    nn = geo.ref .* (p.NE.thickness*p.NE.eps_s*sc.cn_max) .* a[HC_VOL_N]
    np = geo.ref .* (p.PE.thickness*p.PE.eps_s*sc.cp_max) .* a[HC_VOL_P]
    @assert a["thermal2D branch material fraction"] .* p.cell.area ≈ geo.ref
    Q,Ec,Er = budget
    dn = sc.F .* (nn .- start_n) .+ Q
    dp = sc.F .* (np .- start_p) .- Q
    for e in eachindex(nn)
        I = a[HC_BRANCH][e]*sc.I_typ
        vn = a["negative electrode overpotential"][e]*sc.phi
        vp = a["positive electrode overpotential"][e]*sc.phi
        sn = a["negative particle surface lithium concentration"][e]
        sp = a["positive particle surface lithium concentration"][e]
        @assert sn==part[1][end,e] && sp==part[2][end,e]
        Vcontact = a["thermal2D contact voltage drop valid"][e]==1 ? a["thermal2D contact voltage drop"][e]*sc.phi : missing
        hc_row(io[:branches],prefix,e,I,I/geo.ref[e],a["negative electrode interfacial current density"][e]*sc.j,
            a["positive electrode interfacial current density"][e]*sc.j,sn,sp,a[HC_VOL_N][e],a[HC_VOL_P][e],
            a["thermal2D element soc_n"][e],a["thermal2D element soc_p"][e],vn,vp,
            a["thermal2D electrochemical voltage"][e]*sc.phi,a["thermal2D collector voltage drop"][e]*sc.phi,Vcontact,
            a["thermal2D electronic connected mask"][e],a["thermal2D active_mask"][e],a[HC_DP][e],a[HC_DN][e],nn[e],np[e],
            Q[e],carry[e]+Q[e],Ec[e],Er[e],dn[e],dp[e])
        hc_row(io[:assembly],prefix,e,raw[HC_DP][e],raw[HC_DN][e],raw["negative electrode overpotential"][e]*sc.phi,
            raw["positive electrode overpotential"][e]*sc.phi,raw["thermal2D collector power"][e]*sc.P_ref,
            raw["thermal2D contact power"][e]*sc.P_ref)
        hc_row(io[:profiles],prefix,e,view(cn,:,e)...,view(cp,:,e)...,view(ce,:,e)...)
        for (field,x) in (("theta_n",part[1]),("theta_p",part[2]))
            for i in axes(x,1)
                if !(0 <= x[i,e] <= 1)
                    hc_row(io[:exceptions],prefix,e,field,i,x[i,e],"outside_[0_1]")
                elseif i==size(x,1) && !(0 < x[i,e] < 1)
                    hc_row(io[:exceptions],prefix,e,field,i,x[i,e],"surface_not_in_(0_1)")
                end
            end
        end
        for i in axes(ce,1)
            ce[i,e]>0 || hc_row(io[:exceptions],prefix,e,"ce_mol_m3",i,ce[i,e],"nonpositive")
        end
        for (field,v) in (("SOC_n",a["thermal2D element soc_n"][e]),("SOC_p",a["thermal2D element soc_p"][e]))
            0<=v<=1 || hc_row(io[:exceptions],prefix,e,field,missing,v,"outside_SOC_mapping")
        end
    end
    return maximum(abs,dn),maximum(abs,dp)
end

function hc_mechanics(io,prefix,c,a,T,committed,stress,k,angles)
    mesh = c.mesh["czm"]
    sub = mesh.czm_submesh
    m = JuBat.compute_czm_strain_inputs(c,a,T)
    inferred = (dT=m.dT_czm,Δsn=m.Δtheta_n_czm,Δsp=m.Δtheta_p_czm)
    if !isnothing(committed)
        committed == inferred || error("mechanical load disagrees with committed state at $prefix")
    end
    load = isnothing(committed) ? inferred : committed
    pe,ne = zeros(length(a[HC_BRANCH])),zeros(length(a[HC_BRANCH]))
    dt = similar(pe)
    for i in eachindex(sub.thermal_elem_map)
        parent = sub.thermal_elem_map[i]
        mt = sub.material_type[i]
        mt===:PE && (pe[parent]=load.Δsp[i])
        mt===:NE && (ne[parent]=load.Δsn[i])
        dt[parent]=load.dT[i]
        cs,sn = angles[i]
        xx,yy,xy = stress[1][i,k],stress[2][i,k],stress[3][i,k]
        rr = cs^2*xx + sn^2*yy + 2*sn*cs*xy
        tt = sn^2*xx + cs^2*yy - 2*sn*cs*xy
        rt = (yy-xx)*sn*cs + xy*(cs^2-sn^2)
        hc_row(io[:polar],prefix,i,rr,tt,rt)
    end
    @assert ne==a[HC_VOL_N].-c.param.NE.cs0 && pe==a[HC_VOL_P].-c.param.PE.cs0
    for e in eachindex(pe)
        n,p = ne[e],pe[e]
        cn,cp = (JuBat.eigenstrain_of(c.param,mt,0.,n,p) for mt in (:NE,:PE))
        tn,tp,tnc,tpc = (JuBat.eigenstrain_of(c.param,mt,dt[e],0.,0.) for mt in (:NE,:PE,:NCC,:PCC))
        hc_row(io[:load],prefix,e,dt[e]*c.param.scale.T_ref,n,p,cn,cp,tn,tp,tnc,tpc,cn+tn-tnc,cp+tp-tpc)
    end
    return load
end

function hc_stamps(setup,name,res,offset)
    dir = joinpath(setup.casedir,"cycle_0001")
    rows = [split(l,',') for l in Iterators.drop(eachline(joinpath(dir,"mechanical_steps.csv")),1)
        if startswith(l,"1,$name,")]
    if name===:rest1
        snapshot = readlines(joinpath(dir,"rest1_0.0s","mechanical_steps.csv"))
        pushfirst!(rows,split(only(snapshot[2:end]),','))
    end
    ts = res.solve_result["time [s]"]
    @assert length(rows)==length(ts) && length(ts)>1 && first(ts)==0 && all(diff(ts).>0)
    @assert res.t_start+last(ts)==res.t_end==res.final_state.t_global
    dt = Float64[]
    for (k,r) in enumerate(rows)
        @assert r[1]=="1" && r[2]==string(name) && parse(Int,r[3])==offset+k-1
        @assert parse(Float64,r[4])==res.t_start+ts[k] && parse(Float64,r[5])==ts[k]
        @assert parse(Bool,r[14])==(name===:rest1 || k>1)
        k==1 || parse(Bool,r[11]) || error("nonconverged mechanical step $(r[3])")
        h = parse(Float64,r[7])
        @assert k==1 ? h==0 : isapprox(h,ts[k]-ts[k-1];atol=1e-11,rtol=1e-12)
        push!(dt,h)
    end
    return dt
end

function hc_export_phase(setup,geo,name,res,h,offset,carry,prior)
    (; case, casedir, id) = setup
    r,state = res.solve_result,res.final_state
    sc,p = case.param.scale,case.param_dim
    ts = r["time [s]"]
    dt = hc_stamps(setup,name,res,offset)
    Iapp = name===:discharge ? 5. : 0.
    @assert all(==(Iapp),r["cell current [A]"])
    # phase_completed is called after the original options have been restored.
    # Evaluate, but never advance, an isolated endpoint with this phase's own current.
    opt = deepcopy(case.opt)
    opt.Current = t -> Iapp
    endpoint_case = JuBat.Case(p,case.param,opt,case.mesh,case.index)
    _,_,_,endvars,_ = JuBat.CallModel(endpoint_case,copy(state.y),h["time"][length(ts)];
        jacobi="update",mech=state.mech,collect_output=true)
    ea = hc_column(endvars,1)
    @assert only(ea["cell current"])*p.cell.I1C==Iapp
    if name===:discharge
        @assert isapprox(only(ea["cell voltage"])*sc.phi,r["accepted end voltage [V]"];atol=1e-11,rtol=0.)
    end
    sample = JuBat.sample_mechanical_load(case,state.y;dt_seconds=last(dt),sample_time_seconds=res.t_end)
    @assert JuBat.mechanical_eigenstrain(sample)==state.mech.last_eigenstrain
    cz = case.mesh["czm"]
    angles = map(eachrow(cz.bulk_element)) do nodes
        x,y = sum(cz.node[nodes,1]),sum(cz.node[nodes,2])
        (x/hypot(x,y),y/hypot(x,y))
    end
    stress = map(key -> r["diffusion stress $key [Pa]"],("xx","yy","xy"))
    qcols = ("thermal2D transferred charge [C]","thermal2D collector dissipated energy [J]","thermal2D contact dissipated energy [J]")
    nd = length(geo.vol)
    expected = ntuple(_ -> zeros(nd),3)
    start_n = geo.ref .* (p.NE.thickness*p.NE.eps_s*sc.cn_max) .* view(h[HC_VOL_N],:,1)
    start_p = geo.ref .* (p.PE.thickness*p.PE.eps_s*sc.cp_max) .* view(h[HC_VOL_P],:,1)
    Tstart = r["thermal2D temperature at nodes [K]"][:,1]
    dir = mkpath(joinpath(casedir,"accepted",string(name)))
    hc_phase_tables(dir,case) do io
        prev = nothing
        Egen = Eout = 0.
        for k in eachindex(ts)
            initial,last_sample = k==1,k==length(ts)
            step = offset+k-1
            t = res.t_start+ts[k]
            prefix = join((id,1,name,step,t),',')
            Tnd = h[HC_T][:,k]
            T = Tnd.*sc.T_ref
            raw = hc_column(h,k)
            # No global shift. Interior scalar/chemical sources of a constant-current phase
            # are observed in the next assembly. T, stress and propagated budgets stay at k.
            a = initial ? raw : last_sample ? ea : hc_column(h,k+1)
            source = initial ? "initial" : last_sample ? "endpoint" : "next_in_phase"
            source_step = initial || last_sample ? step : step+1
            yhash = hc_state_hash(case,a,Tnd)
            if initial || last_sample
                direct = initial ? (isnothing(prior) ? JuBat.ModelInitialisation(case) : prior.y) : state.y
                @assert yhash==hc_digest(direct)
            end
            lsource = initial ? (isnothing(prior) ? "uninitialized" : "inherited") : last_sample ? "committed" : "reconstructed"
            load = nothing
            if lsource!="uninitialized"
                committed = initial ? prior.mech.last_eigenstrain : last_sample ? state.mech.last_eigenstrain : nothing
                load = hc_mechanics(io,prefix,case,a,Tnd,committed,stress,k,angles)
            end
            hc_temperature(io,prefix,case,geo,T)
            b = map(key -> view(r[key],:,k),qcols)
            inv_n,inv_p = hc_chemistry(io,prefix,case,geo,a,raw,b,carry,start_n,start_p)
            op = hc_foil(io,prefix,geo,raw,case,T,Iapp;aligned=false)
            aligned = hc_foil(io,prefix,geo,a,case,T,Iapp;aligned=true)
            # Integrate the actual heat and current operators. A changed contact map refreshes
            # the CN left source at the same y, T and current as this step's right assembly.
            src = (raw[HC_BRANCH].*sc.I_typ,raw["thermal2D collector power"].*sc.P_ref,raw["thermal2D contact power"].*sc.P_ref)
            refresh = k>2 && (prev.dp!=raw[HC_DP] || prev.dn!=raw[HC_DN])
            if !initial
                w = k==2 ? 1. : 0.5
                for i in 1:3
                    left = refresh ? src[i] : prev.src[i]
                    expected[i] .+= dt[k].*((1-w).*left .+ w.*src[i])
                end
                Egen += dt[k]*((1-w)*(refresh ? op.gen : prev.gen)+w*op.gen)
                Eout += dt[k]*((1-w)*prev.out+w*op.out)
            end
            prev = (; src, op.gen, op.out, dp=raw[HC_DP],dn=raw[HC_DN])
            errs = ntuple(i -> maximum(abs,b[i].-expected[i]),3)
            stored = dot(geo.cap,T .- Tstart)
            I = a[HC_BRANCH].*sc.I_typ
            @assert abs(sum(I)-Iapp)<1e-7 && abs(sum(aligned.weld)-Iapp)<1e-7
            hc_row(io[:balance],prefix,sum(I),sum(aligned.weld),sum(abs,I),sum(abs,aligned.weld),
                sum(b[1]),Egen,Eout,stored,Egen-Eout-stored,errs...,inv_n,inv_p,max(op.err,aligned.err),sum(abs,b[1]))
            valid = only(a["thermal2D terminal voltage valid"])==1
            rawvalid = r["cell voltage valid"][k]
            assembly_time = initial ? t : res.t_start+ts[k-1]
            scheme = initial ? "origin" : k==2 ? "BE" : "CN"
            hc_row(io[:clock],prefix,ts[k],dt[k],assembly_time,k<=2 ? res.t_start : t,initial ? step : step-1,
                source,source_step,lsource,scheme,refresh,Iapp,rawvalid ? r["cell voltage [V]"][k] : missing,rawvalid,
                valid ? only(a["cell voltage"])*sc.phi : missing,valid,only(a["thermal2D Vsolve status"]),
                only(a["thermal2D Vsolve iters"]),last_sample ? r["termination_reason"] : missing,
                yhash,hc_field_hash(a),hc_digest(load))
        end
    end
end

