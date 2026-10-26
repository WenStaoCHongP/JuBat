# Read existing ntheta20 snapshots only. No CallModel, Solve, or state advance.
using SHA, Serialization, Statistics, TOML, LinearAlgebra
include(joinpath(@__DIR__,"czm_cycling_n20.jl"))
include(joinpath(@__DIR__,"arc_validation_identity_20261025.jl"))

function extract_fixed5_n20_reference()
    length(ARGS)==1 || error("Supply explicitly reviewed candidate source manifest")
    root=normpath(joinpath(@__DIR__,".."))
    original=joinpath(root,"output","check_czm_n20_gp_off_fixed5_cycle","20261026_gp_basic_off_fixed5_134143_fdf4689f")
    out=joinpath(root,"docs","validation","arc_cycle_20261025","onset_mesh_audit","grid","n20_reference")
    mkpath(out)
    entry_sha=bytes2hex(sha256(read(@__FILE__)))
    identity=arc_source_manifest(root,joinpath(out,"source_manifest_before.csv"))
    reviewed=Dict(split(line,',';limit=2)[1]=>split(line,',';limit=2)[2] for line in readlines(ARGS[1])[2:end])
    @assert identity==reviewed && VERSION==v"1.11.2" && Threads.nthreads()==1 && BLAS.get_num_threads()==1
    # The saved parameter closures were created by the original probe and case ChooseCell calls.
    JuBat.ChooseCell("Jellyroll");JuBat.ChooseCell("Jellyroll")
    cfg=open(deserialize,joinpath(original,"configuration.bin"))
    failed=open(deserialize,joinpath(original,"failed_gp_step_input.bin"))
    cm=cfg.mesh["czm"];sub=cm.czm_submesh;tm=cfg.mesh["thermal2D"]
    mpn=cfg.mesh["negative particle"];mpp=cfg.mesh["positive particle"]
    nrn=mpn.nlen;nrp=mpp.nlen;nchem=nrn+nrp+cfg.mesh["electrolyte"].nlen
    ne=size(tm.element,1);nb=size(cm.bulk_element,1);Tref=cfg.param.scale.T_ref;L=cfg.param.scale.L
    ne_parent=Vector{Int}(undef,ne);pe_parent=Vector{Int}(undef,ne)
    seen_ne=falses(ne);seen_pe=falses(ne)
    for b in 1:nb
        parent=sub.thermal_elem_map[b]
        if sub.material_type[b]==:NE && !seen_ne[parent]
            ne_parent[parent]=b;seen_ne[parent]=true
        elseif sub.material_type[b]==:PE && !seen_pe[parent]
            pe_parent[parent]=b;seen_pe[parent]=true
        end
    end
    @assert all(seen_ne) && all(seen_pe)
    summary=open(joinpath(out,"reference_field_summary.csv"),"w")
    fields=open(joinpath(out,"reference_parent_fields.csv"),"w")
    println(summary,"event,t_state_s,T_node_min_K,T_node_max_K,T_node_mean_K,T_parent_min_K,T_parent_max_K,T_parent_mean_K,SOCn_min,SOCn_max,SOCn_mean,SOCp_min,SOCp_max,SOCp_mean,F_tc_norm,F_tc_inf,D_max_element,D_max_gp")
    println(fields,"event,t_state_s,parent_thermal,parent_x_m,parent_y_m,T_parent_K,SOCn,SOCp")
    stats(x)=(minimum(x),maximum(x),mean(x))
    saved_sha=Dict{String,String}()
    for (event,name) in (("initial","initial.bin"),("discharge_end","discharge_accepted.bin"),("last_accepted","last_accepted.bin"))
        path=joinpath(original,name);saved_sha[name]=bytes2hex(sha256(read(path)))
        a=open(deserialize,path)
        T=a.y[ne*nchem+1:ne*nchem+tm.nlen]
        sn=[JuBat.particle_volume_average(a.y[(p-1)*nchem+1:(p-1)*nchem+nrn],mpn) for p in 1:ne]
        sp=[JuBat.particle_volume_average(a.y[(p-1)*nchem+nrn+1:(p-1)*nchem+nrn+nrp],mpp) for p in 1:ne]
        Tp=[sum(T[tm.element[p,:]])/4 for p in 1:ne]
        dT=[Tp[sub.thermal_elem_map[b]]-cfg.param.cell.T0 for b in 1:nb]
        dsn=[sub.material_type[b]==:NE ? sn[sub.thermal_elem_map[b]]-cfg.param.NE.cs0 : 0.0 for b in 1:nb]
        dsp=[sub.material_type[b]==:PE ? sp[sub.thermal_elem_map[b]]-cfg.param.PE.cs0 : 0.0 for b in 1:nb]
        ftc=JuBat.assemble_thermal_chemical_load(cm,cfg.param,dT,dsn,dsp)
        if event=="last_accepted"
            @assert a.t_global==failed.load.sample_time_seconds
            @assert dT==failed.load.dT && dsn==failed.load.Δsoc_n && dsp==failed.load.Δsoc_p
        end
        if event=="initial"
            @assert all(==(cfg.param.cell.T0),T) && all(x->isapprox(x,cfg.param.NE.cs0;rtol=0,atol=8eps(cfg.param.NE.cs0)),sn)
            @assert all(x->isapprox(x,cfg.param.PE.cs0;rtol=0,atol=8eps(cfg.param.PE.cs0)),sp)
        end
        gp=JuBat.gp_history_for_step(a.mech,cm)
        println(summary,join((event,a.t_global,stats(T*Tref)...,stats(Tp*Tref)...,stats(sn)...,stats(sp)...,norm(ftc),norm(ftc,Inf),maximum(s.D for s in a.mech.damage_states),maximum(s.D for s in gp)),","))
        for parent in 1:ne
            xy=vec(mean(tm.node[tm.element[parent,:],:];dims=1))*L
            println(fields,join((event,a.t_global,parent,xy[1],xy[2],Tp[parent]*Tref,sn[parent],sp[parent]),","))
        end
    end
    foreach(close,(summary,fields))
    failedsha=bytes2hex(sha256(read(joinpath(original,"failed_gp_step_input.bin"))))
    xi=JuBat.NCweight(sub.mesh_bonded.gs.order)[2]
    open(joinpath(out,"interface_geometry.csv"),"w") do io
        println(io,"coh_id,gp_id,xi,interface_type,x_m,y_m,radius_m,theta_mod_rad,chord_m,winding_turn,parent_thermal,parent_x_m,parent_y_m")
        for (c,coh) in enumerate(cm.cohesive_elements),g in eachindex(xi)
            p1=cm.node[coh.nodes_bottom[1],:];p2=cm.node[coh.nodes_bottom[2],:]
            xy=((1-xi[g])*p1+(1+xi[g])*p2)/2*L
            parent=sub.thermal_elem_map[coh.host_outer_elem]
            pxy=vec(mean(tm.node[tm.element[parent,:],:];dims=1))*L
            println(io,join((c,g,xi[g],coh.interface_type,xy[1],xy[2],norm(xy),atan(xy[2],xy[1]),coh.length*L,sub.winding_turn[coh.host_outer_elem],parent,pxy[1],pxy[2]),","))
        end
    end
    after=arc_source_manifest(root,joinpath(out,"source_manifest_after.csv"))
    @assert after==identity && bytes2hex(sha256(read(@__FILE__)))==entry_sha
    open(joinpath(out,"extraction_metadata.toml"),"w") do io
        TOML.print(io,Dict("entry_sha256"=>entry_sha,"source_unchanged"=>true,"source_paths"=>length(identity),
            "reference_run"=>basename(original),"input_sha256"=>saved_sha,"failed_input_sha256"=>failedsha,
            "thermal_nodes"=>tm.nlen,"thermal_elements"=>ne,"bulk_elements"=>nb,"cohesive_elements"=>length(cm.cohesive_elements),
            "initial_T_K"=>cfg.param.cell.T0*Tref,"initial_csn_normalized"=>cfg.param.NE.cs0,"initial_csp_normalized"=>cfg.param.PE.cs0,"initial_ce_normalized"=>cfg.param.EL.ce0,
            "failed_load_matches_last_accepted_reconstructed_fields_exactly"=>true,
            "time_scope"=>"Only saved t=0,1800,2000.000036 states. No interpolation and no n20 simulation rerun.",
            "mean_scope"=>"Arithmetic nodal/parent-element means; Ftc nodal norm is mesh dependent",
            "diagnostic_input_scope"=>"Existing fixed5 gp_basic OFF trajectory. Separate from the earlier arc frozen p3/p4/p5 tangent diagnosis."))
    end
    println("REFERENCE_EXTRACT_SUCCESS no_solve=true thermal_elements=",ne," source_paths=",length(identity))
end
if abspath(PROGRAM_FILE)==@__FILE__
    extract_fixed5_n20_reference()
end
