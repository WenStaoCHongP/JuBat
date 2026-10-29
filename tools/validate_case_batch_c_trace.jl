using Serialization, LinearAlgebra
include(joinpath(@__DIR__,"..","src","JuBat.jl"))
using .JuBat
const C_OUT = normpath(joinpath(@__DIR__,"..","output","validate_case_batch_c_trace"))
mkpath(C_OUT)

function mech_numbers(ms)
    ms === nothing && return nothing
    return (;u=copy(ms.u_prev), damage=map(s->Tuple(getfield(s,f) for f in fieldnames(typeof(s))),ms.damage_states),
        gp=ms.gp_damage_states === nothing ? nothing : map(s->Tuple(getfield(s,f) for f in fieldnames(typeof(s))),ms.gp_damage_states),
        plastic=ms.plastic_states === nothing ? nothing : map(s->(;eps_p=s.eps_p,kappa=s.kappa,sigma=s.sigma),ms.plastic_states),
        prestress=deepcopy(ms.winding_prestress),node_ref=deepcopy(ms.node_ref),initialized=ms.mechanics_initialized,
        last_eigenstrain=deepcopy(ms.last_eigenstrain))
end
function numerical_result(result)
    Dict(k=>deepcopy(v) for (k,v) in result if !startswith(k,"timing ") && k!="final_state")
end
function fixture_c(kind; param=JuBat.ChooseCell("Jellyroll"))
    p=param
    opt=JuBat.Option(model="SPMe",Nn=3,Ns=2,Np=3,Nrn=4,Nrp=4,
        thermalmodel="distributed2D",thermal_enabled=true,per_element_spme=true)
    opt.mechanicalmodel="none";opt.Current=t->0.5;opt.time=[0.0,0.03];opt.dt=[0.01,0.01];opt.dtType="constant"
    opt.czm.enabled=kind in ("gp","geo")
    opt.czm.area_loss_enabled=true;opt.czm.update_interval=2
    opt.czm.iter_method=kind=="gp" ? "gp_basic" : "basic"
    opt.czm.geo_nonlinear=kind=="geo";opt.czm.j2_plasticity=kind=="geo";opt.czm.winding_prestress=kind=="geo"
    c=JuBat.SetCase(p,opt)
    md=JuBat.jellyroll_collector_seed_mesh(c.param;nθ=8,gsorder=2,czm_enabled=opt.czm.enabled)
    c=JuBat.setup_thermal2D_mesh(c,md)
    if opt.czm.enabled
        c.mesh["czm"]=JuBat.create_czm_mesh(md.czm_submesh,c.mesh["thermal2D"])
        c.mesh["mechanical boundary nodes"] = (
            bonded=JuBat.mechanical_boundary_nodes(md.czm_submesh.mesh_bonded,
                md.czm_submesh.mesh_bonded.element,md.czm_submesh,c.param),
            czm=JuBat.mechanical_boundary_nodes(c.mesh["czm"],
                c.mesh["czm"].bulk_element,md.czm_submesh,c.param))
    end
    return c
end

if abspath(PROGRAM_FILE)==@__FILE__
    println("Historical B-to-C comparison retired: current temperature/current contract intentionally changes its exported trace. Reusable fixtures remain available via include; historical output is preserved.")
end
