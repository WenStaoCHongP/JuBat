function validate_electrical_contact_options(opt::Option)
    opt.czm.contact_resistance_enabled || return nothing
    opt.czm.enabled || throw(ArgumentError(
        "electrical contact resistance requires czm.enabled=true and cohesive damage history"))
    opt.model == "SPMe" && opt.per_element_spme && opt.thermalmodel == "distributed2D" ||
        throw(ArgumentError("electrical contact requires SPMe + per_element_spme + distributed2D"))
    return nothing
end

function SetCase(param_dim::Params, opt::Option, y0::Array=[])
    """
    A function to set up the case study
        Input: param_dim::Params, opt::Option
        Output: case 
    """

    validate_case_separator_options(opt)
    if opt.mix
        opt.model == "SPMe" && opt.per_element_spme && opt.thermal_enabled &&
            opt.thermalmodel == "distributed2D" ||
            throw(ArgumentError("mix requires multi-SPMe, enabled distributed2D thermal model"))
        for (name, electrode) in (("NE",param_dim.NE),("PE",param_dim.PE))
            electrode.dUdx !== nothing && electrode.d2UdxdT !== nothing ||
                throw(ArgumentError("mix requires explicit real-stoichiometry dUdx and d2UdxdT for $name"))
        end
    end
    if opt.foil_collection_enabled
        opt.model == "SPMe" && opt.per_element_spme && opt.thermal_enabled &&
            opt.thermalmodel == "distributed2D" ||
            throw(ArgumentError("foil collection requires multi-SPMe and an enabled distributed2D thermal model"))
        opt.foil_collection_nz >= 1 || throw(ArgumentError("foil collection requires at least one axial interval"))
    end
    validate_electrical_contact_options(opt)
    if opt.czm.contact_resistance_enabled
        param_dim.PCC.rho_contact !== nothing && param_dim.NCC.rho_contact !== nothing ||
            throw(ArgumentError("electrical contact requires PCC/NCC.rho_contact"))
    end
    if opt.model != "SPMe" && opt.model != "thermal" &&
        (param_dim.NE.i0 !== nothing || param_dim.PE.i0 !== nothing)
        throw(ArgumentError("a complete exchange-current law requires SPMe"))
    end
    param_dim = deepcopy(param_dim)
    param = NormaliseParam(param_dim)
    param_dim.scale.h = param.scale.h
    if opt.thermalmodel in ("distributed2D", "ring2D", "ring2D_polar")
        isfinite(param_dim.cell.lambda_r) && param_dim.cell.lambda_r > 0 ||
            throw(ArgumentError("$(opt.thermalmodel) requires positive finite cell.lambda_r"))
        isfinite(param.scale.h) && param.scale.h >= 0 ||
            throw(ArgumentError("$(opt.thermalmodel) requires a nonnegative finite cell.h and Biot number"))
    end

    if opt.model == "thermal"
        # The caller installs the selected thermal mesh before solving.
        mesh = Dict{String,Any}()
        index = Dict{String,Union{Array{Int64},Int64}}()
        return Case(param_dim, param, opt, mesh, index)
    end

    if opt.czm.enabled
        for (interface, collector) in (("PE-PCC", param.PCC), ("NE-NCC", param.NCC))
            normal = ("法向", collector.δ_0, collector.δ_c)
            shear = ("切向", collector.δ_0_t, collector.δ_c_t)
            # model1 keeps an elastic shear law, so it has no shear softening interval.
            modes = opt.czm.model == "mix" ? (normal, shear) : (normal,)
            for (mode, onset, failure) in modes
                if failure > 0 && onset > 0.1 * failure
                    ratio = round(onset / failure; sigdigits=3)
                    @warn "CZM $interface $mode 初始刚度过软：起损开度/失效开度=$ratio > 0.1。"
                end
            end
        end
    end

    # |--negative--|--separator--|--positive--|
    if opt.model == "SPM" || opt.model == "SPMe"
        # negative particle
        mesh_np = SetMesh([0, param.NE.rs], opt.Nrn, opt.meshType, opt.gsorder)
        # positive particle
        mesh_pp = SetMesh([0, param.PE.rs], opt.Nrp, opt.meshType, opt.gsorder)
        mesh = Dict{String,Any}("negative particle"=> mesh_np, "positive particle"=>mesh_pp)
        index = Dict(
            "negative particle lithium concentration"=> collect(1:mesh_np.nlen),
            "positive particle lithium concentration"=> mesh_np.nlen .+ collect(1:mesh_pp.nlen),
            "negative particle surface lithium concentration"=> mesh_np.nlen,
            "positive particle surface lithium concentration"=> mesh_np.nlen + mesh_pp.nlen,
            )
        v0 = mesh_np.nlen + mesh_pp.nlen
        if opt.model == "SPMe"
            # electrolyte
            space = [0, param.NE.thickness,  param.NE.thickness + param.SP.thickness, param.PE.thickness + param.SP.thickness + param.NE.thickness]
            mesh_el = SetMesh(space, [opt.Nn, opt.Ns, opt.Np], opt.meshType, opt.gsorder)
            
            mesh_el_ne = PickElement(mesh_el, collect(1:opt.Nn))
            mesh_el_sp = PickElement(mesh_el, collect(opt.Nn + 1:opt.Nn + opt.Ns))
            mesh_el_pe = PickElement(mesh_el, collect(opt.Nn + opt.Ns + 1:opt.Nn + opt.Ns +  opt.Np))
            mesh["electrolyte"] = mesh_el
            mesh["negative electrode"] = mesh_el_ne
            mesh["separator"] = mesh_el_sp
            mesh["positive electrode"] = mesh_el_pe
            index["electrolyte lithium concentration"] = v0 .+ collect(1:mesh_el.nlen)
            index["electrolyte lithium concentration in negative electrode"] = v0 .+ collect(1:mesh_el_ne.nlen)
            index["electrolyte lithium concentration in positive electrode"] = v0 + mesh_el.nlen .- collect(mesh_el_pe.nlen - 1:-1:0)
            index["electrolyte lithium concentration in separator"] = v0 + mesh_el_ne.nlen - 1 .+ collect(1: mesh_el_sp.nlen)
            v0 += mesh_el.nlen
        end
    elseif opt.model == "P2D"
        # negative particle
        mesh_np = SetMesh([0, param.NE.rs], opt.Nrn, opt.meshType, opt.gsorder)
        # positive particle
        mesh_pp = SetMesh([0, param.PE.rs], opt.Nrp, opt.meshType, opt.gsorder)
        # electrolyte   
        space = [0, param.NE.thickness,  param.NE.thickness + param.SP.thickness, param.PE.thickness + param.SP.thickness + param.NE.thickness]
        mesh_el = SetMesh(space, [opt.Nn, opt.Ns, opt.Np], opt.meshType, opt.gsorder)
        mesh_el_ne = PickElement(mesh_el, collect(1:opt.Nn))
        mesh_el_sp = PickElement(mesh_el, collect(opt.Nn + 1:opt.Nn + opt.Ns))
        mesh_el_pe = PickElement(mesh_el, collect(opt.Nn + opt.Ns + 1:opt.Nn + opt.Ns +  opt.Np))
        mesh_nps = MultipleMesh(mesh_np, mesh_el_ne.nlen)
        mesh_pps = MultipleMesh(mesh_pp, mesh_el_pe.nlen)

        mesh = Dict{String,Any}(
            "negative particle" => mesh_nps, 
            "positive particle" => mesh_pps,
            "electrolyte" => mesh_el,
            "negative electrode" => mesh_el_ne,
            "separator" => mesh_el_sp,
            "positive electrode" => mesh_el_pe,
            )
        index = Dict(
            "negative particle lithium concentration"=> collect(1:mesh_nps.nlen),
            "positive particle lithium concentration"=> mesh_nps.nlen .+ collect(1:mesh_pps.nlen),
            "negative particle surface lithium concentration"=> collect(mesh_np.nlen:mesh_np.nlen:mesh_nps.nlen),
            "positive particle surface lithium concentration"=> mesh_nps.nlen .+ collect(mesh_pp.nlen:mesh_pp.nlen:mesh_pps.nlen),
            )
        v0 = mesh_nps.nlen + mesh_pps.nlen
        index["electrolyte lithium concentration"] = v0 .+ collect(1:mesh_el.nlen)
        index["electrolyte lithium concentration in negative electrode"] = v0 .+ collect(1:mesh_el_ne.nlen)
        index["electrolyte lithium concentration in positive electrode"] = v0 + mesh_el.nlen .- collect(mesh_el_pe.nlen - 1:-1:0)
        index["electrolyte lithium concentration in separator"] = v0 + mesh_el_ne.nlen - 1 .+ collect(1: mesh_el_sp.nlen)
        v0 += mesh_el.nlen
    end 
    if opt.thermalmodel == "lumped"
        index["temperature"] = [v0 + 1]
        v0 += 1
    elseif opt.thermalmodel == "distributed2D"
        # Use the first thermal DOF as a representative temperature in the state vector.
        index["temperature"] = [v0 + 1]
    end
    if opt.model == "P2D"
        index["negative electrode potential"] = v0 .+ collect(1:mesh_el_ne.nlen)
        index["positive electrode potential"] = v0 .+ mesh_el_ne.nlen .+ collect(1:mesh_el_pe.nlen)
        v0 += mesh_el_ne.nlen + mesh_el_pe.nlen
        index["electrolyte potential"] =  v0 .+ collect(1:mesh_el.nlen)
        index["electrolyte potential in negative electrode"] =  v0 .+ collect(1:mesh_el_ne.nlen)
        index["electrolyte potential in positive electrode"] =  v0 .+ mesh_el.nlen .- collect(mesh_el_pe.nlen - 1:-1:0)
        index["electrolyte potential in separator"] =  v0 + mesh_el_ne.nlen - 1 .+ collect(1: mesh_el_sp.nlen)
    end
    case = Case(param_dim, param, opt, mesh, index)
    if opt.model == "SPMe" && opt.per_element_spme
        initialize_spme_matrices!(case)
    end
    return case
end


mutable struct Case
    param_dim::Params                      # dimensional parameters
    param::Params                          # dimensionless parameters
    opt::Option                            # solver options
    mesh::Dict{String, Any}               # discretisation meshes
    index::Dict{String, Union{Array{Int64}, Int64}} # indices of unknowns
end
