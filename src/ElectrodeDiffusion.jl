function  ElectrodeDiffusion(electrode::Electrode, mesh::Mesh, mlen::Int64, c::Matrix{Float64}=zeros(Float64), theta::Float64=0.0, T::Float64=1.0)
    """
        Generate the system equatiuon of M du/dt=Ku+F
        inputs = electrode -- eledtrode parameter
                 mesh -- mesh
                 mlen -- length of unknowns
                 T -- temperature
        outputs = M -- mass matrix
                  K -- stiffness matrix
    """
    M = ElectrodeDiffusion_mass(mesh, mlen)
    K = ElectrodeDiffusion_stiffness(electrode, mesh, mlen, c, theta, T)
    return M, K
end

function ElectrodeDiffusion_mass(mesh::Mesh, mlen::Int64)
    Vi = mesh.element[mesh.gs.ele,:]
    coeff = mesh.gs.x.^2 .* mesh.gs.weight .* mesh.gs.detJ
    return Assemble(Vi, Vi, mesh.gs.Ni, mesh.gs.Ni, coeff, mlen)
end

function particle_gauss_concentration(mesh::Mesh, concentration)
    return sum(mesh.gs.Ni .* concentration[mesh.element[mesh.gs.ele, :]], dims=2)
end

function ElectrodeDiffusion_stiffness(electrode::Electrode, mesh::Mesh, mlen::Int64, c::Matrix{Float64}, theta::Float64, T::Float64=1.0)
    Ds_eff = electrode.Ds(c, T) * Arrhenius(electrode.Eac_D, T) .* (1 .+ theta .* c)
    Vi = mesh.element[mesh.gs.ele,:]
    coeff = - Ds_eff .* mesh.gs.x.^2 .* mesh.gs.weight .* mesh.gs.detJ
    return Assemble(Vi, Vi, mesh.gs.dNidx, mesh.gs.dNidx, coeff, mlen)
end
