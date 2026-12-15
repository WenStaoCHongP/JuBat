using Test, LinearAlgebra, Statistics, SparseArrays
include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
using .JuBat

const CONTACT_OUT = normpath(joinpath(@__DIR__, "..", "output", "test_contact_current_inventory"))

function test_gauss4_polynomials()
    @testset "Four-point Gauss polynomial moments" begin
        # Fifteen-digit tabulated constants, powers through seven and sixteen-term sums:
        # 128 eps bounds their accumulated double-precision rounding independently of the inventory gate.
        w,x=JuBat.GSweight(4,1)
        for k in 0:7
            exact=iseven(k) ? 2.0/(k+1) : 0.0
            @test dot(w,x[:,1].^k) ≈ exact atol=128eps(Float64)*max(1.0,abs(exact)) rtol=0
        end
        w,x=JuBat.GSweight(4,2)
        for k in 0:7, l in 0:7
            exact=(iseven(k) ? 2.0/(k+1) : 0.0)*(iseven(l) ? 2.0/(l+1) : 0.0)
            @test dot(w,x[:,1].^k .* x[:,2].^l) ≈ exact atol=128eps(Float64)*max(1.0,abs(exact)) rtol=0
        end
    end
end

# Synthetic contact parameters test the implementation, not an M50 calibration.
function contact_case(; enabled=true)
    p = JuBat.ChooseCell("Jellyroll")
    o = JuBat.Option(model="SPMe", Nn=3, Ns=2, Np=3, Nrn=4, Nrp=4,
        thermalmodel="distributed2D", thermal_enabled=true, per_element_spme=true)
    o.mechanicalmodel="none"; o.Current=_ -> 0.5
    o.time=[0.0, 0.03]; o.dt=[0.01, 0.01]; o.dtType="constant"
    if enabled
        p.PCC.rho_contact, p.NCC.rho_contact = 2e-5, 3e-5
        o.czm.enabled=true
        o.output_dir=mktempdir()
        o.czm.contact_resistance_enabled=true
    end
    c = JuBat.SetCase(p, o)
    md = JuBat.jellyroll_collector_seed_mesh(c.param; nθ=8, gsorder=2, czm_enabled=o.czm.enabled)
    c = JuBat.setup_thermal2D_mesh(c, md)
    if o.czm.enabled
        submesh = md.czm_submesh
        cm = JuBat.create_czm_mesh(submesh, c.mesh["thermal2D"])
        bonded = submesh.mesh_bonded
        c.mesh["czm"] = cm
        c.mesh["mechanical boundary nodes"] = (
            bonded=JuBat.mechanical_boundary_nodes(bonded, bonded.element, submesh, c.param),
            czm=JuBat.mechanical_boundary_nodes(cm, cm.bulk_element, submesh, c.param),
        )
    else
        @test !o.czm.contact_resistance_enabled && md.czm_submesh === nothing && !haskey(c.mesh,"czm")
    end
    return c
end

# Prescribe GP damage on a real CZM mesh for assembly and time-stepping tests.
function prescribed_damage(c, value)
    cm=c.mesh["czm"]; ms=JuBat.MechState(cm)
    weights=JuBat.NCweight(cm.czm_submesh.mesh_bonded.gs.order)[1]
    gp=[JuBat.DamageState() for _ in eachindex(cm.cohesive_elements), _ in eachindex(weights)]
    face_count=Dict{Tuple{Int,Symbol},Int}()
    for (i, face) in enumerate(cm.cohesive_elements)
        e=cm.czm_submesh.thermal_elem_map[face.host_outer_elem]
        key=(e,face.interface_type)
        face_count[key]=get(face_count,key,0)+1
        for g in eachindex(weights)
            d=value(e, face.interface_type, face_count[key], g)
            gp[i,g].D=d; gp[i,g].D_visc=d; gp[i,g].fractured=d==1.0
        end
    end
    ms.gp_damage_states=gp
    ms.damage_states=JuBat.aggregate_gp_damage_states(gp, weights)
    return ms
end

# Independent dimensional geometry: endpoint distance times height, then the two face resistors in arithmetic mean.
function physical_resistances(c)
    cm=c.mesh["czm"]; p=c.param_dim; ne=size(c.mesh["thermal2D"].element,1)
    Ap=[Float64[] for _ in 1:ne]; An=[Float64[] for _ in 1:ne]
    for face in cm.cohesive_elements
        e=cm.czm_submesh.thermal_elem_map[face.host_outer_elem]
        a,b=face.nodes_bottom
        area=norm(cm.node[b,:]-cm.node[a,:])*p.scale.L*p.cell.width
        push!(face.interface_type==:PE_PCC ? Ap[e] : An[e],area)
    end
    @test all(length.(Ap).==2) && all(length.(An).==2)
    @test all(e -> Ap[e][1]!=Ap[e][2] && An[e][1]!=An[e][2],1:ne)
    return (;Ap, An,
        Rp=[mean(p.PCC.rho_contact ./ A) for A in Ap],
        Rn=[mean(p.NCC.rho_contact ./ A) for A in An],
        Rmp=[mean(p.PCC.thickness ./ (p.PCC.sig .* A)) for A in Ap],
        Rmn=[mean(p.NCC.thickness ./ (p.NCC.sig .* A)) for A in An])
end

function assembly(c,y,ms,current)
    c.opt.Current=_ -> current
    return JuBat.CallModel(c,y,0.0; jacobi="update",mech=ms)
end

function heterogeneous!(c,y)
    nc=c.index["SPMe chemical block length"]; ne=size(c.mesh["thermal2D"].element,1)
    for e in 1:ne
        z=(e-1)/(ne-1)
        y[(e-1)*nc .+ c.index["negative particle lithium concentration"]] .*= 1-0.01z
        y[(e-1)*nc .+ c.index["positive particle lithium concentration"]] .*= 1+0.01z
        y[(e-1)*nc .+ c.index["electrolyte lithium concentration in negative electrode"]] .*= 1-0.003z
        y[(e-1)*nc .+ c.index["electrolyte lithium concentration in positive electrode"]] .*= 1+0.003z
    end
    ti=c.index["thermal2D temperature"]
    y[ti] .+= range(0.0,0.003;length=length(ti))
    return y
end

# Integrate the actual Q4 load vector; partition of unity makes sum(FT) the body-source integral.
function assembled_power(c,q)
    _,_,f=JuBat.ThermalDistributed2D(c,Dict("heat_source_fields"=>q))
    return sum(f)*c.param.scale.P_ref*c.param.cell.width
end

# Exact integral of the piecewise linear FE concentration against r^2, independent of production Gauss averaging.
function radial_average(c,mesh)
    integral=0.0
    for edge in eachrow(mesh.element)
        a,b=edge; r0,r1=mesh.node[a],mesh.node[b]
        integral += c[a]*(r1^3-r0^3)/3 + (c[b]-c[a])/(r1-r0)*
            ((r1^4-r0^4)/4-r0*(r1^3-r0^3)/3)
    end
    return integral/(maximum(mesh.node)^3/3)
end

function run_contact_tests()
    @testset "Contact current, inventory and dissipation" begin
        test_gauss4_polynomials()
        c=contact_case(); y=JuBat.ModelInitialisation_MultiSPMe(c)
        ne=size(c.mesh["thermal2D"].element,1); p=c.param; pd=c.param_dim
        geom=physical_resistances(c)
        pristine=prescribed_damage(c,(_,_,_,_)->0.0)
        ed=JuBat.electrical_resistance_data(c,pristine)

        @testset "G1 dimensional geometry, face maximum and uniform damage" begin
            @test ed.contact.Rp0*p.scale.R_cell ≈ geom.Rp rtol=64eps(Float64)
            @test ed.contact.Rn0*p.scale.R_cell ≈ geom.Rn rtol=64eps(Float64)
            @test ed.Rcc_p*p.scale.R_cell ≈ geom.Rmp rtol=256eps(Float64)
            @test ed.Rcc_n*p.scale.R_cell ≈ geom.Rmn rtol=256eps(Float64)
            ms=prescribed_damage(c,(e,k,f,g)->(k==:PE_PCC ? 0.1 : 0.4)+0.1*f+0.02*g)
            d=JuBat.electrical_resistance_data(c,ms).contact
            weights=JuBat.NCweight(c.mesh["czm"].czm_submesh.mesh_bonded.gs.order)[1]
            gp_mean=dot(weights,collect(eachindex(weights)))/sum(weights)
            @test d.Dp ≈ fill(0.3+0.02gp_mean,ne)
            @test d.Dn ≈ fill(0.6+0.02gp_mean,ne)
            for damage in (0.0,0.5,0.9), current in (0.5,-0.5)
                ms=prescribed_damage(c,(_,_,_,_)->damage)
                _,_,_,v,_=assembly(c,y,ms,current)
                R=(geom.Rp+geom.Rn)/(1-damage)
                @test v["thermal2D contact conductance"]/p.scale.R_cell ≈ 1 ./ R rtol=128eps(Float64)
                Ib=v["thermal2D element branch current"]*p.scale.I_typ
                @test sum(Ib) ≈ current atol=p.scale.I_typ*1e-10 rtol=0
                @test v["thermal2D contact voltage drop"]*p.scale.phi ≈ Ib.*R rtol=128eps(Float64)
                @test v["thermal2D contact power"]*p.scale.P_ref ≈ Ib.^2 .*R rtol=128eps(Float64)
            end
        end

        @testset "G2 heterogeneous loaded and resting real CallModel" begin
            yh=heterogeneous!(c,copy(y))
            ms=prescribed_damage(c,(e,k,_,_)->k==:PE_PCC ? 0.7*e/ne : 0.2+0.3*e/ne)
            areas = c.mesh["thermal2D element area"]
            area_fraction = areas ./ sum(areas)
            for current in (0.5,0.0,-0.5)
                M,K,F,v,_=assembly(c,yh,ms,current)
                Ib=v["thermal2D element branch current"]*p.scale.I_typ
                @test all(isfinite,nonzeros(M)) && all(isfinite,nonzeros(K)) && all(isfinite,F)
                @test abs(sum(Ib)-current)<=p.scale.I_typ*1e-10
                @test maximum(abs.(v["thermal2D branch terminal voltage"].-v["cell voltage"]))<=1e-8
                @test all(>=(0),v["thermal2D collector power"]) && all(>=(0),v["thermal2D contact power"])
                I_e = v["thermal2D element normalized full-material current"]
                @test I_e ≈ Ib ./ (area_fraction .* p.scale.I_typ) rtol=32eps(Float64)
                if current == 0.0
                    @test minimum(Ib) < 0 < maximum(Ib)
                    @test minimum(I_e) < 0 < maximum(I_e)
                    T_e = JuBat.ElementNodalMean(c.mesh["thermal2D"], JuBat.get_thermal_dofs(yh,c))
                    V_zero_current = v["thermal2D element zero-current voltage"]
                    @test v["thermal2D diagnostic zero-current voltage"] == mean(V_zero_current)
                    for e in (1, cld(ne, 2), ne)
                        _, _, _, at_zero = JuBat.SPMe(c, JuBat.extract_element_state(yh,e,c), 0.0;
                            e=e, I_e=0.0, T_e=T_e[e], workspace=JuBat.create_element_workspace(c))
                        @test V_zero_current[e] ≈ at_zero["cell voltage"] atol=2e-12 rtol=0
                    end
                end
            end
        end

        @testset "G3 local, total and near disconnection" begin
            for pole in (:PE_PCC,:NE_NCC)
                ms=prescribed_damage(c,(e,k,_,_)->e==1 && k==pole ? 1.0 : 0.2)
                _,_,F,v,_=assembly(c,y,ms,0.5)
                @test v["thermal2D electronic connected mask"][1]==0.0
                @test v["thermal2D element branch current"][1]==0.0
                @test v["thermal2D collector power"][1]==v["thermal2D contact power"][1]==0.0
                @test isnan(v["thermal2D contact voltage drop"][1]) && isnan(v["thermal2D branch terminal voltage"][1])
                @test v["thermal2D terminal voltage valid"]==1.0
                @test all(iszero,F[1:c.index["SPMe chemical block length"]])
            end
            ms=prescribed_damage(c,(_,_,_,_)->1.0)
            yd=copy(y); ni=c.index["negative particle lithium concentration"]
            yd[ni] .+= range(0.0,0.005;length=length(ni))
            M,K,F,v,_=assembly(c,yd,ms,0.0)
            nc=ne*c.index["SPMe chemical block length"]
            @test v["thermal2D Vsolve status"]==4.0 && v["thermal2D terminal voltage valid"]==0.0
            @test isnan(v["cell voltage"]) && isfinite(v["thermal2D diagnostic zero-current voltage"])
            @test all(iszero,v["thermal2D element branch current"])
            @test all(iszero,v["thermal2D collector power"]) && all(iszero,v["thermal2D contact power"])
            @test all(iszero,F[1:nc]) && norm(K[1:nc,1:nc]*yd[1:nc])>0
            h=1e-5/p.scale.t0
            diffused=(M[1:nc,1:nc]-h*K[1:nc,1:nc])\(M[1:nc,1:nc]*yd[1:nc])
            @test norm(diffused-yd[1:nc])>0 && all(isfinite,diffused)
            @test_throws ErrorException assembly(c,y,ms,0.5)
            for damage in (1-2.0^-30,1-2.0^-40,prevfloat(1.0))
                near=prescribed_damage(c,(e,k,_,_)->e==1 && k==:PE_PCC ? damage : 0.0)
                _,_,_,v,_=assembly(c,y,near,0.5)
                R=geom.Rp[1]/(1-damage)+geom.Rn[1]
                @test v["thermal2D active_mask"][1]==1.0
                @test v["thermal2D contact conductance"][1]/p.scale.R_cell ≈ 1/R rtol=128eps(Float64)
                @test maximum(abs.(v["thermal2D branch terminal voltage"].-v["cell voltage"]))<=1e-8
            end
            @test_throws ErrorException JuBat.CallModel(c,y,0.0;jacobi="update",mech=nothing)
            bad=JuBat.ChooseCell("Jellyroll"); bad.PCC.rho_contact=nothing
            @test_throws ArgumentError JuBat.SetCase(bad,deepcopy(c.opt))
        end

        @testset "G4 scaled Schur accepts a representable tiny conductance" begin
            coeff=(C1=4.0,C2=0.0,alpha_p=-1.0,alpha_n=1.0,C5=1.0)
            q=[0.0,2.0]
            V,ok,_=JuBat.newton_iteration(q,0.0,2,[0.5,0.5],1.0,[coeff,coeff];
                g_contact=fill(2.0^-48,2),r_collector=zeros(2),active_mask=trues(2))
            @test ok && q==[1.0,1.0]
            @test V==4.0-(1.0+2.0^48)
        end

        @testset "G5 dimensional port power and independent Q4 assembly" begin
            ms=prescribed_damage(c,(e,k,_,_)->k==:PE_PCC ? 0.6*e/ne : 0.3)
            for current in (0.5,-0.5)
                _,_,_,v,_=assembly(c,y,ms,current)
                Ib=v["thermal2D element branch current"]*p.scale.I_typ
                for (key,R,qkey) in (("positive",geom.Rmp,"q_pcc"),("negative",geom.Rmn,"q_ncc"))
                    # A constant current in each full-thickness slab gives delta(phi)=j*t/sigma and volume heat=j^2/sigma.
                    P=Ib.^2 .* R
                    @test v["thermal2D $key collector power"]*p.scale.P_ref ≈ P rtol=512eps(Float64)
                    @test assembled_power(c,v["thermal2D $qkey"]) ≈ sum(P) rtol=512eps(Float64)
                end
                Pm=Ib.*(v["thermal2D collector voltage drop"]*p.scale.phi)
                Pc=Ib.*(v["thermal2D contact voltage drop"]*p.scale.phi)
                @test v["thermal2D collector power"]*p.scale.P_ref ≈ Pm rtol=128eps(Float64)
                @test v["thermal2D contact power"]*p.scale.P_ref ≈ Pc rtol=128eps(Float64)
                @test assembled_power(c,v["thermal2D q_contact"]) ≈ sum(Pc) rtol=256eps(Float64)
                @test v["thermal2D q_collector"]==v["thermal2D q_pcc"]+v["thermal2D q_ncc"]
                # Electrode solid current falls linearly; its integral mean square is j(0)^2/3.
                I_e=v["thermal2D element normalized full-material current"]; f=c.mesh["thermal2D layer weights"]
                area_ratio=p.scale.L^2/pd.cell.area
                T_nodes=y[c.index["thermal2D temperature"]]
                T_K=[mean(T_nodes[nodes])*p.scale.T_ref for nodes in eachrow(c.mesh["thermal2D"].element)]
                sig_n=[Base.invokelatest(pd.NE.sig,T) for T in T_K].*p.NE.eps_s^p.NE.brugg_s ./ p.scale.sig
                sig_p=[Base.invokelatest(pd.PE.sig,T) for T in T_K].*p.PE.eps_s^p.PE.brugg_s ./ p.scale.sig
                @test v["thermal2D q_ohm_s_ne"] ≈ f[:,1].*I_e.^2 ./ (3 .* sig_n)*area_ratio rtol=64eps(Float64)
                @test v["thermal2D q_ohm_s_pe"] ≈ f[:,3].*I_e.^2 ./ (3 .* sig_p)*area_ratio rtol=64eps(Float64)
            end
            off=contact_case(;enabled=false)
            yo=JuBat.ModelInitialisation_MultiSPMe(off)
            for current in (0.5,-0.5)
                _,_,_,v,_=assembly(off,yo,nothing,current)
                @test all(iszero,v["thermal2D collector voltage drop"])
                @test v["thermal2D branch terminal voltage"]==v["thermal2D electrochemical voltage"]
                @test maximum(abs.(v["thermal2D branch terminal voltage"].-v["cell voltage"]))<=1e-8
                @test !haskey(v,"thermal2D contact conductance")
                @test all(iszero,v["thermal2D contact power"])
                Ib=v["thermal2D element branch current"]*p.scale.I_typ
                Pm=Ib.^2 .* (geom.Rmp+geom.Rmn)
                @test all(>(0),v["thermal2D collector power"])
                @test v["thermal2D collector power"]*p.scale.P_ref ≈ Pm rtol=512eps(Float64)
                @test assembled_power(off,v["thermal2D q_collector"]) ≈ sum(Pm) rtol=512eps(Float64)
            end
        end

        @testset "F8 accepted quadrature, PP units and signed electrode inventory ($initial)" for initial in (:pristine, :prescribed)
            for applied in (0.5,-0.5)
                c.opt.Current=_ -> applied
                result=if initial == :prescribed
                    ms=prescribed_damage(c,(e,k,_,_)->k==:PE_PCC ? 0.4*e/ne : 0.2)
                    charge_first=applied<0
                    c.opt.Current=_ -> abs(applied)
                    stop=c.opt.time[end]
                    c.opt.cycle=JuBat.CycleOption(;n_cycles=1,charge_first, t_charge=stop,t_discharge=stop,
                        t_rest1=0.0,t_rest2=0.0,dt_cycle=vec(copy(c.opt.dt)),verbose=false,save_detailed=true)
                    cycle=only(JuBat.Solve(c;mechanical_seed=ms).cycle_results)
                    c.opt.cycle=nothing
                    damaged=(charge_first ? cycle.charge : cycle.discharge).solve_result
                    @test damaged["thermal2D positive contact damage used"][:,1] ≈ [0.4*e/ne for e in 1:ne]
                    @test damaged["thermal2D negative contact damage used"][:,1] ≈ fill(0.2,ne)
                    before=ms.gp_damage_states
                    after=damaged["final_state"].mech.gp_damage_states
                    @test axes(after)==axes(before) && all(after[i].D >= before[i].D for i in eachindex(before))
                    damaged
                else
                    JuBat.Solve(c;return_final_state=true)
                end
                @test result["final_state"].mech.mechanics_initialized
                @test result["termination_reason"]=="time_limit"
                t=vec(result["time [s]"]); nt=length(t)
                @test nt>=4 && isapprox(t[end],c.opt.time[end];rtol=8eps(Float64))
                @test all(result["cell voltage valid"])
                current=result["thermal2D element branch current [A]"]
                v0=result["thermal2D electrochemical voltage [V]"]
                dvcc=result["thermal2D collector voltage drop [V]"]
                dvc=result["thermal2D contact voltage drop [V]"]
                vt=result["thermal2D branch terminal voltage [V]"]
                G=result["thermal2D contact conductance [S]"]
                @test maximum(abs.(v0-dvcc-dvc-vt))<=p.scale.phi*1e-8
                @test current ≈ G.*dvc rtol=256eps(Float64)
                @test result["thermal2D collector power [W]"] ≈ current.*dvcc rtol=256eps(Float64)
                @test result["thermal2D contact power [W]"] ≈ current.*dvc rtol=256eps(Float64)
                @test vec(sum(current;dims=1)) ≈ fill(applied,nt) atol=p.scale.I_typ*1e-10 rtol=0
                for (source,budget) in (("element branch current [A]","transferred charge [C]"),
                        ("collector power [W]","collector dissipated energy [J]"),
                        ("contact power [W]","contact dissipated energy [J]"))
                    expected=zeros(ne); s=result["thermal2D $source"]; b=result["thermal2D $budget"]
                    @test all(iszero,b[:,1])
                    for j in 2:nt
                        theta=j==2 ? 1.0 : 0.5
                        expected .+= (t[j]-t[j-1]).*((1-theta).*s[:,j-1]+theta.*s[:,j])
                        @test b[:,j] ≈ expected rtol=256eps(Float64) atol=0
                    end
                end
                @test sum(result["thermal2D contact dissipated energy [J]"][:,end])>0
                Q=result["thermal2D transferred charge [C]"][:,end]
                beta=result["thermal2D branch material fraction"][:,1]
                for (electrode,el,sgn,cscale) in (("negative",pd.NE,-1,p.scale.cn_max),("positive",pd.PE,1,p.scale.cp_max))
                    mesh=c.mesh["$electrode particle"]
                    for e in 1:ne
                        idx=(e-1)*c.index["SPMe chemical block length"] .+ c.index["$electrode particle lithium concentration"]
                        # Source history is the actual assembly sample; inventory uses accepted endpoint states.
                        c0=y[idx]*cscale; c1=result["final_state"].y[idx]*cscale
                        N0=beta[e]*pd.cell.area*el.thickness*el.eps_s*radial_average(c0,mesh)
                        N1=beta[e]*pd.cell.area*el.thickness*el.eps_s*radial_average(c1,mesh)
                        # Subtracting nearly equal inventories amplifies floating linear-solve error; scale the bound by the full inventory.
                        atol=4096eps(Float64)*pd.scale.F*max(abs(N0),abs(N1))
                        @test pd.scale.F*(N1-N0) ≈ sgn*Q[e] atol=atol rtol=0
                    end
                end
            end
        end
    end
end

if "--gauss4-only" in ARGS
    test_gauss4_polynomials()
else
    mkpath(CONTACT_OUT)
    open(joinpath(CONTACT_OUT,"verification.log"),"w") do io
        redirect_stdout(io) do
            redirect_stderr(io) do
                println("Julia ",VERSION,"; threads=",Threads.nthreads(),"; synthetic rho_contact; ntheta=8; 0.03 s")
                println("Scope: G1-G5 contact assembly, plus accepted C/J quadrature and inventory with CZM and feedback on from pristine and prescribed-damage initial states.")
                run_contact_tests()
            end
        end
    end
end
