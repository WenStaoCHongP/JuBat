# 两面分开。GP1/GP2 为线单元端点，按各自半边作为离散积分支撑，区域边界用交长截取。
# 历史参考来自 2026-11-26 末端相邻点和 839/840 共享端点的坐标（米）。
const HC_END_DISTANCE = hypot(0.009857200000000002-0.009356988556700151,1.933894714941238e-17+0.0030402698794979393)
hc_overlap(a,b,c,d) = max(0.,min(b,d)-max(a,c))

function hc_regions(setup,geo,dir)
    (; case) = setup
    m = case.mesh["czm"]
    sub,θ = m.czm_submesh,case.mesh["thermal2D seed theta"]
    _,ξ = JuBat.NCweight(sub.mesh_bonded.gs.order)
    @assert ξ==[-1.,1.]
    L = case.param.scale.L
    fixed = case.mesh["mechanical boundary nodes"].czm
    clamped = union(fixed.end_nodes,fixed.outer)
    sides = NamedTuple[]
    open(joinpath(dir,"probe_map.csv"),"w") do io
        println(io,"face,interface,inner,outer,turn,parent,element,gp,point,x_m,y_m,theta_pi,s_m,end_distance_m,reference,old_angle,clamped,support_lo_m,support_hi_m,delta0_m")
        for (inside,outside) in ((:PCC,:PE),(:PE,:PCC),(:NCC,:NE),(:NE,:NCC))
            ids = findall(e -> sub.material_type[e.host_inner_elem]===inside &&
                sub.material_type[e.host_outer_elem]===outside,m.cohesive_elements)
            sort!(ids;by=i -> sub.thermal_elem_map[m.cohesive_elements[i].host_outer_elem])
            edges = m.cohesive_elements[ids]
            n = length(ids)
            @assert n==length(θ)-1
            @assert all(edges[k].nodes_bottom[2]==edges[k+1].nodes_bottom[1] for k in 1:n-1)
            name = "$(inside)_$(outside)"
            pos = first(edges).interface_type===:PE_PCC
            δ0 = (pos ? case.param_dim.PCC : case.param_dim.NCC).δ_0
            s = vcat(0.,cumsum([e.length*L for e in edges]))
            target = pos ? last(s)-HC_END_DISTANCE : 0.
            ref = argmin(abs.(s.-target))
            old = pos ? argmin(abs.(θ./π .- 41.9)) : 0
            turns = [sub.winding_turn[e.host_outer_elem] for e in edges]
            point = Int[]
            bounds = Float64[0.]
            indices = Int[]
            for (k,e) in enumerate(edges)
                @assert sub.thermal_elem_map[e.host_outer_elem]==k==sub.thermal_elem_map[e.host_inner_elem]
                for gp in 1:2
                    j = k+gp-1
                    node = e.nodes_bottom[gp]
                    x,y = m.node[node,:].*L
                    stop = gp==1 ? (s[k]+s[k+1])/2 : s[k+1]
                    hc_row(io,name,e.interface_type,inside,outside,turns[k],k,ids[k],gp,j,x,y,θ[j]/π,s[j],last(s)-s[j],
                        j==ref,j==old,node in clamped || e.nodes_top[gp] in clamped,last(bounds),stop,δ0)
                    push!(point,j)
                    push!(bounds,stop)
                    push!(indices,2*(ids[k]-1)+gp)
                end
            end
            # Interpolate the exact window angles on this face's piecewise linear reference chain.
            function chord(t)
                j = clamp(searchsortedlast(θ,t),1,n)
                return s[j]+(s[j+1]-s[j])*(t-θ[j])/(θ[j+1]-θ[j])
            end
            windows = [(chord(l),chord(r)) for (l,r) in geo.welds]
            region = Dict("whole"=>diff(bounds))
            function clip(a,b)
                [hc_overlap(bounds[i],bounds[i+1],a,b) for i in eachindex(point)]
            end
            region["fixed_band"] = pos ? clip(last(s)-2HC_END_DISTANCE,last(s)) : clip(0.,2HC_END_DISTANCE)
            region["reference"] = diff(bounds).*(point.==ref)
            pos && (region["old_angle"]=diff(bounds).*(point.==old))
            # Per window: choose the turn of maximum window overlap among turns with dry edges. Keep the most distant
            # contiguous uncovered edge on that turn. Store its extent, never invent a far point.
            for (ear,(lo,hi)) in enumerate(windows)
                region["ear$ear"] = clip(lo,hi)
                touched = unique(turns[k] for k in eachindex(turns) if hc_overlap(s[k],s[k+1],lo,hi)>0)
                dry = [k for k in eachindex(turns) if turns[k] in touched &&
                    all(hc_overlap(s[k],s[k+1],a,b)==0 for (a,b) in windows)]
                if !isempty(dry)
                    turn = argmax(t -> sum(hc_overlap(s[k],s[k+1],lo,hi) for k in eachindex(turns) if turns[k]==t),unique(turns[dry]))
                    far = argmax(k -> minimum(max(a-s[k+1],s[k]-b) for (a,b) in windows),filter(k->turns[k]==turn,dry))
                    region["far$ear"] = clip(s[far],s[far+1])
                end
            end
            push!(sides,(; name,indices,bounds,region,point,δ0))
        end
    end
    open(joinpath(dir,"region_weights.csv"),"w") do io
        println(io,"face,region,element,gp,weight_m")
        for side in sides, (key,w) in sort!(collect(side.region);by=first), i in findall(>(0),w)
            j = side.indices[i]
            hc_row(io,side.name,key,cld(j,2),isodd(j) ? 1 : 2,w[i])
        end
    end
    return sides
end

function hc_segments(io,prefix,side,flags,kind)
    i = 1
    while i<=length(flags)
        if !flags[i]
            i += 1
            continue
        end
        first_index = i
        while i<length(flags) && flags[i+1]
            i += 1
        end
        lo,hi = side.bounds[first_index],side.bounds[i+1]
        hc_row(io,prefix,side.name,kind,lo,hi,hi-lo)
        i += 1
    end
end

function hc_interfaces(setup,geo)
    dir = mkdir(joinpath(setup.casedir,"interfaces"))
    sides = hc_regions(setup,geo,dir)
    n = 2*length(setup.case.mesh["czm"].cohesive_elements)
    κprev,Dprev = zeros(n),zeros(n)
    D,Dv,U,κ,δ,tn,tt = ntuple(_ -> zeros(n),7)
    fractured = falses(n)
    δ0 = zeros(n)
    for side in sides
        δ0[side.indices] .= side.δ0
    end
    @assert all(>(0),δ0)
    path = joinpath(setup.casedir,"cycle_0001")
    inputs = (full=open(joinpath(path,"cohesive_gp_history.csv")),
        boundary=open(joinpath(path,"rest1_0.0s","cohesive_gp_history.csv")))
    headers = (gp="element,gp,delta_eff_m,U,one_minus_U,kappa_m,kappa_over_delta0",
        regions="face,region,support_m,U_max,peak_element,peak_gp,mean_U,kappa_max_m,D_max,Dv_max,abs_Tn_max_Pa,abs_Tt_max_Pa,damaged_m,fractured_m,new_m",
        segments="face,kind,s0_m,s1_m,length_m", onset="face,point,element,gp,D",
        events="face,relative_step,source")
    outputs = Dict{Symbol,IOStream}()
    firststep = Dict{String,Int}()
    timeline = NamedTuple[]
    seen = Set{Tuple{String,Int}}()
    try
        for inio in inputs
            h = split(readline(inio),',')
            @assert h[[2,3,4,8,9,11,12,13,14,15,16,17,20]]==["phase","step","time_s","element","gp","D","D_visc","fractured","separation_n_m","separation_t_m","traction_n_Pa","traction_t_Pa","delta_max_eff_m"]
        end
        for (key,header) in pairs(headers)
            outputs[key] = open(joinpath(dir,"$key.csv"),"w")
            println(outputs[key],HC_KEYS,",",header)
        end
        for phase in ("discharge","rest1")
            clock = joinpath(setup.casedir,"accepted",phase,"clock.csv")
            for r in Iterators.drop(eachline(clock),1)
                a = split(r,',')
                step = parse(Int,a[4])
                prefix = join(a[1:5],',')
                step==0 && continue  # no initialized mechanics at cold start
                duplicate = phase=="rest1" && iszero(parse(Float64,a[6]))
                src = duplicate ? inputs.boundary : inputs.full
                push!(timeline,(;step,prefix,duplicate))
                for j in 1:n
                    v = split(readline(src),',')
                    e,g = parse(Int,v[8]),parse(Int,v[9])
                    @assert v[1:4]==a[2:5] && 2*(e-1)+g==j && (g==1 || g==2)
                    D[j],Dv[j] = parse(Float64,v[11]),parse(Float64,v[12])
                    fractured[j] = parse(Bool,v[13])
                    δ[j] = hypot(max(0.,parse(Float64,v[14])),parse(Float64,v[15]))
                    tn[j],tt[j] = parse(Float64,v[16]),parse(Float64,v[17])
                    κ[j] = parse(Float64,v[20])
                    U[j] = δ[j]/δ0[j]
                    @assert isapprox(κ[j],max(κprev[j],δ[j]);atol=1e-18,rtol=1e-10)
                    @assert Dprev[j]<=D[j]<=1 && 0<=Dv[j]<=1
                    hc_row(outputs[:gp],prefix,e,g,δ[j],U[j],1-U[j],κ[j],κ[j]/δ0[j])
                end
                duplicate && @assert D==Dprev && κ==κprev
                for side in sides
                    ids = side.indices
                    new = (D[ids].>0) .& (Dprev[ids].==0)
                    damaged = D[ids].>0
                    complete = fractured[ids]
                    for i in findall(new)
                        point = (side.name,side.point[i])
                        point in seen && continue
                        j = ids[i]
                        push!(seen,point)
                        get!(firststep,side.name,step)
                        hc_row(outputs[:onset],prefix,point...,cld(j,2),isodd(j) ? 1 : 2,D[j])
                    end
                    hc_segments(outputs[:segments],prefix,side,damaged,"damaged")
                    hc_segments(outputs[:segments],prefix,side,complete,"fractured")
                    hc_segments(outputs[:segments],prefix,side,new,"new")
                    for (key,w) in sort!(collect(side.region);by=first)
                        idx = ids[findall(>(0),w)]
                        j = argmax(i -> U[i],idx)
                        hc_row(outputs[:regions],prefix,side.name,key,sum(w),U[j],cld(j,2),isodd(j) ? 1 : 2,
                            dot(w,view(U,ids))/sum(w),maximum(view(κ,idx)),maximum(view(D,idx)),maximum(view(Dv,idx)),
                            maximum(abs,view(tn,idx)),maximum(abs,view(tt,idx)),dot(w,damaged),dot(w,complete),dot(w,new))
                    end
                end
                copyto!(Dprev,D)
                copyto!(κprev,κ)
            end
        end
        @assert all(eof,inputs)
        for (face,t0) in sort!(collect(firststep);by=first), row in timeline
            abs(row.step-t0)<=2 && hc_row(outputs[:events],row.prefix,face,row.step-t0,row.duplicate ? "rest_origin" : "advance")
        end
    finally
        foreach(close,inputs)
        foreach(close,values(outputs))
    end
end

