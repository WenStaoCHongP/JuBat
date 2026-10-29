using Test, Logging
include(joinpath(@__DIR__,"..","tools","validate_case_batch_c_trace.jl"))
using .JuBat
const H=Dict{String,Union{Array{Float64},Float64}}
const OUT=normpath(joinpath(@__DIR__,"..","output","test_history_update"))
mkpath(OUT)
@testset "Complete history columns fail without mutation" begin
    for debug in (false,true), grow in (false,true), failure in (:missing,:length,:scalar)
        hist=H("x"=>[1.0 2.0;3.0 4.0],"y"=>[5.0 6.0])
        before=deepcopy(hist);aliases=copy(hist);v=grow ? 3 : 2
        values=failure==:missing ? H("x"=>[7.0,8.0]) : failure==:length ? H("x"=>[7.0,8.0,9.0],"y"=>10.0) : H("x"=>7.0,"y"=>10.0)
        expected=failure==:missing ? KeyError : DimensionMismatch
        @test_throws expected JuBat.Variable_update!(hist,values,v;debug_coupling=debug)
        @test hist==before
        @test all(hist[k]===aliases[k] for k in keys(hist))
    end
end
