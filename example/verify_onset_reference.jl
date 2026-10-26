# Verify the exact averaged sparse metric consumed by the Python spectral audit.
using SparseArrays, LinearAlgebra, SHA, TOML
length(ARGS)==1 || error("Supply onset run id")
root=normpath(joinpath(@__DIR__,".."));out=joinpath(root,"output/diagnose_czm_onset_modes",ARGS[1])
path=joinpath(out,"elastic_reference.mtx");lines=readlines(path)
n,m,nz=parse.(Int,split(lines[2]));I=Int[];J=Int[];V=Float64[]
for l in lines[3:end]
    p=split(l);push!(I,parse(Int,p[1]));push!(J,parse(Int,p[2]));push!(V,parse(Float64,p[3]))
end
length(V)==nz || error("incomplete matrix")
B0=sparse(I,J,V,n,m);B=(B0+transpose(B0))*0.5
factor=cholesky(Symmetric(B));issuccess(factor) || error("averaged metric not SPD")
probe=collect(range(1.0,2.0;length=n));x=factor\probe
err=norm(B*x-probe,Inf)/(norm(B,Inf)*norm(x,Inf)+norm(probe,Inf))
open(joinpath(out,"averaged_metric_cholesky.toml"),"w") do io
    TOML.print(io,Dict("exact_average_metric_SPD"=>true,"matrix_sha256"=>bytes2hex(sha256(read(path))),"size"=>n,"nnz"=>nnz(B),"probe_solve_backward_error_inf"=>err,"symmetrization_change_inf"=>norm(B-B0,Inf),"method"=>"SuiteSparse CHOLMOD sparse Cholesky of (B0+B0')/2; no reassembly or nonlinear solve"))
end
println("AVERAGED_METRIC_SPD n=",n," backward_error=",err)
