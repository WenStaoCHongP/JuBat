using Plots, CSV, DataFrames
include("../src/JuBat.jl")

const OUTPUT_DIR = joinpath(@__DIR__, "..", "output", "thermal_example")
mkpath(OUTPUT_DIR)

param_dim = JuBat.ChooseCell("LG M50")
param_dim.cell.v_l = 2.5
opt = JuBat.Option()
opt.thermalmodel = "lumped"
colors = [:black, :blue, :red, :green]
data_dir = joinpath(@__DIR__, "..", "src", "data")
opt.dtType = "auto"
opt.jacobi = "update"
Crates = 1
I1C = 5
pV = plot(xlabel="Output capacity [Ah]", ylabel="Cell voltage [V]")
ylims!(2.5, 4.3)
pT = plot(xlabel="Output capacity [Ah]", ylabel="Temperature [K]", legend=:bottomright)
for i in eachindex(Crates)
    opt.Current = x->  I1C * Crates[i]
    if Crates[i] < 2
        opt.dt = [1 10] / Crates[i]
    else
        opt.dt = [1 10] / Crates[i] / 4
    end
    opt.time = [0 3600/Crates[i]]
    opt.model = "P2D" # choose model, other options are "SPM" or "SPMe"
    case1 = JuBat.SetCase(param_dim, opt)
    result = JuBat.Solve(case1)
    plot!(pV, result["time [s]"]/3600*Crates[i]*5, result["cell voltage [V]"], label=string(Crates[i]) * "C (JuBat)", linecolor=colors[i])
    plot!(pT, result["time [s]"]/3600*Crates[i]*5, result["temperature [K]"], label=string(Crates[i]) * "C (JuBat)", linecolor=colors[i])
    result1 = CSV.read(joinpath(data_dir, "pybamm_P2D_$(Crates[i])C_T.csv"), DataFrame, header = 1)
    result1 = Matrix(result1)
    plot!(pV, result1[:,1]/3600*Crates[i]*5, result1[:,3],label=string(Crates[i]) * "C (PyBaMM)", linestyle =:dot, linecolor=colors[i], lw=2)
    plot!(pT, result1[:,1]/3600*Crates[i]*5, result1[:,4],label=string(Crates[i]) * "C (PyBaMM)", linestyle =:dot, linecolor=colors[i], lw=2)
end

savefig(pV, joinpath(OUTPUT_DIR, "thermal example-V.pdf"))
savefig(pT, joinpath(OUTPUT_DIR, "thermal example-T.pdf"))
