using Plots, CSV, DataFrames, Interpolations, Printf
include("../src/JuBat.jl")

const PARAMETER_SET = "ORegan2022"  # "Chen2020" restores the original comparison
const MIX_HEAT = true
const OUTPUT_ROOT = raw"D:\OneDrive\Desktop\output\data\jellyroll_spme_crates"
const REFERENCE_DIR = joinpath(@__DIR__, "..", "src", "data")
const CRATES = (0.5, 1.0, 2.0)
const N_THETA = 20
const DT = 10.0  # seconds
const PLOT_POINTS = 30
# Initial "Battery open-circuit voltage [V]" from PyBaMM 24.9.0 SPMe at 298.15 K and 0 A.
const JUBAT_CELL, PYBAMM_OCV = Dict(
    "Chen2020" => ("Jellyroll", 4.180952791493631),
    "ORegan2022" => ("Jellyroll_pyecn", 4.181070448678234),
)[PARAMETER_SET]
PARAMETER_SET == "Chen2020" && MIX_HEAT && error("Chen2020 mixing-on reference CSVs are unavailable")
const MIX_LABEL = MIX_HEAT ? "mix_on" : "mix_off"
const OUTPUT_DIR = PARAMETER_SET == "Chen2020" ? OUTPUT_ROOT :
    joinpath(OUTPUT_ROOT, PARAMETER_SET, MIX_LABEL, "all_rates_oregan_electrochem_aligned")

function solve_rate(rate, label)
    param = JuBat.ChooseCell(JUBAT_CELL)
    current = param.cell.I1C * rate
    duration = 3600 / rate
    time_points = [0.0 duration]
    if PARAMETER_SET == "ORegan2022" && rate == 2.0
        # The positive surface approaches unit stoichiometry before the 10 s
        # grid resolves 2.5 V. Add time points only around that cutoff.
        time_points = if MIX_HEAT
            [0.0; collect(1650.250036:0.25:1661.250036);
             collect(1661.275036:0.025:1662.000036); duration]
        else
            [0.0; collect(1580.250036:0.25:1584.000036);
             collect(1584.000286:0.00025:1584.030036); duration]
        end
    end
    opt = JuBat.Option(
        model="SPMe", per_element_spme=true, thermalmodel="distributed2D",
        thermal_enabled=true, thermal_dim="2D", cool_method="surface",
        mechanicalmodel="none", mix=MIX_HEAT, Ns=5, gsorder=2,
        Current=_ -> current, time=time_points, dt=[DT, DT],
        dtType="constant", jacobi="update",
    )
    case = JuBat.SetCase(param, opt)
    mesh_data = JuBat.jellyroll_collector_seed_mesh(case.param;
        nθ=N_THETA, czm_enabled=false, gsorder=opt.gsorder)
    case = JuBat.setup_thermal2D_mesh(case, mesh_data)
    result = JuBat.Solve(case)
    all(result["cell voltage valid"]) || error("Undefined terminal voltage at $label")
    for electrode in ("NE", "PE")
        q_mix = result["thermal2D Q_mix_$(electrode) [W/m3]"]
        if MIX_HEAT
            all(isfinite, q_mix) && any(!iszero, q_mix) ||
                error("Expected finite, nonzero $electrode mixing heat at $label")
            @printf("%s %s mixing heat max abs %.9g W/m3\n", label, electrode, maximum(abs, q_mix))
        else
            all(iszero, q_mix) || error("Unexpected mixing heat at $label")
        end
    end
    time = result["time [s]"]
    # The imposed current is constant and the distributed2D result already holds
    # the volume average of the thermal FE field.
    data = DataFrame(
        "time [s]" => time,
        "capacity [A.h]" => time .* (current / 3600),
        "voltage [V]" => result["cell voltage [V]"],
        "temperature [K]" => result["temperature [K]"],
    )
    @printf("%s  %s  %.3f s  %.4f Ah  %.4f V  %.3f K\n",
        label, result["termination_reason"], last(time), last(data[!, "capacity [A.h]"]),
        last(data[!, "voltage [V]"]), last(data[!, "temperature [K]"]))
    return data
end

# Use only a CSV from an explicitly verified compatible run.
if !isempty(ARGS)
    length(ARGS) == 2 && ARGS[1] == "--reuse-2c" ||
        error("Usage: jellyroll_spme_crates.jl [--reuse-2c CSV]")
    isfile(ARGS[2]) || error("Missing 2C reference CSV: $(ARGS[2])")
end
const REUSED_2C = isempty(ARGS) ? nothing : abspath(ARGS[2])
mkpath(OUTPUT_DIR)

pV = plot(xlabel="Discharge capacity [Ah]", ylabel="Cell voltage [V]",
          legend=:topright, size=(720, 460))
pT = plot(xlabel="Discharge capacity [Ah]", ylabel="Cell temperature [K]",
          legend=:topleft, size=(720, 460))

for (i, rate) in enumerate(CRATES)
    label = @sprintf("%gC", rate)
    reference = CSV.read(joinpath(REFERENCE_DIR,
        "pybamm_SPMe_lumped_$(PARAMETER_SET)_$(label)_$(MIX_LABEL).csv"), DataFrame)
    output = joinpath(OUTPUT_DIR, "jellyroll_$(label).csv")
    data = if rate == 2.0 && REUSED_2C !== nothing
        println("2C reused from $REUSED_2C")
        reused = CSV.read(REUSED_2C, DataFrame)
        if !isfile(output) || !samefile(REUSED_2C, output)
            cp(REUSED_2C, output; force=true)
        end
        reused
    else
        solved = solve_rate(rate, label)
        CSV.write(output, solved)
        solved
    end

    # Sample uniformly in capacity for plotting, keeping all accepted steps in the CSV.
    capacity = data[!, "capacity [A.h]"]
    plot_capacity = range(first(capacity), last(capacity); length=PLOT_POINTS)
    for (panel, column) in ((pV, "voltage [V]"), (pT, "temperature [K]"))
        ref_capacity = reference[!, "capacity [A.h]"]
        ref_values = reference[!, column]
        if panel === pV
            # Show the load step at 0 Ah while retaining the loaded first sample.
            ref_capacity = [first(ref_capacity); ref_capacity]
            ref_values = [PYBAMM_OCV; ref_values]
        end
        plot!(panel, ref_capacity, ref_values;
              label="$label exp", color=i, linewidth=1.5)
        sample = linear_interpolation(capacity, data[!, column])
        scatter!(panel, plot_capacity, sample.(plot_capacity);
                 label="$label sim", color=i, markershape=:diamond,
                 markersize=3, markerstrokewidth=0)
    end
end

initial_param = JuBat.ChooseCell(JUBAT_CELL)
pe, ne = initial_param.PE, initial_param.NE
jubat_ocv = pe.U(pe.cs0 / pe.cs_max) - ne.U(ne.cs0 / ne.cs_max)
scatter!(pV, [0.0], [jubat_ocv]; label=false, markershape=:diamond, markersize=3,
         markercolor=:white, markerstrokecolor=:black)
annotate!(pV, 0.12, jubat_ocv, text("OCV (0 A)", 8, :left))

savefig(pV, joinpath(OUTPUT_DIR, "voltage_vs_capacity.pdf"))
savefig(pT, joinpath(OUTPUT_DIR, "temperature_vs_capacity.pdf"))
