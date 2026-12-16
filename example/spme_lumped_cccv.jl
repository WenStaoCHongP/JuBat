using Printf

if !isdefined(@__MODULE__, :JuBat)
    include(joinpath(@__DIR__, "..", "src", "JuBat.jl"))
end
using .JuBat

function spme_lumped_cccv_case(; dt=[0.5, 5.0], duration_s=10800.0,
        protocol=JuBat.Experiment([(
            "Charge at 5 A until 4.2 V",
            "Hold at 4.2 V until 10 mA",
        )]))
    param = JuBat.ChooseCell("Jellyroll")
    # Match the reference by concentrations rather than an OCV-to-SOC conversion.
    param.NE.cs0 = 19500.0
    param.PE.cs0 = 30000.0
    param.EL.ce0 = 1000.0
    param.cell.T0 = 298.15
    param.cell.T_amb = 298.15
    param.cell.v_h = 4.2

    opt = JuBat.Option(
        model="SPMe", thermalmodel="lumped", mechanicalmodel="none",
        Nn=20, Ns=10, Np=20, Nrn=30, Nrp=30, gsorder=2,
        dtType="auto", dt=dt, time=[0.0 duration_s],
        charge_protocol=protocol,
    )
    return JuBat.SetCase(param, opt)
end

if abspath(PROGRAM_FILE) == @__FILE__
    result = JuBat.Solve(spme_lumped_cccv_case())
    charge = result["charge protocol"]
    println("Termination: ", result["termination_reason"])
    println("CC to CV [s]: ", charge.switch_time_s)
    @printf("End [s, V, A, K]: %.6f, %.8f, %.6f, %.6f\n",
        result["time [s]"][end], result["cell voltage [V]"][end],
        result["cell current [A]"][end], result["temperature [K]"][end])
    @printf("Charge CC / CV / total [Ah]: %.8f / %.8f / %.8f\n",
        charge.cc_Ah, charge.cv_Ah, charge.total_Ah)
end
