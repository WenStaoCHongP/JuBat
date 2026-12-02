#=
与 czm_tab_study_n20.jl 共用极耳工况、物理配置和输出格式。
充电先，初始 SOC = 0.15。
运行：julia --project=. -t1 --startup-file=no example/czm_tab_study_n20_charge_first.jl
可传一个或多个工况名，省略时运行总正极耳宽 24 mm 的全部十组。
混合热和正极沿箔汇流开启，负极局部等势回流。
输出目录 D:/OneDrive/Desktop/output/data/czm_tab_study_n20_charge_first/<时刻>。
=#
include(joinpath(@__DIR__, "czm_tab_study_n20.jl"))

const TAB_STUDY_CHARGE_INITIAL_SOC = 0.15

function tab_study_charge_first(;
        outdir=joinpath("D:/OneDrive/Desktop/output/data", "czm_tab_study_n20_charge_first", Dates.format(now(), "yyyymmdd_HHMMSS_sss")),
        kwargs...)
    return tab_study(; outdir, kwargs..., initial_soc=TAB_STUDY_CHARGE_INITIAL_SOC, charge_first=true)
end

if abspath(PROGRAM_FILE) == @__FILE__
    println(tab_study_charge_first(; layouts=select_tab_study_layouts(ARGS)))
end
