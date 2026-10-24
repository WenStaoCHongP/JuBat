# JuBat
A Julia-based framework for battery modelling. 

Jubat is based on Newman's battery models, including the P2D model, the SPM and the SPMe. All equatins are solved by the finite element method (FEM) with 2nd order elements. Jubat enjoys the benefits from Julia language for speed and 2nd order FEM for accuracy.

Jubat is a compact, readable and fast framework for battery modelling and will be useful for the rapid development of advanced battery management system.

Thermal model and degradation models are under development.

Reference: W. Ai, Y. Liu, Improving the convergence rate of Newman’s battery model using 2nd order finite element method, J. Energy Storage. 67 (2023) 107512. https://doi.org/10.1016/j.est.2023.107512

## 配置取值

配置字符串按大小写精确匹配。

| 配置项 | 合法取值 | 适用范围 |
| --- | --- | --- |
| `opt.model` | `"SPM"`、`"SPMe"`、`"P2D"` | 电化学默认初始化（`opt.y0` 为空） |
| `opt.solveType` | `"Crank-Nicolson"`、`"forward"`、`"backward"` | 电化学差分格式 |

```julia
opt = JuBat.Option()
opt.model = "SPMe"
opt.solveType = "Crank-Nicolson"
```

本分支开发范围为 SPMe + 二维热 + CZM；P2D 虽有初始化分支，但尚未适配分流求解器。
`model="thermal"` 是 `Solve` 的独立纯热入口，需传入 `thermal_variables`，不属于上述电化学初始化。
非法值显式报错，不自动改写或使用默认值替代。

单 SPMe + `distributed2D` 组合已移除；二维 SPMe 耦合需在配置中显式设置 `per_element_spme=true`，并使用 `ModelInitialisation_MultiSPMe` 初始化。
SPMe 的 `none` / `lumped` 热模式及独立 `model="thermal"` 入口保留。
