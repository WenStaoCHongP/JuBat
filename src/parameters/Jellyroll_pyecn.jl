# Preserve Jellyroll geometry/electrochemistry/mechanics; align only five-layer thermal properties.
# Source: example/output/compare_pyecn_jellyroll/comparison_notes.md, PyECN commit 32540fe.
include(joinpath(@__DIR__, "Jellyroll.jl"))

for (layer, conductivity, density, specific_heat) in (
    (param_dim.PE, 1.04, 2895.0, 1270.0),
    (param_dim.NE, 1.58, 1555.0, 1437.0),
    (param_dim.SP, 0.34, 1017.0, 1978.0),
    (param_dim.PCC, 238.0, 2702.0, 903.0),
    (param_dim.NCC, 398.0, 8933.0, 385.0),
)
    layer.lambda = conductivity
    layer.rho = density
    layer.heat_Q = specific_heat
end

# Use the retained JuBat repeat thickness, not PyECN's different layer geometry.
thermal_layers = ((param_dim.PE, 2), (param_dim.NE, 2), (param_dim.SP, 2),
    (param_dim.PCC, 1), (param_dim.NCC, 1))
cell = param_dim.cell
cell.rho = sum(n * layer.thickness * layer.rho for (layer, n) in thermal_layers) / cell.layer
cell.heat_Q = sum(n * layer.thickness * layer.rho * layer.heat_Q for (layer, n) in thermal_layers) /
    sum(n * layer.thickness * layer.rho for (layer, n) in thermal_layers)
cell.mass = cell.rho * cell.volume
cell.lambda_r = cell.layer / sum(n * layer.thickness / layer.lambda for (layer, n) in thermal_layers)
cell.lambda_t = sum(n * layer.thickness * layer.lambda for (layer, n) in thermal_layers) / cell.layer
