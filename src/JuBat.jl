module JuBat
using LinearAlgebra, SparseArrays, Parameters, CSV, Infiltrator, Statistics, Printf, Serialization

include("Option.jl")
include("SetMesh.jl")
include("SetParams.jl")
include("CzmPlasticity.jl")  # PCC/NCC J2 塑性
include("CouplingState.jl")  # 固定边界几何及 CZM 工作区类型定义
include("SeparatorContact.jl")
include("SetCase.jl")
include("ChargeProtocol.jl")
include("CzmBC.jl")  # CZM 边界条件（含支承/端点约束解析、方向投影与刚体转动规范）
include("CohesiveAssembly.jl")
include("czm.jl")  # 实体与耦合系统装配
include("CzmUnitMesh.jl")  # 单元级条带网格（验证用）
include("CzmSolve.jl")
include("CzmPostProcess.jl")  # CZM 后处理/统计/损伤管理
include("Assemble.jl") 
include("ElectrodeDiffusion.jl")
include("ElectrolyteDiffusion.jl")
include("ElectrodePotential.jl")
include("ElectrolytePotential.jl")
include("SPM.jl") 
include("SPMe.jl") 
include("P2D.jl") 
include("Parallelsolution.jl")
include("Tools.jl")
include("CallModel.jl")  # 模型调度：CallModel + CallModel_MultiSPMe
include("Results.jl")
include("Solve.jl")
include("PostProcessing.jl")
include("Materialmatrix.jl")
include("Thermal.jl")
include("ThermalDistributed.jl")
include("ThermalPolar2D.jl")
include("Variables.jl")
include("Initialisation.jl")
include("Mechanical.jl")
include("Jellyrollmodel.jl")
include("ring.jl")
include("CycleSolver.jl")  # 充放电循环求解器
include("CyclePostProcess.jl")  # 循环结果汇总与终止判据


export Assemble, ElectrodeDiffusion, ElectrolyteDiffusion, PostProcessing, SetCase, SetMesh, ChooseCell
export Mesh1D, Mesh2D, GetGS, LagrangeBasis, GSweight, ShapeFunction1D, NormaliseParam, StandardVariables
export SPM, Solve, solve_thermal, SPMe, ModelInitialisation
export ModelInitialisation_MultiSPMe, extract_element_state, get_thermal_dofs
export update_state
export CohesiveElementGeom, CZMAssemblyWorkspace, CZMWorkspace
export Arrhenius, IntV, IntQ4
export jellyroll_collector_seed_mesh, jellyroll_element_properties
export jellyroll_tab_node_indices
export jellyroll_element_centers
export ring_mesh
export setup_thermal2D_mesh
export thermal2D_volume_average_temperature
export ThermalDistributed2D, ThermalDistributed2D_BC
export ThermalDistributed2D_Ring, ThermalRing2D_BC
export ThermalPolar2D_Ring
export identify_boundary_nodes, apply_convection_bc, apply_cool_method
export compute_heat_sources, solve_branch_currents
export thermal_diffusion_stress_2D
# CZM exports
export CohesiveElement, CohesiveMesh, DamageState, MechanicalLoad, CZMResult
export SeparatorContactPair, SeparatorContactState
export CzmSubmesh
export create_czm_mesh, create_unit_czm_strip, compute_separation
export BilinearCohesiveLaw, CohesiveStepData, cohesive_response
export assemble_czm_system, assemble_coupled_system, assemble_bulk_stiffness
export assemble_thermal_chemical_load, assemble_coupled_system_full
export apply_bc_czm
export newton_raphson_czm, solve_czm_step, solve_czm_basic_step, solve_czm_arc_length_step
export collector_params, bulk_stiffness, cohesive_geometry, assembly_workspace
export get_damage_statistics, check_fracture_criterion, reset_damage_states!, accumulate_cycle_damage!
export czm_output_to_variables
# CZM gap conductance exports
export compute_gap_conductance, compute_element_gap_conductance
export get_fractured_elements, compute_all_gap_conductances
export map_czm_damage_to_thermal
# Cycle solver exports
export CycleOption, PhaseType, PHASE_CHARGE, PHASE_REST, PHASE_DISCHARGE
export PhaseResult, CycleResult, CyclingResult
export Experiment
export compute_cs0_from_soc
end
