"""
The small 2-zone case of the single-scenario tests: two values of each uncertainty (8 scenarios), HiGHS, one process.
"""

const SS_FOLDER = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
const SS_FILE = abspath(joinpath(@__DIR__, "..", "experiments", "mga", "single_scenario.jl"))

function _ss_case(; overrides = Dict())
    counts = Dict(name => Dict("Count" => 2) for name in ("Demand", "Gas", "Weather"))
    settings = apply_settings_overrides(load_settings(SS_FOLDER), Dict("Solver" => "HiGHS", "Parallel flag" => false, "Workers" => 2, "Scenarios" => counts))
    settings = apply_settings_overrides(settings, overrides)
    return load_input_data(SS_FOLDER, settings), settings
end

# HiGHS solves to 1e-3 here (build_subproblem), so costs of the same plan differ a little between solves
const SS_SOLVER_TOL = 2e-3
