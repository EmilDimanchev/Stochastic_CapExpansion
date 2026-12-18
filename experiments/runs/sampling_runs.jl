#======================

GridFill sampler: entry points (src/model/sampling)

  test_gridfill_units()                 - solver-free unit tests (tests/gridfill_tests.jl)
  gridfill_test_laptop("gf_1")          - end-to-end pareto run with Sampling "Method" => "GridFill"
  gridfill_test_della("gf_1")           - the same on the Della inputs
  weather_gridfill_test_della("gf_1")   - Della run with weather instead of gas price uncertainty
  test_cut_export_units()               - solver-free unit tests of the cut export (tests/cut_export_tests.jl)
  test_memory_log_units()               - log_memory_status and worker BLAS threads (tests/memory_log_tests.jl)
  test_run_log_units()                  - "Log style" loggers, ITER|/SOLVE| lines and parse_run_log, plus a tiny della/laptop run (tests/run_log_tests.jl)
  test_run_settings_units()             - Della GridFill runs take their sample count from the settings files (tests/run_settings_tests.jl)
  test_cold_start_units()               - "Cold subproblem rounds": first solves from scratch, then warm starts (tests/cold_start_tests.jl)
  test_gurobi_session_units()           - one Gurobi session per process, shared by its models (tests/gurobi_session_tests.jl)
  test_reevaluate_plans_units()         - plans with short names are re-evaluated from a Summary CSV (tests/reevaluate_plans_tests.jl)
  test_board_calibration_units()        - board-style calibration blends: vertex LP, Parents/Weights round trip, exact evaluation (tests/board_calibration_tests.jl)
  test_final_plan_units()               - a solve returns the plan whose convergence was checked; MGA plans meet every budget at once (tests/final_plan_tests.jl)
  test_capacity_bounds_units()          - subproblem capacity limits as variable bounds give the same costs and cuts as rows (tests/capacity_bounds_tests.jl)
  test_cut_rows_units()                 - cuts added without JuMP expressions are the rows JuMP would add (tests/cut_rows_tests.jl)
  cut_export_test_laptop("cx_1")        - gridfill_test_laptop with the cut export on

=======================#

test_gridfill_units(test_index = "gridfill_units") = include(joinpath(@__DIR__, "..", "..", "tests", "gridfill_tests.jl"))
test_cut_export_units(test_index = "cut_export_units") = include(joinpath(@__DIR__, "..", "..", "tests", "cut_export_tests.jl"))
test_memory_log_units(test_index = "memory_log_units") = include(joinpath(@__DIR__, "..", "..", "tests", "memory_log_tests.jl"))
test_run_log_units(test_index = "run_log_units") = include(joinpath(@__DIR__, "..", "..", "tests", "run_log_tests.jl"))
test_run_settings_units(test_index = "run_settings_units") = include(joinpath(@__DIR__, "..", "..", "tests", "run_settings_tests.jl"))
test_cold_start_units(test_index = "cold_start_units") = include(joinpath(@__DIR__, "..", "..", "tests", "cold_start_tests.jl"))
test_gurobi_session_units(test_index = "gurobi_session_units") = include(joinpath(@__DIR__, "..", "..", "tests", "gurobi_session_tests.jl"))
test_reevaluate_plans_units(test_index = "reevaluate_plans_units") = include(joinpath(@__DIR__, "..", "..", "tests", "reevaluate_plans_tests.jl"))
test_board_calibration_units(test_index = "board_calibration_units") = include(joinpath(@__DIR__, "..", "..", "tests", "board_calibration_tests.jl"))
test_final_plan_units(test_index = "final_plan_units") = include(joinpath(@__DIR__, "..", "..", "tests", "final_plan_tests.jl"))
test_capacity_bounds_units(test_index = "capacity_bounds_units") = include(joinpath(@__DIR__, "..", "..", "tests", "capacity_bounds_tests.jl"))
test_cut_rows_units(test_index = "cut_rows_units") = include(joinpath(@__DIR__, "..", "..", "tests", "cut_rows_tests.jl"))

# Laptop inputs, workers and subproblems. `fast` uses one gas and one weather scenario, keeping
# demand uncertainty on.
function _sampling_laptop_setup(; fast::Bool = false)
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(inputs_folder)
    if fast
        settings["Scenarios"]["Gas"]["Count"] = 1
        settings["Scenarios"]["Weather"]["Count"] = 1
    end
    inputs = load_input_data(inputs_folder, settings)
    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)
    return inputs, settings, SPs
end

# End-to-end: full risk-pareto + MGA + wing caps, then GridFill on the finals. Laptop defaults
# are small (coarse 0.1 cells, batches of 8) so the whole loop, feedback included, runs in a
# few minutes; `fast` uses one gas and one weather scenario (demand stays stochastic).
function gridfill_test_laptop(test_index; n_samples::Int = 24, fast::Bool = true, sampling_overrides::AbstractDict = Dict(), cut_export_overrides::AbstractDict = Dict(), run_overrides::AbstractDict = Dict())
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    mkpath(summary_folder)
    inputs, settings, SPs = _sampling_laptop_setup(; fast = fast)
    run_stochastic_exploration_risk_pareto(SPs, inputs, settings, joinpath(results_folder, "Pareto5"), summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true),
        cap_settings = Dict("Cap wings" => true),
        mapping_settings = Dict("Mapping" => false),
        run_settings = merge(Dict{String,Any}("Summary name" => "pareto"), run_overrides),
        sampling_settings = merge(Dict{String,Any}("Method" => "GridFill", "Samples" => n_samples, "Batch size" => 8,
                                                   "GridFill" => Dict("Cell size" => 0.1)), sampling_overrides),
        cut_export_settings = cut_export_overrides)
end

# The same end-to-end run with the cut export on. Writes outputs/Test_<index>/Summary/cut_archive_pareto.h5.
cut_export_test_laptop(test_index; cut_export_overrides::AbstractDict = Dict(), kwargs...) =
    gridfill_test_laptop(test_index; cut_export_overrides = merge(Dict{String,Any}("Export cuts" => true), cut_export_overrides), kwargs...)

# A GridFill run's "Sampling settings" overrides: GridFill on, plus whatever the run script asks for. Every
# other value, the number of samples included, comes from settings.yaml and its settings_della.yaml profile.
gridfill_sampling_overrides(sampling_overrides::AbstractDict = Dict()) = merge(Dict{String,Any}("Method" => "GridFill"), sampling_overrides)

# `inputs_folder` picks the case. Its settings come from settings.yaml and settings_della.yaml; change values
# there, not in the run script. The *_overrides are for one-off tests: `settings_overrides` replaces settings
# keys (nested blocks merge) after the Della profile is loaded, before the inputs are read.
function gridfill_test_della(test_index; inputs_folder = joinpath("inputs", "Inputs_2z_7tech"), settings_overrides::AbstractDict = Dict(), sampling_overrides::AbstractDict = Dict(), cut_export_overrides::AbstractDict = Dict(), run_overrides::AbstractDict = Dict())
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    mkpath(summary_folder)
    settings = load_settings(inputs_folder; profile = "della")
    settings = apply_settings_overrides(settings, settings_overrides)
    inputs = load_input_data(inputs_folder, settings)
    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "GridFill")
    run_stochastic_exploration_risk_pareto(SPs, inputs, settings, results_folder, summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true),
        cap_settings = Dict("Cap wings" => true),
        mapping_settings = Dict("Mapping" => false),
        run_settings = merge(Dict{String,Any}("Summary name" => "GridFill"), run_overrides),
        sampling_settings = gridfill_sampling_overrides(sampling_overrides),
        cut_export_settings = cut_export_overrides)
end

# Scenario counts are read by load_input_data, so they must be set before it runs.
function weather_gridfill_test_della(test_index; sampling_overrides::AbstractDict = Dict())
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    mkpath(summary_folder)
    settings = load_settings(inputs_folder; profile = "della")
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 10
    inputs = load_input_data(inputs_folder, settings)
    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "GridFill")
    run_stochastic_exploration_risk_pareto(SPs, inputs, settings, joinpath(results_folder, "Pareto5"), summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true),
        cap_settings = Dict("Cap wings" => true),
        mapping_settings = Dict("Mapping" => false),
        run_settings = Dict("Summary name" => "GridFill"),
        sampling_settings = gridfill_sampling_overrides(merge(Dict{String,Any}("Write gradients" => true), sampling_overrides)))
end
