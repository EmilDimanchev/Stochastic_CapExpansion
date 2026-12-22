#=========

Least-cost plan of every single scenario, and which plans of a saved run each scenario's near-optimal set
leaves out (experiments/mga/single_scenario.jl). On Della, then on the Mac:

  single_scenario_optima_della("single_scenario_16z"; scenarios = SINGLE_SCENARIO_TRIAL)    # five scenarios
  single_scenario_optima_della("single_scenario_16z")                                       # the rest
  missed_plans_16z("single_scenario_16z", "path/to/outcomes_GridFill.h5")                   # no solves

Calling single_scenario_optima again with the same test_index skips the scenarios already solved.

The reference plans and bounds are from the Dec 17, 2026 run, whose 16-zone model had no line losses, line limits by direction,
or hydro and heat rates by zone. With those inputs check 1 fails in every scenario, so until there is a reference
from a run that has them, pass reference_folder = nothing and a new test_index:
  single_scenario_optima_della("single_scenario_16z_dec21"; reference_folder = nothing)

==========#

const SINGLE_SCENARIO_REFERENCE = joinpath(@__DIR__, "..", "designs", "single_scenario_optima")
const SINGLE_SCENARIO_TRIAL = ["D_1_F_1_W_1", "D_3_F_3_W_3", "D_5_F_5_W_5", "D_4_F_2_W_1", "D_5_F_5_W_3"]

# reference_folder: see read_reference; nothing skips checks 1-3
function single_scenario_optima(inputs_folder, test_index; profile = nothing, settings_overrides::AbstractDict = Dict(), reference_folder = nothing, scenarios = nothing)
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    settings = apply_settings_overrides(load_settings(inputs_folder; profile = profile), settings_overrides)
    inputs = load_input_data(inputs_folder, settings)
    write_scenario_selection(inputs, summary_folder)
    reference = reference_folder === nothing ? nothing : read_reference(reference_folder, inputs)

    # One scenario per worker, so more workers than scenarios would sit idle
    n_scenarios = scenarios === nothing ? length(scenario_table(inputs)) : length(scenarios)
    settings["Workers"] = min(settings["Workers"], n_scenarios)
    configure_parallel_workers!(settings)
    settings["Parallel flag"] && load_model_code!(workers(); files = [abspath(joinpath(@__DIR__, "..", "mga", "single_scenario.jl"))])
    @info(run_header(settings, inputs))

    results = solve_single_scenarios(inputs, settings, joinpath(results_folder, "Scenarios"); reference = reference, scenarios = scenarios)
    write_single_scenario_summary(results, inputs, summary_folder)
    log_memory_status("after the single-scenario solves")
    @info("=== Done: $(count(==("solved"), results.Status)) scenarios solved, $(count(==("failed"), results.Status)) failed")
    return results
end

single_scenario_optima_laptop(test_index; kwargs...) =
    single_scenario_optima(joinpath("inputs", "Inputs_2z_7tech"), test_index; kwargs...)

single_scenario_optima_della(test_index; kwargs...) =
    single_scenario_optima(joinpath("inputs", "Inputs_16z_GenX"), test_index; profile = "della", reference_folder = SINGLE_SCENARIO_REFERENCE, kwargs...)

# With the cheapest saved plan's cost standing in for UB, the analysis has to give the shares in reference_bounds.csv,
# which were computed separately
function check_missed_plan_shares(saved, bounds::DataFrame)
    shares = mktempdir() do folder
        analysis = analyze_missed_plans(saved, bounds.LowerBound_from_cuts_USD, bounds.CheapestSaved_USD, folder; slacks = (0.10,))
        filter(row -> row.Group == "All", analysis.by_scenario).Share_outside
    end
    # The file's shares are rounded to 4 decimals
    maximum(abs.(shares .- bounds.Share_outside_10pct_atleast)) <= 5.1e-5 ||
        error("The analysis doesn't reproduce Share_outside_10pct_atleast in reference_bounds.csv.")
    @info("The analysis reproduces the shares in reference_bounds.csv")
    return nothing
end

# Which plans of the saved run (outcomes_path) each scenario's set leaves out, from the results of
# single_scenario_optima under the same test_index
function missed_plans_16z(test_index, outcomes_path; reference_folder = SINGLE_SCENARIO_REFERENCE)
    summary_folder = joinpath("outputs", "Test_"*string(test_index), "Summary")
    saved = read_saved_plans(outcomes_path)
    check_missed_plan_shares(saved, CSV.read(joinpath(reference_folder, "reference_bounds.csv"), DataFrame; stringtype = String))

    optima = CSV.read(joinpath(summary_folder, "Single_scenario_optima.csv"), DataFrame; stringtype = String)
    solved = Dict(row.Scenario => row for row in eachrow(optima) if row.Status == "solved")
    left_out = setdiff(saved.labels, keys(solved))
    isempty(left_out) || @warn("Without the $(length(left_out)) scenarios that weren't solved: $(join(left_out, ", "))")
    bound(name) = Float64[haskey(solved, label) ? solved[label][name] : NaN for label in saved.labels]
    return analyze_missed_plans(saved, bound("LB_USD"), bound("UB_USD"), summary_folder)
end

# Rewrites the plans check 1 uses (experiments/designs/single_scenario_optima/reference_plans.csv) from a saved run
prepare_single_scenario_reference(outcomes_path; reference_folder = SINGLE_SCENARIO_REFERENCE) =
    write_reference_plans(read_saved_plans(outcomes_path), joinpath(reference_folder, "reference_plans.csv"))

function test_single_scenario_units(test_index = "single_scenario_units")
    for file in ("single_scenario_analysis_tests.jl", "single_scenario_tests.jl", "single_scenario_parallel_tests.jl")
        include(joinpath(@__DIR__, "..", "..", "tests", file))
    end
end
