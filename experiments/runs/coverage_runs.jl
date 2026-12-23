using Serialization, Printf
import HDF5

#============================

Coverage measure from a finished run's files (src/model/master/coverage.jl, docs/coverage_measure.pdf)

The same measure run_stochastic_exploration_risk_pareto computes with "Coverage measure" on, but from
what a run left on disk, with no model and no subproblem solves. It needs the run's inputs folder and
settings (with the same scenario counts, so the cuts' subproblems match the master's) and one cut source:
  <stem>_raw.jls   the cut export's raw copy (CutExportInput): every cut in Float64, and every plan with
                   its per-scenario costs. Exact. The export deletes it after a successful run, so it is
                   only there after a failed export or with a run stopped before validation.
  <stem>.h5        the cut archive. Must be a "cuts" archive (a pruned subset of the cuts, still lower
                   bounds); a "planes" archive is refused: its planes are exact only for blends of the
                   plans, and calibrated planes are not lower bounds at all. β may be stored as Float32;
                   the rounding is measured at the plans (cut_validity in the report). Plans' costs then
                   come from the outcome file (outcomes_path): per-scenario op_cost summed over zones,
                   stored as Float32, a relative rounding of about 1e-7.

  coverage_from_files("inputs/Inputs_2z_7tech", "outputs/Test_x/Summary/cut_archive_pareto.h5";
                      outcomes_path = "outputs/Test_x/Summary/outcomes_pareto.h5")

==============================#

"""
    coverage_from_files(inputs_folder, cut_path; outcomes_path, settings, output_folder, coverage_settings, budget_settings)

Coverage of the near-optimal set of a finished run (see the header). `settings` defaults to the inputs
folder's settings.yaml; pass the run's own (profile, reduced scenario counts) when they differ. The
budget is rebuilt from the anchors' true costs with the run's "Budget settings" (mga_budget_spec).
Writes Coverage_ranges.csv and Coverage_directions.csv to `output_folder` (the cut file's folder by
default) and returns the report.
"""
function coverage_from_files(inputs_folder::AbstractString, cut_path::AbstractString;
        outcomes_path::Union{AbstractString, Nothing} = nothing, settings::AbstractDict = load_settings(inputs_folder),
        output_folder::AbstractString = dirname(cut_path), coverage_settings::AbstractDict = Dict(), budget_settings::AbstractDict = Dict())
    settings = resolve_all_settings(settings, Dict("Coverage settings" => coverage_settings, "Budget settings" => budget_settings))
    inputs = load_input_data(inputs_folder, settings)
    cuts, solves = coverage_files(cut_path, outcomes_path, inputs)
    budgets = mga_budget_spec(anchor_extreme_values(solves, inputs, settings), settings["Budget settings"])
    # With "Parallel flag" and workers, one outer LP per worker; the inputs are sent, since these workers
    # may hold another case's (or none)
    pids = settings["Parallel flag"] && nworkers() > 0 && workers() != [myid()] ? workers() : Int[]
    report = run_coverage(solves, cuts, budgets, inputs, settings; anchors = ["Risk_Weight_$w" for w in ANCHOR_RISK_WEIGHTS],
                          cfg = settings["Coverage settings"], pids = pids)
    log_coverage(report)
    write_coverage_csvs(report, output_folder)
    return report
end

# The cuts (a CutBank, $) and the plans (FinalSolves with θ and no gradients) of a cut file
function coverage_files(cut_path::AbstractString, outcomes_path, inputs::Dict)
    if endswith(cut_path, ".jls")
        input = deserialize(cut_path)::CutExportInput
        solves = [plan_solve(input.plan_ids[j], input.plan_x[:, j], input.plan_θ[:, j], input.p, input.plan_ok[j], inputs) for j in eachindex(input.plan_ids)]
        return table_cut_bank(input.cuts), solves
    end
    distillation, beta_type = HDF5.h5open(f -> (read(f["meta/distillation"]), read(f["meta/beta_type"])), cut_path, "r")
    distillation == "cuts" || error("coverage_from_files: $cut_path is a \"$distillation\" archive. Only a \"cuts\" archive holds lower bounds everywhere; use it or the raw .jls copy.")
    outcomes_path === nothing && error("coverage_from_files: a cut archive holds no plan costs; pass outcomes_path (Summary/outcomes_<name>.h5).")
    @info("Coverage: cuts from $cut_path (β stored as $beta_type), plan costs from $outcomes_path")
    return table_cut_bank(read_cut_h5(cut_path).cuts), outcome_plan_solves(outcomes_path, inputs)
end

# A plan with its per-scenario costs and no gradients
plan_solve(name, x, θ, p, ok, inputs) =
    FinalSolve(String(name), Vector{Float64}(x), Vector{Float64}(θ), zeros(length(x), 0), Vector{Float64}(p), investment_cost(x, inputs)[1], ok)

# Every plan of an outcome file (src/results/Write_outcomes.jl): θ is by_zone/op_cost summed over zones
function outcome_plan_solves(path::AbstractString, inputs::Dict)
    ids, X, ok, op_cost, p = HDF5.h5open(path, "r") do f
        read(f["plans/id"]), read(f["plans/x"]), read(f["plans/ok"]), read(f["by_zone/op_cost"]), read(f["scenarios/probability"])
    end
    θ = dropdims(sum(Float64.(op_cost); dims = 1); dims = 1)       # zones × scenarios × plans -> scenarios × plans
    return [plan_solve(ids[j], X[:, j], θ[:, j], p, ok[j] == 1, inputs) for j in eachindex(ids)]
end

# The anchors' costs in the form run_anchors! returns them (risk weight => "CVaR", "System CVaR",
# "System Expected", in the master's units), from the anchor plans' own θ
function anchor_extreme_values(solves::AbstractVector, inputs::Dict, settings::Dict)
    scale, Ψ = settings["Scaling factor cost"], settings["Value-at-Risk percent"]
    extreme_values = Dict{Float64, Dict{String, Float64}}()
    for w in ANCHOR_RISK_WEIGHTS
        i = findfirst(fs -> fs.name == "Risk_Weight_$w", solves)
        i === nothing && continue
        fs = solves[i]
        inv = investment_cost(fs.x, inputs)[1]
        extreme_values[w] = Dict("CVaR" => solve_cvar(fs, Ψ) / scale, "System CVaR" => (inv + solve_cvar(fs, Ψ)) / scale,
                                 "System Expected" => (inv + solve_ev(fs)) / scale)
    end
    (haskey(extreme_values, 0.0) && haskey(extreme_values, 1.0)) || error("anchor_extreme_values: the plans need Risk_Weight_0.0 and Risk_Weight_1.0 to scale the budget.")
    return extreme_values
end

# Unit tests of the coverage measure (toy model and a short 2-zone run)
test_coverage_units(test_index = "coverage_units") = include(joinpath(@__DIR__, "..", "..", "tests", "coverage_tests.jl"))
test_coverage_gap_units(test_index = "coverage_gap_units") = include(joinpath(@__DIR__, "..", "..", "tests", "coverage_gap_tests.jl"))

#---- Missing plans or loose cuts? (experiments/mga/coverage_gap.jl) ------------------------------

"""
    coverage_gap_test(test_index, inputs_folder, reference_folder; reference_name, n_directions, solve_tolerance, profile, settings_overrides, anchor_weights)

Solves `n_directions` random directions of a finished run's coverage measure and splits their gaps into missing plans
and loose cuts. `reference_folder`: that run's Summary folder, with Summary_<reference_name>.csv and
Coverage_directions.csv. The inputs and settings (`profile`, `settings_overrides`) must be the reference's: its
convergence tolerance is also ε, the budget allowance of the set it measured. `solve_tolerance`: converge this test's
own solves to this instead (nothing: the reference's). Tighter narrows the bounds on the true reach and leaves
the set alone. Each direction is one MGA solve at the loosest budget. Writes Gap_directions.csv and Gap_split.csv to this
test's Summary folder and returns (split, summary).

  coverage_gap_test_della("covgap_16z", "outputs/Test_cov_della_16z_20339909/Summary"; reference_name = "GridFill", solve_tolerance = 2e-4)
"""
function coverage_gap_test(test_index, inputs_folder::AbstractString, reference_folder::AbstractString; reference_name::AbstractString,
        n_directions::Integer = 10, solve_tolerance::Union{Real, Nothing} = nothing, profile = nothing, settings_overrides::AbstractDict = Dict(), anchor_weights = ANCHOR_RISK_WEIGHTS)
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = mkpath(joinpath(results_folder, "Summary"))
    settings = apply_settings_overrides(load_settings(inputs_folder; profile = profile), settings_overrides)
    inputs = load_input_data(inputs_folder, settings)

    # The reference is read before anything is built, so a wrong path or an unfinished run stops here
    reference = read_summary_plans(joinpath(reference_folder, "Summary_$reference_name.csv"), capacity_variable_names(inputs), settings["Scaling factor cost"])
    directions = CSV.read(joinpath(reference_folder, "Coverage_directions.csv"), DataFrame)
    extreme_values = summary_extreme_values(reference)
    rows = gap_test_rows(directions, n_directions, Xoshiro(something(settings["Seed"], 0)))
    CSV.write(joinpath(summary_folder, GAP_DIRECTIONS_FILE), directions[rows, :])
    budget_settings = gap_budget_settings(settings)
    offset = gap_budget_offset(extreme_values, budget_settings, coverage_budget_tolerance(settings["Coverage settings"], settings))

    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)
    # An MGA solve stops at the larger of the two tolerances (budgets_met), so both change; the anchors use the first
    solve_settings = solve_tolerance === nothing ? settings :
        merge(settings, Dict("Convergence tolerance" => solve_tolerance, "Budget convergence tolerance" => solve_tolerance))
    run_stochastic_exploration_risk_pareto(SPs, inputs, solve_settings, joinpath(results_folder, "CoverageGap"), summary_folder;
        budget_settings = merge(budget_settings, Dict("Budget offset" => offset)),
        run_settings = Dict("Summary name" => "covgap", "MGA vectors" => n_directions, "Vector set" => guided_vectors(directions, rows)),
        sampling_settings = Dict("Method" => "None", "Board calibration" => Dict("Blends" => 0)),
        cut_export_settings = Dict("Export cuts" => false),
        coverage_settings = Dict("Coverage measure" => false, "Guided directions" => false),
        anchor_weights = anchor_weights, budget_extremes = extreme_values)
    return split_gap_from_files(inputs, settings, summary_folder, reference_folder; reference_name = reference_name)
end

# One solve per direction, at the loosest budget. "Budget offset" is the reference's, before ε is added
gap_budget_settings(settings::AbstractDict) = merge(Dict{String,Any}(settings["Budget settings"]), Dict("Budget type" => "Transformed", "Tighten budget" => false))

# `settings`: the reference's, for ε. The split from the two runs' files alone: coverage_gap_test's last step, also for a test that stopped early
function split_gap_from_files(inputs::Dict, settings::AbstractDict, summary_folder::AbstractString, reference_folder::AbstractString; reference_name::AbstractString)
    names, scale = capacity_variable_names(inputs), settings["Scaling factor cost"]
    reference = read_summary_plans(joinpath(reference_folder, "Summary_$reference_name.csv"), names, scale)
    test = read_summary_plans(joinpath(summary_folder, "Summary_covgap.csv"), names, scale)
    budgets = relax_budgets(mga_budget_spec(summary_extreme_values(reference), gap_budget_settings(settings)),
                            coverage_budget_tolerance(settings["Coverage settings"], settings))
    split = split_coverage_gaps(CSV.read(joinpath(summary_folder, GAP_DIRECTIONS_FILE), DataFrame), test, reference,
                                budgets["Transformed"], budgets["Transformed"]["budget"], names)
    CSV.write(joinpath(summary_folder, GAP_SPLIT_FILE), split)
    summary = summarize_gap_split(split, CSV.read(joinpath(reference_folder, "Coverage_directions.csv"), DataFrame))
    log_gap_split(split, summary)
    return (split = split, summary = summary)
end

coverage_gap_test_laptop(test_index, reference_folder; kwargs...) =
    coverage_gap_test(test_index, joinpath("inputs", "Inputs_2z_7tech"), reference_folder; kwargs...)

coverage_gap_test_della(test_index, reference_folder; inputs_folder = joinpath("inputs", "Inputs_16z_GenX"), kwargs...) =
    coverage_gap_test(test_index, inputs_folder, reference_folder; profile = "della", kwargs...)
