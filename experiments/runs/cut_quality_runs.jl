#=========

Are cuts stronger when taken slightly off the master's plan? Solves subproblems at MGA plans of a finished run (its
Summary CSV) with each shift, and measures the cuts at the other plans (experiments/mga/cut_quality.jl). No Benders.

  cut_quality_laptop("cutq", "path/to/Summary_pareto.csv")                            2-zone, base settings
  cut_quality_della("cutq_16z", "path/to/Summary_GridFill.csv"; inputs_folder = ...)  Della profile
  test_cut_shift_units()                                                              tests/cut_shift_tests.jl

Writes outputs/Test_<index>/Summary/cut_quality.csv (a row per shift) and cut_quality_pairs.csv (a row per shift
and pair of plans). The plans only have to come from the same input folder: their costs are solved again here.

==========#

# `shifts`: fraction of the way toward the center (cut_center of the Summary's Risk_Weight_* anchors). 0 is listed at
# both ends, so the difference between the two shows drift in time per round and the solver's choice among equal slopes.
function cut_quality(inputs_folder, test_index, summary_csv; profile = nothing, settings_overrides::AbstractDict = Dict(),
                     n_plans::Int = 30, shifts = [0.0, 1e-5, 1e-4, 1e-3, 0.0])
    folder = joinpath("outputs", "Test_"*string(test_index), "Summary")
    mkpath(folder)
    settings = apply_settings_overrides(load_settings(inputs_folder; profile = profile), settings_overrides)
    inputs = load_input_data(inputs_folder, settings)
    labels, X, _ = read_summary_plans(String(summary_csv), inputs)
    anchors = findall(startswith("Risk_Weight_"), labels)
    isempty(anchors) && error("$summary_csv has no Risk_Weight_* anchors to average.")
    chosen = spread_rows(findall(startswith("Random_"), labels), n_plans)
    plans = reduce(hcat, X[chosen])
    center = cut_center(reduce(hcat, X[anchors]), inputs)
    @info("Cut quality: $(length(chosen)) MGA plans, center from $(length(anchors)) anchors, shifts $shifts. " *
          "On average $(round(mean(count(<(1.0), plans; dims = 1)); digits = 1)) of $(size(plans, 1)) capacities are under 1 MW.")

    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)
    quality = measure_cut_quality(SPs, inputs, settings, plans, labels[chosen], center, shifts)
    CSV.write(joinpath(folder, "cut_quality.csv"), quality.summary)
    CSV.write(joinpath(folder, "cut_quality_pairs.csv"), quality.pairs)
    for r in eachrow(quality.summary)
        percent(v) = string(round(100v; sigdigits = 3), "%")
        @info("CUTQ| shift $(r.shift) | floor below true cost: EV $(percent(r.floor_ev_mean)) (worst $(percent(r.floor_ev_worst))), CVaR $(percent(r.floor_cvar_mean)) (worst $(percent(r.floor_cvar_worst))) | " *
              "single cut $(percent(r.single_cut_mean)) (worst $(percent(r.single_cut_worst))) | own plan $(percent(r.own_plan_worst)) | excess $(percent(r.excess)) | " *
              "round $(round(r.round_seconds_median; digits = 2)) s | unsolved $(r.unsolved)")
    end
    log_memory_status("after cut quality")
    return quality
end

cut_quality_laptop(test_index, summary_csv; inputs_folder = joinpath("inputs", "Inputs_2z_7tech"), kwargs...) =
    cut_quality(inputs_folder, test_index, summary_csv; kwargs...)

cut_quality_della(test_index, summary_csv; inputs_folder = joinpath("inputs", "Inputs_2z_7tech"), kwargs...) =
    cut_quality(inputs_folder, test_index, summary_csv; profile = "della", kwargs...)

test_cut_shift_units(test_index = "cut_shift_units") = include(joinpath(@__DIR__, "..", "..", "tests", "cut_shift_tests.jl"))
