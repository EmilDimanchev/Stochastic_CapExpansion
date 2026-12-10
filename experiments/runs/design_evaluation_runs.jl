#=========

Evaluate planner design CSVs (see read_design_csv), e.g.
  run_design_csv_evaluation_laptop("design_csv", "experiments/designs/run13_RA_planner_designs.csv"; rows = 1:10)

==========#

function run_design_csv_evaluation(inputs_folder, test_index, design_file; batch_size = 25, rows = nothing, profile = nothing)
    summary_folder = joinpath("outputs", "Test_"*string(test_index), "Design_Evaluation", "Summary")
    mkpath(summary_folder)
    settings = load_settings(inputs_folder; profile = profile)
    inputs = load_input_data(inputs_folder, settings)

    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)

    evaluate_design_csv(SPs, inputs, settings, design_file, summary_folder; batch_size = batch_size, rows = rows)
end

run_design_csv_evaluation_laptop(test_index, design_file; kwargs...) =
    run_design_csv_evaluation(joinpath("inputs", "Inputs_2z_7tech"), test_index, design_file; kwargs...)

run_design_csv_evaluation_della(test_index, design_file; kwargs...) =
    run_design_csv_evaluation(joinpath("inputs", "Inputs_2z_7tech"), test_index, design_file; profile = "della", kwargs...)


#=========

Re-evaluate every plan of a finished run from its Summary CSV, to get its outcome file
(src/results/Write_outcomes.jl) without repeating the run, e.g. for the 16-zone run
  reevaluate_plans_della("reeval_16z", "path/to/Summary_GridFill.csv";
      inputs_folder = joinpath("inputs", "Inputs_16z_GenX"), settings_overrides = Dict("Subproblems per scenario" => 12))
Solves subproblems only. `rows` picks plans by row number, for a trial.

==========#

function reevaluate_plans(inputs_folder, test_index, summary_csv; profile = nothing, settings_overrides::AbstractDict = Dict(), batch_size = 64,
                          rows = nothing, summary_name = replace(splitext(basename(summary_csv))[1], r"^Summary_" => ""))
    summary_folder = joinpath("outputs", "Test_"*string(test_index), "Summary")
    mkpath(summary_folder)
    target = joinpath(summary_folder, "Summary_$(summary_name).csv")
    isfile(target) && samefile(target, summary_csv) && error("This would overwrite $summary_csv; use another test_index.")
    settings = apply_settings_overrides(load_settings(inputs_folder; profile = profile), settings_overrides)
    inputs = load_input_data(inputs_folder, settings)
    write_scenario_selection(inputs, summary_folder)

    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)

    reevaluate_summary_plans(SPs, inputs, settings, String(summary_csv), summary_folder, String(summary_name); batch_size = batch_size, rows = rows)
end

reevaluate_plans_laptop(test_index, summary_csv; inputs_folder = joinpath("inputs", "Inputs_2z_7tech"), kwargs...) =
    reevaluate_plans(inputs_folder, test_index, summary_csv; kwargs...)

reevaluate_plans_della(test_index, summary_csv; inputs_folder = joinpath("inputs", "Inputs_2z_7tech"), kwargs...) =
    reevaluate_plans(inputs_folder, test_index, summary_csv; profile = "della", kwargs...)
