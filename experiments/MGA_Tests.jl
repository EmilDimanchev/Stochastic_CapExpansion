using Distributed

@everywhere include("../src/Stochastic_CapExpansion.jl")

@everywhere using .Stochastic_CapExpansion
@everywhere using Revise, JuMP, Gurobi, HiGHS, DataFrames, CSV, YAML, Random, LinearAlgebra, Combinatorics, Dates, Distributions
using Clarabel

#=========================

Entry point for the MGA / risk-pareto experiments. Include this file, then call any runner
or check with a test_index. The code lives in the files below:

  mga/     reusable pieces the runners build on
  runs/    laptop and Della entry points (call with a test_index)
  checks/  self-contained diagnostic tests (test_* functions)

=========================#

# Core helpers and the main pareto/MGA driver
include("mga/budget_schedules.jl")        # budget floor/tightening schedule, wing caps
include("mga/run_settings.jl")            # default_*_settings + resolve_settings
include("mga/risk_pareto.jl")             # run_stochastic_exploration_risk_pareto, run_base_mga
include("mga/parallel_mga.jl")            # MGA directions on parallel masters ("MGA masters" > 1)
include("mga/design_evaluation.jl")       # evaluate_subproblems, read_design_csv, evaluate_design_csv, reevaluate_summary_plans
include("mga/cut_quality.jl")              # measure_cut_quality: how strong cuts are when taken slightly off a plan
include("mga/mga_shift.jl")                # compare_mga_shifts: rounds and plans of MGA solves with shifted cuts
include("mga/single_scenario.jl")         # solve_single_scenarios, analyze_missed_plans

# Experiment runners
include("runs/mapping_runs.jl")           # mapping_test_*
include("runs/risk_pareto_runs.jl")       # risk_pareto_*, wing_caps_test_*, warmstart_verification_laptop, parallel_masters_test_laptop, simple_comp
include("runs/design_evaluation_runs.jl") # run_design_csv_evaluation_*, reevaluate_plans_*
include("runs/sampling_runs.jl")          # test_gridfill_units, gridfill_test_*, weather_gridfill_test_della, test_cut_export_units, test_run_log_units, test_run_settings_units, test_cold_start_units, test_final_plan_units, test_capacity_bounds_units, test_cut_rows_units, cut_export_test_laptop
include("runs/single_scenario_runs.jl")   # single_scenario_optima_*, missed_plans_16z, test_single_scenario_units
include("runs/cut_quality_runs.jl")       # cut_quality_*, test_cut_shift_units
include("runs/mga_shift_runs.jl")         # mga_shift_*, test_mga_shift_units

# Diagnostic checks
include("checks/cut_checks.jl")           # test_cut_management, test_cut_pool, test_cut_trim_rules (hours), test_cut_cap_scaling
include("checks/model_checks.jl")         # test_capacity_bound_tightening, test_wing_caps, test_settings_groups, test_case_file_flag, test_summary_payload, test_subproblems_batch, test_design_csv_evaluation, test_cost_by_zone, test_temporal_blocks, test_worker_only_subproblems, test_block_cuts
include("checks/input_checks.jl")         # test_scenario_selection, test_cost_construction, test_thermal_availability, test_weather_library, test_input_conversion, test_scenario_counts_end_to_end, test_genx_conversion
include("checks/sampling_checks.jl")      # test_gridfill_real_model
include("checks/outcome_checks.jl")        # test_outcomes, test_outcome_file, test_reevaluate_plans
include("checks/size_checks.jl")          # monolithic_size (any input folder), test_monolithic_size
