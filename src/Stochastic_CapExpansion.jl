module Stochastic_CapExpansion
    using Revise, JuMP, Gurobi, DataFrames, CSV, YAML, Random, LinearAlgebra, Combinatorics, Dates, Distributed, DistributedArrays, Distributions
    using Clarabel
    # The source files, in load order. Each is includet'd (Revise) into Main, not into this module,
    # so every function and type lands in Main and edits to a file are picked up in a live session.
    # A method signature is evaluated when the method is defined, so a file that defines a type other
    # files annotate with (SubproblemSet in worker_functions.jl, CutPool in cut_pool.jl) comes before
    # them. Otherwise the order is by folder, then alphabetical. A new file has to be added here.
    const SOURCE_FILES = [
        "inputs/Convert_genx.jl",
        "inputs/Convert_powergenome.jl",
        "inputs/Draw_scenarios.jl",
        "inputs/Convert_inputs.jl",
        "inputs/Load_inputs.jl",
        "inputs/cost_construction.jl",
        "inputs/scenario_selection.jl",
        "inputs/scenario_table.jl",            # ScenarioSet
        "model/Stochastic_expansion.jl",
        "model/gurobi_session.jl",
        "model/benders/worker_functions.jl",   # SubproblemSet
        "model/benders/cut_pool.jl",           # CutPool
        "model/benders/cut_exchange.jl",       # CutPacket, PoolSnapshot
        "model/benders/algorithm.jl",
        "model/benders/subproblem_outcomes.jl",
        "model/benders/worker_setup.jl",
        "model/master/master_planning.jl",
        "model/master/parallel_masters.jl",
        "model/mga_vectors.jl",
        "model/sampling/gradient_bank.jl",
        "model/sampling/gridfill_bounds.jl",
        "model/sampling/gridfill_evaluate.jl",
        "model/sampling/gridfill_sampler.jl",
        "model/sampling/board_calibration.jl",
        "model/master/direction_space.jl",   # calls technology_family (board_calibration.jl)
        "model/master/coverage.jl",          # after gridfill_bounds.jl (CutBank) and gradient_bank.jl (FinalSolve)
        "results/Export_cuts.jl",
        "results/Memory_log.jl",
        "results/Run_log.jl",
        "results/Write_outcomes.jl",
        "results/Write_results.jl",
        "settings/load_settings.jl",
    ]
    for (root, _, files) in walkdir(@__DIR__), f in files
        file = relpath(joinpath(root, f), @__DIR__)
        endswith(f, ".jl") && file != "Stochastic_CapExpansion.jl" && !(file in SOURCE_FILES) &&
            error("src/$file isn't in SOURCE_FILES (src/Stochastic_CapExpansion.jl), so it wouldn't be loaded; add it there.")
    end
    # The source files use Distributed's macros (@fetchfrom, @sync, ...) at top level in Main
    Core.eval(Main, :(using Distributed))
    println("Loading Stochastic_CapExpansion module from: ", @__DIR__)
    # Leaves the working directory at the repository root (the parent of src/), as callers expect
    cd(@__DIR__)
    for file in SOURCE_FILES
        includet(file)
    end
    cd("..")

    export write_exploration_results!, load_input_data
    export generate_weights, load_settings
    export benders_algorithm, compute_cvar
    export run_planning_model, build_planning_model, add_optimality_cuts!, add_risk_terms!, add_budget_constraint_bendersMP, update_budget_constraint_bendersMP!, set_objective_bendersMP!
    export run_all_subproblems, build_all_subproblems, set_capacity_parameters!, run_subproblem
    export write_mapping_results, make_results_mapping_dfs
end