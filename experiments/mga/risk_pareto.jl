#============================


The MGA drivers. run_stochastic_exploration_risk_pareto runs the full exploration in stages
(anchors, MGA budget, MGA vectors with budget levels and wing caps, GridFill, cut export), sharing
its state in an ExplorationRun. run_base_mga is the one-scenario baseline: a cost-optimal solve,
then MGA vectors under an expected-cost budget.


==============================#

# Risk weights of the anchor solves, in solve order. Each solve warm-starts the next through the
# shared cut pool, so the order matters; 0.0 (pure CVaR) and 1.0 (pure expected value) are the
# extremes the Transformed budget and the wing caps are scaled by.
const ANCHOR_RISK_WEIGHTS = (0.5, 0.4, 0.3, 0.2, 0.1, 0.6, 0.7, 0.8, 0.9, 0.0, 1.0)

# What the stages of one exploration run share: the master and its subproblems, the cut pool
# and plan bank every solve feeds, where results go, and the Summary rows gathered so far
# (results_cap/results_syscost/results_emissions, one entry per solve, labelled by run_labels).
mutable struct ExplorationRun
    inputs::Dict
    settings::Dict                 # resolved: holds every *_settings block
    MP::Model
    SPs::SubproblemSet
    Eval_SPs                       # SubproblemSet the final solves are also evaluated on, or nothing
    mapping::Bool                  # Summary rows for every Benders iterate, not only the final solve
    results_folder::String
    summary_folder::String
    summary_name::String
    cut_pool::CutPool              # shared by every solve on MP (seed!/separate! bring cuts back)
    bank::Vector{FinalSolve}       # one plan per final solve, for GridFill and the cut export
    use_bank::Bool
    var_names                      # capacity variable names, for GridFill's gradient files
    outcomes                       # outcome writer (src/results/Write_outcomes.jl), or nothing
    run_log                        # vector of TRIMRUN entries, or nothing
    results_cap::Vector{Any}
    results_syscost::Vector{Any}
    results_emissions::Vector{Any}
    run_labels::Vector{Any}
    gaps::Vector{Any}
    run_start::Float64             # time() at the start, for the closing banner
    n_solves::Int                  # SOLVE| lines so far
    n_iters::Int                   # Benders iterations over those solves
    checkpoint_time::Float64       # seconds spent on incremental Summary writes
    direction::Int                 # number of the MGA vector being solved (0 before the first)
    recorder::Int                  # the process that records solves: this one, except on a parallel master (parallel_mga.jl)
end

# Cuts in the pool, live and archived
pool_size(run::ExplorationRun) = length(run.cut_pool.live) + n_archived(run.cut_pool)

# Optional per-run diagnostics (used by test_cut_trim_rules): SP rounds
# (= Benders iterations), MP solves including separation re-solves, live cuts at the first
# MP solve, MP and separation time, and the pool size (live + archived) before/after.
function log_run!(run::ExplorationRun, label, out, archive_before, pool_after)
    run.run_log === nothing && return
    sep = out["Sep hist"]
    entry = (label = label, iterations = length(out["Gaps"]), sp_rounds = length(out["Time SP hist"]),
             mp_solves = length(sep) + sum(s.rounds for s in sep), live_at_start = out["Live cuts at start"],
             mp_time = sum(out["Time MP hist"]), sep_time = sum(s.t_check for s in sep),
             archive_before = archive_before, archive_after = pool_after)
    push!(run.run_log, entry)
    @info("TRIMRUN|$(entry.label)|iters=$(entry.iterations)|sp_rounds=$(entry.sp_rounds)|mp_solves=$(entry.mp_solves)|" *
          "live_at_start=$(entry.live_at_start)|mp_time=$(round(entry.mp_time; digits=3))|sep_time=$(round(entry.sep_time; digits=3))|" *
          "cuts_before=$(entry.archive_before)|archive_after=$(entry.archive_after)")
end

# One SOLVE| line per converged solve (see src/results/Run_log.jl), counted for the closing banner
function log_solve!(run::ExplorationRun, tag, label, out; kwargs...)
    @info(solve_line(tag, label, out; kwargs...))
    run.n_solves += 1
    run.n_iters += length(out["Time SP hist"])
end

log_done(run::ExplorationRun) = @info("=== Done in $(fmt_duration(time() - run.run_start)) ($(run.n_solves) solves, $(run.n_iters) iterations)")

# Rewrites the Summary with every row gathered so far
write_summary!(run::ExplorationRun) =
    write_exploration_results!(run.results_cap, run.results_syscost, run.results_emissions, run.summary_folder,
                               run.run_labels, run.summary_name; mapping = run.mapping)

# Records one converged solve `out` named `label`: its run-log entry and SOLVE| line (labelled
# `tag`, with `weight` or `budgets`), its results folder, its Summary rows, its outcome-file
# entry and its bank plan, then frees its heavy payload. The Summary gets the mapping rows
# (every Benders iterate) when `map_result`, else the final solve's row. pool_after: the size of the cut
# pool the solve used, for the log. A parallel MGA master hands all of this to the main process.
function record_solve!(run::ExplorationRun, tag, label, out, archive_before; budgets = nothing, weight = nothing, map_result = run.mapping,
        pool_after = pool_size(run))
    if run.recorder != myid()
        remotecall_fetch(record_from_master, run.recorder, run.direction, tag, label, out, archive_before, pool_after; budgets = budgets)
        return release_heavy_payload!(out)
    end
    inputs, settings = run.inputs, run.settings
    log_run!(run, label, out, archive_before, pool_after)
    log_solve!(run, tag, label, out; pool_size = pool_after, budgets = budgets, weight = weight)
    log_result_memory!(label*" output", out)
    push!(run.run_labels, label)
    push!(run.gaps, out["Gaps"])
    results_destination = joinpath(run.results_folder, label)
    df_cap, df_syscost, df_emissions = write_results_benders(out, inputs, settings, results_destination; budgets = budgets)
    if map_result
        df_cap, df_syscost, df_emissions = write_mapping_results(out, inputs, settings)
    end
    push!(run.results_cap, df_cap)
    push!(run.results_syscost, df_syscost)
    push!(run.results_emissions, df_emissions)
    record_outcomes!(run.outcomes, label, out)
    if run.use_bank
        fs = record_final_solve!(run.bank, label, out, inputs)
        sampling_settings = settings["Sampling settings"]
        sampling_settings["Method"] == "GridFill" && sampling_settings["Write gradients"] && write_gradient_file(results_destination, fs, run.var_names)
    end
    release_heavy_payload!(out)
end

# Rewrites the Summary with every row so far, so a late failure doesn't lose the run. Never throws.
function checkpoint_summary!(run::ExplorationRun, run_name)
    if run.recorder != myid()
        remotecall_fetch(checkpoint_from_master, run.recorder, run_name)
        return nothing
    end
    isempty(run.results_cap) && return nothing
    try
        t_ckpt = @elapsed write_summary!(run)
        run.checkpoint_time += t_ckpt
        log_detail("Summary checkpoint after $run_name: $(round(t_ckpt; digits=3)) s ($(sum(nrow, run.results_cap)) rows), " *
                   "cumulative $(round(run.checkpoint_time; digits=3)) s")
    catch e
        @warn("Summary checkpoint failed", exception = (e, catch_backtrace()))
    end
    return nothing
end

# Stage 1. Solves the risk-weighted problem at each weight in `weights` (ANCHOR_RISK_WEIGHTS) and
# returns extreme_values: for each weight w, that solve's operating CVaR, Inv + CVaR ("System CVaR")
# and Inv + expected cost ("System Expected"), in scaled cost units. The weights 0.0 and 1.0 set the
# MGA budget's scale. Also returns the plans' capacities (resources then lines, one column per weight).
function run_anchors!(run::ExplorationRun, weights)
    inputs, settings, MP = run.inputs, run.settings, run.MP
    scaling = settings["Scaling factor cost"]
    extreme_values = Dict()
    plans = Vector{Float64}[]
    @info("=== Anchors: $(length(weights)) risk weights")
    for (i, risk) in enumerate(weights)
        case_name = "Risk_Weight_"*string(risk)
        set_objective_bendersMP!(MP, "System_Weighted_CVaR", inputs, settings; obj_weight = risk)
        trim_cuts!(MP, run.cut_pool)
        archive_before = pool_size(run)
        output = benders_algorithm(inputs, settings, MP, run.SPs, case_name; Eval_SPs = run.Eval_SPs, mapping = run.mapping,
                                   risk_aversion_weight = risk, cut_pool = run.cut_pool, solve_type = "Anchor", mga_vector = 0)
        # Not mapped at risk = 0 (with a tolerance for machine precision): its intermediate iterates
        # are unbounded in EV, which would distort the Summary
        record_solve!(run, "A $i/$(length(weights)) w=$risk", case_name, output, archive_before;
                      weight = risk, map_result = run.mapping && risk >= 0.00001)
        push!(plans, vcat(output["MP"]["Capacity"], output["MP"]["Line expansion"]))
        extreme_values[risk] = Dict("CVaR" => output["CVaR"]/scaling,
                                    "System CVaR" => (output["CVaR"] + output["MP"]["Inv_cost"])/scaling,
                                    "System Expected" => (output["Expected Value"] + output["MP"]["Inv_cost"])/scaling)

        log_detail("Risk weight $risk solution has investment cost of $(output["MP"]["Inv_cost"])")
        log_detail("Expected value system cost of " * "Risk weight $risk" * " solution: $(output["Expected Value"] + output["MP"]["Inv_cost"])")
        log_detail("Risk adjusted system cost of " * "Risk weight $risk" * " solution: $((1-risk)*output["CVaR"] + risk*output["Expected Value"]+ output["MP"]["Inv_cost"])")
        log_memory_status("after $case_name (cut pool $(pool_size(run)) cuts, bank $(length(run.bank)) plans)")
    end
    return extreme_values, reduce(hcat, plans)
end

# Stage 2. Adds the MGA budget constraint(s) to the master, scaled by the anchors' extreme_values.
# Returns (budgets, constraint_dict, levels, cap_schedule): the budget values and constraint refs
# by type (as add_budget_constraint_bendersMP keeps them), the Transformed budget levels each MGA
# vector steps through loose -> tight (nothing without tightening: one solve per vector), and the
# wing caps at each level (empty without wing caps).
function add_mga_budget!(run::ExplorationRun, extreme_values)
    MP = run.MP
    budget_settings = run.settings["Budget settings"]
    cap_settings = run.settings["Cap settings"]
    budget_type = budget_settings["Budget type"]
    tighten_budget = budget_settings["Tighten budget"]
    step_size = budget_settings["Tighten step size"]
    budgets = Dict()
    constraint_dict = Dict()
    levels = nothing
    cap_schedule = Dict{Float64,Dict{String,Vector{Float64}}}()

    if tighten_budget && budget_type != "Transformed"
        error("tighten_budget=true is only supported for budget_type == \"Transformed\" (got \"$budget_type\").")
    end

    spec = mga_budget_spec(extreme_values, budget_settings)
    if budget_type == "Transformed"
        transform_sys, transform_cvar = transformed_budget_weights(extreme_values)
        budget_val_transform = spec["Transformed"]["budget"]
        @info("Budget value for transformed budget constraint: $budget_val_transform")
        budgets, constraint_dict = add_budget_constraint_bendersMP(MP, budget_val_transform, "Transformed", budgets;
                                                                   extreme_values = extreme_values, constraint_dict = constraint_dict)
        if tighten_budget
            budget_floor = compute_budget_floor(extreme_values, transform_cvar, transform_sys, budget_settings["Floor offset"])
            levels = compute_budget_tighten_schedule(budget_val_transform, budget_floor, step_size)
            @info("Budget tightening enabled: $(length(levels)) levels per MGA vector, from $(budget_val_transform) down to $(budget_floor) in steps of $(step_size).")
            # Wing caps only make sense with a tightening schedule on the Transformed budget
            if cap_settings["Cap wings"]
                cap_schedule = compute_budget_schedule_wings(extreme_values, levels; k_ev = transform_sys, k_cvar = transform_cvar, n_max = cap_settings["Number of caps"], )
            end
        end
    elseif budget_type == "Box"
        budgets, constraint_dict = add_budget_constraint_bendersMP(MP, spec["CVaR"], "CVaR", budgets; constraint_dict = constraint_dict)
        budgets, constraint_dict = add_budget_constraint_bendersMP(MP, spec["System_Expected"], "System_Expected", budgets; constraint_dict = constraint_dict)
    end
    return (budgets = budgets, constraint_dict = constraint_dict, levels = levels, cap_schedule = cap_schedule)
end

# The MGA budget before any tightening or wing cap, as a budget spec (budget type => right-hand side, in
# the form add_budget_constraint_bendersMP keeps them): the near-optimal set the exploration covers, and
# the one the coverage measure (stage 4c) is of. Scaled by the anchors' extreme_values (run_anchors!).
#   Transformed  k_s·(Inv + EV) + k_c·CVaR <= k_c·CVaR(w=0) + k_s·SysEV(w=1) + "Budget offset"
#   Box          CVaR <= CVaR(w=1) and Inv + EV <= SysEV(w=0)·"Budget multiplier"
function mga_budget_spec(extreme_values::AbstractDict, budget_settings::AbstractDict)
    budget_type = budget_settings["Budget type"]
    if budget_type == "Transformed"
        k = transformed_budget_weights(extreme_values)
        δ = k.transform_cvar*extreme_values[0.0]["CVaR"] + k.transform_sys*extreme_values[1.0]["System Expected"] + budget_settings["Budget offset"]
        return Dict{String,Any}("Transformed" => Dict("budget" => δ, "transform_sys" => k.transform_sys, "transform_cvar" => k.transform_cvar))
    elseif budget_type == "Box"
        return Dict{String,Any}("CVaR" => extreme_values[1.0]["CVaR"],
                                "System_Expected" => extreme_values[0.0]["System Expected"]*budget_settings["Budget multiplier"])
    end
    error("Unknown budget type: $budget_type")
end

# Stage 3. Solves MGA vector `iteration` (of `iterations`), minimizing capacity along `vector`, at
# each budget level in `levels` (or once at the fixed budget when `levels === nothing`). At the
# levels listed in "Cap levels" it also runs the wing caps (run_cap_wings!). A failed level ends
# the vector: tighter levels would fail too. The Summary is rewritten after every level. Runs on the main
# process or, with several "MGA masters", on one of their processes (parallel_mga.jl).
function run_mga_vector!(run::ExplorationRun, iteration, iterations, vector, levels, budgets, constraint_dict, cap_schedule)
    inputs, settings, MP = run.inputs, run.settings, run.MP
    cap_levels = settings["Cap settings"]["Cap levels"]
    run.direction = iteration
    set_objective_bendersMP!(MP, "Capacity", inputs, settings; set_coeffs = vector)
    # Cuts (live + archived) accumulate freely across this vector's runs; trim the pool once per new vector.
    trim_cuts!(MP, run.cut_pool)

    tightening = levels !== nothing
    n_levels = tightening ? length(levels) : 1
    @info("=== MGA vector $iteration/$iterations" * (tightening ? " ($n_levels budget levels)" : ""))
    for level in 1:n_levels
        if tightening
            budgets = update_budget_constraint_bendersMP!(MP, levels[level], "Transformed", budgets)
        end
        run_name = tightening ? "Random_$(iteration)_Budget_$(level)" : "Random_"*string(iteration)
        mga_tag = "MGA $iteration/$iterations" * (tightening ? " L$level/$n_levels" : "")
        try
            archive_before = pool_size(run)
            output_random = mga_benders(inputs, settings, MP, run.SPs, budgets, run_name; Eval_SPs = run.Eval_SPs, mapping = run.mapping,
                                        cut_pool = run.cut_pool, solve_type = "Budget", mga_vector = iteration)
            record_solve!(run, mga_tag, run_name, output_random, archive_before; budgets = budgets)
            if !isempty(cap_schedule) && level in cap_levels # only carry out on budgets asked for
                run_cap_wings!(run, iteration, level, mga_tag, cap_schedule[levels[level]], budgets, constraint_dict)
            end
        catch e
            @warn("Budget too tight (or error), terminating tightening", exception = (e, catch_backtrace()))
            break
        end
        checkpoint_summary!(run, run_name)
    end
end

# After each MGA vector, on the process that records it
function finish_mga_vector!(run::ExplorationRun, iteration, iterations)
    flush_outcomes!(run.outcomes)
    log_memory_status("after MGA vector $iteration of $iterations (cut pool $(pool_size(run)) cuts, bank $(length(run.bank)) plans, " *
                      "$(sum(nrow, run.results_cap; init = 0)) summary rows)")
end

# Stage 3b. At one budget level of MGA vector `iteration`, caps each wing in `schedule` (wing type =>
# its caps, loose -> tight) in turn and solves at every cap, then removes that wing's constraint so it
# doesn't affect the other wing or later runs. A failed cap skips the rest of that wing.
function run_cap_wings!(run::ExplorationRun, iteration, level, mga_tag, schedule, budgets, constraint_dict)
    MP = run.MP
    for key in keys(schedule) # iterates through cvar and ev wings
        caps = schedule[key]
        isempty(caps) && continue
        for (cap_level, cap) in enumerate(caps) # loose -> tight
            if !haskey(budgets, key) # first cap of this wing: add the constraint
                budgets, constraint_dict = add_budget_constraint_bendersMP(MP, cap, key, budgets; constraint_dict = constraint_dict)
            else
                budgets = update_budget_constraint_bendersMP!(MP, cap, key, budgets)
            end

            cap_run_name = "Random_$(iteration)_Budget_$(level)_$(key)_Cap_$(cap_level)"

            try
                archive_before = pool_size(run)
                cap_output = mga_benders(run.inputs, run.settings, MP, run.SPs, budgets, cap_run_name; Eval_SPs = run.Eval_SPs, mapping = run.mapping,
                                         cut_pool = run.cut_pool, solve_type = key == "System_CVaR" ? "CVaR cap" : "EV cap", mga_vector = iteration)
                record_solve!(run, "$mga_tag $(budget_abbreviation(key)) cap $cap_level/$(length(caps))", cap_run_name, cap_output, archive_before; budgets = budgets)
            catch e
                @warn("Cap run $cap_run_name failed, skipping remaining caps for this wing", exception = (e, catch_backtrace()))
                break
            end
        end
        con_ref = constraint_dict[key]
        con_sym = Symbol(name(con_ref))
        delete(MP, con_ref)
        unregister(MP, con_sym)
        delete!(budgets, key)
        delete!(constraint_dict, key)
    end
end

# Stage 4. Samples the interior of the explored space with GridFill and appends its rows
# (GridFill_k, with lineage and prediction columns GF_*) to the Summary rows. The Summary is
# rewritten after every batch with the MGA rows plus the samples solved so far. GridFill's picks
# go in `gridfill_picks` and its cut table in `cut_store`, for the cut export.
function run_gridfill_stage!(run::ExplorationRun, gridfill_picks, cut_store)
    sampling_settings = run.settings["Sampling settings"]
    @info("=== GridFill: up to $(sampling_settings["Samples"]) samples")
    log_memory_status("before GridFill (cut pool $(pool_size(run)) cuts, bank $(length(run.bank)) plans)")
    n_mga = length(run.results_cap)
    checkpoint(c, s, e, l) = begin
        flush_outcomes!(run.outcomes)
        write_exploration_results!(vcat(run.results_cap[1:n_mga], c), vcat(run.results_syscost[1:n_mga], s), vcat(run.results_emissions[1:n_mga], e),
                                   run.summary_folder, vcat(run.run_labels, l), run.summary_name; mapping = run.mapping)
    end
    evaluate(args...) = evaluate_gridfill_batch(args...; outcomes = run.outcomes)
    @time rows_cap, rows_syscost, rows_emissions, gf_labels = run_gridfill_sampling!(run.bank, run.cut_pool, run.MP, run.SPs, run.inputs, run.settings, sampling_settings;
                                                                                     checkpoint = checkpoint, evaluate = evaluate, results_folder = run.results_folder,
                                                                                     pick_log = gridfill_picks, cut_store = cut_store)
    append!(run.results_cap, rows_cap)
    append!(run.results_syscost, rows_syscost)
    append!(run.results_emissions, rows_emissions)
    append!(run.run_labels, gf_labels)
end

# Stage 4b. Board calibration blends (src/model/sampling/board_calibration.jl): blends of every plan in the
# outcome file so far, picked as the planner board picks them, solved and appended as BoardCal_k rows
# (Source = "BoardCal"). The Summary is rewritten after every batch. Off unless "Board calibration" →
# "Blends" > 0; needs the outcome file, which holds the plans' outcomes the designs limit.
function run_board_calibration_stage!(run::ExplorationRun)
    sampling_settings = run.settings["Sampling settings"]
    cfg = board_calibration_settings(sampling_settings)
    cfg === nothing && return nothing
    if run.outcomes === nothing
        @warn("Board calibration needs \"Export outcomes\" on (its designs limit the plans' outcomes); skipping it.")
        return nothing
    end
    @info("=== Board calibration: $(cfg.blends) blends")
    flush_outcomes!(run.outcomes)
    log_memory_status("before board calibration ($(length(run.run_labels)) plans)")
    n_before = length(run.results_cap)
    checkpoint(c, s, e, l) = begin
        flush_outcomes!(run.outcomes)
        write_exploration_results!(vcat(run.results_cap[1:n_before], c), vcat(run.results_syscost[1:n_before], s), vcat(run.results_emissions[1:n_before], e),
                                   run.summary_folder, vcat(run.run_labels, l), run.summary_name; mapping = run.mapping)
    end
    @time rows_cap, rows_syscost, rows_emissions, labels = run_board_calibration!(outcome_part_paths(run.outcomes), run.SPs, run.inputs, run.settings, cfg,
                                                                                  sampling_settings["Batch size"]; outcomes = run.outcomes, checkpoint = checkpoint,
                                                                                  design_path = joinpath(run.summary_folder, "boardcal_designs_$(run.summary_name).csv"))
    append!(run.results_cap, rows_cap)
    append!(run.results_syscost, rows_syscost)
    append!(run.results_emissions, rows_emissions)
    append!(run.run_labels, labels)
    log_memory_status("after board calibration")
    return nothing
end

# Stage 4c. Certified coverage of the near-optimal set (src/model/master/coverage.jl,
# docs/coverage_measure.pdf), off unless "Coverage settings" → "Coverage measure". The set is the MGA
# budget before tightening (mga_budget_spec); the inner set is the bank's plans that meet it at their true
# cost, the outer set the master LP with every cut the run made. Writes Coverage_ranges.csv and
# Coverage_directions.csv next to the Summary and a COVERAGE| block in the log. Guarded like the cut
# export: a failure here can't affect anything the run has written. Measured on the held-out directions
# (evaluation_directions), so its WC continues a guided run's trend. With grouped directions, WC over
# single capacities is logged too, as in the trend. Returns the report, or nothing.
function run_coverage_stage!(run::ExplorationRun, extreme_values, cut_store)
    cfg = run.settings["Coverage settings"]
    cfg["Coverage measure"] || return nothing
    @info("=== Coverage measure")
    try
        cuts, budget_spec = coverage_cut_bank(run, cut_store), mga_budget_spec(extreme_values, run.settings["Budget settings"])
        report = run_coverage(run.bank, cuts, budget_spec, run.inputs, run.settings; anchors = coverage_anchors(), cfg = cfg,
                              directions = evaluation_directions(run, cfg), coverage_workers(run)...)
        log_coverage(report)
        write_coverage_csvs(report, run.summary_folder)
        for (set, set_cfg) in evaluation_sets(cfg)[2:end]
            log_held_out(set, held_out_coverage(run, cuts, budget_spec, set_cfg), "at the end")
        end
        return report
    catch e
        @error("Coverage measure failed; the run's other results are unaffected", exception = (e, catch_backtrace()))
        return nothing
    end
end

# The anchors' names, and the space the test directions are drawn in, scaled by their plans (as run_coverage's)
coverage_anchors() = ["Risk_Weight_$w" for w in ANCHOR_RISK_WEIGHTS]
coverage_space(run::ExplorationRun, cfg) = direction_space(run.inputs, cfg, reduce(hcat, [fs.x for fs in run.bank if fs.name in coverage_anchors()]))

# The held-out test directions: "Directions" of them from their own random stream, so they are never
# among a guided round's candidates (drawn from "Seed"). No MGA solve is aimed at them, so WC on them
# measures coverage without favouring the directions the guided solves targeted, and the same set every
# time makes the change between measurements nearly free of sampling noise.
const EVALUATION_SEED_OFFSET = 1_000_003
evaluation_directions(run::ExplorationRun, cfg) = random_directions(coverage_space(run, cfg), cfg["Directions"],
                                                                    Xoshiro(something(run.settings["Seed"], 0) + EVALUATION_SEED_OFFSET))

# The held-out measurements, as trend label => "Coverage settings": in the run's own direction space, and
# with grouped directions also over single capacities. The second shows whether guiding by groups costs
# coverage of the capacities themselves, and can be compared with runs in the "capacity" space.
function evaluation_sets(cfg)
    base = merge(cfg, Dict("Ranges" => false))
    sets = ["held-out" => base]
    cfg["Direction space"] == "capacity" || push!(sets, "held-out, capacity" => merge(base, Dict("Direction space" => "capacity")))
    return sets
end
held_out_coverage(run::ExplorationRun, cuts, budget_spec, cfg) =
    run_coverage(run.bank, cuts, budget_spec, run.inputs, run.settings; anchors = coverage_anchors(), cfg = cfg,
                 directions = evaluation_directions(run, cfg), coverage_workers(run)...)
log_held_out(set, report, when) = @info(@sprintf("COVERAGE| %s, %s: WC %.4f ± %.4f, largest sampled gap %.3f σ", set, when, report.wc, report.wc_se, report.max_gap))

# Adds one coverage measurement to the run's trend and rewrites Summary/Coverage_trend.csv, so a run that
# stops early keeps the trend so far. `set`: "candidates" (a guided round's) or a held-out set (evaluation_sets).
function record_coverage_trend!(trend::Vector, run::ExplorationRun, solved::Int, set::String, report)
    push!(trend, (Directions_solved = solved, Set = set, WC = report.wc, WC_se = report.wc_se, Max_gap = report.max_gap))
    CSV.write(joinpath(run.summary_folder, "Coverage_trend.csv"), DataFrame(trend))
    return trend
end

# Stage 3, guided ("Coverage settings" → "Guided directions"; random directions are the default). In
# rounds: measure coverage (run_coverage, without the capacity ranges) on the round's candidate
# directions, stop once that WC >= 1 − "Coverage target" (the candidates are fresh and not yet picked
# from, so their WC is unbiased), else solve the "Directions per round" test
# directions with the largest relative gap (h_U − h_L)/w_U as MGA vectors (skipping candidates aimed at
# the same part of U as an earlier pick, guided_picks), on one master or several. The candidates are
# drawn once for the whole run, in orthogonal blocks, one block per round. Every "Evaluation every"
# directions solved (and at the start and the end), WC is also measured on the held-out directions
# (evaluation_sets) for a low-noise trend. Both go to Summary/Coverage_trend.csv.
# "Direction space" sets what the directions weigh: regional technology totals or single capacities
# (direction_space.jl); Summary/Coverage_groups.csv lists the groups.
# An MGA solve along n whose plan is verified closes the gap along n (note, Proposition 7), so each round
# goes where the verified plans are furthest from what the cuts allow. Stops after `iterations` vectors
# at most. With several masters, the same master processes run every round (start_mga_masters). Returns the
# vectors solved.
function run_guided_mga!(run::ExplorationRun, extreme_values, anchor_plans::Matrix{Float64}, iterations::Int, n_masters::Int)
    cfg = run.settings["Coverage settings"]
    budget_spec = mga_budget_spec(extreme_values, run.settings["Budget settings"])
    anchors = coverage_anchors()
    round_cfg = merge(cfg, Dict("Ranges" => false))
    budget = n_masters > 1 ? nothing : add_mga_budget!(run, extreme_values)
    # Every round's candidate directions, drawn once: round r takes block r of N columns. Directions come
    # in orthogonal blocks of up to the number of quantities weighed (random_directions), so consecutive
    # rounds probe directions orthogonal to the earlier rounds' too, until that number is used up.
    N, per_round = cfg["Directions"], cfg["Directions per round"]
    space = coverage_space(run, cfg)
    @info("COVERAGE| directions: " * describe_space(space, run.inputs, cfg))
    write_direction_groups(space, capacity_variable_names(run.inputs), run.summary_folder)
    pool = random_directions(space, N * (cld(iterations, per_round) + 1), Xoshiro(something(run.settings["Seed"], 0)))
    every = cfg["Evaluation every"]
    trend = NamedTuple[]
    vectors = Vector{Float64}[]
    pass = 0
    last_evaluated = -1
    function evaluate!()
        cuts = coverage_cut_bank(run, Ref(nothing))
        for (set, set_cfg) in evaluation_sets(cfg)
            report = held_out_coverage(run, cuts, budget_spec, set_cfg)
            log_held_out(set, report, "$(length(vectors)) directions solved")
            record_coverage_trend!(trend, run, length(vectors), set, report)
        end
        last_evaluated = length(vectors)
    end
    @info("=== Guided MGA: up to $iterations directions, $(cfg["Directions per round"]) per round, until WC >= $(1 - cfg["Coverage target"])")
    # Several masters are started once and kept for every round: a start took ~20 s at 16 zones
    masters = n_masters > 1 ? start_mga_masters(run, extreme_values, n_masters) : nothing
    try
        while length(vectors) < iterations
            pass += 1
            every > 0 && (last_evaluated < 0 || length(vectors) - last_evaluated >= every) && evaluate!()
            report = run_coverage(run.bank, coverage_cut_bank(run, Ref(nothing)), budget_spec, run.inputs, run.settings;
                                  anchors = anchors, cfg = round_cfg, rng = Xoshiro(something(run.settings["Seed"], 0) + pass),
                                  directions = pool[:, (pass - 1) * N + 1 : pass * N], coverage_workers(run)...)
            done = report.wc >= 1 - cfg["Coverage target"]
            # Picked before logging (cheap), so the round's line can say how many candidates were too similar
            picks = guided_picks(report, min(per_round, iterations - length(vectors)); max_similarity = cfg["Max pick similarity"])
            @info(@sprintf("COVERAGE| round %d, %d directions solved: WC %.4f ± %.4f, largest sampled gap %.3f σ%s", pass, length(vectors), report.wc, report.wc_se, report.max_gap,
                           done ? "" : @sprintf(" | picks: ranks [%s] | %d skipped as too similar (cos > %.2f), %d of those used to fill",
                                                join(picks.rows, ", "), picks.skipped, cfg["Max pick similarity"], picks.filled)))
            record_coverage_trend!(trend, run, length(vectors), "candidates", report)
            if done
                @info("Guided MGA: coverage target reached after $(length(vectors)) directions")
                break
            end
            new = guided_vectors(report.directions, picks.rows)
            first = length(vectors) + 1
            append!(vectors, new)
            if n_masters > 1
                run_mga_on_masters!(run, new, extreme_values, anchor_plans, n_masters; first = first, total = iterations, masters = masters)
            else
                for (j, vector) in enumerate(new)
                    run_mga_vector!(run, first + j - 1, iterations, vector, budget.levels, budget.budgets, budget.constraint_dict, budget.cap_schedule)
                    finish_mga_vector!(run, first + j - 1, iterations)
                end
            end
        end
    finally
        masters === nothing || stop_masters!(masters)
    end
    every > 0 && length(vectors) != last_evaluated && evaluate!()
    return vectors
end

# The MGA vectors of rows `rows` of a coverage report's directions (guided_picks). A row's n_* columns are
# the direction n to maximize; an MGA vector is minimized, so it is −n, rescaled to the length of
# generate_weights' random vectors (1000 per capacity on average) so the solves see the same objective
# scale either way.
function guided_vectors(directions::DataFrame, rows::AbstractVector{<:Integer})
    columns = filter(c -> startswith(c, "n_"), names(directions))
    return [(v = -Vector{Float64}(collect(directions[i, columns])); v .* (1000 * sqrt(length(v)) / norm(v))) for i in rows]
end

# Where run_coverage solves its outer LPs: one per subproblem worker, which already holds the run's
# inputs (they built its subproblems), or on this process when the subproblems are here. The workers are
# idle between MGA rounds and after GridFill, when coverage is measured.
coverage_workers(run::ExplorationRun) =
    on_workers(run.SPs) ? (pids = sort!(collect(keys(run.SPs.owners))), inputs_on_workers = true) : (pids = Int[], inputs_on_workers = false)

# Every cut of the run as a CutBank ($): GridFill's cut store when it ran (shared, not copied; its
# solves' βb were freed), else the pool's cuts and the bank's final solves collected into a new table,
# the same cuts the cut export collects.
function coverage_cut_bank(run::ExplorationRun, cut_store)
    cut_store[] === nothing || return table_cut_bank(cut_store[])
    pool_cuts, _ = pool_optimality_cuts(run.cut_pool, run.MP, run.settings)
    return table_cut_bank(collect_cut_table(pool_cuts, run.bank, zeros(Int, length(run.bank))))
end

# Stage 5. Writes the run's cut archive (src/results/Export_cuts.jl). Runs last, and guarded, so a
# failed export can't affect anything the run has already written.
function export_run_cuts(run::ExplorationRun, gridfill_picks, cut_store)
    @info("=== Cut export")
    try
        log_memory_status("before cut export input (cut pool $(pool_size(run)) cuts, bank $(length(run.bank)) plans, $(length(gridfill_picks)) GridFill picks)")
        # GridFill's cut store already holds every cut (and its solves' block gradients were freed)
        export_input = build_cut_export_input(run.cut_pool, run.MP, run.bank, gridfill_picks, run.inputs, run.settings;
                                              run_id = "$(run.summary_name) | $(run.results_folder)", cut_store = cut_store[])
        export_cut_archive(export_input, run.summary_folder, run.settings["Cut export settings"]; file_stem = "cut_archive_$(run.summary_name)")
        log_memory_status("after cut export")
    catch e
        @error("Cut export failed; the run's other results are unaffected", exception = (e, catch_backtrace()))
    end
end

finish_outcome_file!(run::ExplorationRun) = try
    finish_outcomes!(run.outcomes)
catch e
    @error("Outcome export failed; the run's other results are unaffected", exception = (e, catch_backtrace()))
end

# The full exploration: anchors (stage 1), then with "Capacity exploration" on, the MGA budget
# (2), the MGA vectors with their budget levels and wing caps (3), GridFill (4), board calibration
# blends (4b), the Summary and
# outcome file, the coverage measure (4c) and the cut export (5). Returns the MGA vectors, or nothing without exploration.
# Each *_settings keyword overrides keys of the matching settings.yaml block (see run_settings.jl).
# anchor_weights: the anchors' risk weights, in solve order (ANCHOR_RISK_WEIGHTS; a shorter list for quick
# tests). They must include 0.0 and 1.0, which scale the budget.
# budget_extremes: another run's extreme_values (run_anchors!) to scale the MGA budget by, instead of this run's
# anchors, so both runs explore the same near-optimal set (coverage_gap.jl). The anchors are solved either way.
function run_stochastic_exploration_risk_pareto(SPs::SubproblemSet, inputs::Dict, settings::Dict,
        results_folder::String, summary_folder::String;
        budget_settings::AbstractDict = Dict(), cap_settings::AbstractDict = Dict(),
        mapping_settings::AbstractDict = Dict(), run_settings::AbstractDict = Dict(),
        sampling_settings::AbstractDict = Dict(), cut_settings::AbstractDict = Dict(),
        cut_export_settings::AbstractDict = Dict(), outcome_export_settings::AbstractDict = Dict(),
        coverage_settings::AbstractDict = Dict(), anchor_weights = ANCHOR_RISK_WEIGHTS, budget_extremes::Union{AbstractDict, Nothing} = nothing)

    write_scenario_selection(inputs, summary_folder)
    built_with_time_series = writes_scenario_time_series(settings)   # what the subproblems were built to return
    settings = resolve_all_settings(settings, Dict("Budget settings" => budget_settings, "Cap settings" => cap_settings,
                                                   "Mapping settings" => mapping_settings, "Run settings" => run_settings,
                                                   "Sampling settings" => sampling_settings, "Cut settings" => cut_settings,
                                                   "Cut export settings" => cut_export_settings,
                                                   "Outcome export settings" => outcome_export_settings,
                                                   "Coverage settings" => coverage_settings))
    budget_settings = settings["Budget settings"]
    sampling_settings = settings["Sampling settings"]
    cap_settings = settings["Cap settings"]
    run_settings = settings["Run settings"]
    export_cuts = settings["Cut export settings"]["Export cuts"]
    export_cuts && cut_export_config(settings["Cut export settings"])   # a bad or missing export setting stops the run now, not at the end
    # Workers keep the settings the subproblems were built with, and only return the hourly series when
    # those settings write them (write_subproblem_results). An override here can't reach them.
    writes_scenario_time_series(settings) == built_with_time_series ||
        error("run_settings changes whether the scenario time series are written (\"Write case files\" and \"Write all scenarios flag\"), " *
              "but the subproblems were built without that change. Set it in settings before build_all_subproblems.")

    budget_type = budget_settings["Budget type"]
    tighten_budget = budget_settings["Tighten budget"]
    # Wing caps only apply with a tightening schedule on the Transformed budget (see add_mga_budget!)
    do_cap_wings = cap_settings["Cap wings"] && tighten_budget && budget_type == "Transformed"

    mapping = settings["Mapping settings"]["Mapping"]
    if mapping
        @info("Mapping on")
        settings["Per-scenario Summary columns"] = true   # the outcome file holds final solves only, not the Benders iterates mapping records
    end
    coverage = settings["Coverage settings"]["Coverage measure"]
    sampling_method = sampling_settings["Method"]
    sampling_method in SAMPLING_METHODS || error("Unknown sampling \"Method\" $(sampling_method); use one of $(SAMPLING_METHODS).")
    board_cal = board_calibration_settings(sampling_settings)   # a bad value stops the run now, not after exploration

    summary_name = run_settings["Summary name"]
    iterations = run_settings["MGA vectors"]
    n_masters = master_settings(settings)["MGA masters"]
    settings["Risk aversion flag"] = true

    @info(run_header(settings, inputs))
    all(w -> w in anchor_weights, (0.0, 1.0)) || error("anchor_weights must include 0.0 and 1.0: they scale the MGA budget.")
    @info("RUN| Summary \"$summary_name\" | $(length(anchor_weights)) anchors" *
          (run_settings["Capacity exploration"] ? ", $iterations MGA vectors ($(run_settings["Vector type"]))$(n_masters > 1 ? " on $n_masters masters" : "") | $budget_type budget" *
              (tighten_budget ? ", tightening step $(budget_settings["Tighten step size"])" : "") *
              (do_cap_wings ? ", caps at levels $(cap_settings["Cap levels"]) ($(cap_settings["Number of caps"]) per wing)" : "") : ", no MGA") *
          " | sampling $sampling_method" * (sampling_method == "None" ? "" : " ≤ $(sampling_settings["Samples"])") *
          (board_cal === nothing ? "" : " | board calibration $(board_cal.blends)") *
          " | export cuts $(export_cuts ? "on" : "off")" * (coverage ? " | coverage measure" : "") * (mapping ? " | mapping on" : ""))
    # With several masters, start_mga_masters logs this once they run
    run_settings["Capacity exploration"] && n_masters > 1 || @info(processes_started_line())

    MP = build_planning_model(inputs, settings; risk_aversion_weight = settings["Risk aversion weight"])

    # The bank holds one FinalSolve (capacity, per-scenario op cost and capacity gradients) per
    # final solve, for GridFill and the cut export. The converged subproblem outputs in out["SPs"]
    # already hold these duals, so record_solve! copies them before release_heavy_payload! drops them.
    # Results by plan, scenario and zone (src/results/Write_outcomes.jl) are recorded at every final
    # solve and GridFill sample, next to its Summary row; the writer is nothing with "Export outcomes" off.
    run = ExplorationRun(inputs, settings, MP, SPs, run_settings["Eval SPs"], mapping, results_folder, summary_folder, summary_name,
                         CutPool(settings), FinalSolve[], sampling_method == "GridFill" || export_cuts || coverage, capacity_variable_names(inputs),
                         outcome_writer(inputs, settings, summary_folder, summary_name; run_id = "$(summary_name) | $(results_folder)"),
                         run_settings["Run log"], [], [], [], [], [], time(), 0, 0, 0.0, 0, myid())

    # On this process even with several masters: split over two, the anchors started without each other's cuts
    # and took 355 iterations instead of 181 (16 zones, jobs 20337509 and 20047961).
    extreme_values, anchor_plans = run_anchors!(run, anchor_weights)
    if budget_extremes !== nothing
        @info("MGA budget scaled by another run's anchors, not this run's")
        extreme_values = budget_extremes
    end

    export_cuts && !run_settings["Capacity exploration"] && @warn("Export cuts is on but Capacity exploration is off, so no cut archive will be written.")
    if !run_settings["Capacity exploration"]
        finish_outcome_file!(run)
        log_done(run)
        return nothing
    end

    vector_set = run_settings["Vector set"]
    guided = settings["Coverage settings"]["Guided directions"]
    guided && vector_set !== nothing && error("\"Guided directions\" picks its own directions; it can't be combined with a \"Vector set\".")
    vectors = vector_set !== nothing || guided ? vector_set : generate_weights(iterations, length(capacity_variables(MP)), run_settings["Vector type"], settings)
    n_anchor_solves, t_mga = run.n_solves, time()
    if guided
        vectors = run_guided_mga!(run, extreme_values, anchor_plans, iterations, n_masters)
    elseif n_masters > 1
        run_mga_on_masters!(run, vectors[1:iterations], extreme_values, anchor_plans, n_masters)
    else
        budgets, constraint_dict, levels, cap_schedule = add_mga_budget!(run, extreme_values)
        for iteration in 1:iterations
            run_mga_vector!(run, iteration, iterations, vectors[iteration], levels, budgets, constraint_dict, cap_schedule)
            finish_mga_vector!(run, iteration, iterations)
        end
    end
    @info("=== MGA done: $(run.n_solves - n_anchor_solves) solves of $(length(vectors)) directions in $(round(time() - t_mga; digits = 1)) s on $n_masters master(s)")
    # Off by default; uncomment for a run-level Gaps.csv: write_gaps!(run.gaps, run.run_labels, joinpath(results_folder, "Gaps"))

    gridfill_picks = GridFillPick[]
    cut_store = Ref{Union{CutTable,Nothing}}(nothing)   # GridFill's cut table, for the cut export
    sampling_method == "GridFill" && run_gridfill_stage!(run, gridfill_picks, cut_store)
    run_board_calibration_stage!(run)

    @info("=== Final summary write ($(length(run.run_labels)) runs)")
    log_memory_status("before final summary write ($(length(run.run_labels)) runs)")
    t_final = @elapsed write_summary!(run)
    @info("Final summary write: $(round(t_final; digits=3)) s; total checkpoint time $(round(run.checkpoint_time; digits=3)) s")
    finish_outcome_file!(run)
    run_coverage_stage!(run, extreme_values, cut_store)
    export_cuts && export_run_cuts(run, gridfill_picks, cut_store)
    log_done(run)
    return vectors
end

function run_base_mga(SPs, new_inputs::Dict, settings::Dict, results_path::String, summary_folder::String;
        budget_multiplier::Float64 = 1.1, vector_set::Union{AbstractVector, Nothing} = nothing,
        scenario::Int = -1)
    write_scenario_selection(new_inputs, summary_folder)
    configure_parallel_workers!(settings)
    # These solves aren't in an outcome file, so their per-scenario results go in the Summary
    settings = merge(settings, Dict("Per-scenario Summary columns" => true))

    # Result containers
    outputs = []
    labels = [] 
    results_cap = []
    results_syscost = []
    results_emissions = []
    gaps = []
    budget = 0.0

    # Model Settings
    iterations = settings["Run settings"]["MGA vectors"]
    

    

    run_start = time()
    @info(run_header(settings, new_inputs))
    @info("=== Base MGA: cost-optimal solve on scenario $scenario, then $iterations MGA vectors")
    MP = build_planning_model(new_inputs, settings) #### When loaded with one scenario weighted, this is equivalent to a deterministic model with that scenario selected
    SP_one_scen = build_all_subproblems(new_inputs, settings)
    cut_pool = CutPool(settings)
    output = benders_algorithm(new_inputs, settings, MP, SP_one_scen, "OneScenarioLC"; Eval_SPs = SPs, cut_pool = cut_pool)
    log_solve!(tag, label, out; kwargs...) = @info(solve_line(tag, label, out; pool_size = length(cut_pool.live) + n_archived(cut_pool), kwargs...))
    # Records one converged solve `out`: its SOLVE| line (labelled `tag`, named `solve_name`), its
    # results in results_path/`folder` and its Summary row under `label`, then frees its heavy
    # payload. Returns the solve's system-cost row.
    record_solve!(tag, solve_name, label, out, folder; budgets = nothing) = begin
        log_solve!(tag, solve_name, out; budgets = budgets)
        log_result_memory!(solve_name*" output", out)
        df_cap, df_syscost, df_emissions = write_results_benders(out, new_inputs, settings, joinpath(results_path, folder); budgets = budgets)
        release_heavy_payload!(out)
        push!(results_cap, df_cap)
        push!(results_syscost, df_syscost)
        push!(results_emissions, df_emissions)
        push!(labels, label)
        push!(gaps, out["Gaps"])
        df_syscost
    end
    df_syscost = record_solve!("CostOptimal", "OneScenarioLC", "OneScenarioLC", output, "CostOptimal")
    lc_value = df_syscost[1, :EV_SystemCost]
    if budget_multiplier <= 10
        budget = (lc_value) * (budget_multiplier)
    end
    
    vectors = vector_set !== nothing ? vector_set : generate_weights(iterations, length(capacity_variables(MP)), settings["Run settings"]["Vector type"], settings)
    @info("Using budget of $budget for Base MGA test")
    percent_over_lc = round((budget - lc_value)/lc_value * 100, digits=2)
    @info("This budget is $percent_over_lc% over the cost optimal solution")
    budgets = Dict()
    budgets, _ = add_budget_constraint_bendersMP(MP, budget/settings["Scaling factor cost"], "System_Expected", budgets)

    for iteration in 1:iterations
        set_objective_bendersMP!(MP, "Capacity", new_inputs, settings; set_coeffs = vectors[iteration])
        output_random = mga_benders(new_inputs, settings, MP, SP_one_scen, budgets, "Base_MGA_"*string(iteration); Eval_SPs = SPs, cut_pool = cut_pool, mga_vector = iteration)
        record_solve!("Base MGA $iteration/$iterations", "Base_MGA_$iteration", "Random_$iteration", output_random, "Base_MGA_$iteration"; budgets = budgets)
    end
    # Off by default; uncomment for a run-level Gaps.csv: write_gaps!(gaps, labels, joinpath(results_path, "Gaps"))
    write_exploration_results!(results_cap, results_syscost, results_emissions, summary_folder, labels, string(scenario))
    @info("=== Done in $(fmt_duration(time() - run_start)) ($(iterations + 1) solves)")
end
