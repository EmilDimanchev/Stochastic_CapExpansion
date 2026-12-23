#============================

MGA directions on parallel masters ("MGA masters" > 1 in "Master problem settings")

src/model/master/parallel_masters.jl runs the processes, the turns on the subproblem workers and the
exchange of cuts. This file says what one job is: a whole MGA direction, run with the same code as on one
master (run_mga_vector!). Directions are grouped so that each master gets similar ones (direction_queues).

Every solve is recorded on the main process, which alone has the Summary rows, the outcome file and the
bank: record_solve! and checkpoint_summary! on a master process call record_from_master and
checkpoint_from_master there. Names (Random_<i>_...) and the Summary's order follow the direction's
number, whichever master solved it.

==============================#

# What the main process keeps while the masters run. Their calls are tasks that can interleave wherever
# one waits for a file or a process, so each holds `lock` while it touches the run.
struct MGAStage
    run::ExplorationRun
    directions::Vector{Int}         # the direction of each solve recorded so far
    lock::ReentrantLock
end
const MGA_STAGE = Ref{Union{MGAStage, Nothing}}(nothing)

#---- On a master process -------------------------------------------------------------------

# The run as a master process sees it: its own master problem and cut pool, with solves recorded on process 1
function make_mga_context(MP, pool, SPs, inputs, settings, extreme_values)
    run = ExplorationRun(inputs, settings, MP, SPs, nothing, settings["Mapping settings"]["Mapping"], "", "", "", pool, FinalSolve[], false,
                         String[], nothing, nothing, [], [], [], [], [], time(), 0, 0, 0.0, 0, 1)
    return run, add_mga_budget!(run, extreme_values)
end

function run_mga_job!(context, iteration, iterations, vector)
    run, budget = context
    run_mga_vector!(run, iteration, iterations, vector, budget.levels, budget.budgets, budget.constraint_dict, budget.cap_schedule)
end

#---- On the main process -------------------------------------------------------------------

function record_from_master(direction::Int, tag, label, out, archive_before, pool_after; budgets)
    stage = MGA_STAGE[]
    lock(stage.lock) do
        record_solve!(stage.run, tag, label, out, archive_before; budgets = budgets, pool_after = pool_after)
        push!(stage.directions, direction)
    end
    GC.gc()     # nothing else runs on this process meanwhile, and a solve's full results are large
    return nothing
end

checkpoint_from_master(run_name) = (stage = MGA_STAGE[]; lock(() -> checkpoint_summary!(stage.run, run_name), stage.lock); nothing)

# Puts the solves recorded after the first n_before in direction order (solves of one direction stay in the
# order they were made), so results don't depend on which master finished first
function sort_mga_records!(run::ExplorationRun, n_before::Int, directions::Vector{Int})
    order = [1:n_before; n_before .+ sortperm(directions; alg = MergeSort)]
    for rows in (run.results_cap, run.results_syscost, run.results_emissions, run.run_labels, run.gaps)
        permute!(rows, order)
    end
    run.use_bank && permute!(run.bank, order)
    return nothing
end

# n_masters master processes for MGA directions, each with its own copy of the run's cut pool and the MGA
# budget built once. They run until stop_masters! (guided MGA keeps them for every round).
function start_mga_masters(run::ExplorationRun, extreme_values, n_masters::Int)
    run.Eval_SPs === nothing || error("\"MGA masters\" > 1 doesn't support \"Eval SPs\".")
    # A "Run log" vector would be copied to the masters; its entries are added on this process
    settings = merge_settings_profile(run.settings, Dict("Run settings" => Dict("Run log" => nothing)))
    masters = start_masters(n_masters, run.cut_pool, run.MP, run.SPs, run.inputs, settings;
                            make_context = make_mga_context, context_args = (extreme_values,),
                            files = joinpath.(@__DIR__, ["budget_schedules.jl", "risk_pareto.jl", "parallel_mga.jl"]))
    @info(processes_started_line())
    return masters
end

# Stage 3 on n_masters master processes: solves every direction in `vectors`, as the one-master loop does.
# anchor_plans: capacities of the anchor solves, one column each, for grouping the directions. The
# directions are numbered first, first + 1, ... of `total` (guided MGA calls this once per round).
# `masters`: running masters from start_mga_masters (kept afterwards), else new ones are started and stopped.
function run_mga_on_masters!(run::ExplorationRun, vectors, extreme_values, anchor_plans::Matrix{Float64}, n_masters::Int;
                             first::Int = 1, total::Int = first + length(vectors) - 1, masters::Union{MasterSet, Nothing} = nothing)
    if masters === nothing
        masters = start_mga_masters(run, extreme_values, n_masters)
        try
            return run_mga_on_masters!(run, vectors, extreme_values, anchor_plans, n_masters; first = first, total = total, masters = masters)
        finally
            stop_masters!(masters)
        end
    end
    length(masters.pids) == n_masters || error("run_mga_on_masters!: $n_masters masters asked for, $(length(masters.pids)) running.")
    iterations, n_before = length(vectors), length(run.run_labels)
    spread = anchor_spread(anchor_plans)
    queues = direction_queues(vectors, spread, n_masters)
    number(i) = first + i - 1     # the direction number of vectors[i]
    @info("=== MGA: $iterations directions on $n_masters masters, " * join(("M$m: $(join(number.(q), " "))" for (m, q) in enumerate(queues)), "; "))

    MGA_STAGE[] = stage = MGAStage(run, Int[], ReentrantLock())
    try
        run_jobs_on_masters!(run_mga_job!, [(number(i), total, vectors[i]) for i in 1:iterations], queues, masters, run.cut_pool, run.MP;
                             on_finished = i -> lock(() -> finish_mga_vector!(run, number(i), total), stage.lock))
    finally
        MGA_STAGE[] = nothing
    end
    sort_mga_records!(run, n_before, stage.directions)
    return nothing
end
