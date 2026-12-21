#============================

Anchors and MGA directions on parallel masters ("MGA masters" > 1 in "Master problem settings")

src/model/master/parallel_masters.jl runs the processes, the turns on the subproblem workers and the
exchange of cuts. This file says what a job is, run with the same code as on one master: an anchor
(solve_anchor!) or a whole MGA direction (run_mga_vector!). The masters are started once
(start_mga_masters), solve the anchors in chains of neighbouring risk weights (anchor_queues), get the MGA
budget and the main pool's cuts (prepare_mga_masters!), then solve the directions, grouped so that each
master gets similar ones (direction_queues); guided MGA runs a batch of directions per round on them.

Every solve is recorded on the main process, which alone has the Summary rows, the outcome file and the
bank: record_solve! and checkpoint_summary! on a master process call record_from_master and
checkpoint_from_master there. Names (Random_<i>_..., Risk_Weight_<w>) and the Summary's order follow the
direction's number or the anchor's place in the weights, whichever master solved it.

==============================#

# What the main process keeps while the masters run. Their calls are tasks that can interleave wherever
# one waits for a file or a process, so each holds `lock` while it touches the run.
struct MGAStage
    run::ExplorationRun
    directions::Vector{Int}         # the direction (or anchor) of each solve recorded so far
    lock::ReentrantLock
    anchors::Dict{Int, Any}         # anchor position => solve_anchor!'s result
end
MGAStage(run::ExplorationRun) = MGAStage(run, Int[], ReentrantLock(), Dict{Int, Any}())
const MGA_STAGE = Ref{Union{MGAStage, Nothing}}(nothing)

#---- On a master process -------------------------------------------------------------------

# What a master keeps between jobs: the run as it sees it (its own master problem and cut pool, with solves
# recorded on process 1), and the MGA budget once prepare_mga_masters! added it
mutable struct MGAContext
    run::ExplorationRun
    budget::Union{NamedTuple, Nothing}      # add_mga_budget!'s
end

function make_mga_context(MP, pool, SPs, inputs, settings)
    run = ExplorationRun(inputs, settings, MP, SPs, nothing, settings["Mapping settings"]["Mapping"], "", "", "", pool, FinalSolve[], false,
                         String[], nothing, nothing, [], [], [], [], [], time(), 0, 0, 0.0, 0, 1)
    return MGAContext(run, nothing)
end

set_mga_budget!(context::MGAContext, extreme_values) = (context.budget = add_mga_budget!(context.run, extreme_values); nothing)

function run_anchor_job!(context::MGAContext, i, n, risk)
    context.budget === nothing || error("Anchors are solved before the MGA budget is added.")
    result = solve_anchor!(context.run, i, n, risk)
    remotecall_fetch(anchor_from_master, context.run.recorder, i, result)
end

function run_mga_job!(context::MGAContext, iteration, iterations, vector)
    run, budget = context.run, context.budget
    budget === nothing && error("MGA directions need the budget: call prepare_mga_masters! first.")
    run_mga_vector!(run, iteration, iterations, vector, budget.levels, budget.budgets, budget.constraint_dict, budget.cap_schedule)
end

#---- On the main process -------------------------------------------------------------------

function record_from_master(direction::Int, tag, label, out, archive_before, pool_after; kwargs...)
    stage = MGA_STAGE[]
    lock(stage.lock) do
        record_solve!(stage.run, tag, label, out, archive_before; pool_after = pool_after, kwargs...)
        push!(stage.directions, direction)
    end
    GC.gc()     # nothing else runs on this process meanwhile, and a solve's full results are large
    return nothing
end

anchor_from_master(i::Int, result) = (stage = MGA_STAGE[]; lock(() -> (stage.anchors[i] = result), stage.lock); nothing)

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

# n_masters master processes for the anchors and MGA directions, each with its own copy of the run's cut
# pool. They run until stop_masters!.
function start_mga_masters(run::ExplorationRun, n_masters::Int)
    run.Eval_SPs === nothing || error("\"MGA masters\" > 1 doesn't support \"Eval SPs\".")
    # A "Run log" vector would be copied to the masters; its entries are added on this process
    settings = merge_settings_profile(run.settings, Dict("Run settings" => Dict("Run log" => nothing)))
    return start_masters(n_masters, run.cut_pool, run.MP, run.SPs, run.inputs, settings;
                         make_context = make_mga_context,
                         files = joinpath.(@__DIR__, ["budget_schedules.jl", "risk_pareto.jl", "parallel_mga.jl"]))
end

# Stage 1 on the masters: the anchors in chains of neighbouring risk weights, one per master, each from its
# middle outwards (anchor_queues), with cuts exchanged after every solve. Returns what run_anchors! does.
# The objectives match run_anchors!'s, but the extreme anchors' free values (SysEV at w=0, CVaR at w=1) depend on
# the solve order and set the Transformed budget's weights: in a 2-zone run the budget moved 0.4% (26.857 vs 26.974).
function run_anchors_on_masters!(run::ExplorationRun, weights, masters::MasterSet)
    n, n_before = length(masters.pids), length(run.run_labels)
    queues = anchor_queues(weights, n)
    @info("=== Anchors: $(length(weights)) risk weights on $n masters, " * join(("M$m: $(join(weights[q], " "))" for (m, q) in enumerate(queues)), "; "))
    MGA_STAGE[] = stage = MGAStage(run)
    try
        run_jobs_on_masters!(run_anchor_job!, [(i, length(weights), w) for (i, w) in enumerate(weights)], queues, masters, run.cut_pool, run.MP;
                             on_finished = i -> log_memory_status("after Risk_Weight_$(weights[i]) (cut pool $(pool_size(run)) cuts, bank $(length(run.bank)) plans)"))
    finally
        MGA_STAGE[] = nothing
    end
    sort_mga_records!(run, n_before, stage.directions)
    # This process's master as the anchors on one master leave it, for the stages after MGA
    set_objective_bendersMP!(run.MP, "System_Weighted_CVaR", run.inputs, run.settings; obj_weight = last(weights))
    return anchor_results(weights, [stage.anchors[i] for i in eachindex(weights)])
end

# Readies the masters for the MGA directions once the anchors are known: the MGA budget on each, and the main
# pool's cuts each doesn't have yet (so far it only got those that bound for the other masters)
function prepare_mga_masters!(run::ExplorationRun, masters::MasterSet, extreme_values)
    update_masters!(set_mga_budget!, masters, extreme_values)
    share_pool!(masters, run.cut_pool, run.MP)
    return nothing
end

# Stage 3 on n_masters master processes: solves every direction in `vectors`, as the one-master loop does.
# anchor_plans: capacities of the anchor solves, one column each, for grouping the directions. The
# directions are numbered first, first + 1, ... of `total` (guided MGA calls this once per round).
# `masters`: running masters (prepare_mga_masters!), kept afterwards; else new ones are started for these
# directions and stopped.
function run_mga_on_masters!(run::ExplorationRun, vectors, extreme_values, anchor_plans::Matrix{Float64}, n_masters::Int;
                             first::Int = 1, total::Int = first + length(vectors) - 1, masters::Union{MasterSet, Nothing} = nothing)
    if masters === nothing
        masters = start_mga_masters(run, n_masters)
        try
            prepare_mga_masters!(run, masters, extreme_values)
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

    MGA_STAGE[] = stage = MGAStage(run)
    try
        run_jobs_on_masters!(run_mga_job!, [(number(i), total, vectors[i]) for i in 1:iterations], queues, masters, run.cut_pool, run.MP;
                             on_finished = i -> lock(() -> finish_mga_vector!(run, number(i), total), stage.lock))
    finally
        MGA_STAGE[] = nothing
    end
    sort_mga_records!(run, n_before, stage.directions)
    return nothing
end
