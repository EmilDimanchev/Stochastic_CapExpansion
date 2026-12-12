import HDF5
using LinearAlgebra, Printf, Random, Serialization, SparseArrays, Statistics

#==========================================================================================

Pruned Benders cut archive for the Grid Options Explorer

The dashboard builds blends x̄ = Σ w_i x_i of solved plans and needs lower bounds on each
scenario's operating cost at those blends. Each scenario is split into B time blocks
("Subproblems per scenario"), every cut belongs to one block, and a scenario's cost is the sum of
its blocks':
    LB_s(x̄) = Σ_b max_k (α_k + β_k·x̄),  over the cuts k of block b of scenario s.
With B = 1 (meta/n_blocks) that is the plain max over the scenario's cuts.
This file distills the cuts into the ones that matter for such blends and writes them to one HDF5
file. "Distillation" picks how:
  "cuts"    keep a subset of the cuts, pruned until a gap tolerance holds (step 3a).
  "planes"  one plane per (scenario, plan): the sum over blocks of each block's best cut at the plan
            (step 3b). Much smaller with many blocks, and no repair rounds, but the loss between
            plans is only measured, not held to a tolerance. Use it when nearly every cut is some
            plan's best one, as at 16 zones, where "cuts" kept 3.95M of 4.54M (3.5 GB).

Flow (export_cut_archive):
  1. collect   pool cuts + final-solve cuts, unscaled and grouped by subproblem (scenario × block)
  2. save      optionally ("Save raw copy"), a temporary raw copy, so a failed export can be rerun
               without the model. It holds every cut, so it is large at scale (about 14 GB at 16 zones).
  3a. prune    ("cuts") one subproblem at a time, on the workers when there are any (map_cut_groups):
                 dedupe -> keep cuts active at probe blends -> check held-out blends -> repair.
               The repair rounds dominate: each evaluates every cut of the subproblem at a fresh
               held-out set ("Held-out blends" points), up to "Max repair rounds" times.
  3b. planes   ("planes") distill_planes, on main: one pass over the cuts at the plans
  4. write     the HDF5 file ("cuts": shrinking the probe set if it is over budget)
  5. validate  reproduce the logged GridFill bounds (pruning per subproblem on the workers),
               check validity and tightness at the plans

Units: α in $, β in $/MW, x in MW. θ_s is the annual, undiscounted operating cost of scenario
s (variable generation + non-served energy + capacity-reserve slack; no investment).

File layout, as h5py shows it (K cuts, n first-stage variables, N plans). Julia stores arrays
column-major, so a Julia n×K matrix reads as K×n in h5py.
  cuts/scenario    K, int16, 1-based, index into meta/scenario_label and meta/scenario_probability
  cuts/block       K, int16, 1-based, time block of the scenario (1 to meta/n_blocks)
  cuts/alpha       K, float64
  cuts/beta        K×n, float32 or float64 (or cuts/beta_csr/{indptr,indices,data}, 0-based,
                   when sparse; meta/beta_format says which)
  cuts/iteration   K, int16, Benders iteration that generated the cut (0 for a final solve)
  cuts/source      K, int16, 1-based, index into meta/sources: the solve that generated the cut
  cuts/batch       K, int16, GridFill batch that generated the cut (0 for anything before GridFill)
With "planes" (meta/distillation), the planes are stored as the cuts of a file with one block, so
the same reader works. Their source and batch are those of the plan they're exact at, and these are added:
  vars/folded      n, int8, 1 for a capacity with the same value in every plan: its β·x is in
                   alpha and its slope is 0, so the planes hold only for blends of the plans
  summary_planes/{ev,cvar}/{alpha,beta}   one plane per plan for the EV or CVaR of operating cost:
                   floor(x) = max over plans of alpha + beta·x. Slightly looser than the EV or CVaR
                   of the scenario floors.
  meta/plane_loss, meta/calibration       see plane_loss and calibrate_planes
  vars/{name,resource,zone,units}   n strings, column order of beta and x
  plans/id         N strings, the Index column of the Summary CSV
  plans/x          N×n, float32 or float64
  meta/...         run id, probabilities, CVaR α, units, pruning settings, counts, gap statistics

==========================================================================================#

const CUT_EXPORT_CHUNK_PROBES = 64    # points evaluated at once; keeps the reused K × chunk buffer in cache

#---- 1. Collect ----------------------------------------------------------------------------

# The cuts live in a CutTable (gridfill_bounds.jl): the run's one cut store, which GridFill builds
# and hands over, or collect_cut_table builds here when GridFill didn't run.

# Everything the export needs from the run. Only plain data, so it can be saved with Serialization
# and pruned again without the model. `cuts` is the run's own cut store, not a copy.
struct CutExportInput
    run_id::String
    cuts::CutTable
    sources::Vector{String}          # cuts.sources (the same vector)
    skipped_rows::Int                # pool optimality rows with no alpha term (non-optimal subproblem)
    plan_ids::Vector{String}
    plan_x::Matrix{Float64}          # n × N
    plan_θ::Matrix{Float64}          # S × N, from subproblems solved at plan_x
    plan_ok::Vector{Bool}            # false if any of the plan's subproblems failed
    plan_batch::Vector{Int}          # GridFill batch of the plan (0 for anything before GridFill)
    var_name::Vector{String}
    var_resource::Vector{String}
    var_zone::Vector{String}
    var_units::Vector{String}
    p::Vector{Float64}               # S scenario probabilities
    scenario_label::Vector{String}   # D_<s>_F_<f>_W_<k>, as in the Summary's OperatingCost_ columns
    cvar_alpha::Float64
    seed::Int
    scaling_factor_cost::Float64
    picks::Vector{GridFillPick}      # empty if GridFill didn't run
end

# Input from toy or real parts; the inputs/settings wrapper is below.
function build_cut_export_input(pool_cuts, skipped_rows::Int, bank::AbstractVector, picks::AbstractVector; kwargs...)
    isempty(bank) && error("Cut export: no final solves were recorded.")
    return build_cut_export_input(collect_cut_table(pool_cuts, bank, plan_batches(bank, picks)), skipped_rows, bank, picks; kwargs...)
end

# GridFill batch of each plan in the bank (0 for anything before GridFill)
plan_batches(bank::AbstractVector, picks::AbstractVector) = (batch_of = Dict(pk.name => pk.batch for pk in picks); [get(batch_of, fs.name, 0) for fs in bank])

# From a cut table that already holds every cut (GridFill's store): nothing is collected again.
function build_cut_export_input(table::CutTable, skipped_rows::Int, bank::AbstractVector, picks::AbstractVector;
                                run_id::String, var_name, var_resource, var_zone, var_units, scenario_label,
                                cvar_alpha::Real, seed::Integer, scaling_factor_cost::Real)
    isempty(bank) && error("Cut export: no final solves were recorded.")
    plan_batch = plan_batches(bank, picks)
    return CutExportInput(run_id, table, table.sources, skipped_rows,
                          [fs.name for fs in bank], reduce(hcat, [fs.x for fs in bank]), reduce(hcat, [fs.θ for fs in bank]),
                          [fs.ok for fs in bank], plan_batch, var_name, var_resource, var_zone, var_units,
                          bank[1].p, scenario_label, Float64(cvar_alpha), Int(seed), Float64(scaling_factor_cost), collect(picks))
end

# Resource, zone and units of each first-stage variable, in the [x; x_line] order of capacity_variable_names.
function capacity_variable_metadata(inputs::Dict)
    names = capacity_variable_names(inputs)
    R = length(inputs["Resources"])
    zone_map, line_map = inputs["Resource zone map"], Matrix(inputs["Zone map"])
    resource = [replace(inputs["Resources"][r], r"-z\d+$" => "") for r in 1:R]
    zone = ["z$(findfirst(!=(0), zone_map[r, :]))" for r in 1:R]
    line_zone = [join(["z$z" for z in findall(!=(0), line_map[l, :])], "-") for l in 1:inputs["Number of lines"]]
    return (name = names, resource = vcat(resource, fill("Line", length(line_zone))),
            zone = vcat(zone, line_zone), units = fill("MW", length(names)))
end

# cut_store: GridFill's CutTable (run_gridfill_sampling!'s `cut_store`), which already holds every pool
# and final-solve cut; its solves' βb were freed, so the cuts can't be collected from the bank again.
# Without it (GridFill didn't run) the cuts are collected from the pool and the bank.
function build_cut_export_input(cut_pool, MP, bank::AbstractVector, picks::AbstractVector, inputs::Dict, settings::Dict;
                                run_id::String, cut_store::Union{CutTable,Nothing} = nothing)
    pool_cuts, skipped = cut_store === nothing ? pool_optimality_cuts(cut_pool, MP, settings) : (nothing, pool_optimality_cuts(cut_pool, MP, settings; slopes = false)[2])
    meta = capacity_variable_metadata(inputs)
    S, F, K = length(inputs["Demand scenario probabilities"]), length(inputs["Gas price scenario probabilities"]), length(inputs["Weather scenario probabilities"])
    labels = vec(["D_$(s)_F_$(f)_W_$(k)" for s in 1:S, f in 1:F, k in 1:K])   # column-major, same as θ
    return build_cut_export_input(something(cut_store, pool_cuts), skipped, bank, picks; run_id = run_id, var_name = meta.name, var_resource = meta.resource,
                                  var_zone = meta.zone, var_units = meta.units, scenario_label = labels,
                                  cvar_alpha = settings["Value-at-Risk percent"], seed = settings["Seed"],
                                  scaling_factor_cost = settings["Scaling factor cost"])
end

#---- Settings ------------------------------------------------------------------------------

# Hard-indexes every key so a missing setting fails loudly, like CutPool. Keeps numbers only.
function cut_export_config(settings::AbstractDict)
    return (three_parent = Int(settings["3-parent blends"]), two_parent = Int(settings["2-parent blends"]),
            sparse = Int(settings["Sparse blends"]), max_sparse_parents = Int(settings["Max sparse parents"]),
            held_out = Int(settings["Held-out blends"]), max_repair_rounds = Int(settings["Max repair rounds"]),
            clean_rounds = Int(settings["Clean rounds required"]),
            gap_tol = Float64(settings["Gap tolerance"]), near_active_tol = Float64(settings["Near-active tolerance"]),
            duplicate_tol = Float64(settings["Duplicate tolerance"]), float32_tol = Float64(settings["Float32 tolerance"]),
            validity_tol = Float64(settings["Validity tolerance"]), sparse_density = Float64(settings["Sparse density threshold"]),
            target_mb = Float64(settings["Target MB"]), hard_cap_mb = Float64(settings["Hard cap MB"]),
            save_raw = Bool(settings["Save raw copy"]), distillation = cut_distillation(settings["Distillation"]))
end

const CUT_DISTILLATIONS = ("cuts", "planes")

# The "Distillation" setting as a String, or an error naming the valid ones
cut_distillation(method) = method in CUT_DISTILLATIONS ? String(method) :
    error("Cut export settings: Distillation is \"$method\"; it must be one of $(join(CUT_DISTILLATIONS, ", ")).")

#---- 3a. Prune ------------------------------------------------------------------------------

# Relative difference, safe near zero
rel_diff(a, b) = abs(a - b) / max(abs(b), 1.0)

# Random blends of `n_parents` columns of X (n × N), with Dirichlet(1,...,1) weights: normalized
# exponential draws, the same construction as random_parent_blends. Returns n × m.
function random_blends(X::AbstractMatrix, m::Int, n_parents::Int, rng::AbstractRNG)
    out = zeros(size(X, 1), m)
    for j in 1:m
        weights = randexp(rng, n_parents)
        weights ./= sum(weights)
        for (w, parent) in zip(weights, rand(rng, 1:size(X, 2), n_parents))
            out[:, j] .+= w .* view(X, :, parent)
        end
    end
    return out
end

# Sparse blends: a different number of parents, from 2 up to max_parents, for each point.
function random_sparse_blends(X::AbstractMatrix, m::Int, max_parents::Int, rng::AbstractRNG)
    m == 0 && return zeros(size(X, 1), 0)
    return reduce(hcat, [random_blends(X, 1, rand(rng, 2:max(2, max_parents)), rng) for _ in 1:m])
end

# Probe set: every solved plan plus random blends of them. density scales the blend counts.
function build_probe_blends(X::AbstractMatrix, cfg, density::Real, rng::AbstractRNG)
    count(c) = round(Int, c * density)
    return hcat(X, random_blends(X, count(cfg.three_parent), 3, rng), random_blends(X, count(cfg.two_parent), 2, rng),
                random_sparse_blends(X, count(cfg.sparse), cfg.max_sparse_parents, rng))
end

# Blends the coverage check uses: a mix of the same kinds, in the same proportions as the probes.
function build_held_out_blends(X::AbstractMatrix, cfg, rng::AbstractRNG)
    total = cfg.three_parent + cfg.two_parent + cfg.sparse
    share(c) = total == 0 ? 0 : round(Int, cfg.held_out * c / total)
    return hcat(random_blends(X, share(cfg.three_parent), 3, rng), random_blends(X, share(cfg.two_parent), 2, rng),
                random_sparse_blends(X, share(cfg.sparse), cfg.max_sparse_parents, rng))
end

# Calls visit(j, v) for every column j of X, where v[k] = β_k·x_j for cut k (add alpha[k] for the cut's
# value). v is a view into a K × chunk buffer that is reused, so it is only valid during the call.
# The buffer stays cache-sized, and nothing is allocated per chunk: this loop is where the export
# spends its time (K cuts × every probe and held-out point, per subproblem).
function foreach_cut_slopes(visit, beta::AbstractMatrix, X::AbstractMatrix)
    K, m = size(beta, 2), size(X, 2)
    buffer = Matrix{Float64}(undef, K, min(m, CUT_EXPORT_CHUNK_PROBES))
    for cols in Iterators.partition(1:m, CUT_EXPORT_CHUNK_PROBES)
        B = view(buffer, :, 1:length(cols))
        mul!(B, beta', view(X, :, cols))
        for (i, j) in enumerate(cols)
            visit(j, view(B, :, i))
        end
    end
end

# Largest cut value α_k + β_k·v_k over the cuts, and the first cut attaining it (argmax's tie-break)
@inline function first_max_cut(alpha::AbstractVector, v::AbstractVector)
    best_value, best_cut = alpha[1] + v[1], 1
    @inbounds for k in 2:length(alpha)
        value = alpha[k] + v[k]
        if value > best_value
            best_value, best_cut = value, k
        end
    end
    return best_value, best_cut
end

# Largest cut value at each column of X, and the cut attaining it (the first one, on ties).
# −Inf and 0 when there are no cuts.
function best_cut_at(alpha::AbstractVector, beta::AbstractMatrix, X::AbstractMatrix)
    values, cuts = fill(-Inf, size(X, 2)), zeros(Int, size(X, 2))
    isempty(alpha) && return values, cuts
    foreach_cut_slopes(beta, X) do j, v
        values[j], cuts[j] = first_max_cut(alpha, v)
    end
    return values, cuts
end

# Which cuts are within near_tol (relative) of the largest cut at some column of X. near_tol = 0
# keeps only the maximizers, one per column.
function active_cut_mask(alpha::AbstractVector, beta::AbstractMatrix, X::AbstractMatrix, near_tol::Real)
    active = falses(length(alpha))
    isempty(alpha) && return active
    foreach_cut_slopes(beta, X) do j, v
        top, best = first_max_cut(alpha, v)
        active[best] = true
        if near_tol > 0
            threshold = top - near_tol * max(abs(top), 1.0)
            @inbounds for k in eachindex(alpha)
                alpha[k] + v[k] >= threshold && (active[k] = true)
            end
        end
    end
    return active
end

# Indices of the cuts that survive deduplication, sorted.
#   - Identical slopes: only the largest intercept can ever be the max.
#   - Near-duplicates: normalize (α, β·xscale) to unit length, so that both parts are in $ at a
#     typical capacity, round to `tol`, and keep the largest intercept of each group.
# Dropping a near-duplicate can lower the max a little; the coverage check measures that because
# it always compares against the full archive.
function dedupe_cuts(alpha::AbstractVector, beta::AbstractMatrix, xscale::AbstractVector, tol::Real)
    best_of_group = Dict{Any, Int}()
    function keep_best!(key, k)
        current = get(best_of_group, key, 0)
        (current == 0 || alpha[k] > alpha[current]) && (best_of_group[key] = k)
    end
    for k in eachindex(alpha)
        keep_best!(beta[:, k], k)
    end
    survivors = collect(values(best_of_group))
    empty!(best_of_group)
    for k in survivors
        c = vcat(alpha[k], beta[:, k] .* xscale)
        keep_best!(round.(Int, c ./ max(norm(c), eps()) ./ tol), k)
    end
    return sort!(collect(values(best_of_group)))
end

# Prune one subproblem's cuts; returns the kept cut indices (sorted) and the repair rounds used.
# held_out_sets: any iterable of point sets (HeldOutBlends draws them one at a time).
# Repair stops after `clean_rounds` held-out sets in a row expose no gap. One clean set isn't enough
# evidence: gaps can sit in small regions of the blend space that a single sample easily misses.
function prune_scenario(alpha::AbstractVector, beta::AbstractMatrix, probes::AbstractMatrix, held_out_sets,
                        xscale::AbstractVector, near_tol::Real, gap_tol::Real, duplicate_tol::Real, clean_rounds::Int)
    kept = falses(length(alpha))

    # Near-active cuts at the probes, chosen among the deduplicated cuts
    unique_cuts = dedupe_cuts(alpha, beta, xscale, duplicate_tol)
    kept[unique_cuts[active_cut_mask(alpha[unique_cuts], beta[:, unique_cuts], probes, near_tol)]] .= true

    # Coverage check and repair: add the true maximizer wherever a fresh blend exposes a gap
    rounds, clean_in_a_row = 0, 0
    for held_out in held_out_sets
        rounds += 1
        full_values, full_cuts = best_cut_at(alpha, beta, held_out)
        pruned_values, _ = best_cut_at(alpha[kept], beta[:, kept], held_out)
        exposed = rel_diff.(pruned_values, full_values) .> gap_tol
        kept[full_cuts[exposed]] .= true
        clean_in_a_row = any(exposed) ? 0 : clean_in_a_row + 1
        clean_in_a_row >= clean_rounds && break
    end
    return findall(kept), rounds
end

# Prune one subproblem group and measure its final gaps on `test_blends`, which no repair round has
# seen. Returns (kept cut indices, repair rounds used, relative gap at each test blend).
function prune_group(alpha::AbstractVector, beta::AbstractMatrix, probes::AbstractMatrix, held_out_sets,
                     test_blends::AbstractMatrix, xscale::AbstractVector, near_tol::Real, gap_tol::Real, duplicate_tol::Real, clean_rounds::Int)
    isempty(alpha) && return (kept = Int[], rounds = 0, gaps = Float64[])
    kept, rounds = prune_scenario(alpha, beta, probes, held_out_sets, xscale, near_tol, gap_tol, duplicate_tol, clean_rounds)
    full_values, _ = best_cut_at(alpha, beta, test_blends)
    pruned_values, _ = best_cut_at(alpha[kept], beta[:, kept], test_blends)
    return (kept = kept, rounds = rounds, gaps = rel_diff.(pruned_values, full_values))
end

# Kept cuts per group, and the coverage statistics over every group's test gaps (in group order)
function summarize_pruning(results::AbstractVector, gap_tol::Real)
    gaps = reduce(vcat, [r.gaps for r in results]; init = Float64[])
    rounds = [r.rounds for r in results]
    return [r.kept for r in results],
           (max_gap = maximum(gaps; init = 0.0), mean_gap = isempty(gaps) ? 0.0 : mean(gaps),
            q99_gap = isempty(gaps) ? 0.0 : quantile(gaps, 0.99), share_over_tol = isempty(gaps) ? 0.0 : mean(gaps .> gap_tol),
            max_rounds_used = maximum(rounds; init = 0), mean_rounds_used = isempty(rounds) ? 0.0 : mean(rounds), n_points = length(gaps))
end

# Prune every subproblem group with the given blend sets, one group at a time on this process.
# Each block's max is held to the gap tolerance, so a scenario's sum over blocks is too.
function prune_cut_table(table::CutTable, probes::AbstractMatrix, held_out_sets, test_blends::AbstractMatrix,
                         xscale::AbstractVector, near_tol::Real, gap_tol::Real, duplicate_tol::Real, clean_rounds::Int)
    results = [prune_group(table.alpha[g], table.beta[g], probes, held_out_sets, test_blends, xscale, near_tol, gap_tol, duplicate_tol, clean_rounds)
               for g in eachindex(table.alpha)]
    return summarize_pruning(results, gap_tol)
end

# The held-out sets of the coverage check, drawn one at a time from one stream (Xoshiro(seed + 1)):
# iterating gives set 1, 2, ... up to "Max repair rounds", the same arrays a pre-built list held. Each
# iteration starts the stream afresh, so every group sees the same sets, but only the current one
# exists. Pre-building them all was 41 × 20,000 × 373 Float64 ≈ 2.4 GB per worker at 16 zones, ×64
# workers at once: likely what OOM-killed the first 16-zone export.
struct HeldOutBlends
    X::Matrix{Float64}
    cfg::NamedTuple
    seed::Int
end

Base.length(h::HeldOutBlends) = h.cfg.max_repair_rounds
Base.eltype(::Type{HeldOutBlends}) = Matrix{Float64}
function Base.iterate(h::HeldOutBlends, state = (Xoshiro(h.seed + 1), 0))
    rng, drawn = state
    drawn >= length(h) && return nothing
    return build_held_out_blends(h.X, h.cfg, rng), (rng, drawn + 1)
end

# The test blends: the next draw from the held-out stream after every held-out set
function held_out_test_blends(X::AbstractMatrix, cfg, seed::Integer)
    rng = Xoshiro(seed + 1)
    for _ in 1:cfg.max_repair_rounds
        build_held_out_blends(X, cfg, rng)    # drawn and dropped, to reach the same position in the stream
    end
    return build_held_out_blends(X, cfg, rng)
end

# Every blend set the pruning uses, rebuilt from the plans and the seed alone, so a worker can make
# its own copy instead of receiving it. The held-out and test sets don't depend on the budget step,
# so steps stay comparable; the probes shrink with step.density.
function export_blend_sets(X::AbstractMatrix, cfg, density::Real, seed::Integer)
    return (probes = build_probe_blends(X, cfg, density, Xoshiro(seed)), held_out_sets = HeldOutBlends(Matrix{Float64}(X), cfg, seed),
            test_blends = held_out_test_blends(X, cfg, seed))
end

# Pruning context for one budget step: built once per process (main, or each worker)
prune_context(X, cfg, step, seed, xscale) = (sets = export_blend_sets(X, cfg, step.density, seed), cfg = cfg, step = step, xscale = xscale)

# Prunes group g's cuts (intercepts alpha, gradients beta) against the context's blend sets
prune_group_task(ctx, g, (alpha, beta)) = prune_group(alpha, beta, ctx.sets.probes, ctx.sets.held_out_sets, ctx.sets.test_blends, ctx.xscale,
                                                      ctx.step.near_active_tol, ctx.step.gap_tol, ctx.cfg.duplicate_tol, ctx.cfg.clean_rounds)

# Prune every group for one budget step, on the workers when there are any. Identical results
# either way: each group runs the same code on the same (rebuilt) blend sets.
function prune_all_groups(table::CutTable, X::AbstractMatrix, cfg, step, seed::Integer,
        xscale::AbstractVector;
        parallel::Bool = cut_export_parallel_default())
    results = map_cut_groups(prune_context, (X, cfg, step, seed, xscale), prune_group_task, length(table.alpha),
                             g -> (table.alpha[g], table.beta[g]); parallel = parallel)
    return summarize_pruning(results, step.gap_tol)
end

#---- Per-group work on the workers -----------------------------------------------------------
# Subproblem groups are independent, so the expensive loops (pruning, the validation replay) run
# one group per remote call. Each worker builds a shared context once from small arguments (the
# plans, settings, seeds) and receives only its groups' cuts. The context is cleared afterwards,
# as in run_candidate_stage, so nothing stays on the workers.
const CUT_EXPORT_WORKER_CTX = Ref{Any}(nothing)

# Run the export's per-group work on the workers whenever there are any
cut_export_parallel_default() = nworkers() > 0 && workers() != [myid()]

# Worker side of map_cut_groups: build and store the context, clear it, and run one group on it
_set_cut_export_ctx!(build, args) = (CUT_EXPORT_WORKER_CTX[] = build(args...); nothing)
_clear_cut_export_ctx!() = (CUT_EXPORT_WORKER_CTX[] = nothing; nothing)
_cut_export_group_on_worker(work, g, data) = work(CUT_EXPORT_WORKER_CTX[], g, data)

# [work(ctx, g, payload(g)) for g in 1:n_groups], with ctx = build(args...) made once per process.
# In parallel, groups are handed out one at a time to whichever worker is free: repair rounds make
# some groups far slower than others, so a static split would wait on the unluckiest worker.
function map_cut_groups(build, args::Tuple, work, n_groups::Int, payload; parallel::Bool = cut_export_parallel_default())
    if !parallel
        ctx = build(args...)
        return [work(ctx, g, payload(g)) for g in 1:n_groups]
    end
    pids = workers()
    results = Vector{Any}(undef, n_groups)
    next_group = Ref(0)
    try
        @sync for pid in pids
            @async remotecall_wait(_set_cut_export_ctx!, pid, build, args)
        end
        @sync for pid in pids
            @async while true
                g = (next_group[] += 1)    # tasks only switch at the remote call, so this is safe
                g > n_groups && break
                results[g] = remotecall_fetch(_cut_export_group_on_worker, pid, work, g, payload(g))
            end
        end
    finally
        @sync for pid in pids
            @async remotecall_wait(_clear_cut_export_ctx!, pid)
        end
        release_freed_memory!()    # blocking on purpose: see the GC trap in CLAUDE.md
    end
    return [r for r in results]
end

#---- 3b. Planes ----------------------------------------------------------------------------

const PLANE_LOSS_BLENDS = 2000    # held-out blends the plane loss is measured at

# Per-scenario floor at each column of X: S × m. cut_values with the export's reused buffer instead
# of a new K × m matrix per group.
function scenario_floors(table::CutTable, X::AbstractMatrix)
    l = reduce(vcat, [best_cut_at(table.alpha[g], table.beta[g], X)[1]' for g in eachindex(table.alpha)])
    return sum_over_blocks(l, table.n_blocks)
end

# One plane per scenario and plan, as a one-block CutTable (group s, cut j is the plane of plan j):
#     plane_{s,j} = Σ_b (block b's best cut at x_j)
# A sum of valid cuts is a valid floor everywhere, and at x_j it equals the archive's own floor.
# Elsewhere it can be lower, because every block has to use its cut from the same plan's point.
# X: n × N plans. Runs on main: it only evaluates the cuts once at the plans, and sending every cut
# to the workers would take longer.
function distill_planes(table::CutTable, X::AbstractMatrix, plan_ids::AbstractVector{String}, plan_batch::AbstractVector{Int})
    n, N = size(X)
    S = length(table.alpha) ÷ table.n_blocks
    alpha, beta = [zeros(N) for _ in 1:S], [zeros(n, N) for _ in 1:S]
    for g in eachindex(table.alpha)
        isempty(table.alpha[g]) && error("Cut export: subproblem $g has no cuts, so its scenario has no floor.")
        s = mod1(g, S)
        _, best = best_cut_at(table.alpha[g], table.beta[g], X)
        for (j, k) in enumerate(best)
            alpha[s][j] += table.alpha[g][k]
            view(beta[s], :, j) .+= view(table.beta[g], :, k)
        end
    end
    return CutTable(alpha, beta, [collect(1:N) for _ in 1:S], [zeros(Int, N) for _ in 1:S], [collect(plan_batch) for _ in 1:S], 1, collect(plan_ids))
end

# Moves the capacities that are the same in every plan out of the slopes and into the intercepts.
# Exact at every blend of the plans. The zero slopes then compress away. Returns which were folded.
function fold_constant_capacities!(planes::CutTable, X::AbstractMatrix)
    folded = [all(==(first(row)), row) for row in eachrow(X)]
    for s in eachindex(planes.alpha)
        planes.alpha[s] .+= planes.beta[s][folded, :]' * X[folded, 1]
        planes.beta[s][folded, :] .= 0
    end
    return folded
end

# Planes for the EV and CVaR of operating cost: plan j's scenario planes, weighted by the scenario
# probabilities or by the CVaR tail weights of plan j's own costs. Both are valid floors: CVaR is the
# largest weighted cost over all allowed tail weights, so any fixed weights bound it from below.
# θ: S × N op costs at the plans.
function summary_planes(planes::CutTable, θ::AbstractMatrix, p::AbstractVector, α::Real)
    n, N = size(planes.beta[1])
    tail = reduce(hcat, [cvar_tail_weights(c, p, α) ./ α for c in eachcol(θ)])
    weighted(W) = begin
        a, B = zeros(N), zeros(n, N)
        for s in eachindex(planes.alpha)
            a .+= W[s, :] .* planes.alpha[s]
            B .+= planes.beta[s] .* W[s, :]'
        end
        (alpha = a, beta = B)
    end
    return (ev = weighted(repeat(p ./ sum(p), 1, N)), cvar = weighted(tail))
end

# Largest value of the planes at each column j of X, leaving out plane skip[j].
function best_plane_except(alpha::AbstractVector, beta::AbstractMatrix, X::AbstractMatrix, skip::AbstractVector{Int})
    values = zeros(size(X, 2))
    foreach_cut_slopes(beta, X) do j, v
        v[skip[j]] = -Inf
        values[j] = first_max_cut(alpha, v)[1]
    end
    return values
end

# How far the planes' floor falls below the full archive's, relative to the archive's, at the blends
# in Y (which weren't used to build the planes): per scenario, and for the EV and CVaR of both the
# scenario planes and the summary planes.
function plane_loss(table::CutTable, planes::CutTable, summary, Y::AbstractMatrix, p::AbstractVector, α::Real)
    pn = p ./ sum(p)
    full, distilled = scenario_floors(table, Y), scenario_floors(planes, Y)
    loss(floor, archive) = (x = vec((archive .- floor) ./ max.(abs.(archive), 1.0)); (max = maximum(x), mean = mean(x), q99 = quantile(x, 0.99)))
    ev, cvar = vec(pn' * full), cvar_columns(full, pn, α)
    return (scenario = loss(distilled, full),
            ev = loss(vec(pn' * distilled), ev), cvar = loss(cvar_columns(distilled, pn, α), cvar),
            ev_summary = loss(best_cut_at(summary.ev.alpha, summary.ev.beta, Y)[1], ev),
            cvar_summary = loss(best_cut_at(summary.cvar.alpha, summary.cvar.beta, Y)[1], cvar), n_blends = size(Y, 2))
end

# Least-squares fraction f in truth ≈ lb + f·(ub − lb), and the estimate's absolute error.
# f = 0 when the bounds meet everywhere.
function fit_floor_fraction(lb::AbstractVector, ub::AbstractVector, truth::AbstractVector)
    gap = ub .- lb
    f = sum(abs2, gap) == 0 ? 0.0 : dot(truth .- lb, gap) / sum(abs2, gap)
    error_abs = abs.(lb .+ f .* gap .- truth)
    return (fraction = f, error_median = median(error_abs), error_q90 = quantile(error_abs, 0.9), error_max = maximum(error_abs))
end

# Where the true op cost sits between the planes' floor and the parents' ceiling, from the solved
# GridFill samples, each with its own plane left out (it is exact there, so it would hide the gap).
# plan_x, θ: the plans the planes were built from, in plane order. nothing if no sample can be used.
function calibrate_planes(planes::CutTable, summary, plan_x::AbstractMatrix, θ::AbstractMatrix, plan_ids::AbstractVector{String},
                          picks::AbstractVector, p::AbstractVector, α::Real)
    index_of = Dict(id => j for (j, id) in enumerate(plan_ids))
    usable = [pk for pk in picks if haskey(index_of, pk.name) && all(haskey(index_of, q) for q in pk.parent_names)]
    isempty(usable) && return nothing
    own = [index_of[pk.name] for pk in usable]
    X, truth, pn = plan_x[:, own], θ[:, own], p ./ sum(p)
    ceiling = reduce(hcat, [θ[:, [index_of[q] for q in pk.parent_names]] * pk.weights for pk in usable])
    floors = min.(reduce(vcat, [best_plane_except(planes.alpha[s], planes.beta[s], X, own)' for s in eachindex(planes.alpha)]), ceiling)
    ev(costs) = vec(pn' * costs)
    cvar(costs) = cvar_columns(costs, pn, α)
    from_summary(plane, ub) = min.(best_plane_except(plane.alpha, plane.beta, X, own), ub)
    return (n_samples = length(usable),
            ev = fit_floor_fraction(ev(floors), ev(ceiling), ev(truth)), cvar = fit_floor_fraction(cvar(floors), cvar(ceiling), cvar(truth)),
            ev_summary = fit_floor_fraction(from_summary(summary.ev, ev(ceiling)), ev(ceiling), ev(truth)),
            cvar_summary = fit_floor_fraction(from_summary(summary.cvar, cvar(ceiling)), cvar(ceiling), cvar(truth)))
end

# Writes a (possibly nested) NamedTuple of numbers as HDF5 groups and scalars.
function write_named_tuple(group, name::AbstractString, values::NamedTuple)
    target = HDF5.create_group(group, name)
    for (key, value) in pairs(values)
        value isa NamedTuple ? write_named_tuple(target, string(key), value) : (target[string(key)] = value)
    end
end

# Distills the cuts into planes and writes them to output_path. Returns the rows describing the
# result, like write_within_budget. There is nothing to shrink: over the hard cap it errors.
function write_planes(output_path::AbstractString, input::CutExportInput, cfg)
    usable = findall(input.plan_ok)
    isempty(usable) && error("Cut export: every plan has failed subproblems.")
    X, θ, ids = input.plan_x[:, usable], input.plan_θ[:, usable], input.plan_ids[usable]
    α = input.cvar_alpha
    started = time()
    planes = distill_planes(input.cuts, X, ids, input.plan_batch[usable])
    folded = fold_constant_capacities!(planes, X)
    summary = summary_planes(planes, θ, input.p, α)
    log_memory_status("cut export: after building planes")
    held_out = build_held_out_blends(X, merge(cfg, (held_out = min(cfg.held_out, PLANE_LOSS_BLENDS),)), Xoshiro(input.seed + 1))
    loss = plane_loss(input.cuts, planes, summary, held_out, input.p, α)
    calibration = calibrate_planes(planes, summary, X, θ, ids, input.picks, input.p, α)
    distill_seconds = time() - started

    kept = [collect(eachindex(a)) for a in planes.alpha]
    float_types = choose_checked_float_types(planes, kept, X, cfg)
    write_cut_h5(output_path, input, planes, kept, float_types, cfg) do f
        f["vars/folded"] = Int8.(folded)
        for (name, plane) in pairs(summary)
            group = HDF5.create_group(f, "summary_planes/$name")
            write_compressed(group, "alpha", plane.alpha)
            write_compressed(group, "beta", Matrix{float_types.beta}(plane.beta))
        end
        write_named_tuple(f["meta"], "plane_loss", loss)
        calibration === nothing || write_named_tuple(f["meta"], "calibration", calibration)
    end
    mb = filesize(output_path) / 1e6
    mb > cfg.hard_cap_mb && error("Cut export: the planes take $(round(mb; digits = 2)) MB, over the $(cfg.hard_cap_mb) MB hard cap. No file written.")
    mb > cfg.target_mb && @warn("Cut export: the planes take $(round(mb; digits = 2)) MB, over the $(cfg.target_mb) MB target but under the hard cap.")
    rows = [@sprintf("planes: %d from %d cuts, %.2f MB, %d of %d capacities constant; floor lost vs the full archive at %d blends: scenario max %.2e, mean %.2e; EV mean %.2e; CVaR mean %.2e; built in %.1f s",
                     sum(length, kept), n_table_cuts(input.cuts), mb, count(folded), length(folded), loss.n_blends, loss.scenario.max, loss.scenario.mean, loss.ev.mean, loss.cvar.mean, distill_seconds)]
    calibration === nothing || push!(rows, @sprintf("planes: true cost sits at floor + f·(ceiling − floor), from %d GridFill samples: EV f = %.3f (error median \$%.3g, 90%% \$%.3g), CVaR f = %.3f (error median \$%.3g, 90%% \$%.3g)",
                                                     calibration.n_samples, calibration.ev.fraction, calibration.ev.error_median, calibration.ev.error_q90,
                                                     calibration.cvar.fraction, calibration.cvar.error_median, calibration.cvar.error_q90))
    foreach(row -> @info("Cut export " * row), rows)
    return rows
end

#---- 4. Write ------------------------------------------------------------------------------

# Largest relative change in LB_s at any plan if β and/or x are stored as Float32. The dashboard
# computes in Float64, so only the rounding of the stored numbers counts: values are rounded to
# Float32 and converted back before multiplying. α is always Float64.
function float32_lb_change(table::CutTable, kept, X::AbstractMatrix; round_beta::Bool, round_x::Bool)
    worst = 0.0
    rounded(A, on) = on ? Float64.(Float32.(A)) : A
    X_stored = rounded(X, round_x)
    for s in eachindex(kept)
        alpha, beta = table.alpha[s][kept[s]], table.beta[s][:, kept[s]]
        exact, _ = best_cut_at(alpha, beta, X)
        stored, _ = best_cut_at(alpha, rounded(beta, round_beta), X_stored)
        worst = max(worst, maximum(rel_diff.(stored, exact); init = 0.0))
    end
    return worst
end

# Smallest storage that keeps LB within tol at every plan, trying x before β in Float64 because x is the smaller array.
function choose_float_types(table::CutTable, kept, X::AbstractMatrix, tol::Real)
    changes = Dict{String, Float64}()
    for (round_beta, round_x) in ((true, true), (true, false), (false, true))
        change = float32_lb_change(table, kept, X; round_beta = round_beta, round_x = round_x)
        changes["beta $(round_beta ? 32 : 64), x $(round_x ? 32 : 64)"] = change
        change <= tol && return (beta = round_beta ? Float32 : Float64, x = round_x ? Float32 : Float64, changes = changes)
    end
    return (beta = Float64, x = Float64, changes = changes)
end

# choose_float_types, warning about each storage that was too imprecise
function choose_checked_float_types(table::CutTable, kept, X::AbstractMatrix, cfg)
    float_types = choose_float_types(table, kept, X, cfg.float32_tol)
    for (combo, change) in sort!(collect(float_types.changes))
        change > cfg.float32_tol && @warn(@sprintf("Cut export: storing %s changes LB by up to %.2e at the plans, over the %.1e tolerance; using more precision.", combo, change, cfg.float32_tol))
    end
    return float_types
end

# Numeric array with gzip and the shuffle filter. Chunks are whole columns (cuts or plans).
function write_compressed(group, name::AbstractString, data::AbstractArray)
    if isempty(data)
        group[name] = data
        return
    end
    chunk = ndims(data) == 1 ? (min(length(data), 16384),) : (size(data, 1), min(size(data, 2), 4096))
    HDF5.write_dataset(group, name, data; chunk = chunk, shuffle = true, deflate = 6)
end

# Writes the kept cuts of `table` (the run's cuts, or the planes distilled from them), then whatever
# write_details(f) adds for the distillation that made them.
function write_cut_h5(write_details, path::AbstractString, input::CutExportInput, table::CutTable, kept, float_types, cfg)
    n = size(input.plan_x, 1)
    S = length(input.p)
    K = sum(length, kept)
    scenario, block = Vector{Int16}(undef, K), Vector{Int16}(undef, K)
    alpha = Vector{Float64}(undef, K)
    iteration, source, batch = Vector{Int16}(undef, K), Vector{Int16}(undef, K), Vector{Int16}(undef, K)
    beta = Matrix{float_types.beta}(undef, n, K)
    position = 0
    for g in eachindex(kept), k in kept[g]
        position += 1
        scenario[position], block[position], alpha[position] = mod1(g, S), cld(g, S), table.alpha[g][k]
        iteration[position], source[position], batch[position] = table.iteration[g][k], table.source[g][k], table.batch[g][k]
        beta[:, position] = table.beta[g][:, k]
    end
    density = K == 0 ? 0.0 : count(!iszero, beta) / length(beta)
    use_csr = density < cfg.sparse_density

    HDF5.h5open(path, "w") do f
        cuts = HDF5.create_group(f, "cuts")
        write_compressed(cuts, "scenario", scenario)
        write_compressed(cuts, "block", block)
        write_compressed(cuts, "alpha", alpha)
        write_compressed(cuts, "iteration", iteration)
        write_compressed(cuts, "source", source)
        write_compressed(cuts, "batch", batch)
        if use_csr
            # Each Julia column is one cut, so the CSC arrays of the n×K matrix are the CSR arrays of K×n
            csr = HDF5.create_group(cuts, "beta_csr")
            sparse_beta = sparse(beta)
            write_compressed(csr, "indptr", Int64.(sparse_beta.colptr .- 1))
            write_compressed(csr, "indices", Int32.(sparse_beta.rowval .- 1))
            write_compressed(csr, "data", sparse_beta.nzval)
        else
            write_compressed(cuts, "beta", beta)
        end

        vars = HDF5.create_group(f, "vars")
        vars["name"], vars["resource"], vars["zone"], vars["units"] = input.var_name, input.var_resource, input.var_zone, input.var_units

        plans = HDF5.create_group(f, "plans")
        plans["id"] = input.plan_ids
        write_compressed(plans, "x", Matrix{float_types.x}(input.plan_x))

        meta = HDF5.create_group(f, "meta")
        meta["run_id"] = input.run_id
        meta["n_scenarios"] = length(input.p)
        meta["n_blocks"] = table.n_blocks
        meta["lower_bound"] = "LB_s(x) = sum over blocks b of max over the cuts of (scenario s, block b) of alpha + beta . x"
        meta["scenario_probability"] = input.p
        meta["scenario_label"] = input.scenario_label
        meta["distillation"] = cfg.distillation
        meta["sources"] = table.sources
        meta["cvar_alpha"] = input.cvar_alpha
        meta["alpha_units"] = "\$"
        meta["beta_units"] = "\$/MW"
        meta["theta_definition"] = "annual undiscounted operating cost: variable generation + non-served energy + capacity-reserve slack; no investment"
        meta["master_scaling_factor_cost"] = input.scaling_factor_cost   # already removed from every number in this file
        meta["feasibility_cuts"] = "none: subproblems have complete recourse"
        meta["skipped_pool_rows"] = input.skipped_rows
        meta["failed_plans"] = input.plan_ids[.!input.plan_ok]
        # Per (scenario, block), scenario fastest: entry s + (b-1)·n_scenarios. Planes have one block,
        # so their pruned counts are per scenario.
        meta["raw_cuts_per_subproblem"] = length.(input.cuts.alpha)
        meta["pruned_cuts_per_subproblem"] = length.(kept)
        meta["raw_cuts_total"] = n_table_cuts(input.cuts)
        meta["pruned_cuts_total"] = K
        meta["beta_format"] = use_csr ? "csr" : "dense"
        meta["beta_density"] = density
        meta["beta_type"], meta["x_type"] = string(float_types.beta), string(float_types.x)
        write_details(f)
    end
    return path
end

# The pruning settings and the coverage they reached, for a file of pruned cuts
function write_pruning_meta(meta, cfg, step, coverage)
    pruning = HDF5.create_group(meta, "pruning")
    pruning["near_active_tol"] = step.near_active_tol
    pruning["gap_tol"] = step.gap_tol
    pruning["probe_density"] = step.density
    pruning["duplicate_tol"] = cfg.duplicate_tol
    pruning["three_parent_blends"], pruning["two_parent_blends"], pruning["sparse_blends"] = cfg.three_parent, cfg.two_parent, cfg.sparse
    pruning["max_sparse_parents"], pruning["held_out_blends"], pruning["max_repair_rounds"] = cfg.max_sparse_parents, cfg.held_out, cfg.max_repair_rounds
    pruning["clean_rounds_required"] = cfg.clean_rounds

    gap = HDF5.create_group(meta, "coverage_gap")
    gap["max"], gap["mean"], gap["q99"] = coverage.max_gap, coverage.mean_gap, coverage.q99_gap
    gap["share_over_tol"], gap["max_repair_rounds_used"], gap["n_points"] = coverage.share_over_tol, coverage.max_rounds_used, coverage.n_points
    gap["mean_repair_rounds_used"] = coverage.mean_rounds_used
end

# The cuts in a written file, as a CutTable, plus the plans. Used to validate what was really written.
function read_cut_h5(path::AbstractString)
    HDF5.h5open(path, "r") do f
        scenario, block = read(f["cuts/scenario"]), read(f["cuts/block"])
        alpha, iteration, source, batch = read(f["cuts/alpha"]), read(f["cuts/iteration"]), read(f["cuts/source"]), read(f["cuts/batch"])
        S, B = Int(read(f["meta/n_scenarios"])), Int(read(f["meta/n_blocks"]))
        n = length(read(f["vars/name"]))
        K = length(alpha)
        beta = if read(f["meta/beta_format"]) == "csr"
            indptr, indices, data = read(f["cuts/beta_csr/indptr"]), read(f["cuts/beta_csr/indices"]), read(f["cuts/beta_csr/data"])
            Matrix(SparseMatrixCSC(n, K, Int.(indptr) .+ 1, Int.(indices) .+ 1, Float64.(data)))
        else
            Float64.(read(f["cuts/beta"]))
        end
        rows = vec([findall((scenario .== s) .& (block .== b)) for s in 1:S, b in 1:B])   # group order s + (b−1)·S
        table = CutTable([alpha[r] for r in rows], [beta[:, r] for r in rows], [Int.(source[r]) for r in rows],
                         [Int.(iteration[r]) for r in rows], [Int.(batch[r]) for r in rows], B, read(f["meta/sources"]))
        return (cuts = table, plan_ids = read(f["plans/id"]), plan_x = Float64.(read(f["plans/x"])))
    end
end

# Stored (compressed) bytes of every dataset, by path.
function dataset_sizes(path::AbstractString)
    sizes = Pair{String, Int}[]
    function walk!(group, prefix)
        for key in keys(group)
            object = group[key]
            if object isa HDF5.Group
                walk!(object, prefix * key * "/")
            else
                push!(sizes, prefix * key => Int(HDF5.API.h5d_get_storage_size(object)))
            end
        end
    end
    HDF5.h5open(f -> walk!(f, ""), path, "r")
    return sort!(sizes; by = last, rev = true)
end

#---- 5. Validate ---------------------------------------------------------------------------

# The cuts that existed when GridFill batch b was aimed: everything from before b. Batches never
# decrease along a group (see CutTable), so that's a prefix of each group: views, no copy.
function cut_bank_before_batch(table::CutTable, b::Integer)
    n_before = map(table.batch) do batch
        issorted(batch) || error("cut_bank_before_batch: a group's batch numbers decrease; the table isn't in cut-store order.")
        searchsortedfirst(batch, b) - 1
    end
    return CutBank([view(table.alpha[g], 1:n_before[g]) for g in eachindex(n_before)],
                   [view(table.beta[g], :, 1:n_before[g]) for g in eachindex(n_before)], table.n_blocks)
end

# GridFill's reference points for batch b, exactly as the sampler built them: the plans solved
# before b plus seeded random blends of them.
function replay_reference_points(plan_x::AbstractMatrix, plan_ok::AbstractVector{Bool}, plan_batch::AbstractVector{Int},
                                 seed::Integer, b::Integer, prune_blends::Int)
    X = plan_x[:, findall(plan_ok .& (plan_batch .< b))]
    return hcat(X, random_parent_blends(permutedims(X), prune_blends, Xoshiro(hash((seed, b)))))
end

# Small inputs only: each batch's reference points are rebuilt when a group needs them (holding all
# of them was ~0.6 GB per worker at 16 zones). pick_x[i] holds batch i's picks, d × m_i.
replay_context(plan_x, plan_ok, plan_batch, seed, batches, prune_blends, pick_x) =
    (plan_x = plan_x, plan_ok = plan_ok, plan_batch = plan_batch, seed = seed, batches = batches, prune_blends = prune_blends, pick_x = pick_x)

# For each batch, group g's floor at that batch's picks: what prune_cuts kept of the group's cuts
# from before the batch (same helper, same inputs as prune_cuts(cut_bank_before_batch(...))), then
# the max over those cuts, the expression group_cut_values uses. −Inf where nothing was kept.
function replay_group_task(ctx, g, (alpha, beta, batch))
    return map(eachindex(ctx.batches)) do i
        older = findall(batch .< ctx.batches[i])
        isempty(older) && return fill(-Inf, size(ctx.pick_x[i], 2))
        Xref = replay_reference_points(ctx.plan_x, ctx.plan_ok, ctx.plan_batch, ctx.seed, ctx.batches[i], ctx.prune_blends)
        kept = older[active_cut_indices(alpha[older], beta[:, older], Xref)]
        return vec(maximum(alpha[kept] .+ beta[:, kept]' * ctx.pick_x[i]; dims = 1))
    end
end

# Recomputes GF_LB_EV and GF_LB_CVaR by repeating exactly what the sampler did for each batch:
# the same plans and cuts, the same prune_cuts with the same seeded blends, and the same clamp
# inside blend_bracket. These logged bounds use a pruned subset of that batch's cuts, so this is
# the only computation that can match them exactly. Pruning and the per-group floors, nearly all the
# work, run per group (on the workers when there are any); only the brackets are computed here.
function replay_logged_bounds(input::CutExportInput; prune_blends::Int = GRIDFILL_TUNING.prune_blends,
                              parallel::Bool = cut_export_parallel_default())
    picks, table = input.picks, input.cuts
    lb_ev, lb_cvar = zeros(length(picks)), zeros(length(picks))
    batches = unique(pk.batch for pk in picks)
    isempty(batches) && return (lb_ev = lb_ev, lb_cvar = lb_cvar)
    members = [findall(pk -> pk.batch == b, picks) for b in batches]
    pick_x = [reduce(hcat, [picks[m].x for m in ms]) for ms in members]
    floors = map_cut_groups(replay_context, (input.plan_x, input.plan_ok, input.plan_batch, input.seed, batches, prune_blends, pick_x),
                            replay_group_task, length(table.alpha), g -> (table.alpha[g], table.beta[g], table.batch[g]); parallel = parallel)
    for (i, b) in enumerate(batches)
        solved = findall(input.plan_ok .& (input.plan_batch .< b))
        index_of = Dict(input.plan_ids[j] => k for (k, j) in enumerate(solved))
        l = reduce(vcat, [floors[g][i]' for g in eachindex(floors)])     # groups × picks, as group_cut_values returns
        parents = reduce(vcat, [[index_of[name] for name in picks[m].parent_names]' for m in members[i]])
        W = reduce(vcat, [picks[m].weights' for m in members[i]])
        br = bracket_from_floors(sum_over_blocks(l, table.n_blocks), input.plan_θ[:, solved], zeros(length(solved)), input.p, input.cvar_alpha, parents, W)
        lb_ev[members[i]], lb_cvar[members[i]] = br.lb_ev, br.lb_cvar
    end
    return (lb_ev = lb_ev, lb_cvar = lb_cvar)
end

# EV and CVaR floors at each GridFill pick, from the cuts of `table` older than the pick's batch.
function pick_floors(table::CutTable, input::CutExportInput)
    picks = input.picks
    pn = input.p ./ sum(input.p)
    ev, cvar = zeros(length(picks)), zeros(length(picks))
    for b in unique(pk.batch for pk in picks)
        members = findall(pk -> pk.batch == b, picks)
        L = cut_values(cut_bank_before_batch(table, b), reduce(hcat, [picks[i].x for i in members]))
        ev[members] = vec(pn' * L)
        cvar[members] = cvar_columns(L, pn, input.cvar_alpha)
    end
    return (ev = ev, cvar = cvar)
end

# The max and mean of rel_diff over paired values; (0, 0) for none
max_mean_rel(a, b) = isempty(a) ? (0.0, 0.0) : (maximum(rel_diff.(a, b)), mean(rel_diff.(a, b)))

# Step 3 of the spec. Reads the written file back, so it checks what the dashboard will load.
function validate_export(path::AbstractString, input::CutExportInput, cfg; prune_blends::Int = GRIDFILL_TUNING.prune_blends,
                         parallel::Bool = cut_export_parallel_default())
    written = read_cut_h5(path)
    lines = String[]
    say(text) = push!(lines, text)
    say("Cut archive report: $(input.run_id)")
    say("Distillation: $(cfg.distillation)")
    say(@sprintf("Cuts: %d raw -> %d pruned, %d scenarios × %d blocks, %d variables, %d plans", n_table_cuts(input.cuts), n_table_cuts(written.cuts), length(input.p), input.cuts.n_blocks, size(input.plan_x, 1), length(input.plan_ids)))
    say("Feasibility cuts: none (complete recourse). Pool rows with no alpha term, skipped: $(input.skipped_rows).")
    !all(input.plan_ok) && say("Plans with failed subproblems, no checks and no cuts: $(join(input.plan_ids[.!input.plan_ok], ", "))")

    # 1. Logged GridFill bounds
    replay_diff = (ev = (0.0, 0.0), cvar = (0.0, 0.0))
    if isempty(input.picks)
        say("1. Logged bounds: GridFill didn't run, nothing to reproduce.")
    else
        logged_ev, logged_cvar = [pk.lb_ev for pk in input.picks], [pk.lb_cvar for pk in input.picks]
        replay = replay_logged_bounds(input; prune_blends = prune_blends, parallel = parallel)
        replay_diff = (ev = max_mean_rel(replay.lb_ev, logged_ev), cvar = max_mean_rel(replay.lb_cvar, logged_cvar))
        full = pick_floors(input.cuts, input)
        say(@sprintf("1. Logged bounds at %d GridFill picks, relative difference (max, mean):", length(input.picks)))
        say(@sprintf("   replay of the sampler vs logged:  EV %.2e, %.2e   CVaR %.2e, %.2e   (should be ~0)", replay_diff.ev..., replay_diff.cvar...))
        say(@sprintf("   full archive at that batch vs logged:  EV %.2e, %.2e   CVaR %.2e, %.2e   (>= logged: the sampler used a pruned subset and a clamp)", max_mean_rel(full.ev, logged_ev)..., max_mean_rel(full.cvar, logged_cvar)...))
        if cfg.distillation == "cuts"     # a plane can combine cuts from any batch, so planes have no earlier state
            pruned = pick_floors(written.cuts, input)
            say(@sprintf("   pruned file at that batch vs full archive:  EV %.2e, %.2e   CVaR %.2e, %.2e   (overstates the loss: pruning targets the final archive, not this earlier state)", max_mean_rel(pruned.ev, full.ev)..., max_mean_rel(pruned.cvar, full.cvar)...))
        end
    end

    # 2 and 3. Validity and tightness at the plans, from the plans' own subproblem solves
    ok = findall(input.plan_ok)
    X, θ = input.plan_x[:, ok], input.plan_θ[:, ok]
    report_excess(label, L) = begin
        excess = (L .- θ) ./ max.(abs.(θ), 1.0)
        n_over = count(>(cfg.validity_tol), excess)
        i = argmax(excess)
        say(@sprintf("2. Validity, %s: %d of %d (plan, scenario) pairs exceed Op_s by more than %.1e; worst %.2e relative, \$%.3g (%s, %s)",
                     label, n_over, length(excess), cfg.validity_tol, excess[i], (L .- θ)[i], input.plan_ids[ok[i[2]]], input.scenario_label[i[1]]))
        return n_over
    end
    violations_raw = report_excess("full archive", cut_values(table_cut_bank(input.cuts), X))
    L_file = cut_values(table_cut_bank(written.cuts), written.plan_x[:, ok])
    violations_file = report_excess("written file", L_file)
    slack = (θ .- L_file) ./ max.(abs.(θ), 1.0)
    say(@sprintf("3. Tightness of the written file, (Op_s - LB_s) / Op_s: max %.2e, mean %.2e; share below 1e-6: %.3f", maximum(abs, slack), mean(abs, slack), mean(abs.(slack) .< 1e-6)))

    # 4. Sizes
    sizes = dataset_sizes(path)
    say(@sprintf("4. File size: %.2f MB. Stored size per dataset:", filesize(path) / 1e6))
    for (dataset, bytes) in sizes
        bytes >= 1024 && say(@sprintf("   %-28s %9.1f KB", dataset, bytes / 1024))
    end
    return (lines = lines, replay_diff = replay_diff, violations_raw = violations_raw, violations_file = violations_file,
            max_slack = maximum(abs, slack), written = written)
end

#---- The whole export ----------------------------------------------------------------------

# Shrink steps, used in order until the file fits the target. A larger near-active tolerance
# keeps more cuts, so shrinking lowers it. The probes come next, and the gap tolerance last
# because it is the only step that accepts a worse bound.
function budget_steps(cfg)
    steps = [(near_active_tol = cfg.near_active_tol, density = 1.0, gap_tol = cfg.gap_tol),
             (near_active_tol = 0.0, density = 1.0, gap_tol = cfg.gap_tol),
             (near_active_tol = 0.0, density = 0.5, gap_tol = cfg.gap_tol),
             (near_active_tol = 0.0, density = 0.25, gap_tol = cfg.gap_tol),
             (near_active_tol = 0.0, density = 0.25, gap_tol = 10 * cfg.gap_tol)]
    return unique(steps)
end

format_budget_row(step, K, mb, coverage, seconds) =
    @sprintf("near-active %.1e, probe density %.2f, gap tol %.1e: %d cuts, %.2f MB, gap at %d unseen points: max %.2e, mean %.2e, share over tol %.5f%%; repair rounds max %d, mean %.1f; pruned in %.1f s",
             step.near_active_tol, step.density, step.gap_tol, K, mb, coverage.n_points, coverage.max_gap, coverage.mean_gap, 100 * coverage.share_over_tol,
             coverage.max_rounds_used, coverage.mean_rounds_used, seconds)

# Tries budget_steps until the file fits the target. Returns the rows of the size-vs-gap tradeoff;
# `output_path` holds the chosen file. With nothing under the hard cap, it holds no file and this errors.
function write_within_budget(output_path::AbstractString, input::CutExportInput, cfg; parallel::Bool = cut_export_parallel_default())
    usable = findall(input.plan_ok)
    isempty(usable) && error("Cut export: every plan has failed subproblems.")
    X = input.plan_x[:, usable]
    xscale = [max(v, 1.0) for v in vec(maximum(abs, X; dims = 2))]   # typical capacity of each variable, MW

    candidate = output_path * ".tmp"
    rows = String[]
    best_mb = Inf
    for step in budget_steps(cfg)
        started = time()
        kept, coverage = prune_all_groups(input.cuts, X, cfg, step, input.seed, xscale; parallel = parallel)
        prune_seconds = time() - started
        float_types = choose_checked_float_types(input.cuts, kept, X, cfg)
        write_cut_h5(f -> write_pruning_meta(f["meta"], cfg, step, coverage), candidate, input, input.cuts, kept, float_types, cfg)
        mb = filesize(candidate) / 1e6
        push!(rows, format_budget_row(step, sum(length, kept), mb, coverage, prune_seconds))
        @info("Cut export budget step: " * rows[end])
        log_memory_status("cut export after budget step $(length(rows))")
        if mb < best_mb
            best_mb = mb
            mv(candidate, output_path; force = true)
        end
        mb <= cfg.target_mb && break
    end
    rm(candidate; force = true)
    if best_mb > cfg.hard_cap_mb
        rm(output_path; force = true)
        error("Cut export: smallest file is $(round(best_mb; digits = 2)) MB, over the $(cfg.hard_cap_mb) MB hard cap. No file written. Tradeoff:\n" * join(rows, "\n"))
    end
    best_mb > cfg.target_mb && @warn("Cut export: smallest file is $(round(best_mb; digits = 2)) MB, over the $(cfg.target_mb) MB target but under the hard cap.")
    return rows
end

# Runs the whole export and writes <file_stem>.h5 in `folder`. On failure it removes its .h5 and .tmp
# files and rethrows. With "Save raw copy", the raw copy is removed on success and left in place on
# failure; rerun with export_cut_archive_from_raw.
function export_cut_archive(input::CutExportInput, folder::AbstractString, settings::AbstractDict;
                            file_stem::AbstractString = "cut_archive", prune_blends::Int = GRIDFILL_TUNING.prune_blends,
                            parallel::Bool = cut_export_parallel_default())
    cfg = cut_export_config(settings)
    mkpath(folder)
    raw_path = joinpath(folder, file_stem * "_raw.jls")
    output_path = joinpath(folder, file_stem * ".h5")
    if cfg.save_raw
        try
            serialize(raw_path, input)
        catch e
            rm(raw_path; force = true)   # a partial copy can't be read back and only takes disk
            @warn("Cut export: couldn't save the raw copy; continuing without one", exception = (e, catch_backtrace()))
        end
    end
    release_freed_memory!()
    log_memory_status("cut export: before pruning ($(n_table_cuts(input.cuts)) cuts, $(length(input.plan_ids)) plans)")
    # A failure anywhere below leaves an unvalidated .h5 (possibly over the hard cap) and a partial
    # .tmp candidate; both are removed so the only file a failed export leaves is the raw copy.
    local tradeoff, report, prune_seconds, validate_seconds
    try
        prune_seconds = @elapsed tradeoff = cfg.distillation == "planes" ? write_planes(output_path, input, cfg) : write_within_budget(output_path, input, cfg; parallel = parallel)
        log_memory_status("cut export: before validation")
        validate_seconds = @elapsed report = validate_export(output_path, input, cfg; prune_blends = prune_blends, parallel = parallel)
        HDF5.h5open(output_path, "r+") do f
            f["meta/budget_tradeoff"] = tradeoff
            f["meta/validation_report"] = report.lines
        end
    catch
        rm(output_path; force = true)
        rm(output_path * ".tmp"; force = true)
        rethrow()
    end
    @info(@sprintf("Cut export: distilling and writing %.1f s, validation %.1f s", prune_seconds, validate_seconds))
    println(join(report.lines, "\n"))
    println("Size vs gap:\n" * join(tradeoff, "\n"))
    rm(raw_path; force = true)
    return (path = output_path, tradeoff = tradeoff, report = report)
end

# Prune again from the raw copy a failed export left behind, without the model.
export_cut_archive_from_raw(raw_path::AbstractString, folder::AbstractString, settings::AbstractDict; kwargs...) =
    export_cut_archive(deserialize(raw_path), folder, settings; kwargs...)
