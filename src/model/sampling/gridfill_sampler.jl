using LinearAlgebra, Random, Statistics, Distributed

#==========================================================================================

GridFill: cost-space targets, candidate blends and selection

Cost coordinates (anchors E = Risk_Weight_1.0, EV-optimal; R = Risk_Weight_0.0, CVaR-optimal):
    C = Inv + EV op cost,  V = Inv + CVaR op cost
    ĉ = (C − C_E)/(C_R − C_E),  v̂ = (V − V_R)/(V_E − V_R)
EV and CVaR always come from a solve's own per-scenario costs θ (solve_ev / solve_cvar),
never from the Summary's CVaR_SystemCost (a risk-weighted blend).

1. Targets: a grid of cell size g over (ĉ, v̂), restricted to cells above the risk-weight
   sweep (piecewise-linear through the Risk_Weight_* points) and with ĉ + v̂ <= Delta cap.
   A cell is a target if no solved point sat in it when the phase started; it stays open
   until "Per cell" solved points sit in it, or until it is exhausted (GridFillCellState):
   outside the parents' cost hull, or "Max misses" samples/rounds aimed at it landed elsewhere.
   A cell that already holds samples is never exhausted by rounds without a candidate: after
   "Max dry rounds" of them it is parked until the next layer. Solved misses stay cumulative,
   which caps how many samples one cell can send elsewhere.
2. Candidates, one task per open cell (cell_candidates): aim points spread over the cell
   (0.1 to 1 − "Aim margin" of its width on each axis, away from the top and right edges);
   random parent triples from ALL solved points; the barycentric coordinates of the aim in
   the triple's cost triangle are the blend weights. The weights are then re-aimed so the
   predicted position LB + f·(UB − LB) of the bracket (gridfill_bounds.jl; f = "Aim fraction",
   one value or [EV, CVaR]),
   not the raw blend, lands on the aim. Op cost is convex, so a blend's true cost sits near
   the cut lower bound, not the midpoint. Seeded per (Seed, cell, round), so results don't
   depend on how cells are spread over workers.
3. Selection (select_gridfill): greedy on novelty, with a per-cell quota. Novelty combines two
   range-scaled capacity distances: to the nearest solved point or earlier pick anywhere, and to
   the nearest one in the same cell. The
   score is a function argument (novelty_score / bracket_novelty_score / your own).

==========================================================================================#

# Internal tuning (not in settings.yaml); override with run_gridfill_sampling!(...; tuning = ...).
const GRIDFILL_TUNING = (
    aims_per_cell = 6,        # aim points spread over each cell (uniform in the box set by "Aim margin")
    triples_per_aim = 8000,   # random parent triples tested per aim point
    max_weight = 0.95,        # drop blends that are almost a copy of one parent
    reaim_pool = 300,         # most novel valid blends per cell that get re-aimed
    reaim_iters = 3,          # aim' += aim − predicted position, this many times
    prune_blends = 2000,      # random parent blends used (with the solved points) to pick the cuts that matter
)

#---- Cost coordinates ---------------------------------------------------------------------
struct GridFillAnchors
    C_E::Float64
    C_R::Float64
    V_E::Float64
    V_R::Float64
end

# The cost coordinates' scale, from the EV-optimal (Risk_Weight_1.0) and CVaR-optimal (Risk_Weight_0.0)
# anchors among the solves. Errors if either is missing or if the anchors don't span both axes.
function gridfill_anchors(solves::AbstractVector, α::Real)
    # The solve named `name`, or an error if there is none
    find(name) = (i = findfirst(fs -> fs.name == name, solves); i === nothing ? error("GridFill needs anchor $name among the solved points.") : solves[i])
    E, R = find("Risk_Weight_1.0"), find("Risk_Weight_0.0")
    a = GridFillAnchors(E.inv_cost + solve_ev(E), R.inv_cost + solve_ev(R), E.inv_cost + solve_cvar(E, α), R.inv_cost + solve_cvar(R, α))
    (a.C_R > a.C_E && a.V_E > a.V_R) || error("GridFill anchor gaps must be positive (C_R − C_E = $(a.C_R - a.C_E), V_E − V_R = $(a.V_E - a.V_R)).")
    return a
end

# Normalized costs: ĉ = 0 at the EV-optimal anchor and 1 at the CVaR-optimal one; v̂ the reverse
c_hat(a::GridFillAnchors, C) = (C .- a.C_E) ./ (a.C_R - a.C_E)
v_hat(a::GridFillAnchors, V) = (V .- a.V_R) ./ (a.V_E - a.V_R)

# n × 2 matrix of (ĉ, v̂) for solved points
cost_coords(solves::AbstractVector, a::GridFillAnchors, α::Real) =
    hcat(c_hat(a, [fs.inv_cost + solve_ev(fs) for fs in solves]), v_hat(a, [fs.inv_cost + solve_cvar(fs, α) for fs in solves]))

#---- Grid ---------------------------------------------------------------------------------
# The grid cell (i, j) holding cost point k = (ĉ, v̂): cell (i, j) spans [i·g, (i+1)·g) × [j·g, (j+1)·g)
cell_of(k::AbstractVector, g::Real) = (floor(Int, k[1] / g), floor(Int, k[2] / g))

# Cell => number of the points (rows of K, n × 2 (ĉ, v̂)) in it
function cell_counts(K::AbstractMatrix, g::Real)
    counts = Dict{Tuple{Int,Int}, Int}()
    for k in eachrow(K)
        c = cell_of(k, g)
        counts[c] = get(counts, c, 0) + 1
    end
    return counts
end

# Lower frontier v̂(ĉ) of the risk-weight sweep: linear between its points, flat beyond them
function sweep_frontier(sweep::AbstractMatrix)
    o = sortperm(sweep[:, 1])
    cs, vs = sweep[o, 1], sweep[o, 2]
    return c -> c <= cs[1] ? vs[1] : c >= cs[end] ? vs[end] : begin
        i = searchsortedlast(cs, c)
        t = (c - cs[i]) / (cs[i + 1] - cs[i])
        (1 - t) * vs[i] + t * vs[i + 1]
    end
end

# Every cell of the near-optimal region: centre above the sweep frontier, (i+j+1)·g <= δ cap
function grid_cells(sweep::AbstractMatrix, g::Real, δcap::Real)
    frontier = sweep_frontier(sweep)
    n = floor(Int, δcap / g + 1e-9)
    return [(i, j) for i in 0:n-1 for j in 0:n-1 if (i + j + 1) * g <= δcap + 1e-9 && (j + 0.5) * g >= frontier((i + 0.5) * g)]
end

#---- 2-D hull (report unreachable cells) -------------------------------------------------
# z of the cross product (a − o) × (b − o): positive when o → a → b turns counter-clockwise
cross2(o, a, b) = (a[1] - o[1]) * (b[2] - o[2]) - (a[2] - o[2]) * (b[1] - o[1])

# Counter-clockwise convex hull of the rows of K (Andrew's monotone chain)
function convex_hull_2d(K::AbstractMatrix)
    P = sort([Tuple(r) for r in eachrow(K)])
    length(P) <= 2 && return P
    lower, upper = NTuple{2,Float64}[], NTuple{2,Float64}[]
    for p in P
        while length(lower) >= 2 && cross2(lower[end-1], lower[end], p) <= 0; pop!(lower); end
        push!(lower, p)
    end
    for p in reverse(P)
        while length(upper) >= 2 && cross2(upper[end-1], upper[end], p) <= 0; pop!(upper); end
        push!(upper, p)
    end
    return vcat(lower[1:end-1], upper[1:end-1])
end

# Whether point t is inside (or on) the counter-clockwise hull; false for a hull of under 3 points
in_hull(hull, t) = length(hull) >= 3 && all(cross2(hull[i], hull[mod1(i + 1, length(hull))], t) >= -1e-12 for i in eachindex(hull))

# Distance from t to the nearest hull edge (positive inside) and whether that edge is on the
# lower chain. The hull is counter-clockwise, so lower-chain edges run left to right.
function hull_nearest_edge(hull, t)
    length(hull) >= 3 || return (depth = -Inf, lower = false)
    depth, lower = Inf, false
    for i in eachindex(hull)
        a, b = hull[i], hull[mod1(i + 1, length(hull))]
        d = cross2(a, b, t) / hypot(b[1] - a[1], b[2] - a[2])
        d < depth && ((depth, lower) = (d, b[1] > a[1]))
    end
    return (depth = depth, lower = lower)
end

# Centre (ĉ, v̂) of grid cell `cell`
cell_centre(cell, g::Real) = ((cell[1] + 0.5) * g, (cell[2] + 0.5) * g)

# Cells whose centre is inside the hull but less than `margin` cells from its lower chain
function near_lower_frontier(cells, hull, g::Real, margin::Real)
    margin > 0 || return Tuple{Int,Int}[]
    return [c for c in cells if (e = hull_nearest_edge(hull, cell_centre(c, g)); e.lower && 0 <= e.depth / g < margin)]
end

#---- Barycentric weights ------------------------------------------------------------------
# Weights of aim t[i, :] in the triangle K[tri[i, :], :], for every row i (m × 3).
# Degenerate triangles give non-finite weights (filtered by valid_weights).
function barycentric(K::AbstractMatrix, tri::AbstractMatrix{Int}, t::AbstractMatrix)
    m = size(tri, 1)
    W = zeros(m, 3)
    for i in 1:m
        a, b, c = view(K, tri[i, 1], :), view(K, tri[i, 2], :), view(K, tri[i, 3], :)
        v0, v1, v2 = b .- a, c .- a, view(t, i, :) .- a
        den = v0[1] * v1[2] - v1[1] * v0[2]
        w1 = (v2[1] * v1[2] - v1[1] * v2[2]) / den
        w2 = (v0[1] * v2[2] - v2[1] * v0[2]) / den
        W[i, 1], W[i, 2], W[i, 3] = 1 - w1 - w2, w1, w2
    end
    return W
end

# Per row of W (m × 3 blend weights): finite, non-negative and no parent above max_weight
valid_weights(W::AbstractMatrix, max_weight::Real) = [all(isfinite, w) && all(>=(0), w) && maximum(w) < max_weight for w in eachrow(W)]

#---- Context shipped to the candidate tasks ----------------------------------------------
struct GridFillContext
    X::Matrix{Float64}          # n × d solved capacities (parents and novelty references), MW
    Θ::Matrix{Float64}          # S × n per-scenario op costs
    inv::Vector{Float64}        # n investment costs
    K::Matrix{Float64}          # n × 2 solved (ĉ, v̂)
    scale::Vector{Float64}      # d capacity ranges for distances, see capacity_scale
    p::Vector{Float64}
    α::Float64
    anchors::GridFillAnchors
    cuts::CutBank
    g::Float64
    hull::Vector{NTuple{2,Float64}}
    aim_frac::NamedTuple{(:ev, :cvar), NTuple{2,Float64}}   # predicted op cost = LB + f·(UB − LB), per metric (0.5 = bracket midpoint)
    aim_margin::Float64         # aims stay below 1 − aim_margin of the cell's width on each axis
end

const GRIDFILL_DEFAULT_AIM_FRAC = [0.10, 0.13]   # [EV, CVaR]; typical bracket position of the true cost
const GRIDFILL_DEFAULT_AIM_MARGIN = 0.2
const GRIDFILL_AIM_LOW = 0.1                     # aims stay above this fraction of the cell's width

# "Aim fraction" as (ev, cvar): one number for both metrics, or [EV, CVaR]
function aim_fractions(f)
    vals = f isa Real ? (f, f) : (f isa AbstractVector && length(f) == 2) ? (f[1], f[2]) : error("GridFill \"Aim fraction\" must be a number or [EV, CVaR], got $f.")
    all(v -> v isa Real && 0 <= v <= 1, vals) || error("GridFill \"Aim fraction\" values must be in [0, 1], got $f.")
    return (ev = Float64(vals[1]), cvar = Float64(vals[2]))
end

# Range of each capacity over the plans X (n × d, MW), which distances divide by. A capacity that varies
# by no more than CONSTANT_CAPACITY_MW gets Inf, so it adds nothing to a distance. Its range can't be
# tested against 0: a blend of three equal capacities differs from them by round-off, and dividing by a
# range of ~1e-12 MW swamps every other capacity.
const CONSTANT_CAPACITY_MW = 1e-3
capacity_scale(X::AbstractMatrix) = [r > CONSTANT_CAPACITY_MW ? r : Inf for r in vec(maximum(X; dims = 1) .- minimum(X; dims = 1))]

function GridFillContext(solves::AbstractVector, cuts::CutBank, anchors::GridFillAnchors, α::Real, g::Real;
        aim_frac = GRIDFILL_DEFAULT_AIM_FRAC, aim_margin::Real = GRIDFILL_DEFAULT_AIM_MARGIN)
    0 <= aim_margin < 1 - GRIDFILL_AIM_LOW || error("GridFill \"Aim margin\" must be in [0, $(1 - GRIDFILL_AIM_LOW)), got $aim_margin.")
    X = reduce(vcat, [fs.x' for fs in solves])
    K = cost_coords(solves, anchors, α)
    scale = capacity_scale(X)
    return GridFillContext(X, reduce(hcat, [fs.θ for fs in solves]), [fs.inv_cost for fs in solves], K, scale,
                           solves[1].p ./ sum(solves[1].p), Float64(α), anchors, cuts, Float64(g), convex_hull_2d(K), aim_fractions(aim_frac), Float64(aim_margin))
end

# Predicted op costs LB + f·(UB − LB) for EV and CVaR (m-vectors); f = (ev, cvar)
aimed_costs(br, f::NamedTuple) = (ev = br.lb_ev .+ f.ev .* (br.ub_ev .- br.lb_ev), cvar = br.lb_cvar .+ f.cvar .* (br.ub_cvar .- br.lb_cvar))

# Predicted (ĉ, v̂) of the blends (m × 2)
function predicted_position(ctx::GridFillContext, br)
    ac = aimed_costs(br, ctx.aim_frac)
    return hcat(c_hat(ctx.anchors, br.inv .+ ac.ev), v_hat(ctx.anchors, br.inv .+ ac.cvar))
end

# m × d blended capacities Σ_k W[i,k] X[tri[i,k], :]
function blend_capacities(X::AbstractMatrix, tri::AbstractMatrix{Int}, W::AbstractMatrix)
    Y = zeros(size(tri, 1), size(X, 2))
    for i in axes(tri, 1), k in axes(tri, 2)
        Y[i, :] .+= W[i, k] .* view(X, tri[i, k], :)
    end
    return Y
end

# Euclidean distances between the rows of A (n × r) and the rows of B (m × r)
function pairwise_distances(A::AbstractMatrix, B::AbstractMatrix)
    D2 = sum(abs2, A; dims = 2) .+ sum(abs2, B; dims = 2)' .- 2 .* (A * B')
    return sqrt.(max.(D2, 0.0))     # clip tiny negative round-off
end

# Distance from each row of Y (MW) to the nearest row of Ref (MW), range-scaled.
# Works through Y in blocks of `chunk` rows, so the distance matrix is at most chunk × size(Ref, 1)
# instead of size(Y, 1) × size(Ref, 1). Each row's minimum depends only on that row, so the result
# doesn't depend on the block size. In the candidate stage Y holds up to 48k blends per cell and Ref
# every solved plan, on every worker at once, which made the unchunked matrix the largest allocation.
function nearest_distance(Y::AbstractMatrix, Ref::AbstractMatrix, scale::AbstractVector; chunk::Int = 1024)
    chunk >= 1 || error("nearest_distance: chunk must be >= 1, got $chunk.")
    m = size(Y, 1)
    size(Ref, 1) == 0 && return fill(Inf, m)
    Rs = Ref ./ scale'
    out = Vector{Float64}(undef, m)
    for rows in Iterators.partition(1:m, chunk)
        D = pairwise_distances(view(Y, rows, :) ./ scale', Rs)
        out[rows] = vec(minimum(D; dims = 2))
    end
    return out
end

# How different blends are from what the run already has, from two range-scaled distances: d_any to the
# nearest plan anywhere, and d_cell to the nearest plan in the same cell (Inf in an empty cell).
# d_any alone leaves a cell's samples closer together than they need to be; d_cell alone picks near
# copies of plans in other cells. Their geometric mean spreads a cell's samples out without getting
# closer to the other plans (measured on the 16-zone run's 611 explored plans, Dec 2026).
novelty(d_any::Real, d_cell::Real) = isinf(d_cell) ? d_any : sqrt(d_any * d_cell)

# (d_any, d_cell) of the blends Y (m × d, MW), all meant for `cell`, against the solved plans
function novelty_distances(ctx::GridFillContext, cell::Tuple{Int,Int}, Y::AbstractMatrix)
    in_cell = [cell_of(k, ctx.g) == cell for k in eachrow(ctx.K)]
    return nearest_distance(Y, ctx.X, ctx.scale), nearest_distance(Y, ctx.X[in_cell, :], ctx.scale)
end

#---- Step 2: candidates for one cell ------------------------------------------------------
# status: :ok, :aim_missed (blends exist but no predicted position landed in the cell),
# :no_blend (no valid triangle around any aim, inside the parents' cost hull) or
# :outside_hull (cell centre outside the hull of the solved cost points: not fillable by blending).
struct GridFillCellResult
    cell::Tuple{Int,Int}
    status::Symbol
    tri::Matrix{Int}            # m × 3 parent indices (into the context's solves)
    W::Matrix{Float64}          # m × 3 weights
    aim::Matrix{Float64}        # m × 2 aim points (ĉ, v̂)
    X::Matrix{Float64}          # m × d blended capacities
    pred::Matrix{Float64}       # m × 2 predicted position (ĉ, v̂), see predicted_position
    bracket::NamedTuple         # m-vectors: inv, ub/lb/mid for EV and CVaR
    novelty::Vector{Float64}    # how far each blend is from the solved points, see novelty
    n_valid::Int                # valid blends drawn for the cell before the novelty pre-screen (sizes the largest temporaries)
end

# A cell result with no candidates and the given status (d capacities)
function empty_cell_result(cell, status, d; n_valid::Int = 0)
    br = (inv = Float64[], ub_ev = Float64[], lb_ev = Float64[], mid_ev = Float64[], ub_cvar = Float64[], lb_cvar = Float64[], mid_cvar = Float64[])
    return GridFillCellResult(cell, status, zeros(Int, 0, 3), zeros(0, 3), zeros(0, 2), zeros(0, d), zeros(0, 2), br, Float64[], n_valid)
end

# The bracket (a NamedTuple of m-vectors) restricted to the rows idx
subset_bracket(br, idx) = map(v -> v[idx], br)

# Up to n_keep candidate blends for one cell, as a GridFillCellResult: blends of 3 solved parents
# whose predicted position lands in the cell, most novel first. Draws aims in the cell, the parent
# triples whose cost triangle holds each aim, keeps the most novel, re-aims them so their predicted
# position (not the raw blend's) meets the aim, and keeps those that land. The RNG is seeded by
# (seed, cell, round rnd), so the result doesn't depend on which worker runs it.
function cell_candidates(ctx::GridFillContext, cell::Tuple{Int,Int}, tuning, n_keep::Int, seed::Integer, rnd::Integer)
    rng = Xoshiro(hash((seed, cell[1], cell[2], rnd)))
    g, n, d = ctx.g, size(ctx.X, 1), size(ctx.X, 2)
    tris, aims = Matrix{Int}[], Matrix{Float64}[]
    for _ in 1:tuning.aims_per_cell
        # A uniform point in the cell's box from GRIDFILL_AIM_LOW to 1 − aim_margin of its width on
        # each axis (cell corner + fraction, times g), then random parent triples tested against it
        aim = (collect(cell) .+ GRIDFILL_AIM_LOW .+ (1 - ctx.aim_margin - GRIDFILL_AIM_LOW) .* rand(rng, 2)) .* g
        tri = rand(rng, 1:n, tuning.triples_per_aim, 3)
        A = repeat(aim', size(tri, 1))
        ok = valid_weights(barycentric(ctx.K, tri, A), tuning.max_weight)
        push!(tris, tri[ok, :]); push!(aims, A[ok, :])
    end
    tri, aim = reduce(vcat, tris), reduce(vcat, aims)
    if isempty(tri)
        centre = cell_centre(cell, g)
        return empty_cell_result(cell, in_hull(ctx.hull, centre) ? :no_blend : :outside_hull, d)
    end

    # Pre-screen: only the most novel blends are worth re-aiming
    n_valid = size(tri, 1)
    W = barycentric(ctx.K, tri, aim)
    nov = novelty.(novelty_distances(ctx, cell, blend_capacities(ctx.X, tri, W))...)
    top = sortperm(nov; rev = true)[1:min(tuning.reaim_pool, length(nov))]
    tri, aim = tri[top, :], aim[top, :]

    # Re-aim: shift each blend's aim by the miss of its predicted position, same triple
    aim_eff = copy(aim)
    local X, br, P
    for it in 0:tuning.reaim_iters
        if it > 0
            aim_eff .+= aim .- P
        end
        W = barycentric(ctx.K, tri, aim_eff)
        ok = valid_weights(W, tuning.max_weight)
        tri, aim, aim_eff, W = tri[ok, :], aim[ok, :], aim_eff[ok, :], W[ok, :]
        isempty(tri) && return empty_cell_result(cell, :aim_missed, d; n_valid = n_valid)
        X = blend_capacities(ctx.X, tri, W)
        br = blend_bracket(ctx.cuts, ctx.Θ, ctx.inv, ctx.p, ctx.α, tri, W, permutedims(X))
        P = predicted_position(ctx, br)
    end

    landed = [cell_of(P[i, :], g) == cell for i in axes(P, 1)]
    any(landed) || return empty_cell_result(cell, :aim_missed, d; n_valid = n_valid)
    nov = novelty.(novelty_distances(ctx, cell, X)...)
    keep = filter(i -> landed[i], sortperm(nov; rev = true))
    keep = keep[1:min(n_keep, length(keep))]
    return GridFillCellResult(cell, :ok, tri[keep, :], W[keep, :], aim[keep, :], X[keep, :], P[keep, :], subset_bracket(br, keep), nov[keep], n_valid)
end

#---- Step 2, distributed: one remotecall per worker over a static slice of the cells -------
# The context lives in a worker global for the duration of one round and is cleared right
# after, so nothing accumulates across rounds (no pmap / closures holding on to it).
# The cut bank is by far the largest part of the context (GB at 16 zones), so it goes through
# one shared-memory copy (SharedCutBank) and the rest of the context is sent without it.
const GRIDFILL_WORKER_CTX = Ref{Any}(nothing)

# The same context with another cut bank
with_cuts(ctx::GridFillContext, cuts::CutBank) =
    GridFillContext((f === :cuts ? cuts : getfield(ctx, f) for f in fieldnames(GridFillContext))...)

# Worker side of one round: store the context (with the shared cut bank mapped in), clear it, and
# compute the candidates of this worker's cells
_set_gridfill_ctx!(ctx, shared::SharedCutBank) = (GRIDFILL_WORKER_CTX[] = with_cuts(ctx, local_cut_bank(shared)); nothing)
_clear_gridfill_ctx!() = (GRIDFILL_WORKER_CTX[] = nothing; nothing)
_gridfill_cells_on_worker(cells, tuning, n_keep, seed, rnd) = [cell_candidates(GRIDFILL_WORKER_CTX[], c, tuning, n_keep, seed, rnd) for c in cells]

# pruned = (cuts, keep): the workers' bank is cuts' groups restricted to keep (pruned_cut_indices),
# copied straight into shared memory, and ctx.cuts is ignored. That way the pruned bank is never
# built on main's heap (~12 GB at 16 zones). Without it the workers get ctx.cuts.
function run_candidate_stage(ctx::GridFillContext, cells::Vector{Tuple{Int,Int}}, tuning, n_keep::Int, seed::Integer, rnd::Integer;
                             parallel::Bool = nworkers() > 0 && workers() != [myid()], log_memory::Bool = false, pruned = nothing)
    if !parallel
        pruned === nothing || error("run_candidate_stage: `pruned` is for the parallel stage; serially, put the pruned bank in ctx.")
        return [cell_candidates(ctx, c, tuning, n_keep, seed, rnd) for c in cells]
    end
    pids = workers()
    out = Vector{Vector{GridFillCellResult}}(undef, length(pids))
    shared = pruned === nothing ? SharedCutBank(ctx.cuts, pids) : SharedCutBank(pruned[1], pruned[2], pids)
    ctx_light = with_cuts(ctx, empty_cut_bank(ctx.cuts))
    try
        @sync for pid in pids
            @async remotecall_wait(_set_gridfill_ctx!, pid, ctx_light, shared)
        end
        log_memory && log_memory_status("GridFill round $rnd: context on workers ($(n_cuts(shared)) cuts in one shared copy)")
        @sync for (w, pid) in enumerate(pids)
            @async out[w] = remotecall_fetch(_gridfill_cells_on_worker, pid, cells[w:length(pids):end], tuning, n_keep, seed, rnd)
        end
    finally
        @sync for pid in pids
            @async remotecall_wait(_clear_gridfill_ctx!, pid)
        end
        release!(shared)
        release_freed_memory!()    # every worker drops its mapping of the segment and returns freed pages
    end
    results = reduce(vcat, out)
    return results[sortperm([r.cell for r in results])]
end

#---- Target-cell bookkeeping ----------------------------------------------------------------
# attempts: tries per target cell (a pick, or a round without a candidate for it).
# misses:   tries that did not fill it (the sample landed elsewhere / failed, or no candidate
#           while the cell was empty), cumulative across layers; a hit does not reset them.
# exhausted: cells dropped from the open set for good, in this layer and every later one
#           (:outside_hull on first occurrence, :missed after "Max misses" misses).
# dry:      rounds without a candidate for a cell that already holds samples, this layer.
# parked:   cells out of the open set until the next layer (after "Max dry rounds" dry rounds).
# picked:   cells that had at least one sample aimed at them.
struct GridFillCellState
    attempts::Dict{Tuple{Int,Int},Int}
    misses::Dict{Tuple{Int,Int},Int}
    exhausted::Dict{Tuple{Int,Int},Symbol}
    dry::Dict{Tuple{Int,Int},Int}
    parked::Set{Tuple{Int,Int}}
    picked::Set{Tuple{Int,Int}}
end

GridFillCellState() = GridFillCellState(Dict{Tuple{Int,Int},Int}(), Dict{Tuple{Int,Int},Int}(), Dict{Tuple{Int,Int},Symbol}(),
                                        Dict{Tuple{Int,Int},Int}(), Set{Tuple{Int,Int}}(), Set{Tuple{Int,Int}}())

is_exhausted(st::GridFillCellState, cell) = haskey(st.exhausted, cell)
# The cells exhausted for `reason` (:outside_hull or :missed), sorted
exhausted_cells(st::GridFillCellState, reason::Symbol) = sort([c for (c, r) in st.exhausted if r == reason])

# Returns the attempt number (1, 2, ...) for this cell
record_attempt!(st::GridFillCellState, cell) = (st.attempts[cell] = get(st.attempts, cell, 0) + 1)

# Returns true if this miss exhausts the cell. A cell already at its quota (open = false) is
# not exhausted; its next miss in a later layer does that.
function record_miss!(st::GridFillCellState, cell, max_misses::Integer; open::Bool = true)
    st.misses[cell] = get(st.misses, cell, 0) + 1
    (open && st.misses[cell] >= max_misses && !is_exhausted(st, cell)) || return false
    st.exhausted[cell] = :missed
    return true
end

# A round without a candidate. An empty cell is charged a miss. A cell already holding samples
# is charged a dry round instead, and parked for this layer once it has max_dry of them.
function record_no_candidate!(st::GridFillCellState, cell, held::Integer, max_misses::Integer, max_dry::Integer)
    held > 0 || return record_miss!(st, cell, max_misses)
    st.dry[cell] = get(st.dry, cell, 0) + 1
    st.dry[cell] >= max_dry && push!(st.parked, cell)
    return false
end

# New layer: parked cells are tried again
unpark_all!(st::GridFillCellState) = (empty!(st.dry); empty!(st.parked); st)

# Exhausted cells that ended with no solved point and never had a sample aimed at them:
# :frontier if less than frontier_depth cells from the hull's lower chain, :out_of_reach if
# nearest its upper chain. Anything else stays unlabelled and counts as a real gap in coverage.
function label_unreached_cells(st::GridFillCellState, counts::AbstractDict, hull, g::Real, frontier_depth::Real)
    frontier, out_of_reach = Tuple{Int,Int}[], Tuple{Int,Int}[]
    for (c, reason) in st.exhausted
        (reason == :missed && get(counts, c, 0) == 0 && !(c in st.picked)) || continue
        e = hull_nearest_edge(hull, cell_centre(c, g))
        if !e.lower
            push!(out_of_reach, c)
        elseif e.depth / g < frontier_depth
            push!(frontier, c)
        end
    end
    return (frontier = sort(frontier), out_of_reach = sort(out_of_reach))
end

# Exhausts every cell whose candidate result says it lies outside the parents' cost hull
function mark_outside_hull!(st::GridFillCellState, results::AbstractVector)
    for r in results
        r.status == :outside_hull && (st.exhausted[r.cell] = :outside_hull)
    end
    return st
end

#---- Step 3: selection --------------------------------------------------------------------
# Scores take the candidates' current novelty and the pooled candidates; a larger score is
# picked first. novelty_score is the novelty itself; bracket_novelty_score weights it by the
# bracket width in cost-space units (an acquisition-style score).
novelty_score(nov, cands, ctx) = nov
function bracket_novelty_score(nov, cands, ctx)
    a = ctx.anchors
    width = (cands.ub_ev .- cands.lb_ev) ./ (a.C_R - a.C_E) .+ (cands.ub_cvar .- cands.lb_cvar) ./ (a.V_E - a.V_R)
    return nov .* width
end

# Pool the cell results into flat arrays (cell index per row).
function pool_candidates(results::Vector{GridFillCellResult})
    ok = [r for r in results if r.status == :ok]
    isempty(ok) && return nothing
    stack_rows(f) = reduce(vcat, [f(r) for r in ok])
    return (cell = reduce(vcat, [fill(r.cell, size(r.tri, 1)) for r in ok]), tri = stack_rows(r -> r.tri), W = stack_rows(r -> r.W),
            aim = stack_rows(r -> r.aim), X = stack_rows(r -> r.X), pred = stack_rows(r -> r.pred), novelty = stack_rows(r -> r.novelty),
            inv = stack_rows(r -> r.bracket.inv), ub_ev = stack_rows(r -> r.bracket.ub_ev), lb_ev = stack_rows(r -> r.bracket.lb_ev),
            mid_ev = stack_rows(r -> r.bracket.mid_ev), ub_cvar = stack_rows(r -> r.bracket.ub_cvar), lb_cvar = stack_rows(r -> r.bracket.lb_cvar),
            mid_cvar = stack_rows(r -> r.bracket.mid_cvar))
end

# Greedy selection with a per-cell quota (cell => picks still allowed): the candidate with the best
# score each time, counting every earlier pick as a plan. A pick shortens d_any for every candidate and
# d_cell for its own cell's. Returns (row, novelty at pick) in pick order, so every prefix is itself a
# well-spread design.
function select_gridfill(cands, ctx::GridFillContext, quota::AbstractDict, n::Int; score = novelty_score)
    cands === nothing && return Tuple{Int,Float64}[]
    quota = copy(quota)
    Y = cands.X ./ ctx.scale'
    d_any, d_cell = similar(cands.novelty), similar(cands.novelty)
    for cell in unique(cands.cell)
        rows = findall(==(cell), cands.cell)
        d_any[rows], d_cell[rows] = novelty_distances(ctx, cell, cands.X[rows, :])
    end
    picks = Tuple{Int,Float64}[]
    used = falses(length(d_any))          # a row is picked at most once, even if its cell has quota left
    while length(picks) < n
        nov = novelty.(d_any, d_cell)
        s = score(nov, cands, ctx)
        s = [get(quota, cands.cell[i], 0) > 0 && !used[i] ? s[i] : -Inf for i in eachindex(s)]
        i = argmax(s)
        isfinite(s[i]) || break
        used[i] = true
        push!(picks, (i, nov[i]))
        quota[cands.cell[i]] -= 1
        to_pick = vec(pairwise_distances(Y, Y[i:i, :]))
        same_cell = cands.cell .== Ref(cands.cell[i])
        d_any .= min.(d_any, to_pick)
        d_cell[same_cell] .= min.(d_cell[same_cell], to_pick[same_cell])
    end
    return picks
end
