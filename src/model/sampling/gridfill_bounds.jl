using LinearAlgebra, Random, Statistics, JuMP, Distributed, SharedArrays

#==========================================================================================

GridFill: the per-subproblem cut bank and the op-cost bracket of a blend

Every subproblem solve at a capacity x_j gives one supporting hyperplane per subproblem
(scenario s × time block b, see subproblem_blocks),
    θ_{s,b}(x) >= θ_{s,b}(x_j) + β_{s,b}ᵀ (x − x_j) = a + gᵀx,
valid everywhere because each block's op cost is convex in capacity. A scenario's cost is the
sum of its blocks', so its floor is the sum over blocks of each block's best cut. Cuts are held
per subproblem, in groups g = s + (b−1)·S, from two sources:
  - the CutPool (live + archived optimality_cut_* rows of the master): every Benders
    iterate of every anchor / MGA / wing solve, not just the final ones;
  - FinalSolves: the bank's final solves and every evaluated GridFill sample.
All values are unscaled ($ and $/MW), in the [x; x_line] order of capacity_variable_names.

The run keeps one copy of these cuts, a CutTable (the cuts plus where each came from). GridFill
builds it, reads it through a CutBank that shares its arrays (table_cut_bank), appends every batch,
and hands it to the cut export. Once a FinalSolve's cuts are in the table its βb is freed
(release_block_gradients!), since the table's columns are those same gradients. At 16 zones that
one copy is ~13.5 GB, so every extra copy costs as much.

Bracket for a blend x = Σ w_j x_j of solved parents (θ_j their per-scenario costs):
  upper: θ_s(x) <= Σ w_j θ_{j,s} =: θ̄_s                  (convexity)
         EV <= p·θ̄,  CVaR <= CVaR(θ̄)  (tighter than Σ w_j CVaR_j)
  lower: θ_s(x) >= l_s := Σ_b max over the cuts of block b of scenario s
         EV >= p·l,  CVaR >= CVaR(l)  (CVaR is monotone in the scenario costs)
The aiming predictor is LB + f·(UB − LB) ("Aim fraction" f, see predicted_position); it is
never used as a label. The midpoint (f = 0.5) is kept as a lineage column.

==========================================================================================#

# V, M are Vector/Matrix for a bank built on this process, or views into shared memory for a
# read-only bank on a worker (local_cut_bank).
mutable struct CutBank{V<:AbstractVector{Float64}, M<:AbstractMatrix{Float64}}
    a::Vector{V}                   # per group (scenario × block): cut intercepts, $
    G::Vector{M}                   # per group: d × n_g cut gradients, $/MW
    n_blocks::Int                  # B; there are S·B groups, g = s + (b−1)·S
end

# A one-block bank from per-scenario intercepts and gradients, or an empty bank of S·n_blocks groups in d capacities
CutBank(a::Vector{Vector{Float64}}, G::Vector{<:AbstractMatrix}) = CutBank(a, Vector{Matrix{Float64}}(G), 1)
CutBank(S::Int, d::Int; n_blocks::Int = 1) = CutBank([Float64[] for _ in 1:S*n_blocks], [zeros(d, 0) for _ in 1:S*n_blocks], n_blocks)

n_cuts(cb::CutBank) = sum(length, cb.a)                    # over all groups
n_scenarios(cb::CutBank) = length(cb.a) ÷ cb.n_blocks      # S
cut_dimension(cb::CutBank) = size(cb.G[1], 1)              # d, the number of capacities

#---- One copy of a cut bank for every worker on this machine ------------------------------
# Sending a CutBank to each worker copies it once per worker: at 16 zones the pruned GridFill
# bank was ~3 GB (1M cuts × 373 capacities), × 64 workers ≈ 195 GB, which OOM-killed a run.
# A SharedCutBank holds every group's cuts in one shared-memory segment, column-concatenated
# in group order; serializing it to a worker sends only the handle, and each process maps the
# same pages. All pids must be on this machine (Distributed `-p` workers are).
struct SharedCutBank
    a::SharedVector{Float64}       # all intercepts, group by group
    G::SharedMatrix{Float64}       # d × (total cuts) gradients, same order
    offsets::Vector{Int}           # group g's cuts are columns offsets[g]+1 : offsets[g+1]
    n_blocks::Int
end

# Only the cuts in keep[g] of each group g (sorted indices, e.g. from pruned_cut_indices), copied
# straight into the segment, so the pruned bank never needs its own copy on this process's heap.
function SharedCutBank(cb::CutBank, keep::AbstractVector, pids::AbstractVector{<:Integer})
    length(keep) == length(cb.a) || error("SharedCutBank: $(length(keep)) keep lists for $(length(cb.a)) groups.")
    offsets = cumsum([0; length.(keep)])
    procs_ = unique([myid(); pids])
    a = SharedVector{Float64}(offsets[end]; pids = procs_)
    G = SharedMatrix{Float64}(cut_dimension(cb), offsets[end]; pids = procs_)
    a_local, G_local = sdata(a), sdata(G)
    for g in eachindex(cb.a)
        cols = offsets[g]+1:offsets[g+1]
        a_local[cols] = view(cb.a[g], keep[g])
        G_local[:, cols] = view(cb.G[g], :, keep[g])
    end
    return SharedCutBank(a, G, offsets, cb.n_blocks)
end

# Every cut of cb, in shared memory for `pids`
SharedCutBank(cb::CutBank, pids::AbstractVector{<:Integer}) = SharedCutBank(cb, [eachindex(a) for a in cb.a], pids)

n_cuts(sb::SharedCutBank) = sb.offsets[end]

# A CutBank of views into the shared segment (no copy), on whichever process calls it. Read only:
# add_final_solve!/add_pool_cuts! would replace the views with private matrices.
function local_cut_bank(sb::SharedCutBank)
    a, G = sdata(sb.a), sdata(sb.G)
    groups = [sb.offsets[g]+1:sb.offsets[g+1] for g in 1:length(sb.offsets)-1]
    return CutBank([view(a, cols) for cols in groups], [view(G, :, cols) for cols in groups], sb.n_blocks)
end

# Unmap the segment on this process now instead of at its next GC. Other processes keep their
# mappings until they drop their references and collect.
release!(sb::SharedCutBank) = (finalize(sb.a); finalize(sb.G); nothing)

# f(shared) with `cuts` (only cuts keep[g] of each group g, when given) in one shared-memory copy for
# `pids`, released afterwards whether f returns or throws. f stores what the workers keep on the bank
# (GridFill's context, the coverage LPs) and clears it before returning, so release_freed_memory! can
# have every process drop its mapping of the segment and return the freed pages.
function with_shared_cut_bank(f, cuts::CutBank, pids::AbstractVector{<:Integer}; keep = nothing)
    shared = keep === nothing ? SharedCutBank(cuts, pids) : SharedCutBank(cuts, keep, pids)
    try
        return f(shared)
    finally
        release!(shared)
        release_freed_memory!()    # blocking: every worker drops its references and returns freed pages
    end
end

# f(args...) on every process in `pids` at once, returning when all are done
function on_each_process(f, pids::AbstractVector{<:Integer}, args...)
    @sync for pid in pids
        @async remotecall_wait(f, pid, args...)
    end
    return nothing
end

# The cut of group g from a solve at fs.x: intercept θ_g(x_j) − gᵀx_j and slope g = βb[:, g]
function solve_cut(fs, g::Integer)
    grad = fs.βb[:, g]
    return fs.θb[g] - dot(grad, fs.x), grad
end

# One cut per subproblem from a solve at fs.x (only solves with gradients and all scenarios optimal),
# straight into a CutBank. The run's own cuts go through its CutTable (append_solves!); this is for
# building a small bank by hand (tests, checks).
function add_final_solve!(cb::CutBank, fs)
    (fs.ok && has_gradients(fs)) || return cb
    length(fs.θb) == length(cb.a) || error("add_final_solve!: $(fs.name) has $(length(fs.θb)) subproblems, the cut bank $(length(cb.a)) groups.")
    for g in eachindex(cb.a)
        a, grad = solve_cut(fs, g)
        push!(cb.a[g], a)
        cb.G[g] = hcat(cb.G[g], grad)
    end
    return cb
end

# Every optimality cut in the pool, live or archived, unscaled and in pool order. The master row is
#     c·alpha[s,f,k,b] + Σ a_r x_r + Σ a_l x_line_l >= b      (scaled by "Scaling factor cost")
# with c = 1 for an optimal subproblem (c = 0 rows carry no information and are skipped).
# alpha is the scaled op cost of block b of scenario (s,f,k), so θ_{s,b}(x) >= scale·(b − aᵀx)/c.
# Returns the cuts as (group, a, g, name), group = s + (b−1)·S over (s,f,k,b) column-major (the
# FinalSolve θb order), and the number of optimality rows skipped. slopes = false leaves every g
# empty, for when only the count of skipped rows is needed.
function pool_optimality_cuts(pool, MP::Model, settings::Dict; slopes::Bool = true)
    scale = settings["Scaling factor cost"]
    alpha = MP[:alpha]
    xvars = capacity_variables(MP)
    scen_of = Dict(alpha[I] => li for (li, I) in enumerate(CartesianIndices(size(alpha))))   # (s,f,k,b) column-major, same as θb
    pos_of = Dict(v => i for (i, v) in enumerate(xvars))
    d = length(xvars)
    cuts = NamedTuple{(:group, :a, :g, :name), Tuple{Int, Float64, Vector{Float64}, String}}[]
    skipped = 0
    function add_row!(terms, b, cut_name)
        s, c = 0, 0.0
        g = zeros(slopes ? d : 0)
        for (v, coef) in terms
            if haskey(scen_of, v)
                s, c = scen_of[v], coef
            elseif slopes && haskey(pos_of, v)
                g[pos_of[v]] = coef
            end
        end
        if s == 0 || c <= 0
            skipped += 1
            return
        end
        g .= -scale .* g ./ c    # in place, same arithmetic as before
        push!(cuts, (group = s, a = scale * b / c, g = g, name = cut_name))
    end
    for (n, con) in pool.live
        startswith(n, "optimality_cut_") || continue
        terms, b = cut_row(con)
        add_row!(((VariableRef(MP, term.variable), term.coefficient) for term in terms), b, n)
    end
    for j in eachindex(pool.names)
        (pool.alive[j] && startswith(pool.names[j], "optimality_cut_")) || continue
        row = Iterators.flatten((((pool.alpha_vars[pool.alpha_of[j]], pool.alpha_coeff[j]),), zip(pool.x_vars, cut_slopes(pool, j))))
        add_row!(row, pool.b[j], pool.names[j])
    end
    return cuts, skipped
end

#---- The run's cut store --------------------------------------------------------------------
# Cuts per subproblem group g = s + (b−1)·S (the CutBank and FinalSolve.θb order). Within a group the
# order is: pool cuts, then final solves in the order they were appended, so batch numbers never
# decrease along a group (cut_bank_before_batch relies on that).
struct CutTable
    alpha::Vector{Vector{Float64}}   # per group: K_g intercepts, $
    beta::Vector{Matrix{Float64}}    # per group: n × K_g slopes, $/MW
    source::Vector{Vector{Int}}      # per group: index into sources
    iteration::Vector{Vector{Int}}   # per group: Benders iteration (0 for a final solve)
    batch::Vector{Vector{Int}}       # per group: GridFill batch (0 for anything before GridFill)
    n_blocks::Int                    # B: groups are S·B
    sources::Vector{String}          # the solve (or Benders case) each cut came from
end

CutTable(n_groups::Int, n::Int, n_blocks::Int) =
    CutTable([Float64[] for _ in 1:n_groups], [zeros(n, 0) for _ in 1:n_groups], [Int[] for _ in 1:n_groups],
             [Int[] for _ in 1:n_groups], [Int[] for _ in 1:n_groups], n_blocks, String[])

n_table_cuts(t::CutTable) = sum(length, t.alpha)

# The table's cuts as a CutBank. Without masks it shares the table's arrays: nothing is copied, and
# cuts appended to the table later show up in the bank. With masks it copies the selected cuts.
table_cut_bank(table::CutTable) = CutBank(table.alpha, table.beta, table.n_blocks)
table_cut_bank(table::CutTable, masks) =
    CutBank([table.alpha[g][masks[g]] for g in eachindex(masks)], [table.beta[g][:, masks[g]] for g in eachindex(masks)], table.n_blocks)

# Cut names are optimality_cut_<case>_<iteration>_[s,f,k,b]; see add_optimality_cuts!.
function parse_cut_name(name::AbstractString)
    m = match(r"^optimality_cut_(.*)_(\d+)_\[", name)
    m === nothing && error("Unexpected cut name \"$name\"")
    return String(m.captures[1]), parse(Int, m.captures[2])
end

# Index of `label` in the table's sources, adding it if new
source_id!(ids::Dict{String,Int}, t::CutTable, label::AbstractString) =
    get!(ids, label) do
        push!(t.sources, label)
        length(t.sources)
    end

# Source label => its index in t.sources
source_ids(t::CutTable) = Dict(label => i for (i, label) in enumerate(t.sources))

# Appends cuts from pool_optimality_cuts (group, a, g, name), in their order. Each group's new slopes
# go into one preallocated matrix, so no per-cut copies are kept.
function append_pool_cuts!(t::CutTable, pool_cuts)
    n = size(t.beta[1], 1)
    counts = zeros(Int, length(t.alpha))
    foreach(cut -> counts[cut.group] += 1, pool_cuts)
    slopes = [Matrix{Float64}(undef, n, counts[g]) for g in eachindex(counts)]
    filled = zeros(Int, length(t.alpha))
    ids = source_ids(t)
    for cut in pool_cuts
        case, iteration = parse_cut_name(cut.name)
        g = cut.group
        isempty(t.batch[g]) || t.batch[g][end] == 0 || error("append_pool_cuts!: pool cuts must come before any GridFill batch.")
        filled[g] += 1
        slopes[g][:, filled[g]] = cut.g
        push!(t.alpha[g], cut.a); push!(t.source[g], source_id!(ids, t, case))
        push!(t.iteration[g], iteration); push!(t.batch[g], 0)
    end
    for g in eachindex(slopes)
        counts[g] > 0 && (t.beta[g] = hcat(t.beta[g], slopes[g]))
    end
    return t
end

# Every optimality cut in the pool (see pool_optimality_cuts), appended to the table.
function append_pool_cuts!(t::CutTable, pool, MP::Model, settings::Dict)
    length(t.alpha) == length(MP[:alpha]) || error("append_pool_cuts!: the cut table has $(length(t.alpha)) groups, the master $(length(MP[:alpha])) subproblems.")
    cuts, _ = pool_optimality_cuts(pool, MP, settings)
    append_pool_cuts!(t, cuts)
    @info("GridFill cut store: $(length(cuts)) optimality cuts taken from the cut pool ($(length(pool.live)) live, $(n_archived(pool)) archived cuts in the pool)")
    return t
end

# A FinalSolve whose cuts are in a CutTable can have its βb freed (release_block_gradients!). It is
# then 0 × 0, unlike the d × 0 of a solve that never had gradients, so it can't be added twice.
gradients_released(fs) = size(fs.βb) == (0, 0) && !isempty(fs.θb)
# Frees fs.βb (see gradients_released)
release_block_gradients!(fs) = (fs.βb = zeros(0, 0); fs)

# One cut per subproblem for each solve with gradients whose subproblems all solved, in order,
# tagged with its GridFill batch (one number for all, or one per solve). One hcat per group for the
# whole call: appending solve by solve copied every group's matrix each time, ~29 TiB of copies over a
# 16-zone GridFill. release = true frees each solve's βb once its cuts are in the table.
function append_solves!(t::CutTable, solves::AbstractVector, batch; release::Bool = false)
    batches = batch isa Integer ? fill(Int(batch), length(solves)) : collect(Int, batch)
    length(batches) == length(solves) || error("append_solves!: $(length(solves)) solves but $(length(batches)) batch numbers.")
    for fs in solves
        gradients_released(fs) && error("append_solves!: the cuts of $(fs.name) are already in a cut table (its βb was freed).")
    end
    use = [i for i in eachindex(solves) if solves[i].ok && has_gradients(solves[i])]
    isempty(use) && return t
    for i in use
        length(solves[i].θb) == length(t.alpha) || error("append_solves!: $(solves[i].name) has $(length(solves[i].θb)) subproblems, the cut table $(length(t.alpha)) groups.")
    end
    issorted(batches[use]) || error("append_solves!: batch numbers must not decrease along the solves.")
    isempty(t.batch[1]) || t.batch[1][end] <= batches[use[1]] || error("append_solves!: batch $(batches[use[1]]) comes after batch $(t.batch[1][end]).")
    ids = source_ids(t)
    src = [source_id!(ids, t, solves[i].name) for i in use]
    n = size(t.beta[1], 1)
    for g in eachindex(t.alpha)
        slopes = Matrix{Float64}(undef, n, length(use))
        for (j, i) in enumerate(use)
            a, grad = solve_cut(solves[i], g)
            slopes[:, j] = grad
            push!(t.alpha[g], a); push!(t.source[g], src[j]); push!(t.iteration[g], 0); push!(t.batch[g], batches[i])
        end
        t.beta[g] = hcat(t.beta[g], slopes)
    end
    release && foreach(i -> release_block_gradients!(solves[i]), use)
    return t
end

# The cut table of a run from scratch: pool cuts (from pool_optimality_cuts), then the bank's solves
# tagged with their GridFill batch. The same order GridFill builds its store in.
function collect_cut_table(pool_cuts, bank::AbstractVector, plan_batch::AbstractVector{Int})
    S, G, n = length(bank[1].θ), length(bank[1].θb), length(bank[1].x)
    t = CutTable(G, n, G ÷ S)
    append_pool_cuts!(t, pool_cuts)
    append_solves!(t, bank, plan_batch)
    return t
end

# Per-group cut maximum at each column of X (d × m): (S·B) × m. −Inf where a group has no cut.
function group_cut_values(cb::CutBank, X::AbstractMatrix)
    l = fill(-Inf, length(cb.a), size(X, 2))
    for g in eachindex(cb.a)
        isempty(cb.a[g]) && continue
        # a .+ Gᵀ X is n_g × m: every cut of group g at every point; the column max is the group's floor
        l[g, :] = vec(maximum(cb.a[g] .+ cb.G[g]' * X; dims = 1))
    end
    return l
end

# Each group's best cut at the single point x: (index, value) per group, (0, −Inf) for a group without
# cuts. The one-point case of group_cut_values plus active_cut_indices in one matrix-vector product per
# group: with X a d × 1 matrix those go through the matrix-matrix path and take ~3× as long, and asking
# for the index separately repeats the product (tests/coverage_tests.jl, "best cuts at one point").
function group_best_cuts(cb::CutBank, x::AbstractVector)
    best = Vector{Tuple{Int, Float64}}(undef, length(cb.a))
    for g in eachindex(cb.a)
        if isempty(cb.a[g])
            best[g] = (0, -Inf)
        else
            v, j = findmax(cb.a[g] .+ cb.G[g]' * x)
            best[g] = (j, v)
        end
    end
    return best
end

# Per-scenario floor at each column of X: S × m, the sum over a scenario's blocks of each block's
# best cut. −Inf where any block of the scenario has no cut. at_least: a floor on each block's value
# before the sum (0 for the master's cut model, where alpha >= 0; see coverage.jl).
cut_values(cb::CutBank, X::AbstractMatrix; at_least::Real = -Inf) = sum_over_blocks(max.(at_least, group_cut_values(cb, X)), cb.n_blocks)

# Per-group values (S·B × m, groups g = s + (b−1)·S) summed over each scenario's blocks: S × m
sum_over_blocks(l::AbstractMatrix, n_blocks::Integer) =
    dropdims(sum(reshape(l, size(l, 1) ÷ n_blocks, n_blocks, size(l, 2)); dims = 2); dims = 2)

# Keep, per group (scenario × block), only the cuts that attain the maximum at one of the reference
# points (columns of Xref). Any subset of cuts still gives a valid lower bound; keeping those active
# around the parents keeps the bound almost as tight at a fraction of the cost.
prune_cuts(cb::CutBank, Xref::AbstractMatrix) = subset_cuts(cb, pruned_cut_indices(cb, Xref))

# The kept cut indices of every group (what prune_cuts keeps), without copying any cuts. One
# evaluation buffer serves every group.
function pruned_cut_indices(cb::CutBank, Xref::AbstractMatrix)
    buffer = Matrix{Float64}(undef, maximum(length, cb.a; init = 0), min(size(Xref, 2), ACTIVE_CUT_CHUNK))
    return [isempty(cb.a[g]) ? Int[] : active_cut_indices(cb.a[g], cb.G[g], Xref; buffer = buffer) for g in eachindex(cb.a)]
end

# A new bank holding cuts keep[g] of each group g
function subset_cuts(cb::CutBank, keep::AbstractVector)
    out = empty_cut_bank(cb)
    for g in eachindex(cb.a)
        isempty(keep[g]) && continue
        out.a[g] = cb.a[g][keep[g]]
        out.G[g] = cb.G[g][:, keep[g]]
    end
    return out
end

# A bank with cb's groups and dimension but no cuts
empty_cut_bank(cb::CutBank) = CutBank(n_scenarios(cb), cut_dimension(cb); n_blocks = cb.n_blocks)

const ACTIVE_CUT_CHUNK = 500    # reference points evaluated at once: bounds the n_cuts × chunk buffer

# One group's cuts (intercepts a, slopes G: d × n_cuts) that attain the max at some column of Xref,
# sorted. The cut export's replay calls this per group on the workers, so it must stay exactly what
# prune_cuts does. The values a + Gᵀx go into `buffer` (at least n_cuts × ACTIVE_CUT_CHUNK, reused
# across calls): the same product and sum as a .+ G' * Xref[:, cols], without a new matrix per chunk.
# Over a 16-zone GridFill those temporaries were ~7 TiB of allocations on main.
function active_cut_indices(a::AbstractVector, G::AbstractMatrix, Xref::AbstractMatrix;
                            buffer::AbstractMatrix{Float64} = Matrix{Float64}(undef, length(a), min(size(Xref, 2), ACTIVE_CUT_CHUNK)))
    K = length(a)
    size(buffer, 1) >= K && size(buffer, 2) >= min(size(Xref, 2), ACTIVE_CUT_CHUNK) || error("active_cut_indices: buffer is $(size(buffer)), needs at least $K × $(min(size(Xref, 2), ACTIVE_CUT_CHUNK)).")
    keep = Int[]
    for cols in Iterators.partition(axes(Xref, 2), ACTIVE_CUT_CHUNK)
        V = view(buffer, 1:K, 1:length(cols))
        mul!(V, transpose(G), view(Xref, :, cols))
        V .= a .+ V
        append!(keep, vec(getindex.(argmax(V; dims = 1), 1)))
    end
    return unique!(sort!(keep))
end

# CVaR of each column of L (S × m) under probabilities p
cvar_columns(L::AbstractMatrix, p::AbstractVector, α::Real) = [dot(cvar_tail_weights(c, p, α), c) / α for c in eachcol(L)]

# Bracket for m blends at once. Θ: S × n parent op costs; inv: n investment costs; parents:
# m × 3 parent indices; W: m × 3 weights; X: d × m blended capacities.
# Returns a NamedTuple of m-vectors (ub/lb/mid for EV and CVaR, and the exact inv).
blend_bracket(cb::CutBank, Θ::AbstractMatrix, inv::AbstractVector, p::AbstractVector, α::Real,
              parents::AbstractMatrix{Int}, W::AbstractMatrix, X::AbstractMatrix) =
    bracket_from_floors(cut_values(cb, X), Θ, inv, p, α, parents, W)

# The same bracket from the per-scenario cut floors L (S × m) at the blends, already computed
# (the cut export's replay gets them from the workers).
function bracket_from_floors(L::AbstractMatrix, Θ::AbstractMatrix, inv::AbstractVector, p::AbstractVector, α::Real,
                             parents::AbstractMatrix{Int}, W::AbstractMatrix)
    m = size(parents, 1)
    pn = p ./ sum(p)
    θbar = zeros(size(Θ, 1), m)
    for i in 1:m, k in axes(parents, 2)
        θbar[:, i] .+= W[i, k] .* view(Θ, :, parents[i, k])
    end
    L = min.(L, θbar)                     # a cut can never exceed the true cost; guards numerical noise
    ub_ev, lb_ev = vec(pn' * θbar), vec(pn' * L)
    ub_cvar, lb_cvar = cvar_columns(θbar, pn, α), cvar_columns(L, pn, α)
    inv_b = [sum(W[i, k] * inv[parents[i, k]] for k in axes(parents, 2)) for i in 1:m]
    return (inv = inv_b, ub_ev = ub_ev, lb_ev = lb_ev, mid_ev = (ub_ev .+ lb_ev) ./ 2,
            ub_cvar = ub_cvar, lb_cvar = lb_cvar, mid_cvar = (ub_cvar .+ lb_cvar) ./ 2)
end
