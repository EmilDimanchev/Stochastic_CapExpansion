using LinearAlgebra, Random, Statistics, JuMP, DataFrames, CSV, Printf

#==========================================================================================

Certified coverage of the near-optimal set (docs/coverage_measure.pdf)

The near-optimal set P = {x ∈ X : g_i(x) <= δ_i} is the set of plans within the MGA budget(s).
Exploration gives solved plans but not how much of P they cover. This file brackets P between
  inner  L = conv(V), V the verified plans: plans whose subproblems were all solved, so their
         true costs and true budget values g(x) are known, and whose g(x) <= δ. L ⊆ P (P is convex).
  outer  U = {x ∈ X : ĝ(x) <= δ}, ĝ the budget evaluated with the cut model: each block's cost
         replaced by its best cut. Cuts under-estimate operating cost and E[·] and CVaR are
         monotone, so ĝ <= g and P ⊆ U. Any subset of the cuts still gives a valid (looser) U.
and compares them along directions n with support functions
  h_L(n) = max over verified plans of n·x        (a matrix-vector product)
  h_U(n) = max n·x over U                        (one LP: the master with the budget row and the
                                                  cuts, and no subproblem solves)
so that h_L <= h_P <= h_U. The width along n is w(n) = h(n) + h(-n).

How the outer LPs are solved (CoverageLP). At 16 zones the bank holds 1-4.5M cuts of 374
coefficients, far too many rows for one LP that holds them all. Each LP starts from the cuts that
are best at the verified plan furthest along n, then adds violated cuts from the bank, one per
subproblem per round, the way the master's separate! restores archived cuts. Any subset of the cuts
gives an LP over a superset of U, so a support value found with fewer cuts, even when separation stops
at "Max separation rounds", is still an upper bound on h_U: stopping early only loosens the outer set.
With workers (outer_supports), the bank goes to them once in shared memory (SharedCutBank), each worker
builds one CoverageLP, and the directions are handed out one at a time to whichever worker is free.

What the report holds (coverage_report):
  ρ(n)      w_L(n)/w_U(n): a certified lower bound on the share of P's width along n that the
            verified plans already span
  WC        Σ_k w_L(n_k) / Σ_k w_U(n_k) over N random unit directions in scaled coordinates, with
            a bootstrap standard error over the directions. Behaves like the d-th root of the
            volume ratio vol(L)/vol(U), so it means the same in any dimension
  max gap   max_k (h_U(n_k) − h_L(n_k)), scaled units: a LOWER estimate of the Hausdorff distance
            between L and U (the true one is a max over every direction, which sampling can miss)
  ranges    n = ±e_r for every capacity r and n = ±(indicator) for each technology summed over
            zones: inner range ⊆ true range ⊆ outer range, in MW, labelled must-have /
            must-avoid / undetermined (range_label)
  next      the test directions ranked by relative gap (h_U − h_L)/w_U, for the next MGA solves:
            an MGA solve that maximizes n·x closes the gap along n (note, Proposition 7)

Scaled coordinates: z = (x − x̄)/σ, with σ_r the spread of capacity r across the anchor plans (as in
direction_queues). A unit direction ν in z is n = ν./σ in x; x̄ cancels from every width and gap, so
it is never needed. Capacities with σ_r = 0 get no weight in the random directions.

Units. The outer LP is built by build_planning_model, so it is in the master's units: costs divided
by settings["Scaling factor cost"], capacities in MW. Cuts come in as a CutBank (gridfill_bounds.jl),
which is in $ and $/MW, and are divided by the scaling factor as they are added (add_coverage_cuts!).
Budget values (left-hand sides and δ) are always in the master's units.

Budgets. A budget spec is the Dict the master keeps for its budget rows (add_budget_constraint_bendersMP's
existing_budgets): budget type => right-hand side, or for "Transformed" a Dict with "budget",
"transform_sys" and "transform_cvar" ("System_Weighted_CVaR": a Dict with "budget" and "w"). The rows
and the true values of a plan both use BUDGET_CONSTRAINTS' left-hand sides, so they are the same formula.

Terms: plan, cut, CutBank, group (one per subproblem, g = s + (b−1)·S) as in gradient_bank.jl.

==========================================================================================#

# A capacity at or below this (MW) counts as zero in the range labels. The master's capacities
# have a floor of 1e-5 MW (build_planning_model), so an exact 0 test would never fire.
const COVERAGE_ZERO_MW = 1e-3

#---- Budgets ----------------------------------------------------------------------------------

# Right-hand side and parameters (the `p` of BUDGET_CONSTRAINTS' lhs) of one budget spec entry
function budget_rhs_params(budget_type::AbstractString, entry)
    none = (w = NaN, transform_sys = NaN, transform_cvar = NaN)
    if budget_type == "Transformed"
        return Float64(entry["budget"]), merge(none, (transform_sys = Float64(entry["transform_sys"]), transform_cvar = Float64(entry["transform_cvar"])))
    elseif budget_type == "System_Weighted_CVaR"
        return Float64(entry["budget"]), merge(none, (w = Float64(entry["w"]),))
    else
        return Float64(entry), none
    end
end

# Every budget's left-hand side for the cost totals inv (investment), ev (expected operating cost)
# and cvar (CVaR of operating cost), all in the master's units, next to its right-hand side.
# BUDGET_CONSTRAINTS' lhs reads its terms as MP[:inv_cost] etc., so a Dict of numbers under the
# same keys evaluates the master's own formula.
function budget_values(budgets::AbstractDict, inv::Real, ev::Real, cvar::Real)
    terms = Dict(:inv_cost => inv, :expected_alpha => ev, :cvar_term => cvar, :exp_sys_cost => inv + ev)
    return Dict(budget_type => begin
                    rhs, params = budget_rhs_params(budget_type, entry)
                    (lhs = budget_constraint(budget_type).lhs(terms, params), rhs = rhs)
                end for (budget_type, entry) in budgets)
end

# The true budget values g(x) of a solved plan, from its own per-scenario costs θ (never the master's
# estimate). Investment cost is recomputed from x, the same expression as the master's inv_cost.
function plan_budget_values(fs::FinalSolve, budgets::AbstractDict, inputs::Dict, settings::Dict)
    scale, Ψ = settings["Scaling factor cost"], settings["Value-at-Risk percent"]
    inv, _ = investment_cost(fs.x, inputs)
    return budget_values(budgets, inv / scale, solve_ev(fs) / scale, solve_cvar(fs, Ψ) / scale)
end

# The cut model's budget values ĝ(x): each block's cost is its best cut (at least 0, as the master's
# alpha >= 0), a scenario's is the sum over blocks, then E and CVaR as for a solved plan. This is the
# minimum of each budget row over (alpha, u, ζ) at fixed x (note, Proposition 3b), so x is in U
# exactly when every value is within its right-hand side.
cut_model_budget_values(cuts::CutBank, x::AbstractVector, p::AbstractVector, budgets::AbstractDict, inputs::Dict, settings::Dict) =
    floor_budget_values(vec(cut_floors(cuts, reshape(x, :, 1))), x, p, budgets, inputs, settings)

# The cut model's per-scenario cost at each column of X (S × m): each block's best cut, at least 0 (the
# master's alpha >= 0), summed over the scenario's blocks. One matrix product per subproblem group for
# all the plans at once.
cut_floors(cuts::CutBank, X::AbstractMatrix) = sum_over_blocks(max.(0.0, group_cut_values(cuts, X)), cuts.n_blocks)

# ĝ(x) from the cut model's per-scenario costs `floors` at x (a column of cut_floors)
function floor_budget_values(floors::AbstractVector, x::AbstractVector, p::AbstractVector, budgets::AbstractDict,
                             inputs::Dict, settings::Dict)
    scale, Ψ = settings["Scaling factor cost"], settings["Value-at-Risk percent"]
    pn = p ./ sum(p)
    ev = dot(pn, floors)
    cvar = dot(cvar_tail_weights(floors, pn, Ψ), floors) / Ψ
    inv, _ = investment_cost(x, inputs)
    return budget_values(budgets, inv / scale, ev / scale, cvar / scale)
end

# The budget spec with every right-hand side δ raised to δ + tol·max(1, |δ|): the near-optimal set
# P(δ + ε). A final MGA iterate meets its budget for the cut model only, so its true value can be over δ
# by up to the Benders gap. Such a plan is in P(δ + ε) but not in P(δ), so to count it the measure is of
# the larger set, with the outer LP's rows raised by the same ε (note, Section 2). tol = 0: P(δ) itself.
function relax_budgets(budgets::AbstractDict, tol::Real)
    tol == 0 && return budgets
    raise(δ) = δ + tol * max(1.0, abs(δ))
    return Dict{String,Any}(budget_type => entry isa AbstractDict ? merge(entry, Dict("budget" => raise(entry["budget"]))) : raise(entry)
                            for (budget_type, entry) in budgets)
end

# ε of relax_budgets: "Budget tolerance", or with null the tolerance an MGA solve accepts its plan at
# (budgets_met: (cost − δ)/|δ| within the larger of "Budget convergence tolerance" and "Convergence
# tolerance"). Every plan the MGA accepted as meeting its budget is then in the inner set.
coverage_budget_tolerance(cfg::AbstractDict, settings::AbstractDict) =
    something(cfg["Budget tolerance"], max(settings["Budget convergence tolerance"], settings["Convergence tolerance"]))

# Largest excess of any budget value over its right-hand side, each relative to max(1, |rhs|)
max_budget_excess(budget_values::AbstractDict) = maximum((v.lhs - v.rhs) / max(1.0, abs(v.rhs)) for v in values(budget_values))

#---- Inner set: verified plans ----------------------------------------------------------------

# The plans that make up L, as columns of X, plus every plan left out and why. A plan is verified
# when all its subproblems solved (fs.ok) and its true budget values are within the right-hand sides,
# up to `tol` relative to max(1, |rhs|). The default only absorbs rounding: the Transformed budget puts
# the two extreme anchors exactly on δ, and they come out over it by ~1e-16. To admit final MGA iterates
# over the budget by their Benders gap, relax the budget instead (relax_budgets), so U is raised with it.
function verified_plans(solves::AbstractVector, budgets::AbstractDict, inputs::Dict, settings::Dict; tol::Real = 1e-9)
    keep, rejected = Int[], NamedTuple{(:name, :reason, :excess), Tuple{String, String, Float64}}[]
    for (i, fs) in enumerate(solves)
        if !fs.ok
            push!(rejected, (name = fs.name, reason = "a subproblem did not solve", excess = NaN))
            continue
        end
        excess = max_budget_excess(plan_budget_values(fs, budgets, inputs, settings))
        if excess <= tol
            push!(keep, i)
        else
            push!(rejected, (name = fs.name, reason = "over budget", excess = excess))
        end
    end
    X = isempty(keep) ? zeros(length(solves[1].x), 0) : reduce(hcat, [solves[i].x for i in keep])
    return (X = X, names = [solves[i].name for i in keep], rejected = rejected)
end

# How far the cut model sits above the true cost at solved plans: the largest (floor − θ)/max(1, |θ|)
# over plans and scenarios. Cuts are lower bounds, so this is 0 up to rounding. A positive value means
# a cut is invalid somewhere: float32 storage, or cuts from another model or in other units.
function cut_validity_excess(cuts::CutBank, solves::AbstractVector)
    ok = filter(fs -> fs.ok, solves)
    isempty(ok) && return 0.0
    return floor_validity_excess(cut_floors(cuts, reduce(hcat, [fs.x for fs in ok])), ok)
end

# The same from floors already computed at the solves' plans (column j of `floors` at ok_solves[j].x)
floor_validity_excess(floors::AbstractMatrix, ok_solves::AbstractVector) =
    maximum(maximum((floors[:, j] .- fs.θ) ./ max.(1.0, abs.(fs.θ))) for (j, fs) in enumerate(ok_solves))

#---- Outer set: the master LP over U ----------------------------------------------------------

# The LP of U: the master's capacity variables and bounds (X), one cost estimate alpha per subproblem
# with every cut in `cuts`, the CVaR rows (u, ζ tied to the alphas) and one row per budget in `budgets`.
# Built from scratch with build_planning_model and add_risk_terms!, so X and the CVaR rows are exactly
# the master's, and nothing else a running master carries is in it: no level-set row, no wing caps
# (unless they are in `budgets`), no objective-bound rows. Every row is valid for P, so U ⊇ P.
# Before any cut is added: CoverageLP adds them as they are needed. `cuts` only checks that the bank
# fits this master. threads: Gurobi threads (nothing: the master's).
function outer_base_model(inputs::Dict, settings::Dict, cuts::CutBank, budgets::AbstractDict; threads = nothing)
    # The risk flag makes build_planning_model add the CVaR rows; the budget rows need cvar_term
    MP = build_planning_model(inputs, merge(settings, Dict("Risk aversion flag" => true)))
    length(cuts.a) == length(MP[:alpha]) ||
        error("outer_base_model: the cuts have $(length(cuts.a)) subproblem groups, the master $(length(MP[:alpha])) (scenarios × blocks). They come from another model or scenario set.")
    cut_dimension(cuts) == length(MP[:x]) + length(MP[:x_line]) ||
        error("outer_base_model: the cuts are in $(cut_dimension(cuts)) capacities, the master has $(length(MP[:x]) + length(MP[:x_line])).")
    coverage_optimizer!(MP, settings; threads = threads)
    for (budget_type, entry) in budgets
        rhs, params = budget_rhs_params(budget_type, entry)
        spec = budget_constraint(budget_type)
        MP[spec.name] = @constraint(MP, spec.lhs(MP, params) <= rhs, base_name = string(spec.name))
    end
    return MP
end

# Adds cuts keep[g] of each group g (every cut when keep is nothing): for group g (alpha[g],
# column-major over (s,f,k,b)) and its cut a + Gᵀx,
#     alpha[g] − (G/scale)ᵀ[x; x_line] >= a/scale
# the same row add_optimality_cuts! writes. One MOI call per group, without row names: at 16 zones a
# million named JuMP rows would take far longer than the LPs (see add_cut_rows!).
function add_coverage_cuts!(MP::Model, cuts::CutBank, settings::Dict, keep = nothing)
    scale = settings["Scaling factor cost"]
    x_index = index.(vcat(vec(MP[:x]), vec(MP[:x_line])))
    alpha_index = index.(vec(MP[:alpha]))
    solver = backend(MP)
    for g in eachindex(cuts.a)
        cols = keep === nothing ? eachindex(cuts.a[g]) : keep[g]
        isempty(cols) && continue
        G = cuts.G[g]
        functions = [MOI.ScalarAffineFunction(
                         push!([MOI.ScalarAffineTerm(-G[i, j] / scale, x_index[i]) for i in axes(G, 1) if G[i, j] != 0],
                               MOI.ScalarAffineTerm(1.0, alpha_index[g])), 0.0) for j in cols]
        MOI.add_constraints(solver, functions, MOI.GreaterThan.(cuts.a[g][cols] ./ scale))
    end
    MP.is_model_dirty = true
    return MP
end

# Solver settings for the support LPs. The master's own tolerances (1e-3, master_highs_optimizer and
# master_gurobi_attributes) are loose for a bound: an optimality tolerance of 1e-3 can stop short of
# the maximum, which would make h_U too small. HiGHS: dual simplex at default tolerances (1e-7), which
# warm-starts from the previous basis when only the objective changes. Gurobi: the master's attributes
# (threads, concurrent method, warm start) with tolerances of 1e-6. With `threads` (one LP per worker:
# 1), Gurobi gets that many threads and picks its own method: the concurrent method needs a thread per
# algorithm, and after a new objective or new cuts its automatic choice warm-starts simplex.
function coverage_optimizer!(MP::Model, settings::Dict; threads = nothing)
    if settings["Solver"] == "HiGHS"
        set_optimizer(MP, optimizer_with_attributes(HiGHS.Optimizer, "solver" => "simplex"))
    elseif settings["Solver"] == "Gurobi"
        set_optimizer(MP, gurobi_optimizer)
        set_gurobi_attributes!(MP, master_gurobi_attributes(settings))
        set_gurobi_attributes!(MP, ["FeasibilityTol" => 1e-6, "OptimalityTol" => 1e-6])
        threads === nothing || set_gurobi_attributes!(MP, ["Threads" => threads, "Method" => -1])
    else
        error("coverage_optimizer!: unknown Solver $(repr(settings["Solver"])).")
    end
    set_silent(MP)
    return MP
end

# The master's capacity variables in [x; x_line] order (the order of every plan and direction)
capacity_variables(MP::Model) = vcat(vec(MP[:x]), vec(MP[:x_line]))

# h_L(n) = max n·x over the verified plans (columns of Xv)
support_inner(Xv::AbstractMatrix, n::AbstractVector) = maximum(Xv' * n)

#---- Outer LPs with lazy cuts -----------------------------------------------------------------

# One outer LP that holds only some of the bank's cuts and adds the others when they are violated
mutable struct CoverageLP
    MP::Model                      # outer_base_model plus the cuts added so far
    cuts::CutBank                  # the bank searched for violated cuts (views of shared memory on a worker)
    in_model::Vector{BitVector}    # per group: which of its cuts are rows of MP
    x::Vector{VariableRef}         # capacities, [x; x_line]
    alpha::Vector{VariableRef}     # one per group, column-major over (s,f,k,b)
    scale::Float64                 # "Scaling factor cost": the bank is in $, MP in $/scale
    tol::Float64                   # "Separation tolerance"
    max_rounds::Int                # "Max separation rounds"
    settings::Dict
end

function CoverageLP(inputs::Dict, settings::Dict, cuts::CutBank, budgets::AbstractDict;
                    tol::Real = 1e-6, max_rounds::Integer = 100, threads = nothing)
    MP = outer_base_model(inputs, settings, cuts, budgets; threads = threads)
    return CoverageLP(MP, cuts, [falses(length(a)) for a in cuts.a], capacity_variables(MP), vec(MP[:alpha]),
                      settings["Scaling factor cost"], tol, max_rounds, settings)
end

n_rows(lp::CoverageLP) = sum(count, lp.in_model)    # cuts in the LP

# Adds cuts picks[g] of each group, skipping any already in the LP. Returns how many were added.
function add_cuts!(lp::CoverageLP, picks::AbstractVector)
    keep = [filter(j -> !lp.in_model[g][j], unique(picks[g])) for g in eachindex(picks)]
    added = sum(length, keep)
    added == 0 && return 0
    add_coverage_cuts!(lp.MP, lp.cuts, lp.settings, keep)
    for g in eachindex(keep)
        lp.in_model[g][keep[g]] .= true
    end
    return added
end

# Each group's best cut at capacities x: its index and value (in $), or (0, -Inf) for a group without cuts
function best_cuts(cuts::CutBank, x::AbstractVector)
    best = Vector{Tuple{Int, Float64}}(undef, length(cuts.a))
    for g in eachindex(cuts.a)
        if isempty(cuts.a[g])
            best[g] = (0, -Inf)
        else
            v, j = findmax(cuts.a[g] .+ cuts.G[g]' * x)
            best[g] = (j, v)
        end
    end
    return best
end

# The cuts violated at the LP's solution: per group, its best cut at x when that cut is above alpha[g]
# by more than tol·max(1, |value|) (scaled units, like separate!'s test) and not in the LP already. A cut
# already in the LP can look violated by the solver's own feasibility tolerance; it is never added twice.
function violated_cuts(lp::CoverageLP, x::AbstractVector, alpha::AbstractVector)
    picks = [Int[] for _ in lp.cuts.a]
    for (g, (j, v)) in enumerate(best_cuts(lp.cuts, x))
        j == 0 && continue
        value = v / lp.scale
        value - alpha[g] > lp.tol * max(1.0, abs(value)) && !lp.in_model[g][j] && push!(picks[g], j)
    end
    return picks
end

# h_U(n) with lazy cuts: first adds the best cuts at `seed` (a plan near the optimum along n: the
# verified plan furthest along it), then solves, adds the violated cuts and solves again until none is
# violated or max_rounds rounds have run. Cuts stay in the LP for the next direction. The value is an
# upper bound on h_U whenever it stops (every LP is over a superset of U); `capped` says separation hit
# max_rounds with cuts still violated, so the bound may be loose there.
function support_outer!(lp::CoverageLP, n::AbstractVector; seed = nothing)
    t = 0.0
    added = seed === nothing ? 0 : add_cuts!(lp, [j == 0 ? Int[] : [j] for (j, _) in best_cuts(lp.cuts, seed)])
    @objective(lp.MP, Max, sum(n[i] * lp.x[i] for i in eachindex(n) if n[i] != 0; init = AffExpr(0.0)))
    rounds, capped = 0, false
    local h, xv
    while true
        t += @elapsed optimize!(lp.MP)
        termination_status(lp.MP) == MOI.OPTIMAL ||
            error("support_outer!: the outer LP ended with $(termination_status(lp.MP)). INFEASIBLE means no plan meets the budget even under the cut model.")
        # Read the solution before adding rows: JuMP has no values for a model changed since its last solve
        h, xv = objective_value(lp.MP), value.(lp.x)
        picks = violated_cuts(lp, xv, value.(lp.alpha))
        all(isempty, picks) && break
        if rounds == lp.max_rounds
            capped = true    # h is from an LP without these cuts: still an upper bound, maybe a loose one
            break
        end
        added += add_cuts!(lp, picks)
        rounds += 1
    end
    return (h = h, x = xv, time = t, rounds = rounds, added = added, rows = n_rows(lp), capped = capped)
end

#---- Outer LPs on the workers -----------------------------------------------------------------
# One CoverageLP per worker, living in a worker global for one call of outer_supports and cleared
# after it (as GRIDFILL_WORKER_CTX). The bank reaches the workers once, in shared memory.
const COVERAGE_WORKER_LP = Ref{Any}(nothing)

# Worker side: build this worker's LP on the shared bank. inputs === nothing: use the inputs this
# worker's subproblems were built with (WORKER_DATA_CACHE), so they aren't sent again.
function _set_coverage_lp!(shared::SharedCutBank, budgets, settings, inputs, tol, max_rounds)
    inputs === nothing && (inputs = WORKER_DATA_CACHE[:inputs])
    COVERAGE_WORKER_LP[] = CoverageLP(inputs, settings, local_cut_bank(shared), budgets; tol = tol, max_rounds = max_rounds, threads = 1)
    return nothing
end
_clear_coverage_lp!() = (COVERAGE_WORKER_LP[] = nothing; nothing)
_support_on_worker(n, seed) = support_outer!(COVERAGE_WORKER_LP[], n; seed = seed)

"""
    outer_supports(D, seeds, cuts, budgets, inputs, settings; tol, max_rounds, pids, inputs_on_workers)

h_U along every column of `D`, with `seeds[:, k]` the plan whose best cuts start direction k.
Returns one NamedTuple per direction (h, x, time, rounds, added, rows, capped; see support_outer!) and
the setup time (LP build, and the shared copy of the bank with workers).
- `pids` empty: one CoverageLP on this process. Otherwise one per worker in `pids` (all on this machine),
  each taking the next direction when it is free. `inputs_on_workers`: the workers already hold these
  inputs (their subproblems were built from them), so they aren't sent.
"""
function outer_supports(D::AbstractMatrix, seeds::AbstractMatrix, cuts::CutBank, budgets::AbstractDict, inputs::Dict, settings::Dict;
                        tol::Real = 1e-6, max_rounds::Integer = 100,
                        pids::AbstractVector{<:Integer} = Int[], inputs_on_workers::Bool = false)
    K = size(D, 2)
    if isempty(pids)
        t_setup = @elapsed lp = CoverageLP(inputs, settings, cuts, budgets; tol = tol, max_rounds = max_rounds)
        return [support_outer!(lp, D[:, k]; seed = seeds[:, k]) for k in 1:K], t_setup
    end
    results = Vector{Any}(undef, K)
    shared = nothing
    t_setup = 0.0
    try
        t_setup = @elapsed begin
            shared = SharedCutBank(cuts, pids)
            sent = inputs_on_workers ? nothing : inputs
            @sync for pid in pids
                @async remotecall_wait(_set_coverage_lp!, pid, shared, budgets, settings, sent, tol, max_rounds)
            end
        end
        # A local queue of direction numbers: each worker's task takes the next one when its LP is free
        queue = Channel{Int}(K)
        foreach(k -> put!(queue, k), 1:K)
        close(queue)
        @sync for pid in pids
            @async for k in queue
                results[k] = remotecall_fetch(_support_on_worker, pid, D[:, k], seeds[:, k])
            end
        end
    finally
        @sync for pid in pids
            @async remotecall_wait(_clear_coverage_lp!, pid)
        end
        shared === nothing || release!(shared)
        release_freed_memory!()    # every worker drops its LP and its mapping of the shared bank
    end
    return results, t_setup
end

#---- Directions -------------------------------------------------------------------------------

# σ_r: how much capacity r differs across the anchor plans (columns of X_anchor), as in
# run_mga_on_masters!'s spread for direction_queues
anchor_spread(X_anchor::AbstractMatrix) = vec(maximum(X_anchor; dims = 2) .- minimum(X_anchor; dims = 2))

# N directions in x, one per column: n = ν./σ for ν a unit vector over the m capacities with σ > 0 (zero
# weight on the others). A support value along n is then in units of σ. The ν come in orthogonal blocks of
# up to m: the Q of a QR of an m × m Gaussian matrix, its columns' signs fixed by R's diagonal, is a
# uniformly random rotation, so each ν is uniform on the sphere (WC stays unbiased) while the directions
# in a block are mutually orthogonal, which spreads them better than independent draws. Directions from
# column m + 1 on start a new, independent block.
function random_directions(σ::AbstractVector, N::Integer, rng::AbstractRNG)
    active = findall(>(0), σ)
    isempty(active) && error("random_directions: every capacity has the same value in every anchor plan, so there is no scale to sample in.")
    m = length(active)
    D = zeros(length(σ), N)
    for start in 1:m:N
        F = qr(randn(rng, m, m))
        Q = Matrix(F.Q) .* sign.(diag(F.R))'
        cols = start:min(start + m - 1, N)
        D[active, cols] = Q[:, 1:length(cols)] ./ σ[active]
    end
    return D
end

#---- Guided picks -----------------------------------------------------------------------------

"""
    guided_picks(report, k; max_similarity)

Rows of `report.directions` (ranked by relative gap) for the next k guided MGA solves. The largest gaps
first, but a candidate is skipped while the plan its outer LP reached (the maximizer of n·x over U)
points the same way as an earlier pick's, seen from the verified plans' centre in scaled coordinates:
cosine above `max_similarity`. Orthogonal directions can still share one vertex of U, and two MGA solves
aimed at the same vertex mostly find the same plan. When fewer than k candidates pass, the skipped ones
fill the rest in rank order. `report`: a run_coverage report (directions, outer_x, n_directions, σ,
verified).

Returns (rows, skipped, filled): the rows picked, how many higher-ranked candidates were skipped as too
similar on the way, and how many of those then filled the round.
"""
function guided_picks(report, k::Integer; max_similarity::Real = 0.6)
    N, σ = report.n_directions, report.σ
    centre = vec(mean(report.verified.X; dims = 2))
    scaled(x) = [σ[r] > 0 ? (x[r] - centre[r]) / σ[r] : 0.0 for r in eachindex(σ)]
    unit(v) = (l = norm(v); l > 0 ? v ./ l : v)
    target(row) = unit(scaled(report.outer_x[:, report.directions.Direction[row] + (report.directions.Sign[row] == 1 ? 0 : N)]))
    picks, skipped, aims = Int[], Int[], Vector{Float64}[]
    for row in 1:nrow(report.directions)
        length(picks) == k && break
        aim = target(row)
        if any(dot(aim, a) > max_similarity for a in aims)
            push!(skipped, row)
        else
            push!(picks, row)
            push!(aims, aim)
        end
    end
    filled = min(length(skipped), k - length(picks))
    append!(picks, skipped[1:filled])
    return (rows = picks, skipped = length(skipped), filled = filled)
end

# WC = Σ w_L / Σ w_U over the sampled directions, and its bootstrap standard error: the spread of
# the same ratio over `samples` resamples of the directions with replacement.
function width_coverage(wL::AbstractVector, wU::AbstractVector; samples::Integer = 1000, rng::AbstractRNG = Xoshiro(0))
    N = length(wL)
    wc = sum(wL) / sum(wU)
    N < 2 && return (wc = wc, se = NaN)
    boot = [(idx = rand(rng, 1:N, N); sum(view(wL, idx)) / sum(view(wU, idx))) for _ in 1:samples]
    return (wc = wc, se = std(boot))
end

# Labels for a capacity or total with inner range [inner_min, inner_max] and outer range
# [outer_min, outer_max], all in MW (note, Corollary 2):
#   must-have     the outer lower bound is above zero: every near-optimal plan builds it
#   must-avoid    the outer upper bound is zero: no near-optimal plan builds it
#   undetermined  every verified plan builds it, but the cuts do not rule out plans that don't
#   untried       no verified plan builds it, but the cuts do not rule out plans that do
#   open          verified plans both build and avoid it
#   fixed         its lower and upper bounds are equal and above zero (an existing fleet that can't retire)
function range_label(inner_min, inner_max, outer_min, outer_max; fixed::Bool = false, tol::Real = COVERAGE_ZERO_MW)
    outer_max <= tol && return "must-avoid"
    fixed && return "fixed"
    outer_min > tol && return "must-have"
    inner_min > tol && return "undetermined"
    inner_max <= tol && return "untried"
    return "open"
end

# Technology totals: resource name (zone suffix removed, capacity_variable_metadata) => indicator over
# [x; x_line], for every technology in more than one zone, plus all line expansion together.
function technology_aggregates(inputs::Dict)
    resource = capacity_variable_metadata(inputs).resource
    groups = Dict{String, Vector{Float64}}()
    for tech in unique(resource)
        members = resource .== tech
        count(members) > 1 && (groups["Total " * tech] = Float64.(members))
    end
    return groups
end

#---- The report -------------------------------------------------------------------------------

"""
    coverage_report(outer, Xv, σ; names, fixed, aggregates, n_directions, ranges, bootstrap, rng)

Inner/outer comparison for the verified plans `Xv` (d × n), with directions scaled by `σ` (anchor_spread).
`outer(D, seeds)` returns h_U along every column of D (one NamedTuple per column with at least h and
time, as outer_supports), seeds[:, k] being the verified plan furthest along column k. Every direction
goes to it in one call, so workers can share them out. `names`: the d capacity names; `fixed`: which
capacities have equal bounds; `aggregates`: name => indicator vector, for the totals' ranges.
`n_directions` random directions (each two LPs, for n and −n), or the columns of `directions`; `ranges`
adds the ±e_r and ±aggregate LPs.

Returns a NamedTuple: wc, wc_se, max_gap (scaled units, a lower estimate of the Hausdorff distance),
n_directions, directions (a DataFrame, one row per direction and sign, ranked by relative gap, with the
direction's x coefficients), ranges (a DataFrame, one row per capacity and aggregate), lp_times (s per
direction, separation re-solves included), lp_results (outer's NamedTuples), setup_time, and outer_x:
the outer LPs' maximizers of the random directions (d × 2N, column k for n_k, N + k for −n_k).
"""
function coverage_report(outer, Xv::AbstractMatrix, σ::AbstractVector; names::AbstractVector{<:AbstractString},
                         fixed::AbstractVector{Bool} = falses(length(σ)), aggregates::AbstractDict = Dict{String, Vector{Float64}}(),
                         n_directions::Integer = 50, ranges::Bool = true, bootstrap::Integer = 1000,
                         rng::AbstractRNG = Xoshiro(0), zero_tol::Real = COVERAGE_ZERO_MW, directions = nothing)
    size(Xv, 2) > 0 || error("coverage_report: no verified plans, so there is no inner set.")
    d = length(σ)

    # Every LP direction, in one matrix: the random n, then −n, then ±(each capacity), then ±(each total).
    # `directions` (d × N, random_directions) replaces the random draw, e.g. a guided round's block of a pool.
    D = directions === nothing ? random_directions(σ, n_directions, rng) : Matrix{Float64}(directions)
    N = size(D, 2)
    range_specs = Tuple{String, String, Vector{Float64}, Bool}[]
    if ranges
        append!(range_specs, [(names[r], "capacity", Float64.(1:d .== r), fixed[r]) for r in 1:d])
        append!(range_specs, [(name, "total", aggregates[name], false) for name in sort!(collect(keys(aggregates)))])
    end
    all_dirs = hcat(D, -D, (hcat(n, -n) for (_, _, n, _) in range_specs)...)
    seeds = Xv[:, [argmax(Xv' * n) for n in eachcol(all_dirs)]]
    lp_results, setup_time = outer(all_dirs, seeds)
    h_all = [r.h for r in lp_results]
    hL_all = [support_inner(Xv, n) for n in eachcol(all_dirs)]

    # Random directions, both signs: N × 2, column 1 is n, 2 is −n
    hU, hL = reshape(h_all[1:2N], N, 2), reshape(hL_all[1:2N], N, 2)
    wU, wL = vec(sum(hU; dims = 2)), vec(sum(hL; dims = 2))
    wc = width_coverage(wL, wU; samples = bootstrap, rng = rng)
    gap = hU .- hL
    rel_gap = gap ./ max.(wU, eps())
    directions = DataFrame(Direction = repeat(1:N, 2), Sign = repeat([1, -1]; inner = N),
                           h_inner = vec(hL), h_outer = vec(hU), gap = vec(gap),
                           width_inner = repeat(wL, 2), width_outer = repeat(wU, 2), coverage = repeat(wL ./ wU, 2),
                           relative_gap = vec(rel_gap))
    # The direction itself, in x: maximize n·x (an MGA vector minimizes its coefficients·x, so its vector is −n)
    coeffs = hcat(D, -D)
    for i in 1:d
        directions[!, "n_" * names[i]] = coeffs[i, :]
    end
    sort!(directions, :relative_gap; rev = true)
    insertcols!(directions, 1, :Rank => 1:nrow(directions))

    # Ranges along ±e_r and ±aggregate, in MW: column 2N + 2i − 1 is +n of spec i, 2N + 2i is −n
    range_rows = DataFrame(Name = String[], Kind = String[], inner_min = Float64[], inner_max = Float64[],
                           outer_min = Float64[], outer_max = Float64[], Label = String[])
    for (i, (name, kind, _, is_fixed)) in enumerate(range_specs)
        up, down = 2N + 2i - 1, 2N + 2i
        lo_U, hi_U, lo_L, hi_L = -h_all[down], h_all[up], -hL_all[down], hL_all[up]
        push!(range_rows, (name, kind, lo_L, hi_L, lo_U, hi_U, range_label(lo_L, hi_L, lo_U, hi_U; fixed = is_fixed, tol = zero_tol)))
    end
    return (wc = wc.wc, wc_se = wc.se, max_gap = maximum(gap), n_directions = N, directions = directions, ranges = range_rows,
            lp_times = [r.time for r in lp_results], lp_results = lp_results, setup_time = setup_time,
            outer_x = reduce(hcat, [r.x for r in lp_results[1:2N]]))
end

#---- From a run's results ---------------------------------------------------------------------

"""
    run_coverage(solves, cuts, budgets, inputs, settings; anchors, cfg, rng, pids, inputs_on_workers)

The whole measure for a finished exploration: verified plans from `solves` (FinalSolves with their
own θ), the outer LPs from `cuts` (a CutBank in \$) and `budgets` (a budget spec), directions scaled by the
anchor plans (the solves named in `anchors`). `cfg` is the "Coverage settings" block; with a "Budget
tolerance" ε > 0 the set measured is P(δ + ε) (relax_budgets), on both sides (coverage_budget_tolerance
gives ε, by default the MGA solves' own). `pids`: workers for the outer LPs, one LP each (empty: on this
process); `inputs_on_workers`: they already hold `inputs` (see outer_supports). `directions`: test
directions to use instead of `cfg["Directions"]` random ones (coverage_report).

Returns the report, extended with the verified and rejected plans, the plans found outside U (should be
none), the cut validity excess at the solved plans, and the time of those checks.
"""
function run_coverage(solves::AbstractVector, cuts::CutBank, budgets::AbstractDict, inputs::Dict, settings::Dict;
                      anchors::AbstractVector{<:AbstractString}, cfg::AbstractDict, rng::AbstractRNG = Xoshiro(something(settings["Seed"], 0)),
                      pids::AbstractVector{<:Integer} = Int[], inputs_on_workers::Bool = false, directions = nothing)
    ε = coverage_budget_tolerance(cfg, settings)
    budgets = relax_budgets(budgets, ε)     # P(δ + ε): both sides use the same budget
    verified = verified_plans(solves, budgets, inputs, settings)
    anchor_x = [fs.x for fs in solves if fs.name in anchors]
    isempty(anchor_x) && error("run_coverage: none of the anchors $(anchors) is among the solves.")
    σ = anchor_spread(reduce(hcat, anchor_x))

    if cfg["Cut subset"] == "active"
        # Only the cuts that are some group's best at a solved plan: a smaller bank, still a valid U
        cuts = prune_cuts(cuts, reduce(hcat, [fs.x for fs in solves]))
    elseif cfg["Cut subset"] != "all"
        error("Coverage settings: unknown \"Cut subset\" $(repr(cfg["Cut subset"])). Use \"all\" or \"active\".")
    end

    # Checks, from the cut model at every solved plan in one pass (one matrix product per group):
    #   validity  no cut is above a solved plan's true cost (cuts are lower bounds)
    #   outside   every verified plan is in U (L ⊆ P ⊆ U); a plan outside means a cut or budget row is wrong
    # Neither changes the numbers; they certify that the bracket holds for this bank and budget.
    t_checks = @elapsed begin
        ok = filter(fs -> fs.ok, solves)
        floors = cut_floors(cuts, reduce(hcat, [fs.x for fs in ok]))
        validity = floor_validity_excess(floors, ok)
        column = Dict(fs.name => j for (j, fs) in enumerate(ok))
        p = solves[1].p
        outside = [(name = name, excess = max_budget_excess(floor_budget_values(floors[:, column[name]], x, p, budgets, inputs, settings)))
                   for (name, x) in zip(verified.names, eachcol(verified.X))]
        filter!(o -> o.excess > 1e-6, outside)
    end

    names = capacity_variable_names(inputs)
    fixed = vcat(inputs["Capacity lower bounds"] .>= inputs["Capacity upper bounds"], falses(inputs["Number of lines"]))
    outer(D, seeds) = outer_supports(D, seeds, cuts, budgets, inputs, settings; tol = cfg["Separation tolerance"],
                                     max_rounds = cfg["Max separation rounds"], pids = pids, inputs_on_workers = inputs_on_workers)
    report = coverage_report(outer, verified.X, σ; names = names, fixed = fixed, aggregates = technology_aggregates(inputs),
                             n_directions = cfg["Directions"], ranges = cfg["Ranges"], bootstrap = cfg["Bootstrap samples"],
                             rng = rng, directions = directions)
    return merge(report, (verified = verified, outside = outside, cut_validity = validity, n_cuts = n_cuts(cuts),
                          check_time = t_checks, n_workers = length(pids), σ = σ, budgets = budgets, ε = ε))
end

# Coverage_ranges.csv and Coverage_directions.csv in `folder`
function write_coverage_csvs(report, folder::AbstractString)
    mkpath(folder)
    CSV.write(joinpath(folder, "Coverage_ranges.csv"), report.ranges)
    CSV.write(joinpath(folder, "Coverage_directions.csv"), report.directions)
    return folder
end

# The run-log block: one COVERAGE| line with the headline numbers, then the plans left out of L, any
# plan outside U, and the label counts
function log_coverage(report)
    t, r = report.lp_times, report.lp_results
    @info(@sprintf("COVERAGE| budget δ + %.1e·|δ| | WC %.4f ± %.4f over %d directions | largest sampled gap %.3f σ (a lower estimate of the Hausdorff distance) | %d verified plans, %d left out | cut excess at plans %.2e",
                   report.ε, report.wc, report.wc_se, report.n_directions, report.max_gap, size(report.verified.X, 2), length(report.verified.rejected),
                   report.cut_validity))
    @info(@sprintf("COVERAGE| outer LPs: %d directions on %s | %d cuts in the bank, at most %d in an LP | separation: mean %.1f rounds, %d capped | checks %.2f s, setup %.2f s, LP mean %.3f s, max %.3f s, total %.1f s",
                   length(t), report.n_workers == 0 ? "this process" : "$(report.n_workers) workers", report.n_cuts, maximum(x.rows for x in r),
                   mean(x.rounds for x in r), count(x.capped for x in r), report.check_time, report.setup_time, mean(t), maximum(t), sum(t)))
    any(x.capped for x in r) && @warn("COVERAGE| separation stopped at \"Max separation rounds\" for $(count(x.capped for x in r)) directions: their outer values are valid but may be loose")
    for r in report.verified.rejected
        @info(@sprintf("COVERAGE| left out of L: %s (%s%s)", r.name, r.reason, isnan(r.excess) ? "" : @sprintf(", by %.2e of the budget", r.excess)))
    end
    for o in report.outside
        @warn(@sprintf("COVERAGE| verified plan %s is outside U by %.2e of the budget: a cut or budget row is wrong", o.name, o.excess))
    end
    if nrow(report.ranges) > 0
        counts = combine(groupby(report.ranges, :Label), nrow => :n)
        @info("COVERAGE| range labels: " * join(("$(row.Label) $(row.n)" for row in eachrow(counts)), ", "))
    end
end
