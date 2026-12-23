#============================

Why coverage stays below 1: plans not found yet, or loose cuts?

WC (src/model/master/coverage.jl) compares how far the solved plans reach along a direction n (h_inner) with how
far the cuts allow (h_outer). The true reach h_P is in between, so a gap has two parts:
  missing  h_P - h_inner    plans the run did not find
  loose    h_outer - h_P    room the cuts allow but no plan within the budget reaches
An MGA solve along n finds h_P. This test takes a finished run (the reference), picks a few of the directions its
WC was measured on, and solves each one. The reference gives h_inner and h_outer (Coverage_directions.csv) and
the budget (its anchors' costs in the Summary), so only the anchors, for a first set of cuts, and one solve per
direction are new. Run functions: coverage_gap_test_* (experiments/runs/coverage_runs.jl).

The set. The reference measured P(δ + ε): plans up to ε over the budget δ, ε being its MGA convergence
tolerance (relax_budgets). The solves here therefore get δ + ε as their budget (gap_budget_offset), whatever they converge to.

Two bounds on h_P, because a converged MGA plan x* can itself be over the budget it was given, by up to
the tolerance it was solved to:
  above  n·x*, the master's optimum over the cuts (and h_outer, if that is lower)
  below  x* blended with a plan under the budget, just enough to meet the budget. Cost is convex in capacity,
         so the blend is within the budget. The best such plan of either run is used (and h_inner, if higher).

==============================#

const GAP_DIRECTIONS_FILE = "Gap_directions.csv"    # the directions solved: Random_<i> of the test run is row i
const GAP_SPLIT_FILE = "Gap_split.csv"

# A run's Summary CSV as (names, X, ev, cvar): one plan per row of the file, X (capacities × plans, MW), ev
# (Inv + EV) and cvar (operating CVaR), the two terms of the Transformed budget, in the master's units
function read_summary_plans(path::AbstractString, names::AbstractVector, scale::Real)
    df = CSV.read(path, DataFrame)
    missing_columns = setdiff(names, DataFrames.names(df))
    isempty(missing_columns) || error("$path has no column for $(length(missing_columns)) capacities, e.g. $(first(missing_columns)): it is from another case.")
    return (names = string.(df.Index), X = permutedims(Matrix{Float64}(df[:, names])),
            ev = Float64.(df.EV_SystemCost) ./ scale, cvar = Float64.(df.CVaR_OpCost) ./ scale)
end

# The costs that set a run's Transformed budget (mga_budget_spec), from its two extreme anchors
function summary_extreme_values(plans)
    extreme_values = Dict{Float64, Dict{String, Float64}}()
    for w in (0.0, 1.0)
        j = findfirst(==("Risk_Weight_$w"), plans.names)
        j === nothing && error("The reference Summary has no Risk_Weight_$w, which the budget is scaled by.")
        extreme_values[w] = Dict("CVaR" => plans.cvar[j], "System Expected" => plans.ev[j])
    end
    return extreme_values
end

# k random rows of a Coverage_directions.csv, whatever their gap, so their gaps stand for all of them
gap_test_rows(directions::DataFrame, k::Integer, rng::AbstractRNG) =
    k <= nrow(directions) ? randperm(rng, nrow(directions))[1:k] : error("Asked for $k directions, but the reference has $(nrow(directions)).")

# "Budget offset" that puts the MGA budget at δ + ε instead of δ, δ being the reference's budget
function gap_budget_offset(extreme_values::AbstractDict, budget_settings::AbstractDict, ε::Real)
    δ = mga_budget_spec(extreme_values, budget_settings)
    return budget_settings["Budget offset"] + relax_budgets(δ, ε)["Transformed"]["budget"] - δ["Transformed"]["budget"]
end

"""
    true_reach(n, x, cost, X, costs, limit)

Bounds (below, above) on the furthest any plan with budget value <= `limit` goes along `n`, from an MGA solve's
plan `x` with budget value `cost` (see the header). `X` (one plan per column) and `costs`: solved plans to blend with.
"""
function true_reach(n::AbstractVector, x::AbstractVector, cost::Real, X::AbstractMatrix, costs::AbstractVector, limit::Real)
    above = dot(n, x)
    cost <= limit && return (below = above, above = above)
    under = findall(<(limit), costs)
    isempty(under) && return (below = -Inf, above = above)
    # λ_j: share of plan j that brings the blend's cost down to the limit
    below = maximum(above + (cost - limit) / (cost - costs[j]) * (dot(n, view(X, :, j)) - above) for j in under)
    return (below = below, above = above)
end

"""
    split_coverage_gaps(tested, test, reference, budget, limit, names)

One row per solved direction of `tested` (rows of Coverage_directions.csv, in the order they were solved): h_inner,
h_outer, the bounds on the true reach, and the missing part of the gap by each bound, in the direction's scaled
units (σ). `test`, `reference`: read_summary_plans of the two runs. `budget`: the "Transformed" budget entry;
`limit`: δ + ε. A direction whose solve failed has no row.
"""
function split_coverage_gaps(tested::DataFrame, test, reference, budget::AbstractDict, limit::Real, names::AbstractVector)
    cost(plans) = budget["transform_sys"] .* plans.ev .+ budget["transform_cvar"] .* plans.cvar
    X, costs = hcat(reference.X, test.X), vcat(cost(reference), cost(test))
    test_cost = cost(test)
    rows = NamedTuple[]
    for (i, row) in enumerate(eachrow(tested))
        j = findfirst(==("Random_$i"), test.names)
        if j === nothing
            @warn("COVGAP| Random_$i has no plan in the test's Summary (its solve failed or has not run); left out.")
            continue
        end
        n = Float64[row["n_" * name] for name in names]
        reach = true_reach(n, test.X[:, j], test_cost[j], X, costs, limit)
        # L ⊆ P, so the solve must reach at least as far as every reference plan. Falling short by more than
        # solver tolerance means the two runs don't share a budget, inputs or direction.
        reach.above >= row.h_inner - 1e-3 * row.width_outer ||
            error("Random_$i reaches $(reach.above), less than the reference's plans ($(row.h_inner)): the runs' budgets, inputs or directions differ.")
        above = clamp(reach.above, row.h_inner, row.h_outer)
        below = clamp(reach.below, row.h_inner, above)
        push!(rows, (Solve = "Random_$i", Direction = row.Direction, Sign = row.Sign, h_inner = row.h_inner, true_low = below, true_high = above,
                     h_outer = row.h_outer, gap = row.h_outer - row.h_inner, missing_low = below - row.h_inner, missing_high = above - row.h_inner,
                     over_budget = test_cost[j] / limit - 1))
    end
    isempty(rows) && error("split_coverage_gaps: none of the $(nrow(tested)) directions has a solved plan.")
    return DataFrame(rows)
end

"""
    summarize_gap_split(split, directions)

The share of the tested gaps that is missing plans, Σ missing / Σ gap, by each bound on the true reach
(share_low, share_high) with bootstrap standard errors over the directions (se_low, se_high). wc: the reference's
WC, from all its `directions`. true_wc_low, true_wc_high: WC against the true near-optimal set instead of the
cuts', if the tested directions' share holds for all of them (the lower one goes with share_high).
"""
function summarize_gap_split(split::DataFrame, directions::DataFrame; samples::Integer = 1000)
    share(part) = width_coverage(part, split.gap; samples = samples)
    low, high = share(split.missing_low), share(split.missing_high)
    # Every width is in the file twice, once per sign, which cancels in the ratios
    inner, outer = sum(directions.width_inner), sum(directions.width_outer)
    true_wc(s) = inner / (inner + s * (outer - inner))
    return (n = nrow(split), share_low = low.wc, se_low = low.se, share_high = high.wc, se_high = high.se,
            wc = inner / outer, true_wc_low = true_wc(high.wc), true_wc_high = true_wc(low.wc))
end

function log_gap_split(split::DataFrame, s)
    for r in eachrow(split)
        @info(@sprintf("COVGAP| %s (direction %d, sign %+d) | gap %.3f σ | missing plans %.3f to %.3f σ (%.0f%% to %.0f%%) | plan over budget by %.3f%%",
                       r.Solve, r.Direction, r.Sign, r.gap, r.missing_low, r.missing_high, 100 * r.missing_low / r.gap, 100 * r.missing_high / r.gap, 100 * r.over_budget))
    end
    @info(@sprintf("COVGAP| %d directions: missing plans are %.0f%% (± %.0f) to %.0f%% (± %.0f) of the gap, loose cuts the rest", s.n,
                   100 * s.share_low, 100 * s.se_low, 100 * s.share_high, 100 * s.se_high))
    @info(@sprintf("COVGAP| WC %.4f against the cuts; about %.4f to %.4f against the true near-optimal set, if these directions stand for all of them",
                   s.wc, s.true_wc_low, s.true_wc_high))
end
