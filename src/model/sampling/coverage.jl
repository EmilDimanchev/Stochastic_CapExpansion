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
  h_U(n) = max n·x over U                        (one LP: the master with the budget row and every
                                                  cut, and no subproblem solves)
so that h_L <= h_P <= h_U. The width along n is w(n) = h(n) + h(-n).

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
function cut_model_budget_values(cuts::CutBank, x::AbstractVector, p::AbstractVector, budgets::AbstractDict,
                                 inputs::Dict, settings::Dict)
    scale, Ψ = settings["Scaling factor cost"], settings["Value-at-Risk percent"]
    floors = vec(sum_over_blocks(max.(0.0, group_cut_values(cuts, reshape(x, :, 1))), cuts.n_blocks))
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
    worst = 0.0
    for fs in solves
        fs.ok || continue
        floors = vec(sum_over_blocks(max.(0.0, group_cut_values(cuts, reshape(fs.x, :, 1))), cuts.n_blocks))
        worst = max(worst, maximum((floors .- fs.θ) ./ max.(1.0, abs.(fs.θ))))
    end
    return worst
end

#---- Outer set: the master LP over U ----------------------------------------------------------

# The LP of U: the master's capacity variables and bounds (X), one cost estimate alpha per subproblem
# with every cut in `cuts`, the CVaR rows (u, ζ tied to the alphas) and one row per budget in `budgets`.
# Built from scratch with build_planning_model and add_risk_terms!, so X and the CVaR rows are exactly
# the master's, and nothing else a running master carries is in it: no level-set row, no wing caps
# (unless they are in `budgets`), no objective-bound rows. Every row is valid for P, so U ⊇ P.
function outer_model(inputs::Dict, settings::Dict, cuts::CutBank, budgets::AbstractDict)
    # The risk flag makes build_planning_model add the CVaR rows; the budget rows need cvar_term
    MP = build_planning_model(inputs, merge(settings, Dict("Risk aversion flag" => true)))
    length(cuts.a) == length(MP[:alpha]) ||
        error("outer_model: the cuts have $(length(cuts.a)) subproblem groups, the master $(length(MP[:alpha])) (scenarios × blocks). They come from another model or scenario set.")
    cut_dimension(cuts) == length(MP[:x]) + length(MP[:x_line]) ||
        error("outer_model: the cuts are in $(cut_dimension(cuts)) capacities, the master has $(length(MP[:x]) + length(MP[:x_line])).")
    coverage_optimizer!(MP, settings)
    for (budget_type, entry) in budgets
        rhs, params = budget_rhs_params(budget_type, entry)
        spec = budget_constraint(budget_type)
        MP[spec.name] = @constraint(MP, spec.lhs(MP, params) <= rhs, base_name = string(spec.name))
    end
    add_coverage_cuts!(MP, cuts, settings)
    return MP
end

# Adds every cut of the bank: for group g (alpha[g], column-major over (s,f,k,b)) and its cut a + Gᵀx,
#     alpha[g] − (G/scale)ᵀ[x; x_line] >= a/scale
# the same row add_optimality_cuts! writes. One MOI call per group, without row names: at 16 zones a
# million named JuMP rows would take far longer than the LPs (see add_cut_rows!).
function add_coverage_cuts!(MP::Model, cuts::CutBank, settings::Dict)
    scale = settings["Scaling factor cost"]
    x_index = index.(vcat(vec(MP[:x]), vec(MP[:x_line])))
    alpha_index = index.(vec(MP[:alpha]))
    solver = backend(MP)
    for g in eachindex(cuts.a)
        isempty(cuts.a[g]) && continue
        G = cuts.G[g]
        functions = [MOI.ScalarAffineFunction(
                         push!([MOI.ScalarAffineTerm(-G[i, j] / scale, x_index[i]) for i in axes(G, 1) if G[i, j] != 0],
                               MOI.ScalarAffineTerm(1.0, alpha_index[g])), 0.0) for j in axes(G, 2)]
        MOI.add_constraints(solver, functions, MOI.GreaterThan.(cuts.a[g] ./ scale))
    end
    MP.is_model_dirty = true
    return MP
end

# Solver settings for the support LPs. The master's own tolerances (1e-3, master_highs_optimizer and
# master_gurobi_attributes) are loose for a bound: an optimality tolerance of 1e-3 can stop short of
# the maximum, which would make h_U too small. HiGHS: dual simplex at default tolerances (1e-7), which
# warm-starts from the previous basis when only the objective changes. Gurobi: the master's attributes
# (threads, concurrent method, warm start) with tolerances of 1e-6.
function coverage_optimizer!(MP::Model, settings::Dict)
    if settings["Solver"] == "HiGHS"
        set_optimizer(MP, optimizer_with_attributes(HiGHS.Optimizer, "solver" => "simplex"))
    elseif settings["Solver"] == "Gurobi"
        set_optimizer(MP, gurobi_optimizer)
        set_gurobi_attributes!(MP, master_gurobi_attributes(settings))
        set_gurobi_attributes!(MP, ["FeasibilityTol" => 1e-6, "OptimalityTol" => 1e-6])
    else
        error("coverage_optimizer!: unknown Solver $(repr(settings["Solver"])).")
    end
    set_silent(MP)
    return MP
end

# The master's capacity variables in [x; x_line] order (the order of every plan and direction)
capacity_variables(MP::Model) = vcat(vec(MP[:x]), vec(MP[:x_line]))

# h_U(n) = max n·x over U, the plan that attains it, and the solve time in seconds. Sets the objective
# directly rather than with set_objective_bendersMP!(MP, "Capacity", ...; set_coeffs = -n), which
# maximizes the same thing but logs the whole objective at every call.
function support_outer!(MP::Model, n::AbstractVector)
    X = capacity_variables(MP)
    @objective(MP, Max, sum(n[i] * X[i] for i in eachindex(n) if n[i] != 0; init = AffExpr(0.0)))
    t = @elapsed optimize!(MP)
    termination_status(MP) == MOI.OPTIMAL ||
        error("support_outer!: the outer LP ended with $(termination_status(MP)). INFEASIBLE means no plan meets the budget even under the cut model.")
    return (h = objective_value(MP), x = value.(X), time = t)
end

# h_L(n) = max n·x over the verified plans (columns of Xv)
support_inner(Xv::AbstractMatrix, n::AbstractVector) = maximum(Xv' * n)

#---- Directions -------------------------------------------------------------------------------

# σ_r: how much capacity r differs across the anchor plans (columns of X_anchor), as in
# run_mga_on_masters!'s spread for direction_queues
anchor_spread(X_anchor::AbstractMatrix) = vec(maximum(X_anchor; dims = 2) .- minimum(X_anchor; dims = 2))

# N directions in x, one per column: n = ν./σ for ν uniform on the unit sphere of the capacities with
# σ > 0 (zero weight on the others). A support value along n is then in units of σ.
function random_directions(σ::AbstractVector, N::Integer, rng::AbstractRNG)
    active = findall(>(0), σ)
    isempty(active) && error("random_directions: every capacity has the same value in every anchor plan, so there is no scale to sample in.")
    D = zeros(length(σ), N)
    for k in 1:N
        ν = randn(rng, length(active))
        D[active, k] = (ν ./ norm(ν)) ./ σ[active]
    end
    return D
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
    coverage_report(MP, Xv, σ; names, fixed, aggregates, n_directions, ranges, bootstrap, rng)

Inner/outer comparison for the outer LP `MP` (outer_model) and the verified plans `Xv` (d × n), with
directions scaled by `σ` (anchor_spread). `names`: the d capacity names; `fixed`: which capacities have
equal bounds; `aggregates`: name => indicator vector, for the totals' ranges. `n_directions` random
directions (each two LPs, for n and −n); `ranges` adds the ±e_r and ±aggregate LPs.

Returns a NamedTuple: wc, wc_se, max_gap (scaled units, a lower estimate of the Hausdorff distance),
n_directions, directions (a DataFrame, one row per direction and sign, ranked by relative gap, with the
direction's x coefficients), ranges (a DataFrame, one row per capacity and aggregate) and lp_times.
"""
function coverage_report(MP::Model, Xv::AbstractMatrix, σ::AbstractVector; names::AbstractVector{<:AbstractString},
                         fixed::AbstractVector{Bool} = falses(length(σ)), aggregates::AbstractDict = Dict{String, Vector{Float64}}(),
                         n_directions::Integer = 50, ranges::Bool = true, bootstrap::Integer = 1000,
                         rng::AbstractRNG = Xoshiro(0), zero_tol::Real = COVERAGE_ZERO_MW)
    size(Xv, 2) > 0 || error("coverage_report: no verified plans, so there is no inner set.")
    d = length(σ)
    lp_times = Float64[]
    outer(n) = (r = support_outer!(MP, n); push!(lp_times, r.time); r.h)

    # Random directions, both signs
    D = random_directions(σ, n_directions, rng)
    hU = [outer(s * D[:, k]) for k in 1:n_directions, s in (1, -1)]       # N × 2: column 1 is n, 2 is −n
    hL = [support_inner(Xv, s * D[:, k]) for k in 1:n_directions, s in (1, -1)]
    wU, wL = vec(sum(hU; dims = 2)), vec(sum(hL; dims = 2))
    wc = width_coverage(wL, wU; samples = bootstrap, rng = rng)
    gap = hU .- hL
    rel_gap = gap ./ max.(wU, eps())
    directions = DataFrame(Direction = repeat(1:n_directions, 2), Sign = repeat([1, -1]; inner = n_directions),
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

    # Ranges along ±e_r and ±aggregate, in MW
    range_rows = DataFrame(Name = String[], Kind = String[], inner_min = Float64[], inner_max = Float64[],
                           outer_min = Float64[], outer_max = Float64[], Label = String[])
    if ranges
        function add_range!(name, kind, n; is_fixed = false)
            lo_U, hi_U = -outer(-n), outer(n)
            lo_L, hi_L = -support_inner(Xv, -n), support_inner(Xv, n)
            push!(range_rows, (name, kind, lo_L, hi_L, lo_U, hi_U, range_label(lo_L, hi_L, lo_U, hi_U; fixed = is_fixed, tol = zero_tol)))
        end
        for r in 1:d
            add_range!(names[r], "capacity", Float64.(1:d .== r); is_fixed = fixed[r])
        end
        for name in sort!(collect(keys(aggregates)))
            add_range!(name, "total", aggregates[name])
        end
    end
    return (wc = wc.wc, wc_se = wc.se, max_gap = maximum(gap), n_directions = n_directions,
            directions = directions, ranges = range_rows, lp_times = lp_times)
end

#---- From a run's results ---------------------------------------------------------------------

"""
    run_coverage(solves, cuts, budgets, inputs, settings; anchors, cfg, rng)

The whole measure for a finished exploration: verified plans from `solves` (FinalSolves with their
own θ), the outer LP from `cuts` (a CutBank in \$) and `budgets` (a budget spec), directions scaled by the
anchor plans (the solves named in `anchors`). `cfg` is the "Coverage settings" block; with a "Budget
tolerance" ε > 0 the set measured is P(δ + ε) (relax_budgets), on both sides (coverage_budget_tolerance
gives ε, by default the MGA solves' own). Returns the
report, extended with the verified and rejected plans, the plans found outside U (should be none),
the cut validity excess at the solved plans, and the build time.
"""
function run_coverage(solves::AbstractVector, cuts::CutBank, budgets::AbstractDict, inputs::Dict, settings::Dict;
                      anchors::AbstractVector{<:AbstractString}, cfg::AbstractDict, rng::AbstractRNG = Xoshiro(something(settings["Seed"], 0)))
    ε = coverage_budget_tolerance(cfg, settings)
    budgets = relax_budgets(budgets, ε)     # P(δ + ε): both sides use the same budget
    verified = verified_plans(solves, budgets, inputs, settings)
    anchor_x = [fs.x for fs in solves if fs.name in anchors]
    isempty(anchor_x) && error("run_coverage: none of the anchors $(anchors) is among the solves.")
    σ = anchor_spread(reduce(hcat, anchor_x))

    if cfg["Cut subset"] == "active"
        # Only the cuts that are some group's best at a solved plan: a smaller LP, still a valid U
        cuts = prune_cuts(cuts, reduce(hcat, [fs.x for fs in solves]))
    elseif cfg["Cut subset"] != "all"
        error("Coverage settings: unknown \"Cut subset\" $(repr(cfg["Cut subset"])). Use \"all\" or \"active\".")
    end
    validity = cut_validity_excess(cuts, solves)

    # Every verified plan must be in U (P ⊆ U); one outside means a cut or a budget row is wrong
    p = solves[1].p
    outside = [(name = name, excess = max_budget_excess(cut_model_budget_values(cuts, x, p, budgets, inputs, settings)))
               for (name, x) in zip(verified.names, eachcol(verified.X))]
    filter!(o -> o.excess > 1e-6, outside)

    t_build = @elapsed MP = outer_model(inputs, settings, cuts, budgets)
    names = capacity_variable_names(inputs)
    fixed = vcat(inputs["Capacity lower bounds"] .>= inputs["Capacity upper bounds"], falses(inputs["Number of lines"]))
    report = coverage_report(MP, verified.X, σ; names = names, fixed = fixed, aggregates = technology_aggregates(inputs),
                             n_directions = cfg["Directions"], ranges = cfg["Ranges"], bootstrap = cfg["Bootstrap samples"],
                             rng = rng)
    return merge(report, (verified = verified, outside = outside, cut_validity = validity, n_cuts = n_cuts(cuts),
                          build_time = t_build, σ = σ, budgets = budgets, ε = ε))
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
    t = report.lp_times
    @info(@sprintf("COVERAGE| budget δ + %.1e·|δ| | WC %.4f ± %.4f over %d directions | largest sampled gap %.3f σ (a lower estimate of the Hausdorff distance) | %d verified plans, %d left out | %d cuts | outer LP: build %.2f s, %d solves, mean %.3f s, max %.3f s | cut excess at plans %.2e",
                   report.ε, report.wc, report.wc_se, report.n_directions, report.max_gap, size(report.verified.X, 2), length(report.verified.rejected),
                   report.n_cuts, report.build_time, length(t), mean(t), maximum(t), report.cut_validity))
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
