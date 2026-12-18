import HDF5
using LinearAlgebra, Random, Statistics, DataFrames, JuMP

#==========================================================================================

Board calibration blends ("BoardCal"): blends of the evaluated plans chosen the way the planner
board chooses them, each solved exactly, so the board can fit its blend corrections on blends like
its own designs.

The board picks a blend by solving an LP over the weights of the evaluated plans: least cost (or
emissions, regret) under a few limits on blended outcomes. Its optimal blends are LP vertices
that mix 2-3 near-optimal neighbours with lopsided weights, a median of ~14-20 GW from their nearest
part. GridFill's own samples mix three deliberately distant parents (~56 GW), so corrections fitted
on them alone overcorrect board designs. Reference: experiments/designs/board_mix_16z/make_designs.js
and its README (the board's engine, designkit.js, lives with the board in outputs/dashboard_16z).

This file reimplements the essential LP, not the board's corrections:
  w ≥ 0 over the pool, Σ w = 1, where the pool is the plans whose own cost score
      (1 − λ)(Inv + EV) + λ(Inv + CVaR) is within τ% of the best plan's.
  Every outcome of the blend is the plain blend estimate: the weighted average of the plans' own
  per-scenario values, then aggregated (expected value, CVaR, max). CVaR and max are written as LPs
  (Rockafellar-Uryasev, epigraph), so the solve is one LP; the simplex returns a vertex.
  Objective: expected total cost, cost score at risk weight λ, bad-year (CVaR) total cost,
  worst-case regret, or expected emissions (+ a 1e-7 cost-score tie-break, as the board).
  Limits: 1-3 random "<=" / ">=" on system outcomes, one zone's prices or operating cost,
  generation (system, by zone, clean share) and capacity, with the right-hand side drawn between
  the 5th-60th ("<=") or 40th-95th (">=") percentile of the pool's own values.
Designs with no feasible blend, a single plan, or a blend found before are dropped.

Input data come from the run's outcome file (Summary/outcomes_<name>.h5, or its parts while the run
is going), so the step needs "Export outcomes" on and nothing else from the run.

Output: one Summary row and one outcome-file entry per blend, named BoardCal_<k>, with "Parents" and
"Weights" (";"-separated, any number of parts, as GridFill samples) and Source = "BoardCal". Each
blend's design (objective, tolerance, limits) goes in Summary/boardcal_designs_<name>.csv.

==========================================================================================#

const BOARDCAL_SOURCE = "BoardCal"
const BOARDCAL_PREFIX = "BoardCal_"

# Outcome-file metrics the quantities below are built from
const BOARDCAL_METRICS = ("op_cost", "nse_cost", "nse_emergency", "nse_voluntary", "price_avg", "load_payment", "emissions")

# Settings names => internal objective keys
const BOARDCAL_OBJECTIVES = Dict("Expected cost" => :ev, "Cost score" => :score, "Bad-year cost" => :cv, "Regret" => :regret, "Emissions" => :em)
const BOARDCAL_GROUPS = ("System", "Zonal", "Generation", "Generation by zone", "Wind and hydro by zone", "Capacity")

# A part of a blend below this weight is dropped (the board's threshold); weights are written to this many digits
const BOARDCAL_MIN_WEIGHT = 1e-6
const BOARDCAL_WEIGHT_DIGITS = 6

#---- Settings -----------------------------------------------------------------------------
# The "Board calibration" block of "Sampling settings" as a NamedTuple, or nothing when it is missing or
# "Blends" is 0. Errors on a bad value, so a typo stops the run before exploration rather than after it.
function board_calibration_settings(sampling::AbstractDict)
    block = get(sampling, "Board calibration", nothing)
    block === nothing && return nothing
    n = Int(block["Blends"])
    n >= 0 || error("Board calibration \"Blends\" must be >= 0, got $n.")
    n == 0 && return nothing
    objectives = Dict{Symbol,Float64}()
    for (k, v) in block["Objectives"]
        haskey(BOARDCAL_OBJECTIVES, k) || error("Unknown Board calibration objective \"$k\"; use $(sort(collect(keys(BOARDCAL_OBJECTIVES)))).")
        objectives[BOARDCAL_OBJECTIVES[k]] = Float64(v)
    end
    groups = Dict{String,Float64}()
    for (k, v) in block["Limit groups"]
        k in BOARDCAL_GROUPS || error("Unknown Board calibration limit group \"$k\"; use $(collect(BOARDCAL_GROUPS)).")
        groups[k] = Float64(v)
    end
    (all(>=(0), values(objectives)) && sum(values(objectives)) > 0) || error("Board calibration \"Objectives\" weights must be >= 0 and not all 0.")
    all(>=(0), values(groups)) || error("Board calibration \"Limit groups\" weights must be >= 0.")
    risk = Float64.(block["Risk weights"])
    (!isempty(risk) && all(r -> 0 <= r <= 1, risk)) || error("Board calibration \"Risk weights\" must be in [0, 1], got $risk.")
    tol, lims = Float64.(block["Cost tolerance"]), Int.(block["Limits per design"])
    (length(tol) == 2 && 0 <= tol[1] <= tol[2]) || error("Board calibration \"Cost tolerance\" must be [low, high] percent, got $tol.")
    (length(lims) == 2 && 0 <= lims[1] <= lims[2]) || error("Board calibration \"Limits per design\" must be [low, high], got $lims.")
    tries = Int(block["Max tries per blend"])
    tries >= 1 || error("Board calibration \"Max tries per blend\" must be >= 1, got $tries.")
    return (blends = n, tries = tries, objectives = objectives, risk_weights = risk, tolerance = (tol[1], tol[2]),
            limits = (lims[1], lims[2]), groups = groups)
end

#---- Plans --------------------------------------------------------------------------------
struct BoardCalPlans
    names::Vector{String}
    X::Matrix{Float64}                   # N × d capacities, MW (resources then lines)
    inv::Vector{Float64}                 # N investment costs (with fixed O&M), $
    θ::Matrix{Float64}                   # S × N operating cost by scenario (sum over zones), $
    p::Vector{Float64}                   # S scenario probabilities
    α::Float64                           # CVaR tail
    by_zone::Dict{String,Array{Float32,3}}   # metric => Z × S × N
    demand::Matrix{Float64}              # Z × S annual demand, MWh
    generation::Matrix{Float64}          # G × N expected annual generation, MWh
    gen_tech::Vector{String}             # G technology names (resource without -z<k>)
    gen_zone::Vector{Int}                # G zones
    var_tech::Vector{String}             # d technology names, "Line" for lines
    var_zone::Vector{Int}                # d zones, 0 for lines
    cache::Dict{String,Matrix{Float64}}  # quantity values, see boardcal_values
end

n_plans(P::BoardCalPlans) = length(P.names)
n_zones(P::BoardCalPlans) = size(P.demand, 1)

# Zone number of "z<k>" (0 for anything else, e.g. a line's "z1-z2")
zone_number(s::AbstractString) = (m = match(r"^z(\d+)$", s); m === nothing ? 0 : parse(Int, m.captures[1]))

# The plans in one or more outcome files (a finished file or a run's part files, all from one run), in
# file order. Skips plans that failed a subproblem, ids that `exclude` rejects (earlier BoardCal blends),
# and all but the last copy of a repeated id.
function read_boardcal_plans(paths::AbstractVector{<:AbstractString}; exclude = id -> startswith(id, BOARDCAL_PREFIX))
    isempty(paths) && error("read_boardcal_plans: no outcome files.")
    ids, ok = String[], Bool[]
    xs, gens = Matrix{Float64}[], Matrix{Float32}[]
    bz = Dict(m => Array{Float32,3}[] for m in BOARDCAL_METRICS)
    local meta
    for (k, path) in enumerate(paths)
        HDF5.h5open(path, "r") do f
            if k == 1
                meta = (p = read(f["scenarios/probability"]), demand = read(f["scenarios/demand_mwh"]), cost = read(f["vars/investment_cost_per_mw"]),
                        tech = read(f["vars/resource"]), zone = read(f["vars/zone"]), gen = read(f["generation/resource"]), α = read(f["meta/cvar_alpha"]))
            end
            append!(ids, read(f["plans/id"]))
            append!(ok, read(f["plans/ok"]) .== 1)
            push!(xs, read(f["plans/x"]))
            push!(gens, read(f["generation/expected"]))
            foreach(m -> push!(bz[m], read(f["by_zone/$m"])), BOARDCAL_METRICS)
        end
    end
    last_copy = Dict(id => i for (i, id) in enumerate(ids))
    keep = [i for i in eachindex(ids) if ok[i] && !exclude(ids[i]) && last_copy[ids[i]] == i]
    X = permutedims(reduce(hcat, xs)[:, keep])
    by_zone = Dict(m => cat(bz[m]...; dims = 3)[:, :, keep] for m in BOARDCAL_METRICS)
    θ = Float64.(dropdims(sum(by_zone["op_cost"]; dims = 1); dims = 1))
    gen_tech = [replace(g, r"-z\d+$" => "") for g in meta.gen]
    gen_zone = [(m = match(r"-z(\d+)$", g); m === nothing ? 0 : parse(Int, m.captures[1])) for g in meta.gen]
    p = Float64.(meta.p)
    return BoardCalPlans(ids[keep], X, X * Float64.(meta.cost), θ, p ./ sum(p), Float64(meta.α), by_zone, Float64.(meta.demand),
                         Float64.(reduce(hcat, gens)[:, keep]), gen_tech, gen_zone, String.(meta.tech), zone_number.(meta.zone), Dict{String,Matrix{Float64}}())
end
read_boardcal_plans(path::AbstractString; kwargs...) = read_boardcal_plans([path]; kwargs...)

# The part files an OutcomeWriter has flushed so far, in order
outcome_part_paths(writer) = (dir = parts_folder(writer); isdir(dir) ? joinpath.(dir, sort(filter(f -> occursin(r"^part_\d+\.h5$", f), readdir(dir)))) : String[])

#---- Quantities ---------------------------------------------------------------------------
# Technology family of a technology name, as the board groups them
function technology_family(tech::AbstractString)
    t = lowercase(tech)
    occursin(r"wind|offshore", t) && return "wind"
    occursin(r"solar|distributed|\bpv\b", t) && return "solar"
    occursin(r"battery|storage", t) && return "battery"
    occursin("nuclear", t) && return "nuclear"
    occursin("hydro", t) && return "hydro"
    occursin("coal", t) && return "coal"
    occursin("oil", t) && return "oil"
    occursin(r"gas (ct|st)|turbine", t) && return "gasct"
    occursin("gas", t) && return "gascc"
    return "other"
end
const BOARDCAL_FAMILIES = ("gascc", "gasct", "oil", "coal", "nuclear", "wind", "solar", "hydro", "battery")
is_clean_technology(tech::AbstractString) = technology_family(tech) in ("wind", "solar", "nuclear", "hydro") || occursin("geotherm", lowercase(tech))

# Values of a quantity at every plan: S × N for a quantity with one value per scenario, 1 × N for one
# with a single value per plan (generation, clean share, capacity). Names as the board's:
#   oc, total, regret, p, shed, ens, nsec, em               system, by scenario
#   p.z<k>, pt.z<k>, ocz.z<k>                               zone k, by scenario
#   gen.<family>[.z<k>], cleansh                            expected generation, MWh; clean share of it
#   cap.<family>[.z<k>], cap.line                           capacity, MW
# p is the load-weighted wholesale price (load payment over served demand), pt the average hourly price.
function boardcal_values(P::BoardCalPlans, q::AbstractString)
    haskey(P.cache, q) && return P.cache[q]
    zsum(m) = Float64.(dropdims(sum(P.by_zone[m]; dims = 1); dims = 1))
    zone_of(name) = parse(Int, match(r"\.z(\d+)$", name).captures[1])
    served(z) = P.demand[z, :] .- Float64.(P.by_zone["nse_emergency"][z, :, :]) .- Float64.(P.by_zone["nse_voluntary"][z, :, :])
    v = if q == "oc"
        P.θ
    elseif q == "total"
        P.θ .+ P.inv'
    elseif q == "regret"
        T = P.θ .+ P.inv'
        T .- minimum(T; dims = 2)
    elseif q == "p"
        D = sum(P.demand; dims = 1)' .- zsum("nse_emergency") .- zsum("nse_voluntary")
        zsum("load_payment") ./ D
    elseif q == "shed"
        zsum("nse_emergency")
    elseif q == "ens"
        zsum("nse_emergency") .+ zsum("nse_voluntary")
    elseif q == "nsec"
        zsum("nse_cost")
    elseif q == "em"
        zsum("emissions")
    elseif startswith(q, "p.z")
        z = zone_of(q)
        Float64.(P.by_zone["load_payment"][z, :, :]) ./ served(z)
    elseif startswith(q, "pt.z")
        Float64.(P.by_zone["price_avg"][zone_of(q), :, :])
    elseif startswith(q, "ocz.z")
        Float64.(P.by_zone["op_cost"][zone_of(q), :, :])
    elseif q == "cleansh"
        clean = is_clean_technology.(P.gen_tech)
        sum(P.generation[clean, :]; dims = 1) ./ sum(P.generation; dims = 1)
    elseif startswith(q, "gen.")
        parts = split(q, ".")
        rows = [g for g in eachindex(P.gen_tech) if technology_family(P.gen_tech[g]) == parts[2] && (length(parts) == 2 || P.gen_zone[g] == zone_of(q))]
        sum(P.generation[rows, :]; dims = 1)
    elseif q == "cap.line"
        sum(P.X[:, P.var_tech .== "Line"]; dims = 2)'
    elseif startswith(q, "cap.")
        parts = split(q, ".")
        cols = [j for j in eachindex(P.var_tech) if P.var_tech[j] != "Line" && technology_family(P.var_tech[j]) == parts[2] && (length(parts) == 2 || P.var_zone[j] == zone_of(q))]
        sum(P.X[:, cols]; dims = 2)'
    else
        error("Unknown board calibration quantity \"$q\".")
    end
    P.cache[q] = Matrix{Float64}(v)
    return P.cache[q]
end

# CVaR of each column of Y (S × n) at tail α, probabilities p
column_cvar(Y::AbstractMatrix, p::AbstractVector, α::Real) = [dot(cvar_tail_weights(c, p, α), c) / α for c in eachcol(Y)]

# Each plan's own value of quantity q under aggregator agg ("E", "CVaR", "MAX" or "" for a per-plan quantity)
function own_values(P::BoardCalPlans, q::AbstractString, agg::AbstractString)
    Y = boardcal_values(P, q)
    agg == "" && return vec(Y)
    agg == "E" && return vec(P.p' * Y)
    agg == "CVaR" && return column_cvar(Y, P.p, P.α)
    agg == "MAX" && return vec(maximum(Y; dims = 1))
    error("Unknown aggregator \"$agg\".")
end

# The quantities a limit can be drawn on, by group, as (quantity, aggregator, senses allowed). Like the
# board: ">=" only on expected values and per-plan quantities, never on CVaR or system operating cost.
# Quantities that are the same in every plan are left out (a limit on them can't shape a design), and so are
# capacities that vary by under 1 MW and generation by under 1 GWh: those differences are solver noise.
function boardcal_limit_candidates(P::BoardCalPlans)
    Z = n_zones(P)
    both, below = ["<=", ">="], ["<="]
    fut(names; ev = both) = reduce(vcat, [[(q, "E", ev), (q, "CVaR", below)] for q in names]; init = Tuple{String,String,Vector{String}}[])
    zone_names(prefix) = ["$prefix.z$z" for z in 1:Z]
    gen_families = ("gascc", "gasct", "oil", "coal", "nuclear", "wind", "solar", "hydro")
    groups = Dict(
        "System" => vcat(fut(["p", "shed", "ens", "nsec", "em"]), fut(["oc"]; ev = below)),
        "Zonal" => fut(vcat(zone_names("p"), zone_names("pt"), zone_names("ocz"))),
        "Generation" => [(q, "", both) for q in vcat("cleansh", ["gen.$f" for f in gen_families])],
        "Generation by zone" => [(q, "", both) for f in gen_families if !(f in ("wind", "hydro")) for q in zone_names("gen.$f")],
        "Wind and hydro by zone" => [(q, "", both) for f in ("wind", "hydro") for q in zone_names("gen.$f")],
        "Capacity" => [(q, "", both) for q in vcat(["cap.$f" for f in BOARDCAL_FAMILIES], ["cap.$f.z$z" for f in BOARDCAL_FAMILIES for z in 1:Z], "cap.line")])
    min_range(q) = startswith(q, "cap.") ? 1.0 : startswith(q, "gen.") ? 1e3 : 0.0
    varies(q, agg) = (v = own_values(P, q, agg); all(isfinite, v) && maximum(v) - minimum(v) > max(min_range(q), 1e-6 * max(1.0, maximum(abs, v))))
    return Dict(g => [c for c in cands if varies(c[1], c[2])] for (g, cands) in groups)
end

#---- Designs ------------------------------------------------------------------------------
struct BoardCalLimit
    group::String
    quantity::String
    agg::String           # "E", "CVaR" or "" (a per-plan quantity)
    sense::String         # "<=" or ">="
    rhs::Float64
    quantile::Float64     # where rhs was drawn among the pool's own values
end

struct BoardCalDesign
    objective::Symbol     # :ev, :score, :cv, :regret or :em
    λ::Float64            # risk weight of the cost score (0.5 unless objective = :score, as the board)
    τ::Float64            # cost tolerance, percent
    limits::Vector{BoardCalLimit}
end

limit_label(l::BoardCalLimit) = (l.agg == "" ? l.quantity : "$(l.agg)($(l.quantity))") * " $(l.sense) $(round(l.rhs; sigdigits = 6))"
const BOARDCAL_OBJECTIVE_LABEL = Dict(:ev => "E(total)", :score => "cost score", :cv => "CVaR(total)", :regret => "MAX(regret)", :em => "E(em)")

# Each plan's cost score (1 − λ)(Inv + EV) + λ(Inv + CVaR)
cost_scores(P::BoardCalPlans, λ::Real) = P.inv .+ (1 - λ) .* vec(P.p' * P.θ) .+ λ .* column_cvar(P.θ, P.p, P.α)

# Plans whose own cost score is within τ% of the best plan's (the board's seed set with no limits)
function design_pool(P::BoardCalPlans, λ::Real, τ::Real)
    s = cost_scores(P, λ)
    s_star = minimum(s)
    return findall(<=(s_star * (1 + τ / 100) + 1e-12 * abs(s_star)), s), s, s_star
end

# A key drawn with probability proportional to its weight
function draw_weighted(rng::AbstractRNG, weights::AbstractDict)
    ks = sort(collect(keys(weights)); by = string)
    u = rand(rng) * sum(weights[k] for k in ks)
    for k in ks
        (u -= weights[k]) <= 0 && return k
    end
    return ks[end]
end

# The value at fraction u of the sorted values (the board's quantile)
board_quantile(v::AbstractVector, u::Real) = (s = sort(v); s[min(length(s), floor(Int, u * length(s)) + 1)])

# One random design (objective, tolerance and limits), as make_designs.js draws them
function draw_board_design(rng::AbstractRNG, P::BoardCalPlans, cfg, candidates::AbstractDict)
    obj = draw_weighted(rng, cfg.objectives)
    λ = obj == :score ? rand(rng, cfg.risk_weights) : 0.5
    τ = Float64(rand(rng, round(Int, cfg.tolerance[1]):round(Int, cfg.tolerance[2])))
    pool, _, _ = design_pool(P, λ, τ)
    groups = Dict(g => w for (g, w) in cfg.groups if w > 0 && !isempty(get(candidates, g, ())))
    limits, used = BoardCalLimit[], Set{String}()
    isempty(groups) && return BoardCalDesign(obj, λ, τ, limits)
    for _ in 1:rand(rng, cfg.limits[1]:cfg.limits[2])
        g = draw_weighted(rng, groups)
        q, agg, senses = rand(rng, candidates[g])
        sense = rand(rng, senses)
        id = "$agg($q)"
        id in used && continue
        push!(used, id)
        u = sense == "<=" ? 0.05 + 0.55 * rand(rng) : 0.40 + 0.55 * rand(rng)
        push!(limits, BoardCalLimit(g, q, agg, sense, board_quantile(own_values(P, q, agg)[pool], u), u))
    end
    return BoardCalDesign(obj, λ, τ, limits)
end

#---- The LP -------------------------------------------------------------------------------
# A solver that returns a vertex (simplex), from settings["Solver"]
function boardcal_optimizer(settings::AbstractDict)
    solver = settings["Solver"]
    solver == "Gurobi" && return optimizer_with_attributes(gurobi_optimizer, "Method" => 1, "Threads" => 1, "OutputFlag" => 0)
    solver == "HiGHS" && return optimizer_with_attributes(HiGHS.Optimizer, "solver" => "simplex", "output_flag" => false)
    error("Board calibration needs a simplex solver (Solver \"Gurobi\" or \"HiGHS\"), got \"$solver\".")
end

# The plain blend estimate of Y (S × n, the pool's columns) under agg, as a JuMP expression in w:
# expected value, or CVaR / max through auxiliary variables (an upper bound that is tight at the optimum
# when it is minimized or bounded above, which is the only way these are used)
function blend_aggregate!(model::Model, w, Y::AbstractMatrix, agg::AbstractString, p::AbstractVector, α::Real)
    agg == "" && return @expression(model, sum(Y[1, i] * w[i] for i in eachindex(w)))
    agg == "E" && (c = vec(p' * Y); return @expression(model, sum(c[i] * w[i] for i in eachindex(w))))
    yw = Y * w
    if agg == "CVaR"
        t = @variable(model)
        u = @variable(model, [1:size(Y, 1)], lower_bound = 0)
        @constraint(model, u .>= yw .- t)
        return @expression(model, t + sum(p[s] * u[s] for s in eachindex(u)) / α)
    elseif agg == "MAX"
        z = @variable(model)
        @constraint(model, z .>= yw)
        return z
    end
    error("Unknown aggregator \"$agg\".")
end

# Scale that brings a row of values to about 1
row_scale(v::AbstractVector) = (m = maximum(abs, v; init = 0.0); m > 0 && isfinite(m) ? m : 1.0)

# Solves one design: returns (w, pool), w over all N plans (zeros outside the pool), or nothing when the
# limits leave no feasible blend. Every row is scaled to about 1 for the solver.
function solve_board_design(P::BoardCalPlans, d::BoardCalDesign, optimizer)
    pool, score, s_star = design_pool(P, d.λ, d.τ)
    n = length(pool)
    model = Model(optimizer)
    set_silent(model)
    @variable(model, w[1:n] >= 0)
    @constraint(model, sum(w) == 1)
    for l in d.limits
        Y = boardcal_values(P, l.quantity)[:, pool]
        sc = row_scale(own_values(P, l.quantity, l.agg == "CVaR" ? "E" : l.agg)[pool])
        e = blend_aggregate!(model, w, Y ./ sc, l.agg, P.p, P.α)
        l.sense == "<=" ? @constraint(model, e <= l.rhs / sc) : @constraint(model, e >= l.rhs / sc)
    end
    total = boardcal_values(P, "total")[:, pool] ./ abs(s_star)
    obj = if d.objective == :ev
        blend_aggregate!(model, w, total, "E", P.p, P.α)
    elseif d.objective == :score
        (1 - d.λ) * blend_aggregate!(model, w, total, "E", P.p, P.α) + d.λ * blend_aggregate!(model, w, total, "CVaR", P.p, P.α)
    elseif d.objective == :cv
        blend_aggregate!(model, w, total, "CVaR", P.p, P.α)
    elseif d.objective == :regret
        R = boardcal_values(P, "regret")[:, pool]
        blend_aggregate!(model, w, R ./ row_scale(vec(maximum(R; dims = 1))), "MAX", P.p, P.α)
    elseif d.objective == :em
        E = boardcal_values(P, "em")[:, pool]
        blend_aggregate!(model, w, E ./ row_scale(vec(P.p' * E)), "E", P.p, P.α)
    else
        error("Unknown board calibration objective $(d.objective).")
    end
    tiebreak = d.objective == :score ? 0.0 : 1e-7     # the board breaks ties by cost score, except for the score itself
    @objective(model, Min, obj + tiebreak * sum(score[pool[i]] / s_star * w[i] for i in 1:n))
    optimize!(model)
    termination_status(model) == MOI.OPTIMAL || return nothing
    wf = zeros(n_plans(P))
    wf[pool] = max.(value.(w), 0.0)
    return wf, pool
end

#---- Blends -------------------------------------------------------------------------------
mutable struct BoardCalBlend
    name::String
    design::BoardCalDesign
    parents::Vector{String}
    weights::Vector{Float64}     # sum to 1; each has at most BOARDCAL_WEIGHT_DIGITS digits, so it reads back exactly
    x::Vector{Float64}           # Σ weights[k] · X[parent k], MW
    distance::Float64            # to the nearest part, MW (Euclidean over every capacity)
    pool_size::Int
    designs::Int                 # how many designs reached this blend
end

# Parts and written weights of a weight vector over the plans: parts above BOARDCAL_MIN_WEIGHT, renormalized,
# rounded to BOARDCAL_WEIGHT_DIGITS digits with the largest absorbing the rounding so they sum to 1
function blend_parts(w::AbstractVector)
    parts = findall(>(BOARDCAL_MIN_WEIGHT), w)
    isempty(parts) && return Int[], Float64[]
    v = w[parts] ./ sum(w[parts])
    r = round.(v; digits = BOARDCAL_WEIGHT_DIGITS)
    k = argmax(v)
    r[k] = round(1 - (sum(r) - r[k]); digits = BOARDCAL_WEIGHT_DIGITS)
    keep = r .> 0
    return parts[keep], r[keep]
end

# A blend's capacities from its parts and weights
blend_x(X::AbstractMatrix, parts::AbstractVector{Int}, weights::AbstractVector) = vec(sum(weights[k] .* X[parts[k], :] for k in eachindex(parts)))

blend_key(names::AbstractVector, weights::AbstractVector) = join(names, ";") * "|" * join(string.(weights), ";")

# Random designs until `cfg.blends` distinct blends of two or more plans are found, or cfg.tries × that many
# designs were tried. Returns the blends (named BoardCal_1, ...) and counts of what was dropped.
function generate_board_blends(P::BoardCalPlans, cfg, seed::Integer, optimizer)
    rng = Xoshiro(hash((seed, :board_calibration)))
    candidates = boardcal_limit_candidates(P)
    blends, seen = BoardCalBlend[], Dict{String,Int}()
    dropped = Dict(:infeasible => 0, :single => 0, :duplicate => 0)
    tries = 0
    while length(blends) < cfg.blends && tries < cfg.tries * cfg.blends
        tries += 1
        d = draw_board_design(rng, P, cfg, candidates)
        sol = solve_board_design(P, d, optimizer)
        sol === nothing && (dropped[:infeasible] += 1; continue)
        w, pool = sol
        parts, weights = blend_parts(w)
        length(parts) < 2 && (dropped[:single] += 1; continue)
        names = P.names[parts]
        key = blend_key(names, weights)
        if haskey(seen, key)
            dropped[:duplicate] += 1
            blends[seen[key]].designs += 1
            continue
        end
        x = blend_x(P.X, parts, weights)
        dist = minimum(norm(P.X[i, :] .- x) for i in parts)
        push!(blends, BoardCalBlend("$(BOARDCAL_PREFIX)$(length(blends) + 1)", d, names, weights, x, dist, length(pool), 1))
        seen[key] = length(blends)
    end
    return blends, (tries = tries, dropped...)
end

# One line on what the designs gave: parts per blend, distance to the nearest part, objectives
function blends_summary(blends::AbstractVector{BoardCalBlend}, stats)
    isempty(blends) && return "no blends ($(stats.tries) designs: $(stats.infeasible) infeasible, $(stats.single) single plans, $(stats.duplicate) repeats)"
    count_by(f) = (c = Dict{Any,Int}(); foreach(b -> c[f(b)] = get(c, f(b), 0) + 1, blends); join(["$k: $(c[k])" for k in sort(collect(keys(c)); by = string)], ", "))
    q = quantile([b.distance for b in blends] ./ 1000, [0.25, 0.5, 0.75])
    return "$(length(blends)) blends from $(stats.tries) designs ($(stats.infeasible) infeasible, $(stats.single) single plans, $(stats.duplicate) repeats); " *
           "parts per blend $(count_by(b -> length(b.parents))); distance to the nearest part median $(round(q[2]; digits = 1)) GW " *
           "(quartiles $(round(q[1]; digits = 1))-$(round(q[3]; digits = 1))); objectives $(count_by(b -> b.design.objective == :score ? "score $(b.design.λ)" : string(b.design.objective)))"
end

# The provenance file: one row per blend with its design
function write_boardcal_designs(path::AbstractString, blends::AbstractVector{BoardCalBlend})
    mkpath(dirname(path))
    df = DataFrame(Index = [b.name for b in blends],
                   Objective = [BOARDCAL_OBJECTIVE_LABEL[b.design.objective] for b in blends],
                   Risk_weight = [b.design.λ for b in blends],
                   Tolerance_pct = [b.design.τ for b in blends],
                   Limits = [join(limit_label.(b.design.limits), "; ") for b in blends],
                   Limit_groups = [join([l.group for l in b.design.limits], "; ") for b in blends],
                   Limit_quantiles = [join(string.(round.([l.quantile for l in b.design.limits]; digits = 3)), "; ") for b in blends],
                   Parts = [length(b.parents) for b in blends],
                   Distance_GW = [b.distance / 1000 for b in blends],
                   Pool_size = [b.pool_size for b in blends],
                   Designs = [b.designs for b in blends])
    CSV.write(path, df)
    return path
end

#---- Evaluation ---------------------------------------------------------------------------
# A blend's lineage columns on its Summary row, in GridFill's format
function add_boardcal_columns!(df_syscost::DataFrame, b::BoardCalBlend)
    df_syscost[!, :Parents] = [join(b.parents, ";")]
    df_syscost[!, :Weights] = [join(string.(b.weights), ";")]
    df_syscost[!, :Source] = [BOARDCAL_SOURCE]
    return df_syscost
end

# Solves a batch of blends on the subproblems the way GridFill solves its samples (run_subproblems_batch,
# each worker looping over the batch for its own scenarios) and builds their Summary rows and outcome entries
function evaluate_boardcal_batch(blends::AbstractVector{BoardCalBlend}, SPs, inputs::Dict, settings::Dict; outcomes = nothing)
    R = length(inputs["Resources"])
    p = scenario_probabilities(inputs)
    α = settings["Value-at-Risk percent"]
    sps = run_subproblems_batch(SPs, inputs, settings, [b.x[1:R] for b in blends], [b.x[R+1:end] for b in blends]; minimal_payload = false)
    rows_cap, rows_syscost, rows_emissions = DataFrame[], DataFrame[], DataFrame[]
    for (b, sp) in zip(blends, sps)
        inv, inv_by_zone = investment_cost(b.x, inputs)
        fs = final_solve_from_sp_outputs(b.name, b.x, sp, p, inv)
        df_cap, df_syscost, df_emissions = make_results_mapping_dfs(b.x[1:R], b.x[R+1:end], sp, inv, inv_by_zone, solve_cvar(fs, α), solve_ev(fs), inputs, settings)
        add_boardcal_columns!(df_syscost, b)
        record_outcomes!(outcomes, b.name, b.x, sp)
        push!(rows_cap, df_cap); push!(rows_syscost, df_syscost); push!(rows_emissions, df_emissions)
    end
    return rows_cap, rows_syscost, rows_emissions
end

# The whole step. outcome_paths: the run's outcome file(s) so far (outcome_part_paths(writer) after
# flush_outcomes!), whose plans are the blends' parts. cfg: board_calibration_settings. design_path: where
# the provenance CSV goes (nothing: not written). checkpoint(rows_cap, rows_syscost, rows_emissions, labels)
# runs after every batch with every BoardCal row so far. Returns rows_cap, rows_syscost, rows_emissions, labels.
function run_board_calibration!(outcome_paths::AbstractVector{<:AbstractString}, SPs, inputs::Dict, settings::Dict, cfg, batch_size::Integer;
                                outcomes = nothing, design_path = nothing, checkpoint = (c, s, e, l) -> nothing,
                                evaluate = evaluate_boardcal_batch)
    t_design = @elapsed begin
        plans = read_boardcal_plans(outcome_paths)
        n_pool = n_plans(plans)
        blends, stats = generate_board_blends(plans, cfg, settings["Seed"], boardcal_optimizer(settings))
        plans = nothing          # the outcome data (~150 MB at 16 zones) isn't needed for the solves
    end
    @info("Board calibration: $(blends_summary(blends, stats)); $n_pool evaluated plans to blend; designs took $(round(t_design; digits = 1)) s.")
    design_path === nothing || isempty(blends) || write_boardcal_designs(design_path, blends)
    rows_cap, rows_syscost, rows_emissions, labels = DataFrame[], DataFrame[], DataFrame[], String[]
    for (k, batch) in enumerate(Iterators.partition(blends, batch_size))
        t = @elapsed c, s, e = evaluate(collect(batch), SPs, inputs, settings; outcomes = outcomes)
        append!(rows_cap, c); append!(rows_syscost, s); append!(rows_emissions, e)
        append!(labels, [b.name for b in batch])
        @info("Board calibration batch $k: $(length(batch)) blend$(length(batch) == 1 ? "" : "s") solved in $(round(t; digits = 1)) s ($(length(labels))/$(length(blends))).")
        try
            checkpoint(rows_cap, rows_syscost, rows_emissions, labels)
        catch err
            @warn("Board calibration summary checkpoint failed", exception = (err, catch_backtrace()))
        end
    end
    return rows_cap, rows_syscost, rows_emissions, labels
end
