using Statistics

#==========================================================================================

How strong are the cuts taken slightly off a plan (src/model/benders/cut_shift.jl)?

Solves every subproblem at each plan moved toward `center` by each of `shifts`, and compares the cuts with the true
costs at all the plans. No master is solved. Costs are operating costs in $; shortfalls are relative to the true cost.

  floor       What a master holding the other plans' cuts would think a plan costs: each subproblem's best cut from
              any other plan. This is what decides how much a set of cuts tells the master.
  single cut  One plan's cuts alone, checked at another plan.
  own plan    A plan's cuts at that plan. Above zero only because the cut was taken slightly off it.
  excess      The most any one cut lies above the true cost of its subproblem, relative to the scenario costs' mean.
              Should be solver tolerance: a cut is never above the true cost.

==========================================================================================#

# One round of subproblems at capacities x. objective and ok: one entry per subproblem, scenario index fastest, then
# block. slopes: capacities (then lines) × subproblems.
function _cut_round(SPs, inputs, settings, x::Vector{Float64})
    R = length(inputs["Resources"])
    seconds = @elapsed out = run_all_subproblems(SPs, inputs, settings, x[1:R], x[R+1:end]; minimal_payload = true)
    t = block_cut_terms(out)
    n = length(t.objective)
    return (x = x, objective = vec(t.objective), slopes = vcat(reshape(t.capacity_dual, :, n), reshape(t.line_dual, :, n)),
            ok = vec(t.coeff) .== 1, seconds = seconds)
end

# Each subproblem's cost at each plan (columns of X) according to one round's cuts. Never below 0, as in the master.
# A subproblem that didn't solve gives no cut.
function _cut_values(cuts, X::Matrix{Float64})
    values = cuts.slopes'*X .+ (cuts.objective .- vec(sum(cuts.slopes .* cuts.x; dims = 1)))
    return max.(values, 0.0) .* cuts.ok
end

"""
    measure_cut_quality(SPs, inputs, settings, plans, labels, center, shifts)

`plans`: capacities × plans, MW. Returns (summary, pairs): `summary` has a row per entry of `shifts`, `pairs`
a row per (shift, plan the cuts are from, plan they're checked at). `shifts` must contain 0, whose first round gives
the true costs. List 0 twice to see how much the results move between two identical rounds.
"""
function measure_cut_quality(SPs, inputs::Dict, settings::Dict, plans::Matrix{Float64}, labels, center::Vector{Float64}, shifts)
    0 in shifts || error("measure_cut_quality: shifts must contain 0, for the true costs.")
    p, n_plans = scenario_probabilities(inputs), size(plans, 2)
    dims = (length(inputs["Demand scenario probabilities"]), length(inputs["Gas price scenario probabilities"]), length(inputs["Weather scenario probabilities"]))
    by_scenario(v) = vec(sum(reshape(v, length(p), :); dims = 2))       # subproblem costs, summed over blocks
    expected(v) = dot(p, by_scenario(v))
    cvar(v) = compute_cvar(reshape(by_scenario(v), dims), inputs["Demand scenario probabilities"], inputs["Gas price scenario probabilities"],
                           inputs["Weather scenario probabilities"], settings["Value-at-Risk percent"])

    # Unmeasured rounds first: a subproblem's first solves are cold, and compile the code
    for i in 1:get(settings, "Cold subproblem rounds", 0) + 1
        _cut_round(SPs, inputs, settings, plans[:, mod1(i, n_plans)])
    end
    rounds = map(enumerate(shifts)) do (i, shift)
        solved = [_cut_round(SPs, inputs, settings, shift_toward(plans[:, j], center, shift)) for j in 1:n_plans]
        @info("Cut quality: shift $shift done ($i of $(length(shifts))), median round $(round(median(c.seconds for c in solved); digits = 2)) s")
        solved
    end
    exact = rounds[findfirst(==(0), shifts)]
    solved_plans = findall(c -> all(c.ok), exact)
    length(solved_plans) == n_plans || @warn("$(n_plans - length(solved_plans)) plans have unsolved subproblems, so cuts aren't checked there.")
    truth = reduce(hcat, [c.objective for c in exact])
    typical = mean(expected(truth[:, j]) for j in solved_plans)

    summary, pairs = DataFrame(), DataFrame()
    for (i, shift) in enumerate(shifts)
        values = [_cut_values(c, plans) for c in rounds[i]]             # [plan the cuts are from][subproblem, plan]
        excess = maximum(maximum((v .- truth)[c.ok, solved_plans]; init = -Inf) for (v, c) in zip(values, rounds[i]))
        shortfall(cost, v, j) = 1 - cost(v)/cost(truth[:, j])
        single = [shortfall(expected, values[from][:, at], at) for from in 1:n_plans, at in solved_plans]
        for from in 1:n_plans, (c, at) in enumerate(solved_plans)
            push!(pairs, (measurement = i, shift = Float64(shift), cuts_from = labels[from], checked_at = labels[at], shortfall = single[from, c]))
        end
        floors = [reduce((a, b) -> max.(a, b), (values[from][:, at] for from in 1:n_plans if from != at)) for at in solved_plans]
        floor_ev = [shortfall(expected, f, at) for (f, at) in zip(floors, solved_plans)]
        floor_cvar = [shortfall(cvar, f, at) for (f, at) in zip(floors, solved_plans)]
        others = [single[from, c] for from in 1:n_plans, (c, at) in enumerate(solved_plans) if from != at]
        own = [single[at, c] for (c, at) in enumerate(solved_plans)]
        seconds = [c.seconds for c in rounds[i]]
        push!(summary, (measurement = i, shift = Float64(shift),
                        floor_ev_mean = mean(floor_ev), floor_ev_worst = maximum(floor_ev),
                        floor_cvar_mean = mean(floor_cvar), floor_cvar_worst = maximum(floor_cvar),
                        single_cut_mean = mean(others), single_cut_worst = maximum(others),
                        own_plan_worst = maximum(own), excess = excess/typical,
                        unsolved = sum(count(!, c.ok) for c in rounds[i]),
                        round_seconds_median = median(seconds), round_seconds_mean = mean(seconds)))
    end
    return (summary = summary, pairs = pairs)
end

# Row numbers of `n` rows out of `rows`: `groups` groups of neighbors, spread evenly. Neighboring MGA solves share a
# direction, so the plans include both similar and very different ones.
function spread_rows(rows::AbstractVector{Int}, n::Int; groups::Int = max(1, n ÷ 3))
    n <= length(rows) || error("spread_rows: asked for $n of $(length(rows)) rows.")
    width = cld(n, groups)
    width <= length(rows) ÷ groups || return rows[round.(Int, range(1, length(rows); length = n))]
    starts = round.(Int, range(0, length(rows) - width; length = groups))
    return rows[sort!(unique(s + k for s in starts for k in 1:width))][1:min(n, end)]
end
