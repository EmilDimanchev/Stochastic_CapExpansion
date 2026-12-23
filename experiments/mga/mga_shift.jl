using Statistics

#==========================================================================================

Do MGA solves need fewer Benders rounds when their cuts are taken slightly off the plan (cut_shift in mga_benders),
and do they still find the same plans?

Solves the anchors once, without a shift, then every MGA direction at the first (loosest) Transformed budget with each
shift. Every one of those solves gets a new master holding the anchors' cuts and nothing else, so none profits from
another's cuts. The subproblems do keep the basis of the last solve before, which makes a solve a little faster when
it follows a similar one, so the order of the shifts moves on by one with every direction.

Lists of shifts should hold 0 twice: how much two solves without a shift differ is the noise to compare with.

==========================================================================================#

# Direction × place in the order => which entry of `shifts`. With as many directions as shifts, each shift is
# solved once in every place.
shift_order(direction::Int, n_shifts::Int) = circshift(1:n_shifts, 1 - direction)

"""
    compare_mga_shifts(SPs, inputs, settings, shifts; n_directions, anchor_weights, max_rounds, checkpoint)

Returns (solves, plans). `solves` has a row per MGA solve, `plans` its capacities (MW). Rows are compared with the same
direction's solve at the first 0 in `shifts`:
  objective_change   of the MGA objective, relative. Positive: worse, since it's minimized.
  capacity_change    MW that differ, added up over all capacities, relative to the total capacity.
`rounds` counts every round of subproblems, failed checks of the plan itself included. A solve still going after
`max_rounds` has converged = false. checkpoint(solves, plans) runs after every direction.
"""
function compare_mga_shifts(SPs, inputs::Dict, settings::Dict, shifts; n_directions::Int = 6, anchor_weights = (0.0, 1.0),
                            max_rounds::Int = 100, checkpoint = (solves, plans) -> nothing)
    0 in shifts || error("compare_mga_shifts: shifts must contain 0, to compare with.")
    all(w -> w in anchor_weights, (0.0, 1.0)) || error("compare_mga_shifts: anchor_weights must include 0.0 and 1.0, which scale the budget.")
    settings = merge(settings, Dict("Risk aversion flag" => true))
    scale = settings["Scaling factor cost"]
    MP, pool = build_planning_model(inputs, settings), CutPool(settings)
    anchors = map(collect(anchor_weights)) do w
        set_objective_bendersMP!(MP, "System_Weighted_CVaR", inputs, settings; obj_weight = w)
        out = benders_algorithm(inputs, settings, MP, SPs, "Risk_Weight_$w"; risk_aversion_weight = w, cut_pool = pool, solve_type = "Anchor", mga_vector = 0)
        @info("MGASHIFT| anchor w=$w | $(length(out["Time SP hist"])) rounds | $(round(out["Elapsed"]; digits = 1)) s")
        inv = out["MP"]["Inv_cost"]
        (plan = vcat(out["MP"]["Capacity"], out["MP"]["Line expansion"]),
         values = Dict("CVaR" => out["CVaR"]/scale, "System CVaR" => (out["CVaR"] + inv)/scale, "System Expected" => (out["Expected Value"] + inv)/scale))
    end
    extreme_values, anchor_plans = anchor_results(anchor_weights, anchors)
    center = cut_center(anchor_plans, inputs)
    budget = mga_budget_spec(extreme_values, merge(settings["Budget settings"], Dict("Budget type" => "Transformed")))["Transformed"]["budget"]
    start = snapshot_pool(pool, MP)
    @info("MGASHIFT| $(n_cuts(start.cuts)) anchor cuts at the start of every MGA solve | budget $budget | shifts $shifts, $n_directions directions")

    vectors = generate_weights(n_directions, length(capacity_variables(MP)), settings["Run settings"]["Vector type"], settings)[1:n_directions]
    mga_settings = merge(settings, Dict("Max iterations" => max_rounds))
    names = capacity_variable_names(inputs)
    solves, plans = DataFrame(), DataFrame()
    for (direction, vector) in enumerate(vectors)
        found = Dict{Int, Any}()
        for (place, i) in enumerate(shift_order(direction, length(shifts)))
            found[i] = merge((place = place,), _shifted_mga_solve(SPs, inputs, mga_settings, start, extreme_values, budget, vector, center, shifts[i],
                                                                  "Shift_$(i)_Direction_$(direction)"; max_rounds = max_rounds))
            r = found[i]
            @info("MGASHIFT| direction $direction | shift $(shifts[i]) (#$i, solved in place $place) | $(r.converged ? "" : "NOT CONVERGED, ")$(r.rounds) rounds, " *
                  "$(r.failed_checks) failed checks | $(round(r.seconds; digits = 1)) s (MP $(round(r.mp_seconds; digits = 1)), SP $(round(r.sp_seconds; digits = 1))) | objective $(r.objective)")
        end
        reference = found[findfirst(==(0), shifts)]
        for i in eachindex(shifts)
            r = found[i]
            push!(solves, (direction = direction, measurement = i, shift = Float64(shifts[i]), place = r.place, converged = r.converged, rounds = r.rounds,
                           failed_checks = r.failed_checks, seconds = r.seconds, mp_seconds = r.mp_seconds, sp_seconds = r.sp_seconds,
                           objective = r.objective, budget_gap = r.budget_gap, inv_cost = r.inv, expected_cost = r.ev, cvar = r.cvar,
                           objective_change = (r.objective - reference.objective)/abs(reference.objective),
                           capacity_change = sum(abs, r.plan .- reference.plan)/sum(reference.plan)))
            push!(plans, (; direction = direction, measurement = i, shift = Float64(shifts[i]), (Symbol.(names) .=> r.plan)...))
        end
        checkpoint(solves, plans)
    end
    return (solves = solves, plans = plans)
end

# One MGA solve on a new master that holds the cuts of `start` (snapshot_pool)
function _shifted_mga_solve(SPs, inputs, settings, start, extreme_values, budget, vector, center, shift, name; max_rounds)
    MP = build_planning_model(inputs, settings)
    set_objective_bendersMP!(MP, "System_Weighted_CVaR", inputs, settings; obj_weight = 1.0)     # adds the CVaR terms the budget needs
    pool = pool_from_snapshot(start, MP, settings)
    budgets, _ = add_budget_constraint_bendersMP(MP, budget, "Transformed", Dict(); extreme_values = extreme_values)
    set_objective_bendersMP!(MP, "Capacity", inputs, settings; set_coeffs = vector)
    began = time()
    out = try
        mga_benders(inputs, settings, MP, SPs, budgets, name; cut_pool = pool, solve_type = "Budget", mga_vector = 1, cut_shift = shift, cut_center = center)
    catch e
        e isa ErrorException && occursin("did not converge", e.msg) || rethrow()
        @warn(e.msg)
        return (converged = false, rounds = max_rounds, failed_checks = 0, seconds = time() - began, mp_seconds = NaN, sp_seconds = NaN, objective = NaN,
                budget_gap = NaN, inv = NaN, ev = NaN, cvar = NaN, plan = fill(NaN, length(vector)))
    end
    plan = vcat(out["MP"]["Capacity"], out["MP"]["Line expansion"])
    return (converged = true, rounds = length(out["Time SP hist"]), failed_checks = out["Failed plan checks"], seconds = out["Elapsed"],
            mp_seconds = sum(out["Time MP hist"]), sp_seconds = sum(out["Time SP hist"]), objective = dot(vector, plan), budget_gap = maximum(out["Gaps"][end]),
            inv = out["MP"]["Inv_cost"], ev = out["Expected Value"], cvar = out["CVaR"], plan = plan)
end

# A row per entry of the shift list: totals over the directions, and how far plans are from the first solves at 0.
# rounds_change and seconds_change compare totals with the average of the entries at 0.
function summarize_mga_shifts(solves::DataFrame)
    summary = combine(groupby(solves, [:measurement, :shift]), :converged => (c -> count(!, c)) => :not_converged, :rounds => sum => :rounds,
                      :failed_checks => sum => :failed_checks, :seconds => sum => :seconds, :mp_seconds => sum => :mp_seconds, :sp_seconds => sum => :sp_seconds,
                      :objective_change => mean => :objective_change_mean, :objective_change => (v -> maximum(abs, v)) => :objective_change_largest,
                      :capacity_change => mean => :capacity_change_mean, :capacity_change => maximum => :capacity_change_largest)
    unshifted = summary.shift .== 0
    summary.rounds_change = summary.rounds ./ mean(summary.rounds[unshifted]) .- 1
    summary.seconds_change = summary.seconds ./ mean(summary.seconds[unshifted]) .- 1
    return summary
end
