export cut_center, shift_toward, cut_costs_off_plan

#=====================================

The point where cuts are taken, moved slightly off a master plan

Many capacities are zero in a master plan. A subproblem's cost has a kink there, so many slopes are valid, and the
solver may return one that greatly overstates what the first MW saves: a cut that is right at the plan but far too
low elsewhere. At a point moved slightly toward a plan with some of everything, only slopes that also hold just
above zero remain. A cut is valid wherever it's taken. This is the perturbation of Sherali & Lunday (2013).
mga_benders takes its cuts there when given a `cut_shift` (0 by default: cuts at the plan itself).

=====================================#

# The point to move toward: the average of `plans` (columns; capacities then lines, MW), with at least `minimum_mw`
# of everything that can be built, or half its limit where that is less. Capacities the master holds fixed stay at
# their fixed value, so moving a plan toward the center never changes them.
function cut_center(plans::AbstractMatrix{<:Real}, inputs::Dict; minimum_mw::Real = 1000.0)
    lower = vcat(inputs["Capacity lower bounds"], zeros(inputs["Number of lines"]))
    upper = vcat(inputs["Capacity upper bounds"], inputs["Max expansion"])
    size(plans, 1) == length(upper) || error("cut_center: plans have $(size(plans, 1)) capacities, the inputs $(length(upper)).")
    average = vec(sum(plans; dims = 2)) ./ size(plans, 2)
    return [lo >= up ? up : clamp(max(a, min(minimum_mw, (lo + up)/2)), lo, up) for (a, lo, up) in zip(average, lower, upper)]
end

# `plan` moved the fraction `shift` of the way toward `center`. 0 returns the plan itself.
shift_toward(plan::AbstractVector{<:Real}, center::AbstractVector{<:Real}, shift::Real) = plan .+ shift .* (center .- plan)

# Each scenario's operating cost (S × F × K, $) at the point `step` (capacities then lines, MW) away from where
# `cut_terms` (block_cut_terms) were solved, according to those cuts: never more than the true cost, and never below
# 0 per subproblem, as in the master. A subproblem that didn't solve has no cut, so it keeps its objective.
function cut_costs_off_plan(cut_terms, step::AbstractVector{<:Real})
    S, F, K, B = size(cut_terms.objective)
    slopes = vcat(reshape(cut_terms.capacity_dual, :, S*F*K*B), reshape(cut_terms.line_dual, :, S*F*K*B))
    moved = reshape(slopes'*step, S, F, K, B)
    costs = ifelse.(cut_terms.coeff .!= 0, max.(cut_terms.objective .+ moved, 0.0), cut_terms.objective)
    return dropdims(sum(costs; dims = 4); dims = 4)
end
