#==========

What a full-payload subproblem reports for each zone, summed over the year (write_subproblem_results).

OUTCOME_METRICS is the one list of them: it sets the columns of a subproblem's "Outcomes by zone"
matrix (zones × metrics) and the by_zone/ datasets of the outcome file (src/results/Write_outcomes.jl).
To add a metric, add a row here and a column in zonal_outcomes.

Every column is a sum over hours, so a scenario's time blocks combine by adding (BLOCK_SUM_KEYS).
The average price is the one ratio: workers return its numerator, the weighted price sum, and main
divides by "Hours" (average_prices).

==========#

const OUTCOME_METRICS = (
    (name = "op_cost",        units = "\$",    description = "Operating cost: generation, non-served energy and capacity-reserve slack. Generation is counted in the zone that produces it. Sums over zones to the scenario's operating cost."),
    (name = "nse_cost",       units = "\$",    description = "Cost of non-served energy, all segments (part of op_cost)"),
    (name = "crm_slack_cost", units = "\$",    description = "Capacity-reserve slack penalty (part of op_cost; 0 with the CRM off)"),
    (name = "nse_emergency",  units = "MWh",   description = "Emergency load shedding (non-served energy segment 1)"),
    (name = "nse_voluntary",  units = "MWh",   description = "Voluntary curtailment (non-served energy segments 2 and up)"),
    (name = "nse_hours",      units = "h",     description = "Hours a year with more than 1 MW of emergency load shedding"),
    (name = "price_avg",      units = "\$/MWh", description = "Average power price over the year's hours, weighted by representative period"),
    (name = "load_payment",   units = "\$",    description = "Hourly price × served demand. Over served demand (demand_mwh - nse_emergency - nse_voluntary) it gives the load-weighted price"),
    (name = "emissions",      units = "t",     description = "CO2 emitted by the zone's generators"),
    (name = "net_imports",    units = "MWh",   description = "Net energy received over transmission lines, after losses. Sums over zones to minus the line losses."))

# The metric names, in column order
outcome_names() = [m.name for m in OUTCOME_METRICS]

# The column of `metric` in zonal_outcomes' matrix (its row in OUTCOME_METRICS)
function outcome_column(metric::AbstractString)
    column = findfirst(m -> m.name == metric, OUTCOME_METRICS)
    column === nothing && error("Unknown outcome metric \"$metric\"; use one of $(outcome_names()).")
    return column
end

# Emergency load shedding below this isn't counted as an hour of shortage (solver noise)
const NSE_HOUR_THRESHOLD_MW = 1.0

# Zones × OUTCOME_METRICS for a solved subproblem. The price_avg column holds the weighted price sum
# over this block's hours, not the average yet (see the header).
function zonal_outcomes(ED::Model, inputs, settings)
    weights = ED.ext[:Period_weights_scenario]
    scale_cost, scale_demand = settings["Scaling factor cost"], settings["Scaling factor demand"]
    to_dollars = scale_cost*scale_demand
    Z = inputs["Number of zones"]

    annual(hourly) = vec(sum(weights .* hourly; dims = 1))      # T × Z to annual totals by zone
    unserved = value.(ED[:y]).*scale_demand                     # segments × T × Z, MW
    emergency = unserved[1, :, :]
    voluntary = dropdims(sum(unserved[2:end, :, :]; dims = 1); dims = 1)
    served = value.(ED[:demand]).*scale_demand .- emergency .- voluntary
    price = dual.(ED[:power_balance]).*scale_cost./weights      # $/MWh
    net_imports = Z > 1 ? annual(net_line_imports(ED, inputs).*scale_demand) : zeros(Z)

    columns = (
        op_cost        = value.(ED[:cost_by_zone]).*to_dollars,
        nse_cost       = annual(value.(ED[:cost_nse])).*to_dollars,
        crm_slack_cost = value.(ED[:crm_slack_cost_by_zone]).*to_dollars,
        nse_emergency  = annual(emergency),
        nse_voluntary  = annual(voluntary),
        nse_hours      = annual(emergency .> NSE_HOUR_THRESHOLD_MW),
        price_avg      = annual(price),
        load_payment   = annual(price .* served),
        emissions      = value.(ED[:emissions_by_zone]).*scale_demand,
        net_imports    = net_imports)
    return reduce(hcat, [columns[Symbol(name)] for name in outcome_names()])
end

# One metric of a subproblem or scenario result, by zone
zonal_outcome(output::AbstractDict, metric::AbstractString) = output["Outcomes by zone"][:, outcome_column(metric)]

# Average price by zone, $/MWh: every hour of the year counts once, so each representative period
# counts by the hours it stands for.
average_prices(output::AbstractDict) = zonal_outcome(output, "price_avg") ./ output["Hours"]
