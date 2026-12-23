#==========

Builds the `inputs` dictionary from one input folder (see Convert_inputs.jl for the file layout):
costs come from Technologies.csv and Fuels.csv, and hourly data from Weather_library.csv. Scenarios are either
the grid settings.yaml describes (gas and demand distributions, and a number of weather scenarios) or the
rows of Scenarios.csv, if the folder has one (scenario_table.jl).

Optional columns, which change nothing when absent:
  Network.csv       Loss_fraction (share lost in transit); Existing_capacity_back (MW from the line's -1 zone to its
                    +1 zone, where it differs from Existing_capacity)
  Technologies.csv  Heat_rate_MMBtu_per_MWh_z<N> and Energy_limit_CF_z<N> (a zone's own value; blank uses the
                    technology's), Capacity_LB_z<N>, Capacity_UB_z<N>, Capture_rate, Energy_limit_CF,
                    Capex_multiplier_z<N> (on capital cost only; Cost_multiplier_z<N> also scales fixed O&M),
                    Capex_credit (investment tax credit, a share of capital cost), Connection_per_kW_z<N> (grid
                    connection), Capture_credit_per_t ($ per ton of CO2 captured, taken off operating cost)
  Resources_storage.csv  Capex_multiplier, Capex_credit, Connection_per_kW
  Weather_library.csv  Year (the calendar year of each weather scenario, for results files)

==========#

# Reads Weather_library.csv into arrays over the whole library: wind and solar are T × Z × K, demand is
# T × Z × K × P (demand pathways), and weights are T × K in hours per model hour. Demand is either Demand_z<N>,
# one pathway named "", or Demand_<pathway>_z<N>, which needs Scenarios.csv to say how to blend them.
function load_weather_library(inputs_path, Z::Int)
    library = CSV.read(joinpath(inputs_path, "Weather_library.csv"), DataFrame)
    sort!(library, [:Scenario, :Period, :Hour])
    scenarios = sort(unique(library.Scenario))
    K = length(scenarios)
    K > 0 || error("Weather_library.csv in $inputs_path has no scenarios.")
    scenarios == collect(1:K) || error("Weather_library.csv scenarios must be numbered 1 to $K.")
    period_length = maximum(library.Hour)
    n_periods = maximum(library.Period)
    T = period_length * n_periods
    nrow(library) == T * K || error("Weather_library.csv should have $(T * K) rows ($K scenarios × $T hours), found $(nrow(library)).")

    column(name) = reshape(Float64.(library[!, name]), T, K)
    zonal(prefix) = cat([reshape(column("$(prefix)_z$z"), T, 1, K) for z in 1:Z]...; dims = 2)
    zonal_names = unique(String(m[1]) for m in match.(r"^(.+)_z\d+$", names(library)) if m !== nothing)
    is_demand(name) = name == "Demand" || startswith(name, "Demand_")
    demand_names = filter(is_demand, zonal_names)
    isempty(demand_names) && error("Weather_library.csv in $inputs_path has no demand columns.")
    "Demand" in demand_names && length(demand_names) > 1 && error("Weather_library.csv in $inputs_path has both Demand_z<N> and demand pathways ($(join(setdiff(demand_names, ["Demand"]), ", "))).")
    # Any other <Name>_z<N> column is an availability profile a technology can name
    profile_names = filter(!is_demand, zonal_names)
    first_rows = [findfirst(==(k), library.Scenario) for k in 1:K]
    return (demand = cat(zonal.(demand_names)...; dims = 4), pathways = [chopprefix(chopprefix(name, "Demand"), "_") for name in demand_names], wind = zonal("Wind"), solar = zonal("Solar"),
            profiles = Dict(name => zonal(name) for name in profile_names),
            weights = column("Weight") ./ period_length, period_length = period_length, n_periods = n_periods,
            source_files = library.Source_file[first_rows], years = "Year" in names(library) ? Int.(library.Year[first_rows]) : collect(1:K))
end

# Planned outages go in low-demand periods: each period's factor is proportional to its gap below the
# year's peak and averages 1 across the year's weighted hours, so a technology's annual rate is kept.
function planned_outage_factors(system_demand::AbstractVector, weights::AbstractVector, period_length::Int)
    period_peak = vec(maximum(reshape(system_demand, period_length, :), dims = 1))
    period_weight = vec(sum(reshape(weights, period_length, :), dims = 1))
    gap = maximum(period_peak) .- period_peak
    weighted_gap = sum(gap .* period_weight) / sum(period_weight)
    weighted_gap > 0 || error("Every period has the same peak, so planned outages can't be placed.")
    return gap ./ weighted_gap
end

# Hourly availability (T × G × K) of each generator: wind and solar from the library, and thermal
# technologies from their forced and planned outage rates. `system_demand` (T × K) is the demand planned outages avoid.
function generation_availability(technologies, resource_technology, resource_zone, library, selected, system_demand)
    T, G, K = size(library.demand, 1), length(resource_technology), length(selected)
    availability = ones(T, G, K)
    for (index, k) in enumerate(selected), g in 1:G
        row = technologies[resource_technology[g], :]
        if !ismissing(row.Profile)
            haskey(library.profiles, row.Profile) || error("Unknown Profile \"$(row.Profile)\" for $(row.Technology). Valid options: $(join(sort!(collect(keys(library.profiles))), ", ")), or blank.")
            profiles = library.profiles[row.Profile]
            availability[:, g, index] = profiles[:, resource_zone[g], k]
        else
            factors = planned_outage_factors(system_demand[:, index], library.weights[:, k], library.period_length)
            planned = row.Planned_outage_rate .* factors
            maximum(planned) <= 1 || error("$(row.Technology): planned outages exceed 100% in a period; lower Planned_outage_rate.")
            availability[:, g, index] = (1 - row.Forced_outage_rate) .* (1 .- repeat(planned, inner = library.period_length))
        end
    end
    return availability
end

# Capacity bounds (MW) of technology row `t` in zone `z`. Capacity_UB_z<N> columns override the
# technology-wide Capacity_UB, a blank meaning the technology isn't offered there, and
# Capacity_LB_z<N> columns give capacity that must stay (0 if absent).
function technology_capacity_bounds(technologies, t::Int, z::Int)
    upper = "Capacity_UB_z$z" in names(technologies) ? coalesce(technologies[t, "Capacity_UB_z$z"], 0.0) : technologies.Capacity_UB[t]
    lower = "Capacity_LB_z$z" in names(technologies) ? coalesce(technologies[t, "Capacity_LB_z$z"], 0.0) : 0.0
    lower <= upper || error("$(technologies.Technology[t]) in zone $z: Capacity_LB ($lower) is above Capacity_UB ($upper).")
    return Float64(lower), Float64(upper)
end

# Value of `column` for technology row `t` in zone `z`: its <column>_z<N> column where there is one with a value,
# otherwise the technology-wide one.
function technology_zone_value(technologies, column::AbstractString, t::Int, z::Int)
    zonal = "$(column)_z$z" in names(technologies) ? technologies[t, "$(column)_z$z"] : missing
    return coalesce(zonal, technologies[t, column])
end

# The grid of scenarios settings.yaml describes: (weather scenarios of the library used, ScenarioSet)
function load_grid_scenarios!(inputs, settings, library)
    library.pathways == [""] || error("Weather_library.csv has demand pathways ($(join(library.pathways, ", "))), so the case needs a Scenarios.csv.")
    demand = library.demand[:, :, :, 1]
    scenario_settings = settings["Scenarios"]
    demand_fractions, demand_probabilities = select_distribution_scenarios(scenario_settings["Demand"])
    gas_prices, gas_probabilities = select_distribution_scenarios(scenario_settings["Gas"])
    features = weather_features(demand, library.wind, library.solar, library.weights; period_length = library.period_length)
    selected, weather_probabilities = select_weather_scenarios(features, scenario_settings["Weather"]["Count"])

    inputs["Scenario selection"] = Dict(
        "Demand" => Dict("Values" => demand_fractions, "Probabilities" => demand_probabilities),
        "Gas" => Dict("Values" => gas_prices, "Probabilities" => gas_probabilities),
        "Weather" => Dict("Values" => float.(selected), "Probabilities" => weather_probabilities,
                          "Source files" => library.source_files[selected]))

    # Demand scenarios add a flat MW amount sized to each zone. A zone's reference peak is its lowest annual peak across
    # the whole library, so it doesn't change with the selection.
    reference_peak = [minimum(maximum(demand[:, z, k]) for k in axes(demand, 3)) for z in axes(demand, 2)]
    inputs["Demand reference peak"] = reference_peak
    return selected, grid_scenarios(demand_fractions * reference_peak', gas_prices, demand_probabilities, gas_probabilities, weather_probabilities)
end

# The scenarios of Scenarios.csv, keeping only the weather scenarios they use
function load_joint_scenarios!(inputs, scenarios_file, settings, library)
    grid_keys = intersect(["Demand", "Gas", "Weather"], keys(settings["Scenarios"]))
    isempty(grid_keys) || error("$scenarios_file gives the scenarios, so \"Scenarios\" in settings.yaml can't also have $(join(grid_keys, ", ")). Use \"Subset\" to run fewer.")
    scenarios = read_joint_scenarios(scenarios_file, library.pathways, inputs["Number of zones"], size(library.demand, 3))
    selected = sort(unique(scenarios.weather))
    return selected, ScenarioSet(scenarios.label, scenarios.p, [searchsortedfirst(selected, k) for k in scenarios.weather], scenarios.gas_price,
                                 scenarios.blend, scenarios.demand_scale, scenarios.demand_block, nothing)
end

# Hourly system demand of each weather year (T × K), averaged over its scenarios by probability
function mean_system_demand(inputs)
    scenarios = inputs["Scenarios"]
    total, weight = zeros(inputs["Number of periods"], size(inputs["Demand"], 3)), zeros(size(inputs["Demand"], 3))
    for ω in eachindex(scenarios)
        k = scenarios.weather[ω]
        total[:, k] .+= scenarios.p[ω] .* vec(sum(scenario_demand(inputs, ω); dims = 2))
        weight[k] += scenarios.p[ω]
    end
    return total ./ weight'
end

# Upfront cost ($/kW) of row `row` of Technologies.csv in zone `z`, or of Resources_storage.csv (one zone per row,
# `z` = nothing). The columns that change it are optional.
function resource_upfront_cost(row, z::Union{Int,Nothing} = nothing)
    zonal(name) = z === nothing ? name : "$(name)_z$z"
    optional(name, default) = name in names(row) ? Float64(coalesce(row[name], default)) : default
    credit = optional("Capex_credit", 0.0)
    0 <= credit < 1 || error("$(row[1]): Capex_credit must be at least 0 and below 1 (a share, not a percentage), got $credit.")
    return upfront_cost(row.Capex_per_kW; capex_multiplier = optional(zonal("Capex_multiplier"), 1.0), credit = credit,
                        connection_per_kw = optional(zonal("Connection_per_kW"), 0.0))
end

function load_input_data(inputs_path, settings)

    # Collect data here
    inputs = Dict{String, Any}()

    lines_input = CSV.read(joinpath(inputs_path, "Network.csv"), DataFrame, header=true)
    inputs["Number of lines"] = size(lines_input)[1]
    # Collect a list of column names matching z1 z2 etc
    zone_columns = filter(x -> occursin(r"^z\d+$", x), names(lines_input))
    Z = length(zone_columns)
    inputs["Number of zones"] = Z
    inputs["Line capacities"] = Array(lines_input[:, "Existing_capacity"])
    # Existing_capacity is MW from the line's +1 zone to its -1 zone. The other way can differ (optional column, blank or
    # absent: the same).
    inputs["Line capacities back"] = "Existing_capacity_back" in names(lines_input) ?
        Float64.(coalesce.(lines_input[:, "Existing_capacity_back"], inputs["Line capacities"])) : copy(inputs["Line capacities"])
    all(>=(0), inputs["Line capacities back"]) || error("Network.csv in $inputs_path: Existing_capacity_back can't be negative.")
    inputs["Max expansion"] = Array(lines_input[:, "Max_expansion"])
    inputs["CAPEX per MW"] = Array(lines_input[:, "CAPEX_per_MW"])
    inputs["Zone map"] = Array(lines_input[:, zone_columns])
    # Share of the energy sent that is lost on the way (0.028 = 2.8%). Optional column: none means no losses.
    inputs["Line losses"] = "Loss_fraction" in names(lines_input) ? Float64.(lines_input[:, "Loss_fraction"]) : zeros(size(lines_input, 1))
    all(l -> 0 <= l < 1, inputs["Line losses"]) || error("Network.csv in $inputs_path: Loss_fraction must be at least 0 and below 1 (a share, not a percentage).")

    # ~~~
    # Technologies: one row per technology, expanded here to one resource per zone
    # ~~~
    technologies = CSV.read(joinpath(inputs_path, "Technologies.csv"), DataFrame, header=true, stringtype=String)
    fuels = CSV.read(joinpath(inputs_path, "Fuels.csv"), DataFrame, header=true, stringtype=String)
    storage_input = CSV.read(joinpath(inputs_path, "Resources_storage.csv"), DataFrame, header=true, stringtype=String)
    discount_rate = settings["Discount rate"]

    # One resource per zone the technology is offered in
    offered = [(t, z) for t in 1:nrow(technologies) for z in 1:Z if technology_capacity_bounds(technologies, t, z)[2] > 0]
    resource_technology = first.(offered)
    resource_zone = last.(offered)
    gen_resources = ["$(technologies.Technology[t])-z$z" for (t, z) in zip(resource_technology, resource_zone)]
    G = length(gen_resources)
    O = nrow(storage_input)
    storage_flag = O > 0

    inputs["Generation resources"] = gen_resources
    inputs["Number of generation resources"] = G
    inputs["Number of storage resources"] = O
    inputs["Number of resources"] = G + O

    gen_zone_map = zeros(Int, G, Z)
    for g in 1:G
        gen_zone_map[g, resource_zone[g]] = 1
    end
    stor_zone_map = zeros(Int, O, Z)
    for o in 1:O
        stor_zone_map[o, storage_input[o, "Zone"]] = 1
    end
    # Full resource zone map: R × Z  (generation rows first, then storage rows)
    inputs["Resource zone map"] = vcat(gen_zone_map, stor_zone_map)

    # ~~~
    # Scenarios
    # ~~~
    library = load_weather_library(inputs_path, Z)
    T = size(library.demand, 1)
    inputs["Time index"] = collect(1:T)
    inputs["Number of periods"] = T
    scenarios_file = joinpath(inputs_path, "Scenarios.csv")
    joint = isfile(scenarios_file)
    selected, scenarios = joint ? load_joint_scenarios!(inputs, scenarios_file, settings, library) : load_grid_scenarios!(inputs, settings, library)
    inputs["Scenarios"] = scenarios
    inputs["Demand"] = library.demand[:, :, selected, :]       # T × Z × K × P (weather years, demand pathways)
    inputs["Weather years"] = library.years[selected]

    # Representative periods
    inputs["Number of representative periods"] = library.n_periods
    inputs["Set of first periods"] = collect(1:library.period_length:T)
    inputs["Set of last periods"] = collect(library.period_length:library.period_length:T)
    inputs["Period weights"] = library.weights[:, selected]
    # Planned outages follow each weather year's demand, so availability is the same for all its scenarios
    system_demand = joint ? mean_system_demand(inputs) : dropdims(sum(inputs["Demand"]; dims = (2, 4)); dims = (2, 4))
    inputs["Generation availability"] = generation_availability(technologies, resource_technology, resource_zone, library, selected, system_demand)

    # ~~~
    # Costs
    # ~~~
    fuel_row(name) = begin
        match_row = findfirst(==(name), fuels.Fuel)
        match_row === nothing && error("Fuel \"$name\" is not in Fuels.csv.")
        fuels[match_row, :]
    end
    fuel_price(row, gas_price) = ismissing(row.Fuel) ? 0.0 : row.Fuel == "Gas" ? gas_price : fuel_row(row.Fuel).Price_per_MMBtu
    # Capture_rate is optional: the share of a technology's fuel carbon that isn't emitted
    captured(row) = "Capture_rate" in names(technologies) ? coalesce(row.Capture_rate, 0.0) : 0.0
    carbon(row) = ismissing(row.Fuel) ? 0.0 : fuel_row(row.Fuel).Carbon_t_per_MMBtu * (1 - captured(row))
    heat_rates = [Float64(coalesce(technology_zone_value(technologies, "Heat_rate_MMBtu_per_MWh", t, z), 0.0)) for (t, z) in offered]

    credit_per_t(row) = "Capture_credit_per_t" in names(technologies) ? coalesce(row.Capture_credit_per_t, 0.0) : 0.0
    credits = [ismissing(row.Fuel) ? 0.0 : capture_credit(heat_rate, fuel_row(row.Fuel).Carbon_t_per_MMBtu, captured(row), credit_per_t(row))
               for (heat_rate, row) in zip(heat_rates, eachrow(technologies[resource_technology, :]))]

    # $/MWh, G × Ω
    inputs["Variable costs"] = [variable_cost(heat_rates[g],
                                              fuel_price(technologies[resource_technology[g], :], scenarios.gas_price[resource_zone[g], ω]),
                                              technologies.Variable_OM_per_MWh[resource_technology[g]]) - credits[g]
                                for g in 1:G, ω in eachindex(scenarios)]
    # Energy_limit_CF is optional: the share of full-capacity energy a technology can produce in each
    # representative period (see generation_energy_limit in the subproblem), by zone where Energy_limit_CF_z<N> has a
    # value. Blank or 1 means no limit.
    inputs["Energy limit fractions"] = "Energy_limit_CF" in names(technologies) ?
        [Float64(coalesce(technology_zone_value(technologies, "Energy_limit_CF", t, z), 1.0)) for (t, z) in offered] : ones(G)
    all(0 .< inputs["Energy limit fractions"] .<= 1) || error("Energy_limit_CF must be above 0 and at most 1.")
    inputs["CO2 emission intensities"] = [emission_intensity(heat_rates[g], carbon(technologies[t, :])) for (g, t) in enumerate(resource_technology)]

    # $/MW-yr, generation rows first
    gen_investment = [annual_investment_cost(resource_upfront_cost(technologies[t, :], z), technologies.Fixed_OM_per_kW_yr[t], technologies.Life_years[t], discount_rate;
                                             multiplier = technologies[t, "Cost_multiplier_z$z"])
                      for (t, z) in zip(resource_technology, resource_zone)]
    stor_investment = [annual_investment_cost(resource_upfront_cost(storage_input[o, :]), storage_input.Fixed_OM_per_kW_yr[o], storage_input.Life_years[o], discount_rate) for o in 1:O]
    inputs["Investment costs"] = vcat(gen_investment, stor_investment)
    # The fixed O&M part of those, for reporting
    inputs["Fixed O&M costs"] = vcat([1000 * technologies[t, "Cost_multiplier_z$z"] * technologies.Fixed_OM_per_kW_yr[t] for (t, z) in zip(resource_technology, resource_zone)],
                                     1000 .* Float64.(storage_input.Fixed_OM_per_kW_yr))

    # ~~~
    # CRM: outages are already in availability, so thermal derates are 1.0
    # ~~~
    if settings["CRM flag"]
        inputs["CRM Margin"] = Float64.(settings["CRM zones"]["Margin"])
        inputs["CRM Price Cap"] = Float64.(settings["CRM zones"]["Penalty"])
        inputs["CRM Derating Factors"] = Dict(gen_resources[g] => technologies.CRM_derate[resource_technology[g]] for g in 1:G)
    end

    # ~~~
    # Storage and capacity limits
    # ~~~
    gen_bounds = [technology_capacity_bounds(technologies, t, z) for (t, z) in offered]
    x_min, x_max = first.(gen_bounds), last.(gen_bounds)
    if storage_flag
        inputs["Storage power to energy ratio"] = Float64.(storage_input[!,"Power_to_energy_ratio"])
        inputs["Storage discharge loss"] = Float64.(storage_input[!,"Loss_discharge"])
        inputs["Storage charge loss"] = Float64.(storage_input[!,"Loss_charge"])
        inputs["Resources"] = vcat(gen_resources, storage_input[1:end,1])
        inputs["Capacity upper bounds"] = vcat(x_max, storage_input[1:end,"Capacity_UB"])
        storage_min = "Capacity_LB" in names(storage_input) ? Float64.(coalesce.(storage_input[!,"Capacity_LB"], 0.0)) : zeros(O)
        inputs["Capacity lower bounds"] = vcat(x_min, storage_min)
    else
        inputs["Resources"] = gen_resources
        inputs["Capacity upper bounds"] = x_max
        inputs["Capacity lower bounds"] = x_min
    end
    inputs["Storage flag"] = storage_flag
    inputs["Storage"] = storage_input

    # "Subset" is optional: the numbers of the scenarios to keep
    subset = get(settings["Scenarios"], "Subset", nothing)
    return subset === nothing ? inputs : select_scenarios(inputs, Int.(subset))
end
