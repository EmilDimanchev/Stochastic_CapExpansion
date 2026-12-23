#==========

Builds the 2045 16-zone case from a PowerGenome 0.11 output folder, demand pathways by zone, and a reference case that
supplies what PowerGenome doesn't: network, outage rates, hydro limits, reserve margins and existing plants' operating costs.
The source and method of every input is in DATA_SOURCES_16z_2045.md.

Usage, from the repo root after including experiments/MGA_Tests.jl:

  convert_powergenome_case("path/to/powergenome_output", "path/to/demand", "inputs/Inputs_16z_2045")

`demand_folder` holds
  demand_pathways.csv  weather_year, hour (1-8760) and Demand_<pathway>_z<N> in MW, already with grid losses
  demand_zones.csv     zone, median_target_twh, data_centre_twh (flat, inside the target), and <pathway>_twh, each
                       pathway's average over the weather years. Pathways from lowest to highest national demand
It must use the same weather years, in the same order, as PowerGenome's profiles.

Annual costs come from capital cost with this file's lives and the settings' Discount rate, never from PowerGenome's
own annual costs, which assume 20 years.

Scenarios.csv is drawn afterwards, by write_joint_scenarios (Draw_scenarios.jl). Until then the case gets a stand-in with one scenario per weather
year, all at median demand and gas price and labelled Median_<year>. A Scenarios.csv with other labels is never replaced.

==========#

const HOURS_PER_YEAR = 8760

# Model technology, whether the plant must stay, and fuel, by PowerGenome technology. New plants are matched on how their
# name starts, and the first match counts. Run-of-river plants join Hydro because the regional energy limits (EPA) cover both.
const POWERGENOME_EXISTING = Dict(
    "Conventional Hydroelectric" => ("Hydro", true, missing), "Run of River Hydroelectric" => ("Hydro", true, missing), "Small Hydroelectric" => ("Hydro", true, missing),
    "Biomass" => ("Biomass", true, "Biomass"), "Geothermal" => ("Geothermal", true, missing), "distributed_generation" => ("Distributed", true, missing),
    "Conventional Steam Coal" => ("Coal existing", false, "Coal"), "Nuclear" => ("Nuclear existing", false, "Uranium"),
    "Natural Gas Fired Combined Cycle" => ("Gas CC existing", false, "Gas"), "Natural Gas Fired Combustion Turbine" => ("Gas CT existing", false, "Gas"),
    "Other_peaker" => ("Gas CT existing", false, "Gas"), "Natural Gas Steam Turbine" => ("Gas ST existing", false, "Gas"),
    "Onshore Wind Turbine" => ("Wind existing", false, missing), "Solar Photovoltaic" => ("Solar existing", false, missing),
    "Offshore Wind Turbine" => ("Offshore existing", false, missing), "Batteries" => ("Battery existing", false, missing),
    "Hydroelectric Pumped Storage" => ("Pumped hydro", true, missing))
const POWERGENOME_NEW = ["NaturalGas_2-on-1 Combined Cycle (H-Frame) 95% CCS" => ("Gas CCS new", "Gas"), "NaturalGas_2-on-1 Combined Cycle (H-Frame)" => ("Gas CC new", "Gas"),
                         "NaturalGas_Combustion Turbine (F-Frame)" => ("Gas CT new", "Gas"), "UtilityPV" => ("Solar", missing), "LandbasedWind" => ("Wind", missing),
                         "OffShoreWind_Class3_Moderate_fixed" => ("Offshore fixed", missing), "OffShoreWind_Class8_Moderate_floating" => ("Offshore floating", missing),
                         "Utility-Scale Battery Storage" => ("Battery", missing)]
# Technologies whose hourly output comes from PowerGenome. The rest are limited by outage rates.
const POWERGENOME_PROFILED = ("Solar", "Wind", "Offshore fixed", "Offshore floating", "Solar existing", "Wind existing", "Offshore existing", "Distributed")

function read_powergenome_resources(folder)
    path = joinpath(folder, "base", "Inputs", "Inputs_p1", "resources")
    isdir(path) || error("$folder isn't a PowerGenome output folder; no $path.")
    files = filter(f -> endswith(f, ".csv") && !occursin("multistage", f), readdir(path))
    resources = reduce((a, b) -> vcat(a, b; cols = :union), [CSV.read(joinpath(path, f), DataFrame; stringtype = String) for f in files])
    group(r) = begin
        if r.New_Build == 1
            i = findfirst(((name, _),) -> startswith(r.technology, name), POWERGENOME_NEW)
            return i === nothing ? nothing : (POWERGENOME_NEW[i][2][1], false, POWERGENOME_NEW[i][2][2])
        end
        return get(POWERGENOME_EXISTING, r.technology, nothing)
    end
    groups = group.(eachrow(resources))
    unknown = unique(resources.technology[isnothing.(groups)])
    isempty(unknown) || error("No model technology for PowerGenome technologies: $(join(unknown, ", ")). Add them to POWERGENOME_EXISTING or POWERGENOME_NEW.")
    resources.Technology, resources.Must_stay, resources.Model_fuel = getindex.(groups, 1), getindex.(groups, 2), getindex.(groups, 3)
    # Groups PowerGenome lists with no plants
    return resources[(resources.New_Build .== 1) .| (coalesce.(resources.Existing_Cap_MW, 0.0) .> 0), :]
end

# Blend weights of the demand pathways for a national level (TWh): linear between the two pathways around it, else the
# nearest one. `totals` are the pathways' national totals, ascending. The same rule as make_demand.py.
function demand_blend_weights(level::Real, totals::AbstractVector)
    issorted(totals) || error("Demand pathways must go from lowest to highest, got $totals TWh.")
    weights = zeros(length(totals))
    level <= totals[1] && (weights[1] = 1.0; return weights)
    level >= totals[end] && (weights[end] = 1.0; return weights)
    j = searchsortedlast(totals, level)
    weights[j+1] = (level - totals[j]) / (totals[j+1] - totals[j])
    weights[j] = 1 - weights[j+1]
    return weights
end

# Each zone's fixed difference from Henry Hub, 2025$/MMBtu: AEO 2026 regional prices for 2045. Zones not listed are at Henry Hub.
const GAS_DIFFERENCES_2045 = Dict("NYCW" => -1.1, "NYUP" => -1.1, "PJM" => -0.8, "ISNE" => -0.7, "SOU" => 0.4, "NWPP" => 0.4, "WECCC" => 0.4,
                                  "SRCA" => 0.6, "CA" => 0.8, "SRSG" => 1.1)

# Scenarios.csv with one scenario per weather year at median demand and gas price
function median_scenarios(zones, pathways, years, gas_median, gas_differences)
    totals = [sum(zones[!, "$(p)_twh"]) for p in pathways]
    weights = demand_blend_weights(sum(zones.median_target_twh), totals)
    N, blended = length(years), Matrix(zones[:, ["$(p)_twh" for p in pathways]]) * weights
    table = DataFrame(Scenario = ["Median_$y" for y in years], Probability = fill(1 / N, N), Weather = 1:N)
    foreach(((p, w),) -> table[!, "Blend_$p"] = fill(w, N), zip(pathways, weights))
    for z in 1:nrow(zones)
        table[!, "Demand_scale_z$z"] = fill((zones.median_target_twh[z] - zones.data_centre_twh[z]) / blended[z], N)
        table[!, "Demand_block_MW_z$z"] = fill(zones.data_centre_twh[z] * 1e6 / HOURS_PER_YEAR, N)
        table[!, "Gas_price_z$z"] = fill(gas_median + get(gas_differences, zones.zone[z], 0.0), N)
    end
    return table
end

# Technologies.csv, and the hourly profiles it names (hours × zones). Wind and solar sites are ranked within each zone by
# cost per MWh, so tier 1 is every zone's cheapest.
function build_powergenome_technologies(resources, variability, reference, zones, discount_rate; inflation, life, capture_rate, credit_per_t, storage_cost_per_t, carbon)
    Z = nrow(zones)
    rows = resources[.!in.(resources.Technology, Ref(("Battery", "Battery existing", "Pumped hydro"))), :]
    upfront(r) = r.capex_mw * r.regional_cost_multiplier + r.interconnect_capex_mw
    for technology in ("Solar", "Wind"), z in 1:Z
        members = findall((rows.Technology .== technology) .& (rows.Zone .== z))
        cost_per_mwh = [(upfront(r) * capital_recovery_factor(discount_rate, life) + r.Fixed_OM_Cost_per_MWyr) / mean(variability[!, r.Resource]) for r in eachrow(rows[members, :])]
        for (tier, i) in enumerate(sortperm(cost_per_mwh))
            rows.Technology[members[i]] = "$technology T$tier"
        end
    end

    table, profiles = DataFrame(), Dict{String,Matrix{Float64}}()
    for group in groupby(rows, :Technology, sort = true)
        name = first(group.Technology)
        kind, is_new, fuel = replace(name, r" T\d+$" => ""), first(group.New_Build) == 1, first(group.Model_fuel)
        zone_rows = [group[group.Zone .== z, :] for z in 1:Z]
        capacity(frame) = is_new ? [mw > 0 ? mw : GENX_UNLIMITED_MW for mw in frame.Max_Cap_MW] : Float64.(frame.Existing_Cap_MW)
        offered = nrow.(zone_rows) .> 0
        by_zone(f) = [offered[z] ? f(z) : missing for z in 1:Z]
        zone_mean(column) = by_zone(z -> _weighted_mean(zone_rows[z][!, column], capacity(zone_rows[z])))
        has_profile = kind in POWERGENOME_PROFILED
        if has_profile
            profiles[replace(name, " " => "_")] = reduce(hcat, [offered[z] ? _genx_profile_matrix(variability, zone_rows[z].Resource, capacity(zone_rows[z])) : zeros(nrow(variability)) for z in 1:Z])
        end
        heat_rate = ismissing(fuel) ? missing : _weighted_mean(group.Heat_Rate_MMBTU_per_MWh, capacity(group))
        captured = kind == "Gas CCS new" ? capture_rate : 0.0
        forced, planned = has_profile ? (0.0, 0.0) : get(GENX_OUTAGE_RATES, replace(kind, r" (existing|new)$" => ""), (0.0, 0.0))
        if is_new
            allequal(group.capex_mw) && allequal(group.Fixed_OM_Cost_per_MWyr) || error("$name: plant costs differ within the technology, which Technologies.csv can't hold.")
            capex, fixed_om = first(group.capex_mw) / 1000, first(group.Fixed_OM_Cost_per_MWyr) / 1000
            # CO2 transport and storage isn't in NREL's cost
            variable_om = coalesce(first(group.Var_OM_Cost_per_MWh), 0.0) + (captured > 0 ? emission_intensity(heat_rate, carbon[fuel]) * captured * storage_cost_per_t : 0.0)
            cost_multiplier = by_zone(z -> 1.0)
        else
            old = findfirst(==(name), reference.Technology)
            old === nothing && error("$name isn't in the reference case, which supplies existing plants' operating costs.")
            capex, fixed_om, variable_om = 0.0, inflation * reference.Fixed_OM_per_kW_yr[old], inflation * reference.Variable_OM_per_MWh[old]
            # Zones the reference has none in pay the technology's average
            cost_multiplier = by_zone(z -> coalesce(reference[old, "Cost_multiplier_z$z"], 1.0))
        end
        limit = kind == "Hydro" ? findfirst(==("Hydro"), reference.Technology) : nothing
        row = DataFrame("Technology" => name, "Capex_per_kW" => capex, "Fixed_OM_per_kW_yr" => fixed_om, "Life_years" => life, "Fuel" => fuel,
                        "Heat_rate_MMBtu_per_MWh" => heat_rate, "Variable_OM_per_MWh" => variable_om, "Capture_rate" => captured,
                        "Capture_credit_per_t" => captured > 0 ? credit_per_t : missing,
                        "Energy_limit_CF" => limit === nothing ? missing : reference.Energy_limit_CF[limit], "Profile" => has_profile ? replace(name, " " => "_") : missing,
                        "Forced_outage_rate" => forced, "Planned_outage_rate" => planned,
                        "CES_eligible" => ismissing(fuel) || fuel in ("Uranium", "Biomass") || captured > 0 ? 1 : 0, "Contracted" => 1, "CRM_derate" => has_profile ? 0.8 : 1.0)
        total = by_zone(z -> min(sum(capacity(zone_rows[z])), GENX_UNLIMITED_MW))
        columns = ["Cost_multiplier" => cost_multiplier, "Capex_multiplier" => is_new ? zone_mean("regional_cost_multiplier") : fill(missing, Z),
                   "Connection_per_kW" => is_new ? zone_mean("interconnect_capex_mw") ./ 1000 : fill(missing, Z),
                   "Capacity_LB" => by_zone(z -> first(group.Must_stay) ? total[z] : 0.0), "Capacity_UB" => total,
                   "Heat_rate_MMBtu_per_MWh" => ismissing(fuel) ? fill(missing, Z) : zone_mean("Heat_Rate_MMBTU_per_MWh"),
                   "Energy_limit_CF" => by_zone(z -> limit === nothing ? missing : reference[limit, "Energy_limit_CF_z$z"])]
        for (column, values) in columns, z in 1:Z
            row[!, "$(column)_z$z"] = [values[z]]
        end
        table = vcat(table, row; cols = :union)
    end

    # The library's "Wind" and "Solar" columns: each zone's new sites, else its existing plants
    for technology in ("Wind", "Solar")
        tiers = filter(name -> startswith(name, "$technology T"), table.Technology)
        profiles[technology] = reduce(hcat, map(1:Z) do z
            limit(name) = coalesce(only(table[table.Technology .== name, "Capacity_UB_z$z"]), 0.0)
            sources = filter(name -> limit(name) > 0, tiers)
            isempty(sources) && (sources = filter(name -> name == "$technology existing" && limit(name) > 0, table.Technology))
            isempty(sources) ? zeros(nrow(variability)) :
                sum(limit(name) .* profiles[replace(name, " " => "_")][:, z] for name in sources) ./ sum(limit, sources)
        end)
    end
    return table, profiles
end

function build_powergenome_storage(resources, reference_storage; inflation, battery_hours, battery_life, battery_credit)
    table = DataFrame()
    for r in eachrow(sort(resources[in.(resources.Technology, Ref(("Battery", "Pumped hydro"))), :], [:Technology, :Zone]))
        common = (Resources = "$(r.Technology)-z$(r.Zone)", Zone = r.Zone, Storage = 0)
        if r.Technology == "Battery"
            # Capital and fixed costs have a part per MW and a part per MWh
            push!(table, merge(common, (Power_to_energy_ratio = 1 / battery_hours, Loss_discharge = r.Eff_Down, Loss_charge = r.Eff_Up, Capacity_LB = 0.0, Capacity_UB = GENX_UNLIMITED_MW,
                Capex_per_kW = (r.capex_mw + battery_hours * r.capex_mwh) / 1000, Fixed_OM_per_kW_yr = (r.Fixed_OM_Cost_per_MWyr + battery_hours * r.Fixed_OM_Cost_per_MWhyr) / 1000,
                Life_years = battery_life, Capex_credit = battery_credit, Capex_multiplier = r.regional_cost_multiplier, Connection_per_kW = r.interconnect_capex_mw / 1000)))
        else
            old = findfirst(startswith(r.Technology), reference_storage.Resources)
            push!(table, merge(common, (Power_to_energy_ratio = r.Existing_Cap_MW / r.Existing_Cap_MWh, Loss_discharge = r.Eff_Down, Loss_charge = r.Eff_Up, Capacity_LB = r.Existing_Cap_MW,
                Capacity_UB = r.Existing_Cap_MW, Capex_per_kW = 0.0, Fixed_OM_per_kW_yr = inflation * reference_storage.Fixed_OM_per_kW_yr[old], Life_years = 30.0,
                Capex_credit = 0.0, Capex_multiplier = 1.0, Connection_per_kW = 0.0)))
        end
    end
    return table
end

# Weather_library.csv: `rep_weeks` weeks of each weather year, chosen once and shared by all its scenarios. `pathways` is
# name => hours × zones for the whole record, `reference_demand` the median demand used to choose the weeks. Every
# pathway's own peak week is kept too, since electrification can move the peak to winter.
function build_powergenome_library(pathways, reference_demand, profiles, years, period_length; rep_weeks)
    n_weeks, Z = HOURS_PER_YEAR ÷ period_length, size(reference_demand, 2)
    tables, weeks_table = DataFrame[], DataFrame()
    profile_names = sort!(collect(keys(profiles)))
    for (k, year) in enumerate(years)
        all_hours = (k-1)*HOURS_PER_YEAR+1:k*HOURS_PER_YEAR
        whole_weeks = all_hours[1:n_weeks*period_length]       # the last day of the year isn't in a week
        demand, wind, solar = reference_demand[whole_weeks, :], profiles["Wind"][whole_weeks, :], profiles["Solar"][whole_weeks, :]
        peak_week(series) = (argmax(vec(sum(series[whole_weeks, :], dims = 2))) - 1) ÷ period_length + 1
        forced = unique(vcat(_extreme_weeks(demand, wind, solar, period_length), [peak_week(series) for (_, series) in pathways]))
        weeks, counts = select_representative_weeks(_week_features(demand, wind, solar, period_length), rep_weeks; forced = forced)
        hours = reduce(vcat, [whole_weeks[(w-1)*period_length+1:w*period_length] for w in weeks])
        # Hours each model hour stands for, so that the year has all 8,760
        weights = repeat(counts .* (HOURS_PER_YEAR / (n_weeks * period_length)), inner = period_length)
        table = DataFrame(Scenario = k, Year = year, Source_file = 1, Zone_profiles = "source", Period = repeat(1:rep_weeks, inner = period_length),
                          Hour = repeat(1:period_length, outer = rep_weeks), Weight = weights .* period_length)
        # Clustering shifts annual totals a little, so each zone's demand and resource energy is put back
        for (name, series) in pathways, z in 1:Z
            table[!, "Demand_$(name)_z$z"] = round.(Int, _rescale_to_total(series[hours, z], weights, sum(series[all_hours, z])))
        end
        for name in profile_names, z in 1:Z
            table[!, "$(name)_z$z"] = round.(_rescale_to_total(profiles[name][hours, z], weights, sum(profiles[name][all_hours, z]); limit = 1.0), digits = 4)
        end
        push!(tables, table)
        first_days = Date(year) .+ Day.(7 .* (weeks .- 1))
        append!(weeks_table, DataFrame(Scenario = k, Year = year, Period = 1:rep_weeks, Week = weeks, First_day = first_days, Last_day = first_days .+ Day(6), Weeks_represented = counts,
                                       Always_kept = in.(weeks, Ref(forced))))
    end
    return reduce(vcat, tables), weeks_table
end

# Reference network with costs in new dollars. Lines the reference has no cost for would expand for free, so they get the
# other lines' average.
function _powergenome_network(reference, inflation)
    table = copy(reference)
    costs = inflation .* Float64.(table.CAPEX_per_MW)
    costs[costs .== 0] .= mean(costs[costs .> 0])
    table.CAPEX_per_MW = round.(costs, digits = 1)
    return table
end

# The reference case's settings (unserved-energy costs and reserve margins included) with this case's discount rate, and no
# scenario grid, because Scenarios.csv gives the scenarios
function _write_powergenome_settings(reference_folder, new_folder, discount_rate, crm_zones)
    lines = readlines(joinpath(reference_folder, "settings.yaml"))
    block_start = findfirst(line -> occursin(r"^\"?(Discount rate|Scenarios|CRM zones)\"?:", line), lines)
    kept = lines[1:block_start-1]
    while startswith(kept[end], "# ") && !startswith(kept[end], "# ~")      # the old block's own comments
        pop!(kept)
    end
    open(joinpath(new_folder, "settings.yaml"), "w") do io
        println(io, join(kept, "\n"))
        println(io, "# Real, for every technology: about NREL ATB's value without tax credits")
        println(io, "Discount rate: $discount_rate")
        println(io, "# Scenarios.csv lists the scenarios. To run only some of them, give their numbers: Scenarios: {Subset: [1, 2, 3]}")
        println(io, "Scenarios: {}")
        YAML.write(io, Dict("CRM zones" => crm_zones))
    end
    della = joinpath(reference_folder, "settings_della.yaml")
    isfile(della) && cp(della, joinpath(new_folder, "settings_della.yaml"); force = true)
end

"""
    convert_powergenome_case(powergenome_folder, demand_folder, new_folder; kwargs...) -> report

Writes the 2045 case to `new_folder` (see the top of this file). Keywords, all in 2025 dollars: `discount_rate`, `life`,
`battery_life`, `battery_hours`, `battery_credit` (share of capital cost), `capture_credit` and `storage_cost_per_t` (\$ per tonne
of CO2 captured), `gas_median`, `gas_differences` (by region, for the stand-in scenarios; Draw_scenarios.jl uses the same ones), `fuels`, `inflation` (from the
reference case's 2020 dollars), `rep_weeks`, `reference_folder` and `overwrite`.
"""
function convert_powergenome_case(powergenome_folder::AbstractString, demand_folder::AbstractString, new_folder::AbstractString;
                                  reference_folder::AbstractString = joinpath("inputs", "Inputs_16z_GenX"), rep_weeks::Integer = 12, period_length::Integer = 168,
                                  discount_rate = 0.043, life = 30.0, battery_life = 15.0, battery_hours = 4.0, battery_credit = 0.125,
                                  capture_rate = 0.95, capture_credit = 16.0,
                                  inflation = 321.943 / 258.811,                 # consumer prices, 2020 to 2025 (PowerGenome's cpi_data.csv)
                                  storage_cost_per_t = 27.0 * inflation,         # the reference case's CO2 transport and storage, 2020 dollars
                                  fuels = DataFrame(Fuel = ["Gas", "Coal", "Uranium", "Oil", "Biomass"], Carbon_t_per_MMBtu = [0.053, 0.095, 0.0, 0.073, 0.0],
                                                    Price_per_MMBtu = [missing, 2.47, 0.49, 22.74, round(5.0 * inflation, digits = 2)]),
                                  gas_median = 5.0,
                                  gas_differences = GAS_DIFFERENCES_2045,
                                  overwrite::Bool = false)
    if isdir(new_folder) && !isempty(readdir(new_folder))
        overwrite || error("$new_folder already has files. Pass overwrite = true to replace them.")
    end
    read_table(path...) = CSV.read(joinpath(path...), DataFrame; stringtype = String)
    resources = read_powergenome_resources(powergenome_folder)
    variability = CSV.read(joinpath(powergenome_folder, "base", "Inputs", "Inputs_p1", "system", "Generators_variability.csv"), DataFrame; types = Float64)
    zones, demand = read_table(demand_folder, "demand_zones.csv"), read_table(demand_folder, "demand_pathways.csv")
    reference, reference_network = read_table(reference_folder, "Technologies.csv"), read_table(reference_folder, "Network.csv")
    reference_storage, reference_settings = read_table(reference_folder, "Resources_storage.csv"), load_settings(reference_folder)

    # The three sources must agree on zones and hours
    Z = nrow(zones)
    all(r -> zones.zone[r.Zone] == r.region, eachrow(resources)) || error("PowerGenome's zone numbers don't follow the order of demand_zones.csv.")
    count(c -> occursin(r"^z\d+$", c), names(reference_network)) == Z || error("$reference_folder doesn't have $Z zones.")
    years = unique(demand.weather_year)
    nrow(demand) == nrow(variability) == length(years) * HOURS_PER_YEAR || error("Expected $(HOURS_PER_YEAR) hours for each of $(length(years)) weather years; demand has $(nrow(demand)), PowerGenome $(nrow(variability)).")
    demand.weather_year == repeat(years, inner = HOURS_PER_YEAR) && demand.hour == repeat(1:HOURS_PER_YEAR, outer = length(years)) || error("demand_pathways.csv must be sorted by weather_year and hour.")
    pathway_names = [String(m[1]) for m in match.(r"^Demand_(.+)_z1$", names(demand)) if m !== nothing]
    pathways = [name => Matrix{Float64}(demand[:, ["Demand_$(name)_z$z" for z in 1:Z]]) for name in pathway_names]
    for (name, series) in pathways
        average = vec(sum(series, dims = 1)) ./ length(years) ./ 1e6
        all(isapprox.(average, zones[!, "$(name)_twh"]; rtol = 1e-3)) || error("Pathway $name doesn't match its averages in demand_zones.csv.")
    end

    carbon = Dict(fuels.Fuel .=> fuels.Carbon_t_per_MMBtu)
    technologies, profiles = build_powergenome_technologies(resources, variability, reference, zones, discount_rate; inflation = inflation, life = life,
        capture_rate = capture_rate, credit_per_t = capture_credit, storage_cost_per_t = storage_cost_per_t, carbon = carbon)
    storage = build_powergenome_storage(resources, reference_storage; inflation = inflation, battery_hours = battery_hours, battery_life = battery_life, battery_credit = battery_credit)
    scenarios = median_scenarios(zones, pathway_names, years, gas_median, gas_differences)
    median_demand = sum(scenarios[1, "Blend_$name"] .* series for (name, series) in pathways) .* [scenarios[1, "Demand_scale_z$z"] for z in 1:Z]' .+
                    [scenarios[1, "Demand_block_MW_z$z"] for z in 1:Z]'
    library, weeks = build_powergenome_library(pathways, median_demand, profiles, years, period_length; rep_weeks = rep_weeks)

    mkpath(new_folder)
    for (file, table) in (("Weather_library.csv", library), ("Technologies.csv", technologies), ("Resources_storage.csv", storage), ("Fuels.csv", fuels),
                          ("Network.csv", _powergenome_network(reference_network, inflation)), ("Representative_weeks.csv", weeks), ("Demand_zones.csv", zones))
        CSV.write(joinpath(new_folder, file), table)
    end
    _write_powergenome_settings(reference_folder, new_folder, discount_rate, reference_settings["CRM zones"])

    scenarios_path = joinpath(new_folder, "Scenarios.csv")
    if !isfile(scenarios_path) || all(startswith("Median_"), string.(read_table(scenarios_path).Scenario))
        CSV.write(scenarios_path, scenarios)
        @warn("$scenarios_path is a stand-in: one scenario per weather year, all at median demand and gas price.")
    end
    @info("Built $new_folder: $(nrow(technologies)) technologies, $(nrow(storage)) storage resources, $(length(years)) weather years of $rep_weeks weeks.")
    return (technologies = technologies, storage = storage, weeks = weeks, scenarios = scenarios)
end
