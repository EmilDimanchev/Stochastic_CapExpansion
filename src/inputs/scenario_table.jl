#==========

The scenario table: one row per scenario ω, the only scenario index the model uses.

Everything that differs between scenarios is looked up here: which weather year it has, its gas price
and demand in each zone, and its probability. Hourly data is stored once per weather year (and demand
pathway), never per scenario.

A case's scenarios come from one of:
  - a grid: every combination of the demand, gas and weather scenarios chosen in settings.yaml
    (grid_scenarios), numbered with demand varying fastest, then gas, then weather. That order is the one
    saved cut archives and outcome files use.
  - Scenarios.csv in the input folder (read_joint_scenarios): one row per scenario, each with its own demand by
    zone, gas price by zone and weather year. Columns:
      Scenario                 name used in results files, e.g. S001 (letters, digits and _)
      Probability              sums to 1
      Weather                  Scenario number in Weather_library.csv
      Blend_<pathway>          weight of each demand pathway, summing to 1. Pathways are the Demand_<pathway>_z<N>
                               columns of Weather_library.csv; with plain Demand_z<N> there are no Blend columns
      Demand_scale_z<N>        multiplies the blended hourly demand
      Demand_block_MW_z<N>     MW added to every hour, after scaling (data centres)
      Gas_price_z<N>           $/MMBtu
Either way, "Scenarios: Subset" in the settings (scenario numbers) keeps only some of them.

==========#

struct ScenarioSet
    label::Vector{String}            # Ω names, used in results files: D_1_F_2_W_3 in a grid
    p::Vector{Float64}               # Ω probabilities
    weather::Vector{Int}             # Ω weather years: the K index of the loaded hourly data
    gas_price::Matrix{Float64}       # Z × Ω, $/MMBtu
    # Hourly demand in zone z is demand_scale[z,ω] × the blend[:,ω]-weighted sum of the demand pathways, plus
    # demand_block[z,ω] MW in every hour. One pathway with weight 1 and scale 1 is the weather year's own demand.
    blend::Matrix{Float64}           # P × Ω, weight of each demand pathway
    demand_scale::Matrix{Float64}    # Z × Ω
    demand_block::Matrix{Float64}    # Z × Ω, MW
    levels::Union{Vector{NTuple{3,Int}}, Nothing}   # Ω (demand, gas, weather) scenario numbers of a grid
end

# By content; the default for a struct holding arrays is identity
Base.:(==)(a::ScenarioSet, b::ScenarioSet) = all(getfield(a, f) == getfield(b, f) for f in fieldnames(ScenarioSet))
Base.length(scenarios::ScenarioSet) = length(scenarios.p)
Base.eachindex(scenarios::ScenarioSet) = Base.OneTo(length(scenarios))

# Number of scenarios Ω, and their probabilities
n_scenarios(inputs::AbstractDict) = length(inputs["Scenarios"])
scenario_probabilities(inputs::AbstractDict) = inputs["Scenarios"].p

# Every combination of the demand (S), gas (F) and weather (K) scenarios. `demand_adders` is S × Z MW, added to
# every hour; gas costs the same in every zone.
function grid_scenarios(demand_adders::AbstractMatrix, gas_prices::AbstractVector, P_s::AbstractVector, P_f::AbstractVector, P_k::AbstractVector)
    Z = size(demand_adders, 2)
    levels = vec([(s, f, k) for s in eachindex(P_s), f in eachindex(P_f), k in eachindex(P_k)])
    Ω = length(levels)
    return ScenarioSet(["D_$(s)_F_$(f)_W_$(k)" for (s, f, k) in levels], [P_s[s]*P_f[f]*P_k[k] for (s, f, k) in levels], last.(levels),
                       [gas_prices[levels[ω][2]] for _ in 1:Z, ω in 1:Ω], ones(1, Ω), ones(Z, Ω),
                       [demand_adders[levels[ω][1], z] for z in 1:Z, ω in 1:Ω], levels)
end

# Scenarios.csv as a ScenarioSet, with `weather` still in library numbers. `pathways` are the demand pathways of the
# weather library and `n_weather` its number of scenarios.
function read_joint_scenarios(path::AbstractString, pathways::AbstractVector{<:AbstractString}, Z::Int, n_weather::Int)
    table = CSV.read(path, DataFrame; stringtype = String)
    blends = pathways == [""] ? String[] : "Blend_" .* pathways
    zonal(prefix) = ["$(prefix)_z$z" for z in 1:Z]
    expected = vcat("Scenario", "Probability", "Weather", blends, zonal("Demand_scale"), zonal("Demand_block_MW"), zonal("Gas_price"))
    problem(text) = error("$path: $text")
    missing_columns, extra_columns = setdiff(expected, names(table)), setdiff(names(table), expected)
    isempty(missing_columns) || problem("missing columns $(join(missing_columns, ", ")).")
    isempty(extra_columns) || problem("unknown columns $(join(extra_columns, ", ")). Demand pathways of this case: $(isempty(blends) ? "none" : join(pathways, ", ")).")
    nrow(table) > 0 || problem("no scenarios.")
    any(ismissing, Matrix(table)) && problem("blank cells.")

    values(columns) = permutedims(Matrix{Float64}(table[:, columns]))      # columns × Ω
    label, p = string.(table.Scenario), Float64.(table.Probability)
    allunique(label) && all(occursin.(r"^\w+$", label)) || problem("Scenario names must be unique, with only letters, digits and _.")
    all(>(0), p) && isapprox(sum(p), 1; atol = 1e-6) || problem("Probability must be positive and sum to 1 (sums to $(sum(p))).")
    all(k -> isinteger(k) && 1 <= k <= n_weather, table.Weather) || problem("Weather must be a scenario of Weather_library.csv, 1 to $n_weather.")
    blend = isempty(blends) ? ones(1, nrow(table)) : values(blends)
    all(>=(0), blend) && all(isapprox.(sum(blend; dims = 1), 1; atol = 1e-6)) || problem("the Blend_ columns must be at least 0 and sum to 1 in every row.")
    demand_scale, demand_block, gas_price = values(zonal("Demand_scale")), values(zonal("Demand_block_MW")), values(zonal("Gas_price"))
    all(>=(0), demand_scale) && all(>=(0), demand_block) || problem("Demand_scale and Demand_block_MW can't be negative.")
    all(>(0), gas_price) || problem("Gas_price must be positive.")
    return ScenarioSet(label, p ./ sum(p), Int.(table.Weather), gas_price, blend, demand_scale, demand_block, nothing)
end

"""
    select_scenarios(inputs, ωs)

A copy of `inputs` holding only scenarios `ωs` (rows of the scenario table), with their probabilities scaled
to sum to 1. A single scenario of a grid is not what setting every "Count" to 1 gives: that is the mean
demand and gas price and the most central weather year, which aren't scenarios of the full set.

`inputs` isn't changed. Entries that don't depend on the scenario are shared with it, not copied.
"""
function select_scenarios(inputs::AbstractDict, ωs::AbstractVector{<:Integer})
    all_scenarios = inputs["Scenarios"]
    !isempty(ωs) && allunique(ωs) && all(in(eachindex(all_scenarios)), ωs) ||
        error("select_scenarios: choose different scenarios from 1 to $(length(all_scenarios)), got $ωs.")
    years = sort(unique(all_scenarios.weather[ωs]))      # only their hourly data is kept
    p = all_scenarios.p[ωs]
    selected = copy(inputs)
    selected["Demand"] = inputs["Demand"][:, :, years, :]
    selected["Generation availability"] = inputs["Generation availability"][:, :, years]
    selected["Period weights"] = inputs["Period weights"][:, years]
    selected["Weather years"] = inputs["Weather years"][years]
    selected["Variable costs"] = inputs["Variable costs"][:, ωs]
    selected["Scenarios"] = ScenarioSet(all_scenarios.label[ωs], p ./ sum(p), [searchsortedfirst(years, k) for k in all_scenarios.weather[ωs]],
                                        all_scenarios.gas_price[:, ωs], all_scenarios.blend[:, ωs], all_scenarios.demand_scale[:, ωs],
                                        all_scenarios.demand_block[:, ωs], all_scenarios.levels === nothing ? nothing : all_scenarios.levels[ωs])
    return selected
end

# "125 scenarios (5 demand × 5 gas × 5 weather)", for the run log
function describe_scenarios(scenarios::ScenarioSet)
    n = "$(length(scenarios)) scenarios"
    scenarios.levels === nothing && return "$n ($(length(unique(scenarios.weather))) weather years)"
    S, F, K = (length(unique(getindex.(scenarios.levels, i))) for i in 1:3)
    return "$n ($S demand × $F gas × $K weather)"
end

# Annual demand of scenario ω in each zone, MWh, before any load shedding
annual_scenario_demand(inputs::AbstractDict, ω::Int) =
    vec(sum(inputs["Period weights"][:, inputs["Scenarios"].weather[ω]] .* scenario_demand(inputs, ω); dims = 1))

# Hourly demand of scenario ω before its flat block, hours × zones (MW). Not stored anywhere: each
# subproblem computes its own hours.
function scenario_demand_profile(inputs::AbstractDict, ω::Int, hours = 1:inputs["Number of periods"])
    scenarios = inputs["Scenarios"]
    pathways = view(inputs["Demand"], hours, :, scenarios.weather[ω], :)     # hours × Z × P
    profile = zeros(length(hours), size(pathways, 2))
    for (p, weight) in enumerate(view(scenarios.blend, :, ω))
        iszero(weight) || (profile .+= weight .* view(pathways, :, :, p))
    end
    return profile .* scenarios.demand_scale[:, ω]'
end

# Hourly demand of scenario ω, block included
scenario_demand(inputs::AbstractDict, ω::Int, hours = 1:inputs["Number of periods"]) =
    scenario_demand_profile(inputs, ω, hours) .+ inputs["Scenarios"].demand_block[:, ω]'
