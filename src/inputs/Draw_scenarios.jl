using CSV, DataFrames, Distributions, LinearAlgebra, Random, Statistics, YAML

#==========

Draws the joint scenarios of a case (Scenarios.csv, columns in scenario_table.jl) from the rules in its Scenario_rules.yaml:

  write_joint_scenarios("inputs/Inputs_16z_2045")

Every scenario is equally likely and has its own national demand, zone shares of it, Henry Hub price, zone gas prices and weather year.
The draws are stratified (a Latin hypercube): each uncertain quantity is cut into as many equally likely slices as there are
scenarios, and each slice is used once. So 125 scenarios match every distribution closely, which 125 independent draws wouldn't.
The quantities are drawn as independent; the remaining chance correlations are removed as far as the slices allow, and weather years
are placed so that each one sees low and high values of everything.

==========#

# N × D standard normal values. Every column holds the same N stratified values, in an order that makes the columns close to
# uncorrelated (Iman and Conover, 1982: remove the sample correlation, then put the stratified values back in the new order).
function stratified_normals(rng::AbstractRNG, N::Int, D::Int; rounds::Int = 20)
    N > D + 1 || error("$N scenarios are too few to keep $D uncertain quantities uncorrelated.")
    slices = quantile.(Normal(), ((1:N) .- 0.5) ./ N)
    draws = reduce(hcat, [shuffle(rng, slices) for _ in 1:D])
    worst(x) = D == 1 ? 0.0 : maximum(abs, cor(x) - I)
    best = draws
    for _ in 1:rounds
        decorrelated = draws / cholesky(Symmetric(cor(draws))).U
        draws = reduce(hcat, [slices[invperm(sortperm(column))] for column in eachcol(decorrelated)])
        worst(draws) < worst(best) && (best = draws)
    end
    return best
end

# A weather year (1 to K) for each row of `draws`. Years are used equally often, or once more for some if N/K isn't whole. Rows swap
# years while that brings each year's average of every column closer to zero; `weights` says how much each column counts.
function balanced_weather(rng::AbstractRNG, draws::AbstractMatrix, K::Int, weights::AbstractVector; sweeps::Int = 50)
    N = size(draws, 1)
    years = shuffle(rng, vcat(repeat(1:K, N ÷ K), shuffle(rng, 1:K)[1:N % K]))
    counts = [count(==(k), years) for k in 1:K]
    totals = reduce(hcat, [vec(sum(draws[years .== k, :], dims = 1)) for k in 1:K])       # D × K
    imbalance(total, k) = sum(weights .* abs2.(total)) / counts[k]^2
    for _ in 1:sweeps
        improved = false
        for i in 1:N-1, j in i+1:N
            a, b = years[i], years[j]
            a == b && continue
            change = draws[j, :] .- draws[i, :]
            new_a, new_b = totals[:, a] .+ change, totals[:, b] .- change
            if imbalance(new_a, a) + imbalance(new_b, b) < imbalance(totals[:, a], a) + imbalance(totals[:, b], b) - 1e-12
                totals[:, a], totals[:, b] = new_a, new_b
                years[i], years[j] = b, a
                improved = true
            end
        end
        improved || break
    end
    return years
end

# Standard normal values moved to the part of the distribution between the percentiles `cut`, still as standard normal values
cut_normal(z, cut) = quantile(Normal(), cut[1] + (cut[2] - cut[1]) * cdf(Normal(), z))

"""
    gas_deviation_history(history, states; skip_years, correlation_weight)

Spread (\$/MMBtu, in the dollars of the last year of `history`) and correlation of the yearly differences between each state's
power-plant gas price and Henry Hub, around their own average. Pairs of states with fewer than 6 shared years count as uncorrelated.
"""
function gas_deviation_history(history::AbstractDataFrame, states::AbstractVector{<:AbstractString}; skip_years = Int[], correlation_weight::Real = 1.0)
    mmbtu_per_mcf = 1.037
    rows = history[.!in.(history.Year, Ref(skip_years)), :]
    to_last = history.CPI[argmax(history.Year)] ./ rows.CPI
    deviations = map(states) do state
        difference = (rows[!, "$(state)_per_Mcf"] ./ mmbtu_per_mcf .- rows.Henry_Hub_per_MMBtu) .* to_last
        count(!ismissing, difference) >= 6 || error("Gas prices for $state cover fewer than 6 years; use another state's.")
        difference .- mean(skipmissing(difference))
    end
    correlation = Matrix{Float64}(I, length(states), length(states))
    for i in eachindex(states), j in 1:i-1
        shared = .!ismissing.(deviations[i]) .& .!ismissing.(deviations[j])
        count(shared) >= 6 || continue
        correlation[i, j] = correlation[j, i] = correlation_weight * cor(Float64.(deviations[i][shared]), Float64.(deviations[j][shared]))
    end
    isposdef(correlation) || error("The gas price correlations don't fit together; lower \"Correlation weight\".")
    return [std(skipmissing(d)) for d in deviations], correlation
end

# Root mean square, over zones, of the change in the log of a zone's share of national demand between the first and last year
function demand_share_history(state_load::AbstractDataFrame, zone_shares::AbstractDataFrame, zones::AbstractVector)
    years = filter(startswith("MWh_"), names(state_load))
    rows = Dict(state_load.State .=> 1:nrow(state_load))
    use(zone, year) = sum(r.Share_of_state * state_load[rows[r.State], year] for r in eachrow(zone_shares) if r.Zone == zone && haskey(rows, r.State))
    log_share(year) = (mwh = [use(z, year) for z in zones]; log.(mwh ./ sum(mwh)))
    return sqrt(mean(abs2, log_share(years[end]) .- log_share(years[1])))
end

"""
    draw_joint_scenarios(zones, pathways, n_weather, gas_history, gas_differences, rules)

The scenario table as a DataFrame, plus the draws behind it. `zones` is Demand_zones.csv, `pathways` the demand pathways from lowest to
highest, `gas_differences` each zone's fixed difference from Henry Hub, and `rules` the contents of Scenario_rules.yaml.
"""
function draw_joint_scenarios(zones::AbstractDataFrame, pathways::AbstractVector{<:AbstractString}, n_weather::Int, gas_history::AbstractDataFrame,
                              gas_differences::AbstractDict, rules::AbstractDict)
    N, Z, rng = rules["Count"], nrow(zones), Xoshiro(rules["Seed"])
    demand, gas = rules["Demand"], rules["Gas"]
    zone_state = [gas["State"][z] for z in zones.zone]
    states = unique(zone_state)
    gas_sd, gas_correlation = gas_deviation_history(gas_history, states; skip_years = gas["Skip years"], correlation_weight = gas["Correlation weight"])

    # Columns: national demand, Henry Hub, one per zone (demand share), one per state (gas deviation)
    draws = stratified_normals(rng, N, 2 + Z + length(states))
    weather = balanced_weather(rng, draws, n_weather, vcat(5.0, 5.0, ones(Z + length(states))))   # demand level and gas price matter most
    national = demand["Shift"] .+ demand["Scale"] .* exp.(demand["Sigma"] .* cut_normal.(draws[:, 1], Ref(demand["Cut"])))
    henry_hub = gas["Median"] .* exp.(gas["Sigma"] .* cut_normal.(draws[:, 2], Ref(gas["Cut"])))
    shares = zones.demand_share' .* exp.(demand["Share sigma"] .* draws[:, 3:2+Z])                # N × Z
    targets = national .* shares ./ sum(shares, dims = 2)
    state_deviation = draws[:, 3+Z:end] * cholesky(Symmetric(gas_correlation)).U .* gas_sd'

    # Demand: blend the pathways around the national level, then scale each zone to its target less data centres. The averages are over
    # all weather years, so a hot or cold year keeps its own total.
    pathway_twh = Matrix{Float64}(zones[:, ["$(p)_twh" for p in pathways]])                        # Z × P
    blend = reduce(hcat, [demand_blend_weights(level, vec(sum(pathway_twh, dims = 1))) for level in national])   # P × N
    scale = (targets .- zones.data_centre_twh') ./ (pathway_twh * blend)'
    all(>(0), scale) || error("A zone's demand target is below its data-centre load; lower \"Share sigma\".")

    table = DataFrame(Scenario = ["S" * lpad(ω, 3, '0') for ω in 1:N], Probability = fill(1 / N, N), Weather = weather)
    foreach(((p, name),) -> table[!, "Blend_$name"] = blend[p, :], enumerate(pathways))
    limited = 0
    for z in 1:Z
        expected = henry_hub .+ get(gas_differences, zones.zone[z], 0.0)
        lowest = gas["Lowest share"] .* expected
        price = expected .+ state_deviation[:, findfirst(==(zone_state[z]), states)]
        limited += count(price .< lowest)
        table[!, "Demand_scale_z$z"] = round.(scale[:, z], digits = 6)
        table[!, "Demand_block_MW_z$z"] = fill(round(zones.data_centre_twh[z] * 1e6 / HOURS_PER_YEAR, digits = 3), N)
        table[!, "Gas_price_z$z"] = round.(max.(price, lowest), digits = 4)
    end
    return (table = table, national = national, henry_hub = henry_hub, targets = targets, draws = draws, gas_sd = Dict(states .=> gas_sd), limited = limited)
end

# Draws a case's scenarios and writes its Scenarios.csv. Replaces the converter's stand-in; a real one needs overwrite = true.
function write_joint_scenarios(case_folder::AbstractString; overwrite::Bool = false, gas_differences = GAS_DIFFERENCES_2045)
    read_table(path...) = CSV.read(joinpath(path...), DataFrame; stringtype = String)
    path = joinpath(case_folder, "Scenarios.csv")
    overwrite || !isfile(path) || all(startswith("Median_"), string.(read_table(path).Scenario)) || error("$path already has scenarios. Pass overwrite = true to replace them.")
    rules = YAML.load_file(joinpath(case_folder, "Scenario_rules.yaml"))
    history = joinpath(dirname(abspath(rstrip(case_folder, '/'))), rules["History folder"])
    library = read_table(case_folder, "Weather_library.csv")
    pathways = [String(m[1]) for m in match.(r"^Demand_(.+)_z1$", names(library)) if m !== nothing]
    drawn = draw_joint_scenarios(read_table(case_folder, "Demand_zones.csv"), pathways, length(unique(library.Scenario)), read_table(history, "gas_prices.csv"), gas_differences, rules)
    CSV.write(path, drawn.table)
    @info("Wrote $(nrow(drawn.table)) scenarios to $path. $(drawn.limited) of $(length(drawn.targets)) zone gas prices were raised to their lower limit.")
    return drawn
end
