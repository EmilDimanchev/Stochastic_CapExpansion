using Test, Statistics, Random, LinearAlgebra

"""
Tests for drawing joint scenarios (src/inputs/Draw_scenarios.jl): the sampling steps, a made-up 2-zone case checked by hand, then the
representativeness of the real 125 scenarios in inputs/Inputs_16z_2045 if that folder exists. Nothing is solved.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/draw_scenarios_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

toy_gas_history() = DataFrame("Year" => 2010:2018, "CPI" => vcat(fill(100.0, 8), 200.0), "Henry_Hub_per_MMBtu" => fill(3.0, 9),
    "AA_per_Mcf" => 1.037 .* (3.0 .+ [1, -1, 1, -1, 1, -1, 1, -1, 50]), "BB_per_Mcf" => 1.037 .* (4.0 .+ [2, -2, 2, -2, 2, -2, 2, -2, 0]),
    "CC_per_Mcf" => [missing, missing, missing, missing, 3.0, 4.0, 5.0, 3.0, 4.0])

toy_rules() = Dict("Count" => 40, "Seed" => 1,
    "Demand" => Dict("Shift" => 20.0, "Scale" => 10.0, "Sigma" => 0.3, "Cut" => [0.01, 0.99], "Share sigma" => 0.1),
    "Gas" => Dict("Median" => 5.0, "Sigma" => 0.4, "Cut" => [0.01, 0.99], "Skip years" => [2018], "Correlation weight" => 0.5, "Lowest share" => 0.5,
                  "State" => Dict("Z1" => "AA", "Z2" => "BB")))
toy_zones() = DataFrame(zone = ["Z1", "Z2"], demand_share = [0.4, 0.6], median_target_twh = [12.0, 18.0], data_centre_twh = [1.0, 2.0],
                        low_twh = [10.0, 16.0], high_twh = [20.0, 24.0])

@testset "Drawing joint scenarios" begin
    @testset "Stratified and balanced draws" begin
        draws = stratified_normals(Xoshiro(1), 60, 8)
        slices = quantile.(Normal(), ((1:60) .- 0.5) ./ 60)
        @test all(sort(column) ≈ slices for column in eachcol(draws))          # every slice once in every column
        @test maximum(abs, cor(draws) - I) < 0.05
        years = balanced_weather(Xoshiro(2), draws, 7, ones(8))
        @test sort([count(==(k), years) for k in 1:7]) == [8, 8, 8, 9, 9, 9, 9]
        spread(y) = maximum(abs(mean(draws[y .== k, 1])) for k in 1:7)
        @test spread(years) < spread(shuffle(Xoshiro(3), years))
        @test_throws ErrorException stratified_normals(Xoshiro(1), 8, 8)
        @test cut_normal(0.0, [0.01, 0.99]) ≈ 0 atol = 1e-12
        @test cdf(Normal(), cut_normal(-8.0, [0.01, 0.99])) ≈ 0.01 atol = 1e-6
    end

    @testset "Past gas deviations" begin
        history = toy_gas_history()
        sd, correlation = gas_deviation_history(history, ["AA", "BB"]; skip_years = [2018], correlation_weight = 0.5)
        # In the last year's dollars (CPI 200 against 100), although that year's own prices are skipped
        @test sd ≈ [2, 4] .* std([1, -1, 1, -1, 1, -1, 1, -1])
        @test correlation ≈ [1 0.5; 0.5 1]
        history.CPI .= vcat(fill(100.0, 7), 200.0, 200.0)                     # 2010-2016 now count double
        @test gas_deviation_history(history, ["AA"]; skip_years = [2018])[1][1] ≈ std([2, -2, 2, -2, 2, -2, 2, -1])
        @test_throws ErrorException gas_deviation_history(history, ["CC"])     # 5 years are too few
    end

    @testset "Past demand shares" begin
        load = DataFrame(State = ["AA", "BB"], MWh_2010 = [100.0, 100.0], MWh_2020 = [100.0, 300.0])
        shares = DataFrame(Zone = ["Z1", "Z1", "Z2"], State = ["AA", "BB", "BB"], Share_of_state = [1.0, 0.5, 0.5])
        @test demand_share_history(load, shares, ["Z1", "Z2"]) ≈ sqrt((log(0.625 / 0.75)^2 + log(0.375 / 0.25)^2) / 2)
    end

    @testset "A 2-zone table" begin
        zones, rules = toy_zones(), toy_rules()
        draw(r = rules) = draw_joint_scenarios(zones, ["low", "high"], 3, toy_gas_history(), Dict("Z1" => -1.0), r)
        drawn = draw()
        t = drawn.table
        @test draw().table == t && draw(merge(rules, Dict("Seed" => 2))).table != t
        @test median(drawn.national) ≈ 30 atol = 0.1
        @test vec(sum(drawn.targets, dims = 2)) ≈ drawn.national
        for ω in 1:40, z in 1:2                                               # the table gives each zone its target, on the pathways' averages
            profile = t[ω, "Blend_low"] * zones.low_twh[z] + t[ω, "Blend_high"] * zones.high_twh[z]
            @test t[ω, "Demand_scale_z$z"] * profile + t[ω, "Demand_block_MW_z$z"] * 8760 / 1e6 ≈ drawn.targets[ω, z] rtol = 1e-5
            @test t[ω, "Gas_price_z$z"] >= 0.5 * (drawn.henry_hub[ω] + (z == 1 ? -1 : 0)) - 1e-4
        end
        @test drawn.limited > 0
        plain = draw(merge(rules, Dict("Gas" => merge(rules["Gas"], Dict("Lowest share" => -100.0)))))
        @test mean(plain.table.Gas_price_z1 .- plain.henry_hub) ≈ -1 atol = 1e-3    # deviations average zero
        @test std(plain.table.Gas_price_z2 .- plain.henry_hub) ≈ plain.gas_sd["BB"] rtol = 0.05
        @test_throws ErrorException draw(merge(rules, Dict("Demand" => merge(rules["Demand"], Dict("Share sigma" => 3.0)))))

        # It loads as a scenario table, and an existing one isn't replaced by accident
        mktempdir() do root
            folder = mkpath(joinpath(root, "case"))
            mkpath(joinpath(root, "history"))
            CSV.write(joinpath(root, "history", "gas_prices.csv"), toy_gas_history())
            CSV.write(joinpath(folder, "Demand_zones.csv"), zones)
            CSV.write(joinpath(folder, "Weather_library.csv"), DataFrame(Scenario = 1:3, Demand_low_z1 = 1.0, Demand_low_z2 = 1.0, Demand_high_z1 = 1.0, Demand_high_z2 = 1.0))
            YAML.write_file(joinpath(folder, "Scenario_rules.yaml"), merge(rules, Dict("History folder" => "history")))
            write_joint_scenarios(folder; gas_differences = Dict("Z1" => -1.0))
            read = read_joint_scenarios(joinpath(folder, "Scenarios.csv"), ["low", "high"], 2, 3)
            @test read.gas_price[1, :] ≈ t.Gas_price_z1 && read.weather == t.Weather
            @test_throws ErrorException write_joint_scenarios(folder)
        end
    end

    case = joinpath(@__DIR__, "..", "inputs", "Inputs_16z_2045")
    isdir(case) && @testset "The 125 scenarios of the 2045 case are representative" begin
        zones = CSV.read(joinpath(case, "Demand_zones.csv"), DataFrame)
        rules = YAML.load_file(joinpath(case, "Scenario_rules.yaml"))
        names_p = ["baseline", "ira_low", "decarb"]
        s = read_joint_scenarios(joinpath(case, "Scenarios.csv"), names_p, 16, 15)
        @test length(s) == rules["Count"] == 125 && all(s.p .≈ 1 / 125)
        # Demand by zone, averaged over weather years, worked back from the file
        twh = s.demand_scale .* (Matrix(zones[:, names_p .* "_twh"]) * s.blend) .+ s.demand_block .* 8760 ./ 1e6
        national = vec(sum(twh, dims = 1))
        # The 5th and 95th percentiles are just inside 5,200 and 6,900 because both tails are cut at 1%
        @test quantile(national, [0.05, 0.5, 0.95]) ≈ [5200, 5800, 6900] rtol = 0.015
        @test all(isapprox.(vec(mean(twh ./ national', dims = 2)), zones.demand_share; rtol = 0.005))
        # A zone with no fixed difference and a small deviation stands in for Henry Hub
        hub = s.gas_price[findfirst(==("TRE"), zones.zone), :]
        @test median(hub) ≈ rules["Gas"]["Median"] atol = 0.15
        @test abs(cor(national, hub)) < 0.05
        for (z, name) in enumerate(zones.zone)
            @test mean(s.gas_price[z, :] .- hub) ≈ get(GAS_DIFFERENCES_2045, name, 0.0) atol = 0.08
        end
        for k in 1:15
            rows = s.weather .== k
            @test count(rows) in (8, 9)
            for values in (national, hub)                                     # low and high values in every weather year
                @test minimum(values[rows]) < quantile(values, 1 / 3) && maximum(values[rows]) > quantile(values, 2 / 3)
            end
        end
        # The demand share spread in the rules is what the history shows
        history(file) = CSV.read(joinpath(case, "..", rules["History folder"], file), DataFrame; stringtype = String)
        @test rules["Demand"]["Share sigma"] ≈ demand_share_history(history("state_load.csv"), history("zone_state_shares.csv"), zones.zone) atol = 0.005
    end
end
