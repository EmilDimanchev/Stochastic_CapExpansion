using Test, Random, Statistics

"""
Tests for the PowerGenome reader (src/inputs/Convert_powergenome.jl): a made-up 2-zone case with 2 weather years, checked by
hand, then the real 16-zone 2045 case if inputs/Inputs_16z_2045 exists. The 16-zone case is only loaded, never solved.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/powergenome_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

# Writes a PowerGenome output folder, a demand folder and a reference case; returns their paths
function _write_toy_powergenome(root)
    years, hours, rng = [2008, 2019], 2 * 8760, MersenneTwister(1)
    out = joinpath(root, "pg", "base", "Inputs", "Inputs_p1")
    foreach(mkpath, (joinpath(out, "resources"), joinpath(out, "system"), joinpath(root, "demand"), joinpath(root, "reference")))
    regions = ["AA", "BB"]
    plant(name, z, technology; new = 0, mw = 0.0, max_mw = -1.0, heat = 0.0, capex = 0.0, connection = 0.0, fom = 0.0, vom = 0.0, multiplier = 1.0) =
        (Resource = name, Zone = z, region = regions[z], technology = technology, New_Build = new, Existing_Cap_MW = mw, Max_Cap_MW = max_mw, Heat_Rate_MMBTU_per_MWh = heat,
         capex_mw = capex, interconnect_capex_mw = connection, regional_cost_multiplier = multiplier, Fixed_OM_Cost_per_MWyr = fom, Var_OM_Cost_per_MWh = vom)
    solar, wind, ccs = "UtilityPV_Class1_Moderate_", "LandbasedWind_Class4_Moderate_", "NaturalGas_2-on-1 Combined Cycle (H-Frame) 95% CCS_Moderate"
    plants = DataFrame([
        plant("a_coal", 1, "Conventional Steam Coal"; mw = 1000.0, heat = 10.0, fom = 1.0),
        plant("b_gas", 2, "Natural Gas Fired Combustion Turbine"; mw = 300.0, heat = 10.0), plant("b_oil", 2, "Other_peaker"; mw = 100.0, heat = 14.0),
        plant("a_hydro", 1, "Conventional Hydroelectric"; mw = 200.0), plant("a_river", 1, "Run of River Hydroelectric"; mw = 50.0),
        plant("a_batteries", 1, "Batteries"),                          # listed with no capacity
        plant("a_ccs", 1, ccs; new = 1, heat = 7.0, capex = 2e6, connection = 1.1e5, fom = 5e4, vom = 4.0, multiplier = 1.2),
        plant("b_ccs", 2, ccs; new = 1, heat = 7.0, capex = 2e6, connection = 1.1e5, fom = 5e4, vom = 4.0),
        plant("a_sun_dear", 1, solar; new = 1, max_mw = 500.0, capex = 8e5, connection = 9e5, fom = 2e4),      # listed before the cheap site
        plant("a_sun_cheap", 1, solar; new = 1, max_mw = 700.0, capex = 8e5, connection = 1e5, fom = 2e4),
        plant("b_wind", 2, wind; new = 1, max_mw = 900.0, capex = 1.3e6, connection = 3e5, fom = 3e4)])
    CSV.write(joinpath(out, "resources", "Plants.csv"), plants)
    storage = DataFrame(Resource = ["a_pumped", "b_battery"], Zone = [1, 2], region = regions, technology = ["Hydroelectric Pumped Storage", "Utility-Scale Battery Storage_Lithium Ion_Moderate"],
        New_Build = [0, 1], Existing_Cap_MW = [80.0, 0.0], Existing_Cap_MWh = [800.0, 0.0], Max_Cap_MW = [-1.0, -1.0], capex_mw = [0.0, 3.4e5], capex_mwh = [0.0, 1.5e5],
        interconnect_capex_mw = [0.0, 1.1e5], regional_cost_multiplier = [0.0, 1.05], Fixed_OM_Cost_per_MWyr = [1.0, 8000.0], Fixed_OM_Cost_per_MWhyr = [0.0, 4000.0], Eff_Up = [0.9, 0.92], Eff_Down = [0.9, 0.92])
    CSV.write(joinpath(out, "resources", "Storage.csv"), storage)
    CSV.write(joinpath(out, "resources", "Resource_multistage_data.csv"), DataFrame(Resource = ["a_coal"], WACC = [0.0]))

    hour = repeat(0:23, hours ÷ 24)
    day = repeat(1:hours÷24, inner = 24)
    profile(name) = occursin("sun", name) ? max.(0.0, sin.((hour .- 6) .* π ./ 12)) .* (0.6 .+ 0.3 .* rand(rng, hours)) : name == "b_wind" ? 0.2 .+ 0.6 .* rand(rng, hours) : ones(hours)
    CSV.write(joinpath(out, "system", "Generators_variability.csv"), DataFrame("Time_Index" => 1:hours, [name => profile(name) for name in vcat(plants.Resource, storage.Resource)]...))

    # "high" peaks in one January week, "low" in one July week
    base = 1000.0 .+ 200.0 .* sin.(hour .* π ./ 12) .+ 50.0 .* rand(rng, hours)
    in_week(w) = [(mod1(d, 365) - 1) ÷ 7 + 1 == w for d in day]
    demand = DataFrame(weather_year = repeat(years, inner = 8760), hour = repeat(1:8760, 2))
    for (name, level, week) in (("low", 1.0, 28), ("high", 1.5, 3)), z in 1:2
        demand[!, "Demand_$(name)_z$z"] = level .* z .* (base .+ 600.0 .* in_week(week))
    end
    CSV.write(joinpath(root, "demand", "demand_pathways.csv"), demand)
    average(name) = [sum(demand[!, "Demand_$(name)_z$z"]) / 2 / 1e6 for z in 1:2]
    zones = DataFrame(zone = regions, median_target_twh = [11.0, 22.0], data_centre_twh = [1.0, 2.0], low_twh = average("low"), high_twh = average("high"))
    CSV.write(joinpath(root, "demand", "demand_zones.csv"), zones)

    reference = DataFrame(Technology = ["Coal existing", "Gas CT existing", "Hydro"], Fixed_OM_per_kW_yr = [60.0, 10.0, 40.0], Variable_OM_per_MWh = [2.0, 5.0, 0.0],
        Energy_limit_CF = [missing, missing, 0.38], Cost_multiplier_z1 = [1.1, 1.0, 1.0], Cost_multiplier_z2 = [missing, missing, missing],
        Energy_limit_CF_z1 = [missing, missing, 0.3], Energy_limit_CF_z2 = [missing, missing, missing])
    CSV.write(joinpath(root, "reference", "Technologies.csv"), reference)
    CSV.write(joinpath(root, "reference", "Resources_storage.csv"), DataFrame(Resources = ["Pumped hydro-z1"], Fixed_OM_per_kW_yr = [40.0]))
    CSV.write(joinpath(root, "reference", "Network.csv"), DataFrame(Lines = 1:3, z1 = 1, z2 = -1, Existing_capacity = 100.0, Max_expansion = 100.0, CAPEX_per_MW = [1000.0, 0.0, 3000.0]))
    cp(joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech", "settings.yaml"), joinpath(root, "reference", "settings.yaml"))
    return joinpath(root, "pg"), joinpath(root, "demand"), joinpath(root, "reference"), demand, zones
end

@testset "PowerGenome reader" begin
    mktempdir() do root
        pg, demand_folder, reference, demand, zones = _write_toy_powergenome(root)
        new = joinpath(root, "new")
        convert(; kwargs...) = convert_powergenome_case(pg, demand_folder, new; reference_folder = reference, rep_weeks = 6, inflation = 1.25, storage_cost_per_t = 30.0,
                                                        gas_differences = Dict("AA" => 1.0), kwargs...)
        t = convert().technologies
        row(name) = t[findfirst(==(name), t.Technology), :]
        settings = load_settings(new)
        settings["Parallel flag"] = false
        inputs = load_input_data(new, settings)
        investment(name) = inputs["Investment costs"][findfirst(==(name), inputs["Resources"])]
        crf(life) = 0.043 / (1 - 1.043^-life)

        @testset "Plants" begin
            coal, peakers, hydro = row("Coal existing"), row("Gas CT existing"), row("Hydro")
            @test (coal.Capacity_LB_z1, coal.Capacity_UB_z1) == (0.0, 1000.0) && ismissing(coal.Capacity_UB_z2)
            @test coal.Fixed_OM_per_kW_yr == 75.0 && coal.Variable_OM_per_MWh == 2.5       # the reference case's, not PowerGenome's
            @test investment("Coal existing-z1") ≈ 1000 * 1.1 * 75
            @test peakers.Capacity_UB_z2 == 400.0 && peakers.Heat_rate_MMBtu_per_MWh_z2 ≈ 11.0
            @test investment("Gas CT existing-z2") ≈ 1000 * 12.5                           # no reference multiplier for the zone
            @test (hydro.Capacity_LB_z1, hydro.Capacity_UB_z1, hydro.Energy_limit_CF_z1) == (250.0, 250.0, 0.3)   # must stay
            @test !any(startswith("Battery existing"), inputs["Resources"])
            # New plants: annual cost from capital cost, a multiplier on the plant only
            @test investment("Gas CCS new-z1") ≈ 1000 * ((1.2 * 2000 + 110) * crf(30) + 50)
            @test investment("Battery-z2") ≈ 1000 * ((1.05 * 0.875 * (340 + 4*150) + 110) * crf(15) + 8 + 4*4)
            # Carbon capture: gas at median plus zone difference, NREL's variable cost, storage at $30/t less a $16/t credit
            ccs = findfirst(==("Gas CCS new-z1"), inputs["Generation resources"])
            @test inputs["Variable costs"][ccs, 1] ≈ 7 * 6.0 + 4.0 + 7 * 0.053 * 0.95 * (30 - 16)
            @test inputs["CO2 emission intensities"][ccs] ≈ 7 * 0.053 * 0.05
            # Tier 1 is the cheaper site, whatever the order in the file
            @test (row("Solar T1").Capacity_UB_z1, row("Solar T2").Capacity_UB_z1) == (700.0, 500.0)
            @test row("Solar T1").Connection_per_kW_z1 == 100.0 && ismissing(row("Solar T1").Capacity_UB_z2)
            pumped = findfirst(==("Pumped hydro-z1"), inputs["Storage"].Resources)
            @test inputs["Storage power to energy ratio"][pumped] == 0.1 && inputs["Storage"].Capacity_LB[pumped] == 80.0
        end

        @testset "Hourly data" begin
            library = CSV.read(joinpath(new, "Weather_library.csv"), DataFrame)
            weeks = CSV.read(joinpath(new, "Representative_weeks.csv"), DataFrame)
            variability = CSV.read(joinpath(pg, "base", "Inputs", "Inputs_p1", "system", "Generators_variability.csv"), DataFrame)
            for (k, year) in enumerate((2008, 2019))
                rows, full = library[library.Scenario .== k, :], demand[demand.weather_year .== year, :]
                weights = rows.Weight ./ 168
                @test sum(weights) ≈ 8760 && nrow(rows) == 6 * 168 && all(rows.Year .== year)
                for name in ("low", "high"), z in 1:2                                      # each pathway keeps its annual energy
                    @test sum(weights .* rows[!, "Demand_$(name)_z$z"]) ≈ sum(full[!, "Demand_$(name)_z$z"]) rtol = 1e-4
                end
                @test sum(weights .* rows.Solar_T1_z1) ≈ sum(variability.a_sun_cheap[(k-1)*8760+1:k*8760]) rtol = 1e-3
                @test issubset([3, 28], weeks.Week[weeks.Scenario .== k])                  # both pathways' peak weeks
                @test sum(weeks.Weeks_represented[weeks.Scenario .== k]) == 52
            end
            @test inputs["Weather years"] == [2008, 2019]
            # The stand-in scenarios hit the median target on average over the weather years, data centres included
            totals = [mean(annual_scenario_demand(inputs, ω)[z] for ω in 1:2) / 1e6 for z in 1:2]
            @test totals ≈ zones.median_target_twh rtol = 1e-3
        end

        @testset "Network, settings and scenarios" begin
            @test inputs["CAPEX per MW"] == [1250.0, 2500.0, 3750.0]       # in new dollars, and the free line gets the others' average
            @test settings["Discount rate"] == 0.043 && settings["CRM zones"] == load_settings(reference)["CRM zones"]
            @test_throws ErrorException convert()                         # an existing folder needs overwrite
            # A stand-in is replaced, a real Scenarios.csv is kept
            path = joinpath(new, "Scenarios.csv")
            scenarios = CSV.read(path, DataFrame)
            scenarios.Scenario = ["S001", "S002"]
            CSV.write(path, scenarios)
            convert(overwrite = true)
            @test CSV.read(path, DataFrame).Scenario == ["S001", "S002"]
        end

        @testset "Demand blend" begin
            @test demand_blend_weights(5.0, [6.0, 8.0, 12.0]) == [1, 0, 0] && demand_blend_weights(13.0, [6.0, 8.0, 12.0]) == [0, 0, 1]
            @test demand_blend_weights(9.0, [6.0, 8.0, 12.0]) == [0, 0.75, 0.25] && demand_blend_weights(8.0, [6.0, 8.0, 12.0]) == [0, 1, 0]
        end

        # A solve needs every piece to be consistent
        SPs = build_all_subproblems(inputs, settings)
        x = [min(3000.0, ub) for ub in inputs["Capacity upper bounds"]]
        @test all(o -> o["coeff"] == 1, run_all_subproblems(SPs, inputs, settings, x, zeros(3)))
    end

    big = joinpath(@__DIR__, "..", "inputs", "Inputs_16z_2045")
    isdir(big) && @testset "The 2045 16-zone case" begin
        settings = load_settings(big)
        inputs = load_input_data(big, settings)
        zones = CSV.read(joinpath(big, "Demand_zones.csv"), DataFrame)
        upper = Dict(inputs["Resources"] .=> inputs["Capacity upper bounds"])
        gw(name) = sum(mw for (r, mw) in upper if replace(r, r"-z\d+$" => "") == name) / 1000
        # Existing capacity as PowerGenome's own output has it (check_output.py, job 20433825)
        for (name, expected) in ("Coal existing" => 73.5, "Gas CC existing" => 286.1, "Gas CT existing" => 129.7, "Nuclear existing" => 95.4, "Solar existing" => 206.9,
                                 "Wind existing" => 99.8, "Hydro" => 78.3, "Pumped hydro" => 23.1, "Distributed" => 192.0)
            @test gw(name) ≈ expected atol = 0.06
        end
        @test count(startswith("Solar T"), inputs["Resources"]) == 46 && count(startswith("Wind T"), inputs["Resources"]) == 33
        # Demand by zone at the median, averaged over the weather years; needs no scenarios but the pathways
        weights, pathways = inputs["Period weights"], inputs["Demand"]
        for (p, name) in enumerate(("baseline", "ira_low", "decarb")), z in 1:16
            average = mean(sum(weights[:, k] .* pathways[:, z, k, p]) for k in axes(weights, 2)) / 1e6
            size(weights, 2) == 15 && @test average ≈ zones[z, "$(name)_twh"] rtol = 1e-3
        end
        @test all(isapprox.(sum(weights; dims = 1), 8760)) && all(0 .<= inputs["Generation availability"] .<= 1)
        @test all(>(0), inputs["CAPEX per MW"]) && all(>=(0), inputs["Investment costs"])
        hourly = Base.summarysize(inputs["Demand"]) + Base.summarysize(inputs["Generation availability"])
        println("16 zones: $(length(inputs["Resources"])) resources, $(describe_scenarios(inputs["Scenarios"])), $(round(hourly / 1e6; digits = 0)) MB of hourly data per process while building")
        # One week of one scenario builds (not solved)
        @test build_subproblem(inputs, settings, 1; hours = 1:168) isa Any
    end
end
