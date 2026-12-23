using Test, HDF5

"""
Tests for joint scenarios (Scenarios.csv, src/inputs/scenario_table.jl): each scenario has its own demand by zone, gas price
by zone and weather year. All on copies of the 2-zone case, 10 representative periods at most, solved on this process.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/joint_scenarios_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

const JOINT_FOLDER = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")

# Calls f(folder) on a copy of the 2-zone case, after `change!(folder)`
joint_case(f, change!) = mktempdir() do folder
    foreach(file -> cp(joinpath(JOINT_FOLDER, file), joinpath(folder, file)), readdir(JOINT_FOLDER))
    change!(folder)
    f(folder)
end

function joint_settings(; joint = true)
    settings = load_settings(JOINT_FOLDER)
    settings["Parallel flag"] = false
    settings["Cold subproblem rounds"] = 1000      # every solve from scratch
    joint && (settings["Scenarios"] = Dict{String,Any}())
    return settings
end

# A two-pathway, three-scenario table for the 2-zone case. S002 and S003 share weather scenario 7.
joint_table() = DataFrame(Scenario = ["S001", "S002", "S003"], Probability = [0.5, 0.3, 0.2], Weather = [2, 7, 7],
    Blend_low = [1.0, 0.25, 0.0], Blend_high = [0.0, 0.75, 1.0],
    Demand_scale_z1 = [0.9, 1.0, 1.1], Demand_scale_z2 = [1.0, 1.2, 0.8],
    Demand_block_MW_z1 = [0.0, 500.0, 800.0], Demand_block_MW_z2 = [100.0, 0.0, 50.0],
    Gas_price_z1 = [3.0, 5.0, 9.0], Gas_price_z2 = [4.0, 4.5, 11.0])

# Splits demand into a "low" and a "high" pathway (high is 30% higher, more so in the evening) and adds calendar years
function add_pathways!(folder; table = joint_table())
    path = joinpath(folder, "Weather_library.csv")
    library = CSV.read(path, DataFrame)
    for z in 1:2
        library[!, "Demand_low_z$z"] = library[!, "Demand_z$z"]
        library[!, "Demand_high_z$z"] = library[!, "Demand_z$z"] .* (1.3 .+ 0.1 .* (library.Hour .> 17))
    end
    library.Year = 2006 .+ library.Scenario
    CSV.write(path, select(library, Not(["Demand_z1", "Demand_z2"])))
    CSV.write(joinpath(folder, "Scenarios.csv"), table)
end

@testset "Joint scenarios" begin
    @testset "A grid written as Scenarios.csv is the same case" begin
        settings = joint_settings(joint = false)
        for (name, count) in (("Demand", 2), ("Gas", 2), ("Weather", 2))
            settings["Scenarios"][name]["Count"] = count
        end
        grid = load_input_data(JOINT_FOLDER, settings)
        scenarios = grid["Scenarios"]
        library_scenarios = Int.(grid["Scenario selection"]["Weather"]["Values"])
        shift = -minimum(scenarios.demand_block)       # the grid's low demand is a negative MW block, which Scenarios.csv can't have
        table = DataFrame(Scenario = scenarios.label, Probability = scenarios.p, Weather = library_scenarios[scenarios.weather])
        for z in 1:2
            table[!, "Demand_scale_z$z"] = scenarios.demand_scale[z, :]
            table[!, "Demand_block_MW_z$z"] = scenarios.demand_block[z, :] .+ shift
            table[!, "Gas_price_z$z"] = scenarios.gas_price[z, :]
        end
        shifted = copy(grid)
        shifted["Scenarios"] = ScenarioSet(scenarios.label, scenarios.p, scenarios.weather, scenarios.gas_price, scenarios.blend, scenarios.demand_scale,
                                           scenarios.demand_block .+ shift, scenarios.levels)
        joint = joint_case(folder -> load_input_data(folder, joint_settings()), folder -> CSV.write(joinpath(folder, "Scenarios.csv"), table))
        for name in ("Demand", "Variable costs", "Period weights", "Investment costs")
            @test joint[name] == grid[name]
        end
        # Planned outages follow the weather year's demand, which a flat block doesn't change
        @test joint["Generation availability"] ≈ grid["Generation availability"] rtol = 1e-10
        @test scenario_probabilities(joint) ≈ scenario_probabilities(grid) rtol = 1e-12
        x = fill(15_000.0, length(grid["Resources"]))
        solves = [run_all_subproblems(build_all_subproblems(inp, joint_settings()), inp, joint_settings(), x, [500.0]) for inp in (shifted, joint)]
        @test scenario_objectives(solves[1]) ≈ scenario_objectives(solves[2]) rtol = 1e-6
        for ω in 1:8
            @test solves[1][ω]["capacity dual"] ≈ solves[2][ω]["capacity dual"] rtol = 1e-5
        end
    end

    joint_case(add_pathways!) do folder
        settings = joint_settings()
        inputs = load_input_data(folder, settings)
        library = CSV.read(joinpath(folder, "Weather_library.csv"), DataFrame)
        table = joint_table()
        year_rows(ω) = library.Scenario .== table.Weather[ω]

        @testset "Demand, gas and weather follow the table" begin
            @test size(inputs["Demand"])[3:4] == (2, 2)          # only the two weather scenarios used, two pathways
            @test inputs["Weather years"] == [2008, 2013] && inputs["Scenarios"].weather == [1, 2, 2]
            for ω in 1:3, z in 1:2
                rows = library[year_rows(ω), :]
                expected = table[ω, "Demand_scale_z$z"] .* (table.Blend_low[ω] .* rows[!, "Demand_low_z$z"] .+ table.Blend_high[ω] .* rows[!, "Demand_high_z$z"]) .+ table[ω, "Demand_block_MW_z$z"]
                @test scenario_demand(inputs, ω)[:, z] ≈ expected
                @test scenario_demand(inputs, ω, 25:48)[:, z] ≈ expected[25:48]
                @test annual_scenario_demand(inputs, ω)[z] ≈ sum(expected .* rows.Weight) / maximum(library.Hour)
            end
            # Gas plants pay their own zone's price; nothing else moves
            technologies = CSV.read(joinpath(folder, "Technologies.csv"), DataFrame)
            for (g, resource) in enumerate(inputs["Generation resources"]), ω in 1:3
                name, z = match(r"^(.*)-z(\d)$", resource).captures
                row = technologies[findfirst(==(name), technologies.Technology), :]
                if isequal(row.Fuel, "Gas")
                    @test inputs["Variable costs"][g, ω] ≈ row.Heat_rate_MMBtu_per_MWh * table[ω, "Gas_price_z$z"] + row.Variable_OM_per_MWh
                else
                    @test inputs["Variable costs"][g, ω] == inputs["Variable costs"][g, 1]
                end
            end
        end

        @testset "Planned outages keep their annual rate and avoid the mean peak" begin
            mean_demand = 0.6 .* sum(scenario_demand(inputs, 2); dims = 2) .+ 0.4 .* sum(scenario_demand(inputs, 3); dims = 2)
            g = findfirst(==("Nuclear-z1"), inputs["Generation resources"])
            availability, weights = inputs["Generation availability"][:, g, 2], inputs["Period weights"][:, 2]
            @test sum(availability .* weights) / sum(weights) ≈ 0.98 * 0.93
            @test availability[argmax(vec(mean_demand))] ≈ 0.98
        end

        @testset "The subproblem serves that demand" begin
            x = fill(20_000.0, length(inputs["Resources"]))
            full = scenario_objectives(run_all_subproblems(build_all_subproblems(inputs, settings), inputs, settings, x, [500.0]))
            @test allunique(round.(full; sigdigits = 8))

            # A subset keeps its scenarios' costs, in the order asked for
            for subset in ([2], [3, 1])
                part = load_input_data(folder, merge(settings, Dict("Scenarios" => Dict("Subset" => subset))))
                @test part["Scenarios"].label == table.Scenario[subset]
                @test sum(scenario_probabilities(part)) ≈ 1 && scenario_probabilities(part) ≈ table.Probability[subset] ./ sum(table.Probability[subset])
                @test part["Weather years"][part["Scenarios"].weather] == [2008, 2013, 2013][subset]
                costs = scenario_objectives(run_all_subproblems(build_all_subproblems(part, settings), part, settings, x, [500.0]))
                @test costs ≈ full[subset] rtol = 1e-6
            end
            @test_throws ErrorException select_scenarios(inputs, [1, 1])
            @test_throws ErrorException select_scenarios(inputs, [4])
        end

        @testset "Results files" begin
            selection = joinpath(folder, "selection")
            write_scenario_selection(inputs, selection)
            written = CSV.read(joinpath(selection, "Scenario_selection.csv"), DataFrame)
            demand = [annual_scenario_demand(inputs, ω) for ω in 1:3]
            @test string.(written.Scenario) == table.Scenario && written.Weather_year == [2008, 2013, 2013]
            @test written.Demand_TWh ≈ sum.(demand) ./ 1e6
            @test written.Gas_price_mean[1] ≈ (3*demand[1][1] + 4*demand[1][2]) / sum(demand[1])

            SPs = build_all_subproblems(inputs, settings)
            writer = outcome_writer(inputs, settings, joinpath(folder, "outcomes"), "joint")
            x = fill(20_000.0, length(inputs["Resources"]))
            record_outcomes!(writer, "plan", vcat(x, 500.0), run_all_subproblems(SPs, inputs, settings, x, [500.0]; minimal_payload = false))
            h5open(finish_outcomes!(writer), "r") do file
                @test read(file["scenarios/label"]) == table.Scenario && read(file["scenarios/probability"]) ≈ table.Probability
                @test read(file["scenarios/weather_year"]) == [2008, 2013, 2013]
                @test read(file["scenarios/gas_price"]) == [table.Gas_price_z1'; table.Gas_price_z2']
                @test read(file["scenarios/demand_twh"]) ≈ written.Demand_TWh
                @test read(file["scenarios/demand_mwh"]) ≈ reduce(hcat, demand)
                @test !haskey(file, "scenarios/demand_level") && !haskey(file, "scenarios/gas_value")
            end
        end
    end

    @testset "A bad table stops the load, saying why" begin
        function load_error(; settings = joint_settings(), change! = identity)
            table = joint_table()
            change!(table)
            try
                joint_case(folder -> load_input_data(folder, settings), folder -> add_pathways!(folder; table = table))
                return ""
            catch e
                return sprint(showerror, e)
            end
        end
        @test load_error() == ""
        @test occursin("can't also have Demand, Gas, Weather", load_error(settings = joint_settings(joint = false)))
        @test occursin("missing columns Gas_price_z2", load_error(change! = t -> select!(t, Not(:Gas_price_z2))))
        @test occursin("unknown columns Blend_medium", load_error(change! = t -> t.Blend_medium = zeros(3)))
        @test occursin("sum to 1", load_error(change! = t -> t.Probability = [0.5, 0.3, 0.3]))
        @test occursin("Blend_ columns", load_error(change! = t -> t.Blend_high = [0.1, 0.75, 1.0]))
        @test occursin("Weather must be", load_error(change! = t -> t.Weather = [1, 2, 11]))
        @test occursin("unique", load_error(change! = t -> t.Scenario = ["S001", "S001", "S003"]))
        @test occursin("Gas_price must be positive", load_error(change! = t -> t.Gas_price_z1 = [3.0, 0.0, 1.0]))
        # Demand pathways can't be loaded as a grid
        message = try
            joint_case(folder -> load_input_data(folder, joint_settings(joint = false)), folder -> (add_pathways!(folder); rm(joinpath(folder, "Scenarios.csv"))))
        catch e
            sprint(showerror, e)
        end
        @test occursin("needs a Scenarios.csv", message)
    end
end
