using Test

"""
Tests for the optional cost columns of Technologies.csv and Resources_storage.csv: tax credits (Capex_credit,
Capture_credit_per_t), capital-only regional multipliers (Capex_multiplier) and grid connection (Connection_per_kW).
Loads copies of the 2-zone case; solves nothing.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/cost_columns_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Cost columns" begin
    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    rate = settings["Discount rate"]
    function load_changed(; technologies! = identity, storage! = identity)
        mktempdir() do copy_folder
            foreach(f -> cp(joinpath(folder, f), joinpath(copy_folder, f)), readdir(folder))
            for (file, change!) in (("Technologies.csv", technologies!), ("Resources_storage.csv", storage!))
                table = CSV.read(joinpath(folder, file), DataFrame)
                change!(table)
                CSV.write(joinpath(copy_folder, file), table)
            end
            return load_input_data(copy_folder, settings)
        end
    end
    base = load_input_data(folder, settings)
    technologies = CSV.read(joinpath(folder, "Technologies.csv"), DataFrame)
    storage = CSV.read(joinpath(folder, "Resources_storage.csv"), DataFrame)
    investment(inp, resource) = inp["Investment costs"][findfirst(==(resource), inp["Resources"])]
    gas = technologies[findfirst(==("Gas"), technologies.Technology), :]
    crf(life) = rate / (1 - (1 + rate)^-life)

    @testset "Capital cost" begin
        # A blank means no credit, no connection cost and a multiplier of 1
        inp = load_changed(technologies! = t -> begin
            t.Capex_credit = [name == "Gas" ? 0.2 : missing for name in t.Technology]
            t.Capex_multiplier_z1 = [name == "Gas" ? 1.5 : missing for name in t.Technology]
            t.Connection_per_kW_z1 = [name == "Gas" ? 110.0 : missing for name in t.Technology]
            t.Connection_per_kW_z2 = fill(missing, nrow(t))
        end)
        cost(upfront, z) = 1000 * gas["Cost_multiplier_z$z"] * (upfront * crf(gas.Life_years) + gas.Fixed_OM_per_kW_yr)
        @test investment(inp, "Gas-z1") ≈ cost(1.5 * 0.8 * gas.Capex_per_kW + 110, 1)     # neither applies to grid connection
        @test investment(inp, "Gas-z2") ≈ cost(0.8 * gas.Capex_per_kW, 2)
        others = findall(r -> !startswith(r, "Gas-"), base["Resources"])
        @test inp["Investment costs"][others] == base["Investment costs"][others]
        @test inp["Fixed O&M costs"] == base["Fixed O&M costs"] && inp["Variable costs"] == base["Variable costs"]
        @test_throws ErrorException load_changed(technologies! = t -> t.Capex_credit = fill(12.5, nrow(t)))
    end

    @testset "Storage" begin
        inp = load_changed(storage! = t -> (t.Capex_credit = [0.125, missing]; t.Connection_per_kW = [110.0, 0.0]; t.Capex_multiplier = [1.1, 1.0]))
        first_row = storage[1, :]
        @test investment(inp, first_row.Resources) ≈ 1000 * ((1.1 * 0.875 * first_row.Capex_per_kW + 110) * crf(first_row.Life_years) + first_row.Fixed_OM_per_kW_yr)
        @test investment(inp, storage.Resources[2]) == investment(base, storage.Resources[2])
    end

    @testset "Capture credit" begin
        fuels = CSV.read(joinpath(folder, "Fuels.csv"), DataFrame)
        carbon = fuels.Carbon_t_per_MMBtu[findfirst(==("Gas"), fuels.Fuel)]
        change(rate) = t -> begin
            t.Capture_rate = [name == "Gas" ? rate : 0.0 for name in t.Technology]
            t.Capture_credit_per_t = [name == "Gas" ? 16.0 : missing for name in t.Technology]
        end
        g = findall(startswith("Gas-"), base["Generation resources"])
        inp = load_changed(technologies! = change(0.9))
        @test inp["Variable costs"][g, :] ≈ base["Variable costs"][g, :] .- 16 * gas.Heat_rate_MMBtu_per_MWh * carbon * 0.9
        @test inp["CO2 emission intensities"][g] ≈ 0.1 .* base["CO2 emission intensities"][g]
        rest = setdiff(1:length(base["Generation resources"]), g)
        @test inp["Variable costs"][rest, :] == base["Variable costs"][rest, :]
        @test load_changed(technologies! = change(0.0))["Variable costs"] == base["Variable costs"]    # nothing captured, no credit
    end
end
