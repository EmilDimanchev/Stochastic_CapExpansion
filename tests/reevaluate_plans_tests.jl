using Test

"""
Tests for re-evaluating plans from a Summary CSV (reevaluate_summary_plans), on a few 2-zone scenarios.

Plan names are short on purpose: CSV.jl reads a column of short strings as an inline type (String15),
not String, which used to stop a run after its first batch had been solved.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_reevaluate_plans_units()
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Re-evaluating plans with short names" begin
    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = apply_settings_overrides(load_settings(folder), Dict("Solver" => "HiGHS", "Parallel flag" => false,
        "Scenarios" => Dict("Demand" => Dict("Count" => 2), "Gas" => Dict("Count" => 1), "Weather" => Dict("Count" => 1))))
    inputs = load_input_data(folder, settings)
    SPs = build_all_subproblems(inputs, settings)
    names_x = capacity_variable_names(inputs)
    plans = [fill(scale * 10_000.0, length(names_x)) for scale in (1.0, 1.5, 2.0)]
    R = length(inputs["Resources"])
    costs = map(plans) do x
        out = run_all_subproblems(SPs, inputs, settings, x[1:R], x[R+1:end])
        evaluate_subproblems(out, inputs["Demand scenario probabilities"], inputs["Gas price scenario probabilities"],
                             inputs["Weather scenario probabilities"], settings["Value-at-Risk percent"])
    end

    mktempdir() do dir
        saved = DataFrame("Index" => ["Blend_001", "Blend_002", "Blend_003"], (names_x[j] => [x[j] for x in plans] for j in eachindex(names_x))...,
                          "EV_OpCost" => first.(costs), "CVaR_OpCost" => last.(costs), "Parents" => ["a|b", "a|c", "b|c"])
        path = joinpath(dir, "Summary_saved.csv")
        CSV.write(path, saved)

        labels, X, _ = read_summary_plans(path, inputs)
        @test labels isa Vector{String}
        @test X ≈ plans

        # All but the first plan, in two batches
        done = reevaluate_summary_plans(SPs, inputs, settings, path, dir, "again"; rows = 2:3, batch_size = 1)
        @test done == ["Blend_002", "Blend_003"]
        again = CSV.read(joinpath(dir, "Summary_again.csv"), DataFrame)
        @test again.Index == done
        @test again.EV_OpCost ≈ first.(costs)[2:3] rtol = 1e-4
        @test again.Saved_EV_OpCost ≈ first.(costs)[2:3]
        @test isfile(joinpath(dir, "outcomes_again.h5"))
    end
end
