using Test

"""
Tests for the analysis of which saved plans each scenario's near-optimal set leaves out (analyze_missed_plans in
experiments/mga/single_scenario.jl) and for its 16-zone reference files. No solves.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/single_scenario_analysis_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Plans missed by single scenarios" begin
    @testset "Status of one plan" begin
        # C* is between 100 and 102; at 10% slack the set's limit is between 110 and 112.2
        @test plan_status(110.0, 100.0, 102.0, 0.10 + 1e-12) == "inside"
        @test plan_status(111.0, 100.0, 102.0, 0.10) == "undecided"
        @test plan_status(112.3, 100.0, 102.0, 0.10) == "outside"
    end

    @testset "By hand" begin
        # Three scenarios (the last one not solved), four plans. Investment 10, so costs are 10 + operating.
        saved = (id = ["Risk_Weight_0.0", "Risk_Weight_1.0", "Random_1", "GridFill_1"], x = zeros(1, 4), names = ["x"],
                 investment = fill(10.0, 4), operating = [90.0 95 101 130; 190 215 190 290; 1 1 1 1],
                 labels = ["A", "B", "C"], probability = [0.5, 0.3, 0.2])
        # Costs:  A 100 105 111 140 with C* in [100, 102];  B 200 225 200 300 with C* = 200
        mktempdir() do folder
            a = analyze_missed_plans(saved, [100.0, 200.0, NaN], [102.0, 200.0, NaN], folder; slacks = (0.10,))
            all_plans = filter(row -> row.Group == "All", a.by_scenario)
            @test all_plans.Scenario == ["A", "B"]
            @test all_plans.Share_inside == [0.5, 0.5]
            @test all_plans.Share_undecided == [0.25, 0.0]
            @test all_plans.Share_outside == [0.25, 0.5]
            @test filter(row -> row.Group == "Anchors" && row.Scenario == "B", a.by_scenario).Share_outside == [0.5]
            @test a.by_plan.Scenarios_inside == [2, 1, 1, 0]
            @test a.by_plan.Scenarios_outside == [0, 1, 0, 2]
            @test a.by_plan.Scenarios_undecided == [0, 0, 1, 0]
            @test a.by_plan.Probability_outside ≈ [0, 0.3, 0, 0.8]
            @test a.thresholds.Slack_all_plans_low ≈ [140/102 - 1, 0.5]
            @test a.thresholds.Slack_all_plans_high ≈ [0.4, 0.5]
            @test a.thresholds.Slack_any_plan_low ≈ [0.0, 0.0]
            @test names(a.premiums) == ["Plan", "A", "B"]
            @test a.premiums.B ≈ [0, 0.125, 0, 0.5]
            @test all(isfile(joinpath(folder, f)) for f in ("Missed_by_scenario.csv", "Missed_by_plan.csv", "Slack_thresholds.csv", "Premiums.csv"))
        end
    end

    @testset "Saved run and its reference files" begin
        settings = load_settings(joinpath(@__DIR__, "..", "inputs", "Inputs_16z_GenX"); profile = "della")
        inputs = load_input_data(joinpath(@__DIR__, "..", "inputs", "Inputs_16z_GenX"), settings)
        reference = read_reference(SINGLE_SCENARIO_REFERENCE, inputs)
        @test length(reference) == 125
        # Check 1's investment half, which needs no solve
        @test all(relative_difference(first(investment_cost(r.x, inputs)), r.investment) <= CHECK_INVESTMENT_TOL for r in values(reference))
        @test all(r.lower_bound < r.investment + r.operating for r in values(reference))
    end
end
