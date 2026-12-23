using Test
using Logging
using LinearAlgebra, Random, DataFrames, CSV

"""
Tests of the split of a coverage gap into missing plans and loose cuts (experiments/mga/coverage_gap.jl).

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_coverage_gap_units()
Set COVERAGE_GAP_TEST_INTEGRATION = false (before including) to skip the two short 2-zone runs.
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))
isdefined(Main, :COVERAGE_GAP_TEST_INTEGRATION) || (COVERAGE_GAP_TEST_INTEGRATION = true)

# Two capacities; cost x1² + x2² (convex), so the plans within cost 1 are the unit disc and h_P(n) = |n|
gap_toy_cost(x) = sum(abs2, x)

@testset "Bounds on the true reach" begin
    n = [1.0, 0.0]
    X = [0.0 0.5; 0.0 0.0]
    costs = [gap_toy_cost(x) for x in eachcol(X)]
    # A plan within the budget is its own bound on both sides
    @test true_reach(n, [1.0, 0.0], 1.0, X, costs, 1.0) == (below = 1.0, above = 1.0)
    # A plan over it: the true reach, 1, is between the bounds, and the blend below is within the budget
    x = [1.05, 0.0]
    reach = true_reach(n, x, gap_toy_cost(x), X, costs, 1.0)
    @test reach.below < 1 < reach.above == 1.05
    @test gap_toy_cost([reach.below, 0.0]) <= 1
    # The best plan to blend with is used: here (0.5, 0), not (0, 0)
    only_origin = true_reach(n, x, gap_toy_cost(x), X[:, 1:1], costs[1:1], 1.0)
    @test only_origin.below < reach.below
    # Plans at or over the budget can't bring a blend under it
    @test true_reach(n, x, gap_toy_cost(x), [1.0; 0.0;;], [1.0], 1.0).below == -Inf
end

@testset "Splitting the gaps" begin
    names = ["A", "B"]
    # Budget value = ev (weights 1 and 0). Limit 1. Direction 1 along A, direction 2 along -B
    budget = Dict("budget" => 1.0, "transform_sys" => 1.0, "transform_cvar" => 0.0)
    tested = DataFrame(Direction = [1, 2], Sign = [1, -1], h_inner = [0.6, 0.0], h_outer = [1.4, 2.0], width_inner = [1.0, 1.0],
                       width_outer = [2.0, 3.0], n_A = [1.0, 0.0], n_B = [0.0, -1.0])
    reference = (names = ["Ref"], X = [0.6; 0.0;;], ev = [0.5], cvar = [0.0])
    # Random_2 is listed first: solves are matched by name, not by order
    test = (names = ["Random_2", "Random_1"], X = [0.0 1.0; -2.5 0.0], ev = [1.0, 1.0], cvar = [0.0, 0.0])
    split = split_coverage_gaps(tested, test, reference, budget, 1.0, names)
    @test split.Solve == ["Random_1", "Random_2"]
    @test split.missing_low ≈ [0.4, 2.0] && split.missing_high ≈ [0.4, 2.0]   # the second is held to h_outer
    @test split.gap ≈ [0.8, 2.0]

    s = summarize_gap_split(split, tested)
    @test s.share_low ≈ s.share_high ≈ 2.4 / 2.8
    @test s.wc ≈ 2 / 5
    @test s.true_wc_low ≈ 2 / (2 + 3 * 2.4 / 2.8)
    # All gaps missing plans: WC is already the true one. None: the plans found cover the whole set
    all_missing = transform(split, :gap => :missing_low, :gap => :missing_high)
    @test summarize_gap_split(all_missing, tested).true_wc_low ≈ s.wc
    none = transform(split, :gap => (g -> 0 .* g) => :missing_low, :gap => (g -> 0 .* g) => :missing_high)
    @test summarize_gap_split(none, tested).true_wc_high ≈ 1

    # A failed solve is left out, and a solve that falls short of the reference's own plans stops the split
    without_2 = (names = test.names[2:2], X = test.X[:, 2:2], ev = test.ev[2:2], cvar = test.cvar[2:2])
    @test (@test_logs (:warn,) split_coverage_gaps(tested, without_2, reference, budget, 1.0, names)).Solve == ["Random_1"]
    short = (names = ["Random_1"], X = [0.5; 0.0;;], ev = [1.0], cvar = [0.0])
    @test_throws ErrorException split_coverage_gaps(tested[1:1, :], short, reference, budget, 1.0, names)
end

@testset "Budget and directions" begin
    extremes = Dict(0.0 => Dict("CVaR" => 2.0, "System Expected" => 9.0), 1.0 => Dict("CVaR" => 6.0, "System Expected" => 5.0))
    budget_settings = Dict("Budget type" => "Transformed", "Budget offset" => 1.0)
    δ = mga_budget_spec(extremes, budget_settings)["Transformed"]["budget"]
    raised = mga_budget_spec(extremes, merge(budget_settings, Dict("Budget offset" => gap_budget_offset(extremes, budget_settings, 0.01))))
    @test raised["Transformed"]["budget"] ≈ δ * 1.01
    directions = DataFrame(Rank = 1:20)
    rows = gap_test_rows(directions, 5, Xoshiro(1))
    @test length(unique(rows)) == 5 && rows == gap_test_rows(directions, 5, Xoshiro(1))
    @test_throws ErrorException gap_test_rows(directions, 21, Xoshiro(1))
end

#---- Integration: a short 2-zone run with the coverage measure, then the test on it ---------------

if COVERAGE_GAP_TEST_INTEGRATION
    @testset "Gap split of a short 2-zone run" begin
        folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
        counts = Dict("Demand" => Dict("Count" => 2), "Gas" => Dict("Count" => 1), "Weather" => Dict("Count" => 2))
        overrides = Dict("Parallel flag" => false, "Convergence tolerance" => 1e-3, "Scenarios" => counts)
        settings = apply_settings_overrides(load_settings(folder), overrides)
        inputs = load_input_data(folder, settings)
        out = mktempdir()
        reference_folder = mkpath(joinpath(out, "Reference"))
        log_path = joinpath(out, "run.log")
        n_directions = 4
        result = open(log_path, "w") do io
            with_logger(ConsoleLogger(io)) do
                run_stochastic_exploration_risk_pareto(build_all_subproblems(inputs, settings), inputs, settings, joinpath(out, "Pareto"), reference_folder;
                    budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => false),
                    run_settings = Dict("Summary name" => "ref", "MGA vectors" => 2),
                    coverage_settings = Dict("Coverage measure" => true, "Directions" => 10, "Ranges" => false))
                # Fewer anchors than the reference: the split must not depend on them
                coverage_gap_test("coverage_gap_units", folder, reference_folder; reference_name = "ref", n_directions = n_directions, solve_tolerance = 2e-4,
                                  settings_overrides = overrides, anchor_weights = (0.5, 0.0, 1.0))
            end
        end
        foreach(m -> println("  ", m.match), eachmatch(r"COVGAP\|[^\n]*", read(log_path, String)))
        split = result.split
        @test nrow(split) == n_directions
        @test all(split.h_inner .<= split.true_low .<= split.true_high .<= split.h_outer)
        # A plan is over the measured set's budget by at most the test's own tolerance, not the reference's 1e-3
        @test all(split.over_budget .<= 2e-4 + 1e-6)
        @test 0 <= result.summary.share_low <= result.summary.share_high <= 1
        @test result.summary.wc - 1e-9 <= result.summary.true_wc_low <= result.summary.true_wc_high <= 1 + 1e-9
    end
end
