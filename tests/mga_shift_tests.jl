using Test, Random

"""
Tests for MGA solves with shifted cuts (cut_shift in mga_benders, cut_costs_off_plan) and the comparison of
shifts (compare_mga_shifts, summarize_mga_shifts), on a few 2-zone scenarios.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_mga_shift_units()
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "MGA with shifted cuts" begin
    @testset "Costs off the plan, by hand" begin
        # 2 scenarios × 2 blocks, one capacity and one line
        terms = (objective = reshape([10.0, 20, 30, 5], 2, 1, 1, 2), coeff = reshape([1, 1, 0, 1], 2, 1, 1, 2),
                 capacity_dual = reshape([-1.0, -2, -100, -9], 1, 2, 1, 1, 2), line_dual = reshape([-0.5, 0, -100, 0], 1, 2, 1, 1, 2))
        @test cut_costs_off_plan(terms, [0.0, 0.0]) == reshape([40.0, 25], 2, 1, 1)
        # scenario 1: 10 - 2 - 2, and an unsolved block that keeps its 30; scenario 2: 20 - 4, and 5 - 18 cut off at 0
        @test cut_costs_off_plan(terms, [2.0, 4.0]) == reshape([36.0, 16], 2, 1, 1)
    end

    @testset "Order of the shifts" begin
        places = reduce(hcat, [shift_order(d, 6) for d in 1:6])
        @test all(sort(places[:, d]) == 1:6 for d in 1:6) && all(sort(places[p, :]) == 1:6 for p in 1:6)
    end

    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = apply_settings_overrides(load_settings(folder), Dict("Solver" => "HiGHS", "Parallel flag" => false, "Convergence tolerance" => 1e-3,
        "Scenarios" => Dict("Demand" => Dict("Count" => 3), "Gas" => Dict("Count" => 1), "Weather" => Dict("Count" => 1))))
    inputs = load_input_data(folder, settings)
    SPs = build_all_subproblems(inputs, settings)
    R = length(inputs["Resources"])

    @testset "Estimated cost is a lower bound" begin
        rng = MersenneTwister(5)
        solve(x) = run_all_subproblems(SPs, inputs, settings, x[1:R], x[R+1:end])
        from, to = [min.(20_000 .* rand(rng, R + inputs["Number of lines"]), vcat(inputs["Capacity upper bounds"], inputs["Max expansion"])) for _ in 1:2]
        truth = [o["SP objective"] for o in solve(to)]
        estimate = cut_costs_off_plan(block_cut_terms(solve(from)), to .- from)
        @test size(estimate) == size(truth) && all(estimate .<= truth .* (1 + 1e-6))
    end

    shifts = [0.0, 1e-3, 1e-1, 0.0]
    saved = Ref(0)
    result = compare_mga_shifts(SPs, inputs, settings, shifts; n_directions = 2, checkpoint = (s, p) -> (saved[] = nrow(s)))
    solves = result.solves

    @testset "Shifted solves end on a plan that meets the budget" begin
        @test nrow(solves) == nrow(result.plans) == saved[] == 8
        @test all(solves.converged)
        @test all(solves.budget_gap .<= 1e-3)                    # from solving the plan itself, not the shifted cuts
        @test all(solves.failed_checks[solves.shift .== 0] .== 0)
        @test all(abs.(solves.objective_change) .< 1e-2)
        @test all(solves.objective_change[solves.measurement .== 1] .== 0) && all(solves.capacity_change[solves.measurement .== 1] .== 0)
        @test solves.place[solves.direction .== 2] == [4, 1, 2, 3]
        # The reported costs are the reported plan's
        r, plan = solves[3, :], collect(Float64, result.plans[3, 4:end])
        θ = [o["SP objective"] for o in run_all_subproblems(SPs, inputs, settings, plan[1:R], plan[R+1:end])]
        @test dot(vec(θ), scenario_probabilities(inputs)) ≈ r.expected_cost rtol = 1e-5
    end

    @testset "Summary" begin
        summary = summarize_mga_shifts(solves)
        @test summary.shift == shifts && summary.rounds == [sum(solves.rounds[solves.measurement .== i]) for i in 1:4]
        @test summary.rounds_change[1] ≈ -summary.rounds_change[4]
    end

    @testset "A solve that runs out of rounds is reported, not an error" begin
        short = compare_mga_shifts(SPs, inputs, settings, [0.0]; n_directions = 1, max_rounds = 1)
        @test !only(short.solves.converged) && only(short.solves.rounds) == 1
    end

    @testset "Refused" begin
        MP = build_planning_model(inputs, settings)
        @test_throws ErrorException mga_benders(inputs, settings, MP, SPs, Dict(), "no_center"; cut_shift = 1e-4)
        @test_throws ErrorException mga_benders(inputs, settings, MP, SPs, Dict(), "mapping"; cut_shift = 1e-4, cut_center = zeros(R), mapping = true)
        @test_throws ErrorException compare_mga_shifts(SPs, inputs, settings, [1e-4])
    end
end
