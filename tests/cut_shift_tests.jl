using Test, Random

"""
Tests for cuts taken slightly off a plan (cut_center, shift_toward) and the measurement of their strength
(measure_cut_quality, spread_rows), on a few 2-zone scenarios.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_cut_shift_units()
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Shifted cuts" begin
    @testset "Center and shift" begin
        # capacities: ordinary, zero in every plan, small limit, fixed fleet; then one line
        bounds = Dict("Capacity lower bounds" => [0.0, 0.0, 0.0, 700.0], "Capacity upper bounds" => [50_000.0, 50_000.0, 100.0, 700.0],
                      "Max expansion" => [5000.0], "Number of lines" => 1)
        plans = [4000.0 8000; 0 0; 0 100; 700 700; 0 3000]
        center = cut_center(plans, bounds)
        @test center == [6000.0, 1000.0, 50.0, 700.0, 1500.0]
        plan = [0.0, 0.0, 100.0, 700.0, 0.0]
        @test shift_toward(plan, center, 0.0) == plan
        @test shift_toward(plan, center, 1e-4) ≈ [0.6, 0.1, 99.995, 700.0, 0.15]
        @test shift_toward(plan, center, 1e-4)[4] === 700.0        # a fixed fleet doesn't move at all
        @test_throws ErrorException cut_center(plans[1:4, :], bounds)
    end

    @testset "Choosing plans" begin
        rows = collect(12:611)
        picked = spread_rows(rows, 30)
        @test length(picked) == 30 && allunique(picked) && issubset(picked, rows)
        @test picked[1:3] == 12:14 && picked[end] == 611
        @test spread_rows(1:10 |> collect, 10) == 1:10
        @test length(unique(spread_rows(collect(1:11), 9))) == 9
        @test_throws ErrorException spread_rows([1, 2], 3)
    end

    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = apply_settings_overrides(load_settings(folder), Dict("Solver" => "HiGHS", "Parallel flag" => false,
        "Scenarios" => Dict("Demand" => Dict("Count" => 2), "Gas" => Dict("Count" => 1), "Weather" => Dict("Count" => 2))))
    inputs = load_input_data(folder, settings)
    SPs = build_all_subproblems(inputs, settings)
    R, L = length(inputs["Resources"]), inputs["Number of lines"]
    upper = vcat(inputs["Capacity upper bounds"], inputs["Max expansion"])
    rng = MersenneTwister(3)
    peak = maximum(sum(inputs["Demand"][:, :, 1]; dims = 2))
    plans = min.(peak .* rand(rng, R + L, 5) .* (rand(rng, R + L, 5) .< 0.5), upper)        # about half the capacities at zero
    center = cut_center(plans, inputs)
    quality = measure_cut_quality(SPs, inputs, settings, plans, string.("P", 1:5), center, [0.0, 1e-4, 0.0])

    @testset "Cuts stay below the true cost, on and off the plan" begin
        @test quality.summary.shift == [0.0, 1e-4, 0.0]
        @test all(quality.summary.unsolved .== 0)
        @test all(quality.summary.excess .< 1e-5)
        @test all(quality.summary.own_plan_worst[[1, 3]] .< 1e-5)       # exact at the plan without a shift
        @test all(quality.summary.own_plan_worst .< 1e-2)
        @test size(quality.pairs, 1) == 3*5*5
        @test all(quality.summary.floor_ev_mean .<= quality.summary.single_cut_mean .+ 1e-9)
    end

    @testset "Numbers match a direct calculation" begin
        cost(x) = run_all_subproblems(SPs, inputs, settings, x[1:R], x[R+1:end])
        p = scenario_probabilities(inputs)
        expected(out) = dot(p, vec([o["SP objective"] for o in out]))
        off = shift_toward(plans[:, 2], center, 1e-4)
        out = cost(off)
        step = plans[:, 4] .- off
        # Per subproblem (one block per scenario on this case), as the master keeps them
        cut = dot(p, vec([max(0.0, o["SP objective"] + dot(vcat(o["capacity dual"], o["line dual"]), step)) for o in out]))
        row = only(filter(r -> r.measurement == 2 && r.cuts_from == "P2" && r.checked_at == "P4", eachrow(quality.pairs)))
        blocks = length(out[1]["Block SP objective"])
        @test blocks == 1
        @test 1 - row.shortfall <= 1 + 1e-6
        @test (1 - row.shortfall)*expected(cost(plans[:, 4])) ≈ cut rtol = 1e-3
    end
    @test_throws ErrorException measure_cut_quality(SPs, inputs, settings, plans, string.("P", 1:5), center, [1e-4])
end
