using Test

"""
Tests for "Cold subproblem rounds": a subproblem's first solves start from scratch, later ones
warm-start (prepare_subproblem_start!).

HiGHS checks the behaviour on a real subproblem. There is no Gurobi license on the laptop, so for
Gurobi a mock optimizer records which LPWarmStart each solve would use.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/cold_start_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Cold subproblem rounds" begin
    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    @test settings["Cold subproblem rounds"] == 4
    @test load_settings(joinpath(@__DIR__, "..", "inputs", "Inputs_16z_GenX"); profile = "della")["Cold subproblem rounds"] == 4

    settings["Parallel flag"] = false
    inputs = load_input_data(folder, settings)
    n_x, n_line = length(inputs["Resources"]), inputs["Number of lines"]
    with_rounds(n) = merge(settings, Dict("Cold subproblem rounds" => n))
    build(s) = build_subproblem(inputs, s, [1, 1, 1])
    simplex(SP) = MOI.get(SP, MOI.SimplexIterations())
    function solve!(SP, s, scale)
        set_subproblem_capacity!(SP, scale .* fill(10_000.0, n_x), scale .* fill(2_000.0, n_line))
        return run_subproblem(SP, inputs, s; minimal_payload = true)
    end

    @testset "HiGHS solves" begin
        s4, s0 = with_rounds(4), with_rounds(0)
        cold, warm = build(s4), build(s0)
        for (i, scale) in enumerate([0.1, 2.0, 0.5, 1.0])
            out_cold, out_warm = solve!(cold, s4, scale), solve!(warm, s0, scale)
            @test out_cold["coeff"] == out_warm["coeff"] == 1
            @test out_cold["SP objective"] ≈ out_warm["SP objective"] rtol = 1e-5
            # The same work as a model that has never been solved
            fresh = build(s4)
            solve!(fresh, s4, scale)
            @test simplex(cold) == simplex(fresh)
            @test MOI.Utilities.state(backend(cold)) == MOI.Utilities.ATTACHED_OPTIMIZER # not rebuilt
        end
        # The fourth solve was cold and left a basis; the fifth, at the same point, only has to check it
        @test simplex(cold) > 0
        solve!(cold, s4, 1.0)
        @test simplex(cold) == 0
    end

    @testset "Gurobi LPWarmStart per solve" begin
        function warm_starts(settings_gurobi, n)
            model = Model(() -> MOI.Utilities.MockOptimizer(MOI.Utilities.UniversalFallback(MOI.Utilities.Model{Float64}())))
            model.ext[:Solve_count] = 0
            return map(1:n) do _
                prepare_subproblem_start!(model, settings_gurobi)
                get_optimizer_attribute(model, "LPWarmStart")
            end
        end
        gurobi(n) = merge(with_rounds(n), Dict("Solver" => "Gurobi"))
        @test warm_starts(gurobi(4), 6) == [0, 0, 0, 0, 1, 1]
        @test warm_starts(gurobi(0), 2) == [1, 1]
        no_key = delete!(gurobi(4), "Cold subproblem rounds") # settings files from before the key existed
        @test warm_starts(no_key, 2) == [1, 1]
    end
end
