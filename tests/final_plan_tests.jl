using Test

"""
Tests for how a Benders solve ends (evaluate_final_plan! and budgets_met in src/model/benders/algorithm.jl):
the plan it returns is one whose convergence was checked, and an MGA plan meets every budget at once.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/final_plan_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Final plan" begin
    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Parallel flag"] = false
    settings["Scenarios"]["Demand"]["Count"] = 1
    settings["Scenarios"]["Gas"]["Count"] = 3
    settings["Scenarios"]["Weather"]["Count"] = 1
    settings["Convergence tolerance"] = 1e-3

    @testset "budgets_met" begin
        s = Dict("Budget convergence tolerance" => 1e-3, "Convergence tolerance" => 1e-5)
        @test budgets_met([5e-4, -0.2], s)
        @test budgets_met([-0.3, -0.2], s)       # under every budget
        @test !budgets_met([2e-3, -0.2], s)
        @test budgets_met([2e-3], merge(s, Dict("Convergence tolerance" => 1e-2))) # the looser tolerance counts
    end

    inputs = load_input_data(folder, settings)
    SPs = build_all_subproblems(inputs, settings)
    MP = build_planning_model(inputs, settings)
    pool = CutPool(settings)
    scale = settings["Scaling factor cost"]
    anchors = Dict(map([0.5, 0.0, 1.0]) do w
        set_objective_bendersMP!(MP, "System_Weighted_CVaR", inputs, settings; obj_weight = w)
        w => benders_algorithm(inputs, settings, MP, SPs, "final_anchor_$w"; cut_pool = pool)
    end)
    inv(out) = out["MP"]["Inv_cost"]/scale
    ev(out) = out["Expected Value"]/scale
    cvar(out) = out["CVaR"]/scale

    @testset "Anchor returns the plan its bound belongs to" begin
        for (w, out) in anchors
            @test risk_weighted_cost(inv(out), ev(out), cvar(out), w) ≈ out["UB_hist"][end] rtol = 1e-5
            @test round.(out["MP"]["Capacity"]; digits = 2) in out["Capacity per iteration"]
        end
    end

    @testset "MGA plan meets both budgets at once" begin
        budgets, rows = add_budget_constraint_bendersMP(MP, anchors[1.0]["CVaR"]/scale * 0.8, "CVaR", Dict())
        ev_budget = (inv(anchors[0.0]) + ev(anchors[0.0])) * 1.02
        budgets, rows = add_budget_constraint_bendersMP(MP, ev_budget, "System_Expected", budgets; constraint_dict = rows)
        for (i, v) in enumerate(generate_weights(4, length(MP[:x]) + length(MP[:x_line]), "random", settings))
            set_objective_bendersMP!(MP, "Capacity", inputs, settings; set_coeffs = v)
            out = mga_benders(inputs, settings, MP, SPs, budgets, "final_mga_$i"; cut_pool = pool, mga_vector = i)
            tol = 1e-3 + 1e-5 # the final evaluation re-solves the same plan, so allow solver round-off
            @test cvar(out) <= budgets["CVaR"] * (1 + tol)
            @test inv(out) + ev(out) <= ev_budget * (1 + tol)
            # The last iterate, not a later master solve
            @test round.(out["MP"]["Capacity"]; digits = 2) == out["Capacity per iteration"][end]
            # One UB entry per iteration, not the same vector repeated
            @test length(out["UB_hist"]) == length(out["Gaps"]) && (length(out["Gaps"]) == 1 || allunique(out["UB_hist"]))
        end
    end
end
