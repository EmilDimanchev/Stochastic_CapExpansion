using Test
using Distributed
using Logging

"""
Tests of the CVaR wing's caps, which bound Inv + CVaR ("System_CVaR"). They used to bound operating
CVaR alone, so a plan could meet a cap by building more and still sit far above the Inv + CVaR frontier.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/wing_cap_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

function _wing_cap_settings()
    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Parallel flag"] = false
    for source in ("Gas", "Weather", "Demand")
        settings["Scenarios"][source]["Count"] = 2
    end
    return settings, load_input_data(folder, settings)
end

@testset "Wing caps on Inv + CVaR" begin
    @testset "The schedule caps Inv + CVaR, and every cap is feasible" begin
        # (risk weight, Inv, EV op cost, CVaR op cost): a convex frontier, EV-optimal (1.0) to CVaR-optimal (0.0)
        anchors = [(1.0, 100.0, 80.0, 180.0), (0.8, 110.0, 70.5, 162.0), (0.6, 121.0, 62.0, 143.0),
                   (0.3, 135.0, 54.0, 123.0), (0.0, 150.0, 48.0, 107.0)]
        extreme = Dict(w => Dict("System Expected" => inv + ev, "CVaR" => cv, "System CVaR" => inv + cv) for (w, inv, ev, cv) in anchors)
        k_ev = 1 / (extreme[0.0]["System Expected"] - extreme[1.0]["System Expected"])
        k_cvar = 1 / (extreme[1.0]["CVaR"] - extreme[0.0]["CVaR"])
        T(v) = k_ev * v["System Expected"] + k_cvar * v["CVaR"]
        low, high = minimum(T, values(extreme)), T(extreme[0.0])
        budgets = [high + 1, low + 0.6 * (high - low)]
        schedule = compute_budget_schedule_wings(extreme, budgets; k_ev = k_ev, k_cvar = k_cvar, n_max = 2)

        # Points along the solved frontier, as (T, Inv + CVaR); T and Inv + CVaR interpolate linearly
        by_ev = sort(collect(values(extreme)); by = v -> v["System Expected"])
        frontier = [((1 - t) * T(a) + t * T(b), (1 - t) * a["System CVaR"] + t * b["System CVaR"])
                    for (a, b) in zip(by_ev[1:end-1], by_ev[2:end]) for t in 0:0.01:1]
        for B in budgets
            @test Set(keys(schedule[B])) == Set(["System_Expected", "System_CVaR"])
            caps = schedule[B]["System_CVaR"]
            @test length(caps) == 2
            @test issorted(caps; rev = true) # loose -> tight
            @test all(extreme[0.0]["System CVaR"] .< caps .< extreme[1.0]["System CVaR"])
            @test all(cap -> any(t <= B + 1e-9 && v <= cap for (t, v) in frontier), caps)
        end

        # With T fixed, moving cost from operation to investment raises Inv + CVaR, so the caps must move with it
        shifted = Dict(w => merge(v, Dict("System CVaR" => v["System CVaR"] + 10)) for (w, v) in extreme)
        moved = compute_budget_schedule_wings(shifted, budgets; k_ev = k_ev, k_cvar = k_cvar, n_max = 2)
        @test all(moved[B]["System_CVaR"] ≈ schedule[B]["System_CVaR"] .+ 10 for B in budgets)
        @test all(moved[B]["System_Expected"] == schedule[B]["System_Expected"] for B in budgets)
    end

    @testset "The master's row is Inv + CVaR" begin
        settings, inputs = _wing_cap_settings()
        MP = build_planning_model(inputs, settings)
        @test_throws ErrorException add_budget_constraint_bendersMP(MP, 500.0, "System_CVaR", Dict()) # no CVaR terms yet
        set_objective_bendersMP!(MP, "System_Weighted_CVaR", inputs, settings; obj_weight = 0.5)
        budgets, constraints = add_budget_constraint_bendersMP(MP, 500.0, "System_CVaR", Dict())
        row = constraint_object(constraints["System_CVaR"])
        lhs = MP[:inv_cost] + MP[:cvar_term]
        @test all(isapprox(coefficient(row.func, x), coefficient(lhs, x); atol = 1e-12) for x in all_variables(MP))
        @test normalized_rhs(constraints["System_CVaR"]) ≈ 500.0 - constant(lhs)

        # What the driver does between caps and after the wing
        budgets = update_budget_constraint_bendersMP!(MP, 400.0, "System_CVaR", budgets)
        @test budgets["System_CVaR"] == 400.0
        row_name = Symbol(name(constraints["System_CVaR"])) # gone once the row is deleted
        delete(MP, constraints["System_CVaR"])
        unregister(MP, row_name)
        _, constraints = add_budget_constraint_bendersMP(MP, 300.0, "System_CVaR", Dict())
        @test normalized_rhs(constraints["System_CVaR"]) ≈ 300.0 - constant(lhs)
    end

    @testset "A small run holds Inv + CVaR to the caps" begin
        settings, inputs = _wing_cap_settings()
        settings["Convergence tolerance"] = 1e-3
        SPs = build_all_subproblems(inputs, settings)
        folder = mktempdir()
        summary_folder = mkpath(joinpath(folder, "Summary"))
        log_path = joinpath(folder, "run.log")
        open(log_path, "w") do io
            with_logger(ConsoleLogger(io)) do
                run_stochastic_exploration_risk_pareto(SPs, inputs, settings, joinpath(folder, "Pareto"), summary_folder;
                    budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true, "Tighten step size" => 10.0),
                    cap_settings = Dict("Cap wings" => true, "Cap levels" => [1]),
                    run_settings = Dict("Summary name" => "caps", "MGA vectors" => 1))
            end
        end
        log = read(log_path, String)
        @test !occursin("skipping remaining caps", log)
        @test !occursin("terminating tightening", log)

        # The caps as the log's SOLVE| lines give them, against the cost of the plan each solve returned
        df = CSV.read(joinpath(summary_folder, "Summary_caps.csv"), DataFrame)
        solves = [m for m in eachmatch(r"SOLVE\|.*\| (Random_\S*System_CVaR_Cap_\d+) \|.*SysCVaR≤([\d.e+]+)", log)]
        @test length(solves) == 2
        for m in solves
            plan = df[only(findall(==(m[1]), string.(df.Index))), :]
            cost, cap = plan.Investment_Cost + plan.CVaR_OpCost, parse(Float64, m[2]) * settings["Scaling factor cost"]
            println("  $(m[1]): Inv + CVaR / cap = $(round(cost / cap; digits = 5))")
            @test cost <= cap * 1.002 # convergence tolerance 1e-3
        end
    end
end
