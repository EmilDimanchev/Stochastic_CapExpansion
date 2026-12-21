using Test

"""
Tests for the single-scenario optima (experiments/mga/single_scenario.jl) on 2 zones, with two values of
each uncertainty (8 scenarios).

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_single_scenario_units()
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

include("single_scenario_helpers.jl")

# Total cost ($) of plan x in every scenario, in the order of scenario_table
function _ss_costs(x, SPs, inputs, settings)
    R = length(inputs["Resources"])
    θ = vec(scenario_objectives(run_all_subproblems(SPs, inputs, settings, x[1:R], x[R+1:end]), scenario_dims(SPs)...))
    return first(investment_cost(x, inputs)) .+ θ
end

@testset "Single-scenario optima" begin
    inputs, settings = _ss_case()
    table = scenario_table(inputs)
    labels = [scenario.label for scenario in table]
    SPs = build_all_subproblems(inputs, settings)
    solver_tol = SS_SOLVER_TOL

    @testset "One scenario's inputs" begin
        before = deepcopy(inputs)
        @test labels[1:3] == ["D_1_F_1_W_1", "D_2_F_1_W_1", "D_1_F_2_W_1"]      # demand fastest
        plans = [fill(mw, length(capacity_variable_names(inputs))) for mw in (5_000.0, 15_000.0)]
        costs = [_ss_costs(x, SPs, inputs, settings) for x in plans]
        for (ω, scenario) in enumerate(table)
            one = single_scenario_inputs(inputs, scenario.s, scenario.f, scenario.k)
            @test [one["Number of $name scenarios"] for name in ("demand", "gas price", "weather")] == [1, 1, 1]
            @test scenario_probabilities(one) == [1.0]
            one_SPs = build_all_subproblems(one, settings)
            for (x, cost) in zip(plans, costs)
                @test only(_ss_costs(x, one_SPs, one, settings)) ≈ cost[ω] rtol = 1e-5
            end
        end
        # The scenarios do differ at the first plan, so matching the wrong one would have been noticed. (At the second,
        # coal and nuclear serve everything and the gas price doesn't matter.)
        @test allunique(round.(costs[1]; sigdigits = 7))
        @test isequal(inputs, before)
    end

    mktempdir() do folder
        results = solve_single_scenarios(inputs, settings, joinpath(folder, "serial"))
        x_names = capacity_variable_names(inputs)

        @testset "Optimality against the anchors" begin
            @test results.Scenario == labels && all(==("solved"), results.Status)
            @test all(results.LB_USD .<= results.UB_USD .* (1 + 1e-6))
            @test maximum(results.Gap) <= settings["Convergence tolerance"]
            # Each optimum's cost, solved again on the full scenario set
            for (ω, row) in enumerate(eachrow(results))
                @test _ss_costs(Float64[row[c] for c in x_names], SPs, inputs, settings)[ω] ≈ row.Best_plan_USD rtol = solver_tol
            end
            MP = build_planning_model(inputs, settings)
            pool = CutPool(settings)
            for w in (0.0, 0.5, 1.0)
                set_objective_bendersMP!(MP, "System_Weighted_CVaR", inputs, settings; obj_weight = w)
                out = benders_algorithm(inputs, settings, MP, SPs, "anchor_$w"; cut_pool = pool)
                θ = vec(scenario_objectives(out["SPs"], scenario_dims(SPs)...))
                @test all(results.Best_plan_USD .<= (out["MP"]["Inv_cost"] .+ θ) .* (1 + solver_tol))
                # Knowing the scenario in advance can't cost more on average than one plan for all of them
                w == 1.0 && @test sum(results.Probability .* results.LB_USD) <= (out["MP"]["Inv_cost"] + out["Expected Value"]) * (1 + solver_tol)
            end
        end

        @testset "Summary files" begin
            write_single_scenario_summary(results, inputs, folder)
            optima = CSV.read(joinpath(folder, "Single_scenario_optima.csv"), DataFrame)
            @test optima.Scenario == labels && isempty(intersect(names(optima), x_names))
            plan_names, X, _ = read_summary_plans(joinpath(folder, "Summary_SingleScenario.csv"), inputs)
            @test plan_names == labels
            @test X[3] ≈ max.(Float64[results[3, c] for c in x_names], 0.0)
        end

        # What a saved run would say about each scenario: here its plan is the scenario's own optimum
        reference = Dict(row.Scenario => (plan = "Saved_$(row.Scenario)", x = max.(Float64[row[c] for c in x_names], 0.0), investment = row.Investment_USD,
                                          operating = row.Operating_USD, lower_bound = 0.9 * row.LB_USD) for row in eachrow(results))

        @testset "Checks, failures and restart" begin
            wrong_cost, bad_plan, high_bound, fine = labels[1:4]
            broken = copy(reference)
            broken[wrong_cost] = merge(reference[wrong_cost], (operating = 1.01 * reference[wrong_cost].operating,))
            broken[bad_plan] = merge(reference[bad_plan], (x = [1.0],))        # wrong length: throws
            broken[high_bound] = merge(reference[high_bound], (lower_bound = 1.1 * reference[high_bound].lower_bound / 0.9,))
            out_folder = joinpath(folder, "checks")
            first_run = solve_single_scenarios(inputs, settings, out_folder; reference = broken, scenarios = labels[1:4])
            @test first_run.Status == ["failed", "failed", "solved", "solved"]
            @test first_run.Check_1_same_model[1] == false && startswith(first_run.Error[1], "Check 1")
            @test !ismissing(first_run.Error[2])
            @test first_run.Check_3_lower[3] == false && first_run.Check_2_upper[3] == true
            @test all(first_run[4, c] for c in ("Check_1_same_model", "Check_2_upper", "Check_3_lower"))
            write_single_scenario_summary(first_run, inputs, joinpath(folder, "checks_summary"))
            @test CSV.read(joinpath(folder, "checks_summary", "Summary_SingleScenario.csv"), DataFrame).Index == [high_bound, fine]

            # A restart solves the two failed scenarios and leaves the files of the others alone
            written = [mtime(scenario_result_path(out_folder, label)) for label in (high_bound, fine)]
            second_run = solve_single_scenarios(inputs, settings, out_folder; reference = reference, scenarios = labels[1:4])
            @test all(==("solved"), second_run.Status)
            @test written == [mtime(scenario_result_path(out_folder, label)) for label in (high_bound, fine)]
            @test_throws ErrorException solve_single_scenarios(inputs, settings, out_folder; scenarios = ["D_9_F_1_W_1"])
        end

        @testset "Not converging is a recorded failure" begin
            few_inputs, few = _ss_case(overrides = Dict("Max iterations" => 2))
            run = solve_single_scenarios(few_inputs, few, joinpath(folder, "few"); scenarios = labels[1:1])
            @test only(run.Status) == "failed" && occursin("within 2 iterations", only(run.Error))
        end
    end
end
