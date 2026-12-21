using Test
using Distributed

"""
Tests for the single-scenario optima (experiments/mga/single_scenario.jl) on two worker processes.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/single_scenario_parallel_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))
include("single_scenario_helpers.jl")

@testset "Single-scenario optima on two workers" begin
    inputs, settings = _ss_case()
    parallel = merge(settings, Dict("Parallel flag" => true))
    labels = [scenario.label for scenario in scenario_table(inputs)]
    before = nprocs() > 1 ? workers() : Int[]
    mktempdir() do folder
        configure_parallel_workers!(parallel)
        try
            load_model_code!(workers(); files = [SS_FILE])
            serial = solve_single_scenarios(inputs, settings, joinpath(folder, "serial"))
            run = solve_single_scenarios(inputs, parallel, joinpath(folder, "parallel"))
            @test run.Scenario == labels && all(==("solved"), run.Status)
            @test run.Best_plan_USD ≈ serial.Best_plan_USD rtol = SS_SOLVER_TOL
            @test all(run.LB_USD .<= serial.UB_USD .* (1 + SS_SOLVER_TOL)) && all(serial.LB_USD .<= run.UB_USD .* (1 + SS_SOLVER_TOL))
            # Each scenario was solved on its own process's models, not on a set shared by the workers
            @test all(remotecall_fetch(() -> length(WORKER_SP_CACHE), pid) == 0 for pid in workers())

            # A worker that dies (as one out of memory would) costs its scenario only. The more specific method, defined on the
            # workers alone, ends the process that gets the second scenario.
            for pid in workers()
                remotecall_wait(Core.eval, pid, Main, :(solve_single_scenario(label::String, inputs::Dict, settings::Dict, reference::Nothing) =
                    label == $(labels[2]) ? exit(1) : invoke(solve_single_scenario, Tuple{String,Dict,Dict,Any}, label, inputs, settings, reference)))
            end
            died = solve_single_scenarios(inputs, parallel, joinpath(folder, "died"); scenarios = labels[1:4])
            @test died.Status == ["solved", "failed", "solved", "solved"]
            @test occursin("Exited", died.Error[2]) || occursin("terminated", died.Error[2])
        finally
            rmprocs(setdiff(workers(), before, [1]))
        end
    end
end
