using Test

"""
Tests for the Gurobi session each process shares between its models (src/model/gurobi_session.jl).

The sharing itself needs a Gurobi license, so that part is skipped where there is none (the laptop).

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_gurobi_session_units()
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Gurobi session" begin
    @testset "every model goes through gurobi_optimizer" begin
        src = joinpath(@__DIR__, "..", "src")
        code(path) = join((first(split(line, '#')) for line in eachline(path)), "\n")
        direct = [relpath(joinpath(root, f), src) for (root, _, files) in walkdir(src) for f in files
                  if endswith(f, ".jl") && occursin(r"Gurobi\.(Optimizer|Env\()", code(joinpath(root, f)))]
        @test direct == [joinpath("model", "gurobi_session.jl")]
    end

    previous = GUROBI_SESSION[]
    try
        @testset "opened once, and only for Gurobi" begin
            GUROBI_SESSION[] = nothing
            folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
            settings = merge(load_settings(folder), Dict("Solver" => "HiGHS", "Parallel flag" => false))
            inputs = load_input_data(folder, settings)
            build_planning_model(inputs, settings)
            build_subproblem(inputs, settings, [1, 1, 1])
            @test GUROBI_SESSION[] === nothing

            GUROBI_SESSION[] = session = Gurobi.Env(started = false)   # unstarted: needs no license
            @test gurobi_session() === gurobi_session() === session
        end

        GUROBI_SESSION[] = nothing
        licensed = try
            gurobi_session()
            true
        catch e
            @info("No Gurobi license here, so the shared-session solves are skipped: $(sprint(showerror, e))")
            false
        end
        licensed && @testset "models share the session but not their attributes" begin
            models = [Model(gurobi_optimizer) for _ in 1:2]
            foreach(set_silent, models)
            set_gurobi_attributes!(models[1], ["Method" => 2, "Threads" => 1])
            set_gurobi_attributes!(models[2], ["Method" => 1, "Threads" => 2])
            for (i, model) in enumerate(models)
                @variable(model, x >= i)
                @objective(model, Min, x)
                optimize!(model)
                @test objective_value(model) ≈ i
                @test unsafe_backend(model).env === gurobi_session()
            end
            @test get_optimizer_attribute(models[1], "Method") == 2 && get_optimizer_attribute(models[1], "Threads") == 1
            @test get_optimizer_attribute(models[2], "Method") == 1 && get_optimizer_attribute(models[2], "Threads") == 2
        end
    finally
        GUROBI_SESSION[] = previous
    end
end
