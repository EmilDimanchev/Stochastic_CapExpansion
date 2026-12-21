using Test, Random

"""
Tests for cut rows built without JuMP expressions (add_cut_rows!, add_optimality_cuts!): the same rows, under
the same names, as @constraint adds. test_cut_management and test_cut_pool (experiments/checks/cut_checks.jl)
cover archiving, restoring, the violation scan, pruning and trimming.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/cut_rows_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Cut rows" begin
    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    inputs = load_input_data(folder, settings)

    @testset "Cut rows added directly are the rows JuMP would add" begin
        rng, MP = MersenneTwister(5), build_planning_model(inputs, settings)
        dims, R, L, scale = size(MP[:alpha]), length(MP[:x]), length(MP[:x_line]), settings["Scaling factor cost"]
        θ, g, g_line, coeff = 1e9 .* rand(rng, dims...), -1e4 .* rand(rng, R, dims...), -1e3 .* rand(rng, L, dims...), ones(dims...)
        g[3] = 0.0                                                    # a zero slope
        x̂, x̂_line = 500 .* rand(rng, R), 100 .* rand(rng, L)
        added = add_optimality_cuts!(MP, θ, g, g_line, x̂, x̂_line, coeff, inputs, settings, 7, "direct")
        reference = @constraint(MP, [s in 1:dims[1], f in 1:dims[2], k in 1:dims[3], b in 1:dims[4]],
            coeff[s,f,k,b]*MP[:alpha][s,f,k,b] >= θ[s,f,k,b]/scale + sum(g[r,s,f,k,b]/scale*(MP[:x][r] - x̂[r]) for r in 1:R)
                                                  + sum(g_line[l,s,f,k,b]/scale*(MP[:x_line][l] - x̂_line[l]) for l in 1:L), base_name = "optimality_cut_direct_7_")
        @test Set(keys(added)) == Set(name.(reference))               # same names, so logs and exports read the same
        variables = all_variables(MP)
        for con in reference
            mine, jump = constraint_object(added[name(con)]), constraint_object(con)
            @test name(added[name(con)]) == name(con)
            @test all(v -> coefficient(mine.func, v) == coefficient(jump.func, v), variables)
            @test mine.set.lower - mine.func.constant ≈ jump.set.lower - jump.func.constant rtol = 1e-12
        end
    end

    @testset "A subproblem that didn't solve puts no limit on capacity" begin
        rng, MP = MersenneTwister(6), build_planning_model(inputs, settings)
        dims, R, L = size(MP[:alpha]), length(MP[:x]), length(MP[:x_line])
        coeff = ones(dims...); coeff[2] = 0
        # What an infeasible solve leaves behind: large slopes that would force capacity to be built
        added = add_optimality_cuts!(MP, 1e9 .* rand(rng, dims...), fill(-1e5, R, dims...), zeros(L, dims...),
                                     zeros(R), zeros(L), coeff, inputs, settings, 1, "unsolved")
        row(I) = constraint_object(added["optimality_cut_unsolved_1_[$(join(Tuple(I), ","))]"])
        unsolved, solved = row(CartesianIndices(dims)[2]), row(CartesianIndices(dims)[1])
        @test all(v -> coefficient(unsolved.func, v) == 0, all_variables(MP)) && unsolved.set.lower == 0
        @test coefficient(solved.func, MP[:alpha][1]) == 1 && coefficient(solved.func, MP[:x][1]) != 0
    end
end
