using Test, Random

"""
Tests for the subproblems' capacity limits as variable bounds (CapacityBounds in
src/model/benders/worker_functions.jl): same objectives and cuts as the limits written as rows.

Cuts are compared on cold solves. At a capacity of exactly zero the operating cost has a kink, so several
slopes are correct, and which one a warm-started solve returns depends on where it started, with rows
or with bounds.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/capacity_bounds_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

# The same subproblem with each capacity bound replaced by the row it stands for, so that x and x_line
# are the only things a new capacity point changes and their duals are the whole cut slope
function with_capacity_rows(SP)
    b = SP.ext[:Capacity_bounds]
    delete_upper_bound.(b.variables)
    for (v, factor, r) in zip(b.variables, b.factors, b.resources)
        @constraint(SP, v <= factor*SP[:x][r])
    end
    for (v, l) in zip(b.flows, b.lines)
        delete_lower_bound(v)
        delete_upper_bound(v)
        @constraint(SP, v <= (b.existing_lines_back[l] + SP[:x_line][l])*b.flow_factor)
        @constraint(SP, v >= -(b.existing_lines[l] + SP[:x_line][l])*b.flow_factor)
    end
    return SP
end

@testset "Capacity limits as bounds" begin
    # Generation, storage and flow limits are variable bounds, so fixing x or x_line alone would leave them at the old
    # capacity. Only set_subproblem_capacity! may fix a subproblem's capacities in src/.
    @testset "capacities are set only through set_subproblem_capacity!" begin
        src = joinpath(@__DIR__, "..", "src")
        code(path) = join((first(split(line, '#')) for line in eachline(path)), "\n")
        fixes = [relpath(joinpath(root, f), src) for (root, _, files) in walkdir(src) for f in files
                 if endswith(f, ".jl") && occursin(r"fix\.?\(\s*SP\[:x(_line)?\]", code(joinpath(root, f)))]
        @test fixes == [joinpath("model", "benders", "worker_functions.jl")]
        body = read(joinpath(src, "model", "benders", "worker_functions.jl"), String)
        @test count(r"fix\.?\(\s*SP\[:x(_line)?\]", body) == 2   # the two lines of set_subproblem_capacity!
    end

    folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Parallel flag"] = false
    settings["Cold subproblem rounds"] = 1000 # every solve from scratch
    inputs = load_input_data(folder, settings)
    R, L, scale = length(inputs["Resources"]), inputs["Number of lines"], settings["Scaling factor cost"]
    hours = inputs["Set of first periods"][1]:inputs["Set of last periods"][3]
    build() = build_subproblem(inputs, settings, [1, 1, 1]; hours = hours)

    rng = MersenneTwister(11)
    peak = maximum(sum(inputs["Demand"][:, :, 1]; dims = 2))
    points = [(peak*s .* rand(rng, R) .* (rand(rng, R) .< 0.7), 1000 .* rand(rng, L)) for s in (0.1, 0.3, 0.6, 1.0) for _ in 1:4]
    solve!(SP, (x, x_line)) = (set_subproblem_capacity!(SP, x, x_line); run_subproblem(SP, inputs, settings; minimal_payload = true))

    bounds_SP, rows_SP = build(), with_capacity_rows(build())
    n_rows(SP) = num_constraints(SP; count_variable_in_set_constraints = false)
    @test n_rows(rows_SP) - n_rows(bounds_SP) == length(bounds_SP.ext[:Capacity_bounds].variables) + 2*length(bounds_SP.ext[:Capacity_bounds].flows)

    @testset "Same objective and cut as rows" begin
        for (x, x_line) in points
            out = solve!(bounds_SP, (x, x_line))
            fix.(rows_SP[:x], x)
            fix.(rows_SP[:x_line], x_line)
            prepare_subproblem_start!(rows_SP, settings)
            optimize!(rows_SP)
            @test out["coeff"] == 1
            @test out["SP objective"] ≈ objective_value(rows_SP)*scale rtol = 1e-9
            @test out["capacity dual"] ≈ dual.(FixRef.(rows_SP[:x])).*scale rtol = 1e-7
            @test out["line dual"] ≈ dual.(FixRef.(rows_SP[:x_line])).*scale rtol = 1e-7 atol = 1e-6
        end
    end

    @testset "A cut never exceeds the true cost" begin
        outs = [solve!(bounds_SP, p) for p in points]
        for (i, (x, l)) in enumerate(points), (j, (x2, l2)) in enumerate(points)
            cut = outs[i]["SP objective"] + outs[i]["capacity dual"]'*(x2 - x) + outs[i]["line dual"]'*(l2 - l)
            @test cut <= outs[j]["SP objective"]*(1 + 1e-6)
        end
    end

    @testset "Only changed capacities are moved, and to the right place" begin
        (x, l), (x2, l2) = points[10], points[11]
        x_mixed = copy(x); x_mixed[1:2:end] = x2[1:2:end]
        solve!(bounds_SP, (x, l))
        stepped = solve!(bounds_SP, (x_mixed, l2))
        fresh = solve!(build(), (x_mixed, l2))
        @test stepped["SP objective"] ≈ fresh["SP objective"] rtol = 1e-9
        b = bounds_SP.ext[:Capacity_bounds]
        @test upper_bound.(b.variables) ≈ b.factors .* x_mixed[b.resources]
        @test upper_bound.(b.flows) ≈ (b.existing_lines .+ l2)[b.lines] .* b.flow_factor
        @test lower_bound.(b.flows) == -upper_bound.(b.flows)
    end

    @testset "Slightly negative capacity solves as zero" begin
        storage = inputs["Number of generation resources"] + 1   # its charge + discharge <= x row holds x itself
        # Within the master's feasibility tolerance, and -0.02 MW, which the HiGHS master has returned for storage
        for (r, tiny) in ((1, -1e-4), (storage, -0.02), (storage, -1e-3))
            x, l = max.(points[12][1], 0.0), points[12][2]
            x[r] = 0.0
            at_zero = solve!(bounds_SP, (x, l))
            x[r] = tiny
            below = solve!(bounds_SP, (x, l))
            @test below["coeff"] == 1
            @test below["SP objective"] ≈ at_zero["SP objective"] rtol = 1e-6
        end
    end
end
