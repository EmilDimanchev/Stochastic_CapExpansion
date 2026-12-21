using Test
using Distributed
using Logging
using LinearAlgebra, Random, Statistics, DataFrames, CSV, JuMP

"""
Tests of the certified coverage measure (src/model/master/coverage.jl, docs/coverage_measure.pdf).

Usage:
  julia --project=. tests/coverage_tests.jl
or, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_coverage_units()
Set COVERAGE_TEST_INTEGRATION = false (before including) to skip the 2-zone run, which takes a few minutes.

The toy model (tests/sampling_toy_helpers.jl): each subproblem's op cost is convex piecewise linear
in capacity with known pieces (ToyCost), so with every piece as a cut the outer set U is exactly the
near-optimal set P, and P's support function can be computed with an LP written here from scratch.
The outer LP itself is built by the real code (build_planning_model on a small inputs Dict), with a
cost scaling factor of 10, so its units are checked too.
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))
include(joinpath(@__DIR__, "sampling_toy_helpers.jl"))   # ToyCost, toy_cost, toy_block_solve

isdefined(Main, :COVERAGE_TEST_INTEGRATION) || (COVERAGE_TEST_INTEGRATION = true)

#---- A toy master --------------------------------------------------------------------------

# R resources and one line in one zone, S equally likely demand scenarios of B blocks each. d = R + 1.
function cov_toy_inputs(; R = 2, S = 6, B = 2, ub = fill(20.0, R), cinv = fill(1.0, R), line_capex = 0.5, line_max = 20.0)
    return Dict{String,Any}(
        "Resources" => ["r$i" for i in 1:R], "Number of generation resources" => R, "Number of storage resources" => 0,
        "Number of zones" => 1, "Number of lines" => 1, "Resource zone map" => ones(R, 1), "Zone map" => ones(1, 1),
        "Investment costs" => Float64.(cinv), "CAPEX per MW" => [line_capex], "Max expansion" => [line_max],
        "Capacity upper bounds" => Float64.(ub), "Capacity lower bounds" => zeros(R),
        "Demand scenario probabilities" => fill(1 / S, S), "Gas price scenario probabilities" => [1.0], "Weather scenario probabilities" => [1.0],
        "Set of first periods" => collect(1:B), "Set of last periods" => collect(1:B))
end

cov_toy_settings(B; scale = 10.0) = Dict{String,Any}("Solver" => "HiGHS", "Risk aversion flag" => true, "CRM flag" => false,
    "Scaling factor cost" => scale, "Value-at-Risk percent" => 0.2, "Subproblems per scenario" => B, "Seed" => 3)

const COV_CFG = Dict{String,Any}("Budget tolerance" => 1e-9, "Cut subset" => "all", "Directions" => 20, "Ranges" => true, "Bootstrap samples" => 200,
                                "Separation tolerance" => 1e-6, "Max separation rounds" => 100, "Direction space" => "capacity", "Regions" => nothing)

# Every piece of the toy cost as a cut: U = P
cov_all_pieces(tc::ToyCost, B) = CutBank([tc.a[g, :] for g in axes(tc.a, 1)], [Matrix(tc.c[g, :, :]') for g in axes(tc.a, 1)], B)

# Tangent cuts from solves at the columns of Xs
function cov_tangent_cuts(tc::ToyCost, p, B, Xs)
    cb = CutBank(length(p), size(Xs, 1); n_blocks = B)
    foreach(x -> add_final_solve!(cb, toy_block_solve("t", x, tc, p, B)), eachcol(Xs))
    return cb
end

# The outer LP with every cut of the bank in it from the start: the reference for lazy separation (only
# for toys: at 16 zones it would be far too large)
function cov_full_lp(inputs, settings, cuts, budgets)
    lp = CoverageLP(inputs, settings, cuts, budgets)
    add_cuts!(lp, [collect(eachindex(a)) for a in cuts.a])
    return lp
end

# coverage_report's `outer` from one LP on this process
cov_outer(lp) = (D, seeds) -> ([support_outer!(lp, n) for n in eachcol(D)], 0.0)

cov_solve(name, x, tc, p, B, inputs) = toy_block_solve(name, x, tc, p, B; inv_cost = investment_cost(x, inputs)[1])

# P's support function from scratch: t_g >= every piece, CVaR by Rockafellar-Uryasev, the Transformed
# budget, all in the master's units (divided by `scale`), and x >= 1e-5 as in the master.
function cov_exact_model(tc::ToyCost, inputs, settings, budgets)
    scale, Ψ = settings["Scaling factor cost"], settings["Value-at-Risk percent"]
    S, B = length(inputs["Demand scenario probabilities"]), settings["Subproblems per scenario"]
    p = inputs["Demand scenario probabilities"]
    cost = vcat(inputs["Investment costs"], inputs["CAPEX per MW"]) ./ scale
    d = length(cost)
    m = Model(HiGHS.Optimizer); set_silent(m)
    @variable(m, 1e-5 <= x[i in 1:d] <= vcat(inputs["Capacity upper bounds"], inputs["Max expansion"])[i])
    @variable(m, t[1:S*B])
    @constraint(m, [g in 1:S*B, l in axes(tc.a, 2)], t[g] >= (tc.a[g, l] + dot(tc.c[g, l, :], x)) / scale)
    @variable(m, ζ); @variable(m, u[1:S] >= 0)
    θ = [sum(t[s + (b - 1) * S] for b in 1:B) for s in 1:S]
    @constraint(m, [s in 1:S], u[s] >= θ[s] - ζ)
    inv, ev, cvar = dot(cost, x), dot(p, θ), ζ + sum(p .* u) / Ψ
    k = budgets["Transformed"]
    lhs = k["transform_sys"] * (inv + ev) + k["transform_cvar"] * cvar
    return m, x, lhs
end

function cov_exact_support(tc, inputs, settings, budgets, n)
    m, x, lhs = cov_exact_model(tc, inputs, settings, budgets)
    @constraint(m, lhs <= budgets["Transformed"]["budget"])
    @objective(m, Max, dot(n, x))
    optimize!(m)
    return objective_value(m)
end

# A toy with a budget halfway between the cheapest plan and the plan at the middle of the box
function cov_toy(; seed = 1, R = 2, S = 6, B = 2)
    rng = Xoshiro(seed)
    inputs, settings = cov_toy_inputs(; R = R, S = S, B = B), cov_toy_settings(B)
    d = R + 1
    tc = toy_cost(rng, S * B, 4, d)
    p = inputs["Demand scenario probabilities"]
    budgets = Dict{String,Any}("Transformed" => Dict("budget" => Inf, "transform_sys" => 0.05, "transform_cvar" => 0.03))
    m, x, lhs = cov_exact_model(tc, inputs, settings, budgets)
    @objective(m, Min, lhs); optimize!(m)
    g_min, x_min = objective_value(m), value.(x)
    g_mid = plan_budget_values(cov_solve("mid", fill(10.0, d), tc, p, B, inputs), budgets, inputs, settings)["Transformed"].lhs
    budgets["Transformed"]["budget"] = g_min + 0.5 * (g_mid - g_min)
    return (rng = rng, inputs = inputs, settings = settings, tc = tc, p = p, B = B, d = d, budgets = budgets, x_min = x_min)
end

# Verified plans: random points of the box with true g <= δ, plus the cheapest plan
function cov_plans(t; n = 200)
    solves = [cov_solve("x$i", 20 .* rand(t.rng, t.d), t.tc, t.p, t.B, t.inputs) for i in 1:n]
    push!(solves, cov_solve("min", t.x_min, t.tc, t.p, t.B, t.inputs))
    return solves
end

#---- Tests -------------------------------------------------------------------------------------

@testset "Coverage measure" begin
    t = cov_toy()
    pieces = cov_all_pieces(t.tc, t.B)
    solves = cov_plans(t)
    V = verified_plans(solves, t.budgets, t.inputs, t.settings)
    @test 5 <= size(V.X, 2) < length(solves)       # the budget cuts through the box
    @test all(r.reason == "over budget" && r.excess > 0 for r in V.rejected)

    @testset "CVaR lift: the LP's minimum budget value at fixed x is ĝ(x)" begin
        loose = Dict{String,Any}("Transformed" => merge(t.budgets["Transformed"], Dict("budget" => 1e6)), "CVaR" => 1e6, "System_Expected" => 1e6)
        partial = cov_tangent_cuts(t.tc, t.p, t.B, 20 .* rand(t.rng, t.d, 3))
        for x0 in eachcol(20 .* rand(t.rng, t.d, 5)), cuts in (partial, pieces)
            MP = cov_full_lp(t.inputs, t.settings, cuts, loose).MP
            fix.(capacity_variables(MP), x0; force = true)
            direct = cut_model_budget_values(cuts, x0, t.p, loose, t.inputs, t.settings)
            for (budget_type, entry) in loose
                _, params = budget_rhs_params(budget_type, entry)
                @objective(MP, Min, budget_constraint(budget_type).lhs(MP, params))
                optimize!(MP)
                @test objective_value(MP) ≈ direct[budget_type].lhs rtol = 1e-7
            end
        end
        # With every piece as a cut, ĝ is g
        for fs in solves[1:5]
            @test cut_model_budget_values(pieces, fs.x, t.p, t.budgets, t.inputs, t.settings)["Transformed"].lhs ≈
                  plan_budget_values(fs, t.budgets, t.inputs, t.settings)["Transformed"].lhs rtol = 1e-10
        end
    end

    @testset "Sandwich: h_L <= h_P <= h_U, and h_U = h_P with every piece" begin
        partial = cov_tangent_cuts(t.tc, t.p, t.B, 20 .* rand(t.rng, t.d, 6))
        MP_exact, MP_partial = cov_full_lp(t.inputs, t.settings, pieces, t.budgets), cov_full_lp(t.inputs, t.settings, partial, t.budgets)
        for _ in 1:20
            n = randn(t.rng, t.d)
            hP = cov_exact_support(t.tc, t.inputs, t.settings, t.budgets, n)
            @test support_inner(V.X, n) <= hP + 1e-7
            @test hP <= support_outer!(MP_partial, n).h + 1e-7
            @test support_outer!(MP_exact, n).h ≈ hP atol = 1e-6
        end
        # Every verified plan is in U: ĝ <= δ, and the LP is feasible with x fixed there
        @test all(max_budget_excess(cut_model_budget_values(partial, x, t.p, t.budgets, t.inputs, t.settings)) <= 0 for x in eachcol(V.X))
        MP = cov_full_lp(t.inputs, t.settings, partial, t.budgets).MP
        fix.(capacity_variables(MP), V.X[:, 1]; force = true)
        optimize!(MP)
        @test termination_status(MP) == MOI.OPTIMAL
        @test cut_validity_excess(partial, solves) <= 1e-12
    end

    @testset "Monotonicity in cuts and plans" begin
        A = cov_tangent_cuts(t.tc, t.p, t.B, 20 .* rand(t.rng, t.d, 3))
        more = cov_tangent_cuts(t.tc, t.p, t.B, 20 .* rand(t.rng, t.d, 3))
        AB = CutBank([vcat(A.a[g], more.a[g]) for g in eachindex(A.a)], [hcat(A.G[g], more.G[g]) for g in eachindex(A.a)], t.B)
        subset = subset_cuts(pieces, [sort(randperm(t.rng, length(a))[1:2]) for a in pieces.a])
        MP_A, MP_AB = cov_full_lp(t.inputs, t.settings, A, t.budgets), cov_full_lp(t.inputs, t.settings, AB, t.budgets)
        MP_all, MP_sub = cov_full_lp(t.inputs, t.settings, pieces, t.budgets), cov_full_lp(t.inputs, t.settings, subset, t.budgets)
        for _ in 1:15
            n = randn(t.rng, t.d)
            @test support_outer!(MP_AB, n).h <= support_outer!(MP_A, n).h + 1e-7
            @test support_outer!(MP_sub, n).h >= support_outer!(MP_all, n).h - 1e-7
            @test support_inner(V.X, n) >= support_inner(V.X[:, 1:end÷2], n)
        end
    end

    @testset "A budget tolerance measures P(δ + ε) on both sides" begin
        ε = 0.05
        δ = t.budgets["Transformed"]["budget"]
        relaxed = relax_budgets(t.budgets, ε)
        @test relaxed["Transformed"]["budget"] ≈ δ + ε * max(1, abs(δ))
        @test t.budgets["Transformed"]["budget"] == δ                      # the spec it came from is unchanged
        Vr = verified_plans(solves, relaxed, t.inputs, t.settings)
        @test size(Vr.X, 2) > size(V.X, 2)
        MP = cov_full_lp(t.inputs, t.settings, cov_tangent_cuts(t.tc, t.p, t.B, 20 .* rand(t.rng, t.d, 4)), relaxed)
        @test all(support_inner(Vr.X, n) <= support_outer!(MP, n).h + 1e-7 for n in eachcol(randn(t.rng, t.d, 15)))
    end

    @testset "WC estimator: boxes L = [0, λ]^d in U = [0, 1]^d give WC = λ" begin
        h_box(side, n) = side * sum(max.(n, 0))
        for d in (2, 4), λ in (0.3, 0.8)
            D = randn(t.rng, d, 25)
            wU = [h_box(1, n) + h_box(1, -n) for n in eachcol(D)]
            wL = [h_box(λ, n) + h_box(λ, -n) for n in eachcol(D)]
            wc = width_coverage(wL, wU; rng = Xoshiro(1))
            @test wc.wc ≈ λ
            @test wc.se < 1e-12
        end
    end

    @testset "An MGA solve closes the gap along its direction" begin
        MP = cov_full_lp(t.inputs, t.settings, pieces, t.budgets)
        for _ in 1:5
            n = randn(t.rng, t.d)
            top = support_outer!(MP, n)
            Vn = verified_plans([solves; cov_solve("top", top.x, t.tc, t.p, t.B, t.inputs)], t.budgets, t.inputs, t.settings; tol = 1e-6)
            @test "top" in Vn.names
            @test support_outer!(MP, n).h - support_inner(Vn.X, n) <= 1e-6
        end
    end

    @testset "Certificates: must-have and must-avoid" begin
        # Its own names: a testset shares the enclosing testset's locals.
        # θ = max(200 − 40·x1, 20) in every subproblem, so the budget needs x1 >= 4.3. r2 has an upper bound of 0.
        inputs = cov_toy_inputs(; R = 2, S = 2, B = 1, ub = [20.0, 0.0])
        settings = cov_toy_settings(1; scale = 1.0)
        a, c = repeat([200.0 20.0], 2), zeros(2, 2, 3)
        c[:, 1, 1] .= -40.0
        tc = ToyCost(a, c)
        p = inputs["Demand scenario probabilities"]
        budgets = Dict{String,Any}("System_Expected" => 30.0)
        plans = [cov_solve("p$i", x, tc, p, 1, inputs) for (i, x) in enumerate(([4.5, 0.0, 1.0], [6.0, 0.0, 0.0], [5.0, 0.0, 3.0]))]
        Vc = verified_plans(plans, budgets, inputs, settings)
        @test length(Vc.names) == 3
        MP = cov_full_lp(inputs, settings, cov_all_pieces(tc, 1), budgets)
        report = coverage_report(cov_outer(MP), Vc.X, [1.0, 0.0, 1.0]; names = capacity_variable_names(inputs), fixed = [false, true, false],
                                 n_directions = 5, bootstrap = 50)
        label(name) = only(report.ranges[report.ranges.Name .== name, :Label])
        @test label("r1") == "must-have"
        @test only(report.ranges[report.ranges.Name .== "r1", :outer_min]) ≈ 170 / 39 atol = 1e-5   # x1 + 200 − 40 x1 <= 30 (the line at its 1e-5 floor adds ~1e-7)
        @test label("r2") == "must-avoid"
        @test label("Line 1") == "open"
        @test all(report.ranges.inner_min .>= report.ranges.outer_min .- 1e-7)
        @test all(report.ranges.inner_max .<= report.ranges.outer_max .+ 1e-7)
        @test range_label(1.0, 2.0, 0.0, 3.0) == "undetermined"
        @test range_label(0.0, 0.0, 0.0, 3.0) == "untried"
    end

    @testset "Guided MGA vectors are −n at the random vectors' scale" begin
        directions = DataFrame(Rank = 1:2, relative_gap = [0.5, 0.2], n_a = [1.0, 0.0], n_b = [0.0, -2.0])
        v = guided_vectors(directions, [1, 2])
        @test length(v) == 2
        @test v[1] ≈ [-1000 * sqrt(2), 0.0]
        @test v[2] ≈ [0.0, 1000 * sqrt(2)]
        @test guided_vectors(directions, [2]) == v[2:2]
    end

    @testset "Random directions come in orthogonal blocks, uniform on the sphere" begin
        σ = [2.0, 0.0, 1.0, 4.0]                      # capacity 2 doesn't vary: no weight on it
        D = random_directions(σ, 7, Xoshiro(1))       # blocks of 3: columns 1:3, 4:6, 7
        @test all(D[2, :] .== 0)
        Z = D .* σ                                     # back to scaled coordinates
        @test Z[:, 1:3]' * Z[:, 1:3] ≈ I(3) atol = 1e-12
        @test Z[:, 4:6]' * Z[:, 4:6] ≈ I(3) atol = 1e-12
        @test norm(Z[:, 7]) ≈ 1
        # Uniform: the mean of many directions is ~0 and each coordinate's second moment is 1/m
        big = random_directions(ones(3), 30_000, Xoshiro(2))
        @test maximum(abs, mean(big; dims = 2)) < 0.02
        @test all(abs.(vec(mean(big .^ 2; dims = 2)) .- 1 / 3) .< 0.01)
        # Each block's first column is a fresh draw, not a fixed axis
        @test random_directions(ones(3), 1, Xoshiro(3)) != random_directions(ones(3), 1, Xoshiro(4))
    end

    @testset "Guided picks skip candidates aimed at the same part of U" begin
        # Verified plans centred at 0. Rows 1 and 2 reach the same outer plan, row 3 another one.
        # Row k of the ranking is direction k with sign +1, so its maximizer is column k of outer_x.
        directions = DataFrame(Rank = 1:3, Direction = 1:3, Sign = [1, 1, 1], relative_gap = [0.5, 0.4, 0.3])
        report = (directions = directions, n_directions = 3, space = (A = I, σ = [1.0, 1.0]),
                  verified = (X = [-1.0 1.0; -1.0 1.0],),
                  outer_x = [5.0 5.1 0.0 0 0 0; 0.0 0.2 5.0 0 0 0])
        @test guided_picks(report, 2) == (rows = [1, 3], skipped = 1, filled = 0)
        @test guided_picks(report, 3) == (rows = [1, 3, 2], skipped = 1, filled = 1)   # the skipped one fills the rest
        @test guided_picks(report, 2; max_similarity = 1.0).rows == [1, 2]             # no filter: rank order
    end

    @testset "The report on the toy" begin
        MP = cov_full_lp(t.inputs, t.settings, cov_tangent_cuts(t.tc, t.p, t.B, V.X), t.budgets)
        σ = anchor_spread(V.X)
        report = coverage_report(cov_outer(MP), V.X, σ; names = capacity_variable_names(t.inputs), n_directions = 30, bootstrap = 200)
        @test 0 < report.wc <= 1
        @test report.wc_se > 0
        @test all(report.directions.h_inner .<= report.directions.h_outer .+ 1e-7)
        @test issorted(report.directions.relative_gap; rev = true)
        @test report.max_gap ≈ maximum(report.directions.gap)
        @test nrow(report.directions) == 60 && nrow(report.ranges) == t.d
        # Widths are in units of σ: scaling a capacity's spread scales nothing else
        @test all(report.directions.width_outer .> 0)
    end

    @testset "Best cuts at one point agree with the matrix helpers" begin
        cb = cov_tangent_cuts(t.tc, t.p, t.B, 20 .* rand(t.rng, t.d, 30))
        push!(cb.a, Float64[]); push!(cb.G, zeros(t.d, 0))     # a group without cuts
        x = 20 .* rand(t.rng, t.d)
        best = group_best_cuts(cb, x)
        @test [v for (_, v) in best] ≈ vec(group_cut_values(cb, reshape(x, :, 1)))
        @test all(isempty(cb.a[g]) ? j == 0 : j in active_cut_indices(cb.a[g], cb.G[g], reshape(x, :, 1)) for (g, (j, _)) in enumerate(best))
    end

    @testset "Lazy cuts give the support values of the LP with every cut" begin
        # Tangent cuts from many solves, so most of the bank is never needed and separation has work to do
        many = cov_tangent_cuts(t.tc, t.p, t.B, 20 .* rand(t.rng, t.d, 60))
        MP_all = cov_full_lp(t.inputs, t.settings, many, t.budgets)
        lp = CoverageLP(t.inputs, t.settings, many, t.budgets)
        D = randn(t.rng, t.d, 12)
        seeds = V.X[:, [argmax(V.X' * n) for n in eachcol(D)]]
        full = [support_outer!(MP_all, n).h for n in eachcol(D)]
        lazy = [support_outer!(lp, D[:, k]; seed = seeds[:, k]) for k in axes(D, 2)]
        @test [r.h for r in lazy] ≈ full atol = 1e-6
        @test !any(r.capped for r in lazy)
        @test n_rows(lp) < n_cuts(many)
        # From an empty LP (no seed), separation alone finds the cuts
        r0 = support_outer!(CoverageLP(t.inputs, t.settings, many, t.budgets), D[:, 1])
        @test r0.h ≈ full[1] atol = 1e-6
        @test r0.rounds > 0
        # Stopped before any separation: fewer cuts, so still an upper bound on h_U
        rc = support_outer!(CoverageLP(t.inputs, t.settings, many, t.budgets; max_rounds = 0), D[:, 1])
        @test rc.capped
        @test rc.h >= full[1] - 1e-7
        # The batch entry point, and the report built on it
        batch, _ = outer_supports(D, seeds, many, t.budgets, t.inputs, t.settings)
        @test [r.h for r in batch] ≈ full atol = 1e-6
        σ = anchor_spread(V.X)
        names = capacity_variable_names(t.inputs)
        by_model = coverage_report(cov_outer(MP_all), V.X, σ; names = names, n_directions = 10, bootstrap = 50, rng = Xoshiro(5))
        by_lazy = coverage_report((D, S) -> outer_supports(D, S, many, t.budgets, t.inputs, t.settings), V.X, σ;
                                  names = names, n_directions = 10, bootstrap = 50, rng = Xoshiro(5))
        @test by_lazy.wc ≈ by_model.wc atol = 1e-6
        @test by_lazy.ranges.outer_max ≈ by_model.ranges.outer_max atol = 1e-6
        @test by_lazy.ranges.outer_min ≈ by_model.ranges.outer_min atol = 1e-6
    end
end

# Outer LPs on two workers, one CoverageLP each, against the same LPs on this process. Starts two worker
# processes and loads the model code on them (about a minute), so it runs with the integration tests.
function test_coverage_workers()
    @testset "Outer LPs on workers match this process" begin
        t = cov_toy(seed = 2)
        V = verified_plans(cov_plans(t), t.budgets, t.inputs, t.settings)
        many = cov_tangent_cuts(t.tc, t.p, t.B, 20 .* rand(t.rng, t.d, 40))
        D = randn(t.rng, t.d, 9)
        seeds = V.X[:, [argmax(V.X' * n) for n in eachcol(D)]]
        here, _ = outer_supports(D, seeds, many, t.budgets, t.inputs, t.settings)
        pids = addprocs(2)
        try
            load_model_code!(pids)
            sent, _ = outer_supports(D, seeds, many, t.budgets, t.inputs, t.settings; pids = pids)
            @test [r.h for r in sent] ≈ [r.h for r in here] atol = 1e-6
            # Inputs the workers already hold, as after build_all_subproblems (risk_pareto's coverage_workers)
            foreach(pid -> remotecall_wait(_set_worker_problem_data!, pid, t.inputs, t.settings, 0), pids)
            cached, _ = outer_supports(D, seeds, many, t.budgets, t.inputs, t.settings; pids = pids, inputs_on_workers = true)
            @test [r.h for r in cached] ≈ [r.h for r in here] atol = 1e-6
            @test all(pid -> remotecall_fetch(() -> Main.COVERAGE_WORKER_LP[] === nothing, pid), pids)   # cleared after the call
        finally
            rmprocs(pids)
        end
    end
end

#---- Integration: a short 2-zone run with the coverage measure on --------------------------------

if COVERAGE_TEST_INTEGRATION
    test_coverage_workers()

    @testset "Coverage on a short 2-zone run" begin
        folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
        settings = load_settings(folder)
        settings["Parallel flag"] = false
        settings["Convergence tolerance"] = 1e-3
        settings["Scenarios"]["Gas"]["Count"] = 1
        settings["Scenarios"]["Weather"]["Count"] = 2
        settings["Scenarios"]["Demand"]["Count"] = 2
        inputs = load_input_data(folder, settings)
        SPs = build_all_subproblems(inputs, settings)
        out = mktempdir()
        summary_folder = mkpath(joinpath(out, "Summary"))
        log_path = joinpath(out, "run.log")
        t_run = @elapsed open(log_path, "w") do io
            with_logger(ConsoleLogger(io)) do
                run_stochastic_exploration_risk_pareto(SPs, inputs, settings, joinpath(out, "Pareto"), summary_folder;
                    budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => false),
                    run_settings = Dict("Summary name" => "cov", "MGA vectors" => 4),
                    cut_export_settings = Dict("Export cuts" => true, "Save raw copy" => false),
                    coverage_settings = Dict("Coverage measure" => true, "Directions" => 30, "Direction space" => "capacity"))
            end
        end
        log = read(log_path, String)
        println("  2-zone run: $(round(t_run; digits = 1)) s")
        foreach(m -> println("  ", m.match), eachmatch(r"COVERAGE\|[^\n]*", log))
        @test occursin("COVERAGE| budget", log)
        @test !occursin("is outside U", log)
        @test !occursin("Coverage measure failed", log)

        ranges = CSV.read(joinpath(summary_folder, "Coverage_ranges.csv"), DataFrame)
        directions = CSV.read(joinpath(summary_folder, "Coverage_directions.csv"), DataFrame)
        @test nrow(directions) == 60
        @test all(directions.h_inner .<= directions.h_outer .+ 1e-6)
        @test all(ranges.inner_min .>= ranges.outer_min .- 1e-4)
        @test all(ranges.inner_max .<= ranges.outer_max .+ 1e-4)

        # The same measure offline, from the cut archive (pruned, maybe Float32) and the outcome file.
        # Pruning only removes cuts, so U can only grow: outer ranges at least as wide, WC at most the run's.
        offline = coverage_from_files(folder, joinpath(summary_folder, "cut_archive_cov.h5"); settings = settings,
                                      outcomes_path = joinpath(summary_folder, "outcomes_cov.h5"), output_folder = mkpath(joinpath(out, "offline")),
                                      coverage_settings = Dict("Directions" => 30, "Direction space" => "capacity"))
        @test isempty(offline.outside)
        @test all(offline.directions.h_inner .<= offline.directions.h_outer .+ 1e-6)
        live_ranges = Dict(r.Name => r for r in eachrow(ranges))
        for r in eachrow(offline.ranges)
            @test r.outer_max >= live_ranges[r.Name].outer_max - 1e-3
            @test r.outer_min <= live_ranges[r.Name].outer_min + 1e-3
        end
        println("  offline: WC $(round(offline.wc; digits = 4)) ± $(round(offline.wc_se; digits = 4)), largest gap $(round(offline.max_gap; digits = 3)) σ, " *
                "cut excess at plans $(offline.cut_validity), $(offline.n_cuts) cuts, mean LP $(round(mean(offline.lp_times); digits = 4)) s")
        show(stdout, MIME("text/plain"), ranges; allrows = true, allcols = true); println()
        # By default ε is the MGA solves' own tolerance, so every plan they accepted is verified
        @test offline.ε == max(settings["Budget convergence tolerance"], settings["Convergence tolerance"])
        @test all(i -> "Random_$i" in offline.verified.names, 1:4)
        @test isempty(offline.verified.rejected)
        # ε = 0: P(δ) itself. The MGA plans over δ drop out; the extreme anchors, exactly on δ, stay despite rounding
        strict = coverage_from_files(folder, joinpath(summary_folder, "cut_archive_cov.h5"); settings = settings,
                                     outcomes_path = joinpath(summary_folder, "outcomes_cov.h5"), output_folder = mkpath(joinpath(out, "strict")),
                                     coverage_settings = Dict("Directions" => 30, "Direction space" => "capacity", "Budget tolerance" => 0.0))
        println("  with ε = 0: WC $(round(strict.wc; digits = 4)) ± $(round(strict.wc_se; digits = 4)), " *
                "largest gap $(round(strict.max_gap; digits = 3)) σ, $(size(strict.verified.X, 2)) verified")
        @test size(strict.verified.X, 2) < size(offline.verified.X, 2)
        @test all(w -> "Risk_Weight_$w" in strict.verified.names, (0.0, 1.0))
        @test isempty(strict.outside)
        @test mean(offline.lp_times) < 5

        # Guided directions: rounds of 2 directions, then a coverage measurement, until 4 are solved,
        # over single capacities and over regional technology totals
        for space in ("capacity", "region-family")
            guided_log = joinpath(out, "guided_$space.log")
            guided_summary = mkpath(joinpath(out, "SummaryGuided_$space"))
            open(guided_log, "w") do io
                with_logger(ConsoleLogger(io)) do
                    run_stochastic_exploration_risk_pareto(SPs, inputs, settings, joinpath(out, "PG_$space"), guided_summary;
                        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => false),
                        run_settings = Dict("Summary name" => "guided", "MGA vectors" => 4),
                        coverage_settings = Dict("Coverage measure" => true, "Guided directions" => true, "Directions per round" => 2,
                                                 "Coverage target" => 0.0, "Directions" => 20, "Direction space" => space))
                end
            end
            glog = read(guided_log, String)
            rounds = [m.match for m in eachmatch(r"COVERAGE\| round[^\n]*", glog)]
            foreach(r -> println("  ", r), rounds)
            @test length(rounds) == 2
            # The trend: candidates at each round (0 and 2 solved), held-out at the start and the end (Evaluation every 10)
            trend = CSV.read(joinpath(guided_summary, "Coverage_trend.csv"), DataFrame)
            foreach(r -> println("  trend: $(r.Set) after $(r.Directions_solved): WC $(round(r.WC; digits = 4)) ± $(round(r.WC_se; digits = 4))"), eachrow(trend))
            @test trend[trend.Set .== "candidates", :Directions_solved] == [0, 2]
            @test trend[trend.Set .== "held-out", :Directions_solved] == [0, 4]
            # Guiding by totals also tracks WC over single capacities, in the trend and after the final measure
            @test trend[trend.Set .== "held-out, capacity", :Directions_solved] == (space == "capacity" ? [] : [0, 4])
            @test occursin("held-out, capacity, at the end", glog) == (space == "region-family")
            @test !occursin("Coverage measure failed", glog)
            groups = CSV.read(joinpath(guided_summary, "Coverage_groups.csv"), DataFrame)
            directions = CSV.read(joinpath(guided_summary, "Coverage_directions.csv"), DataFrame)
            for g in groupby(groups, :Group), row in eachrow(directions)      # one weight per group
                @test length(unique(round.([row["n_" * c] for c in g.Capacity]; sigdigits = 10))) == 1
            end
            @test all(0 .< trend.WC .<= 1)
            summary = CSV.read(joinpath(guided_summary, "Summary_guided.csv"), DataFrame)
            @test all(i -> any(==("Random_$i"), string.(summary.Index)), 1:4)
            @test occursin("COVERAGE| budget", glog)
        end
    end
end
