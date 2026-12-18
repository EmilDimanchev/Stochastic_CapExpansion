using Test
using LinearAlgebra, Random, Statistics, DataFrames, CSV, JuMP

"""
Tests for the board calibration blends (src/model/sampling/board_calibration.jl).

1. On synthetic plans (HiGHS for the design LP only): designs with linear limits return vertex blends
   (at most one part more than limits), every design's plain blend estimates meet its limits and beat
   every single plan that meets them, written weights read back exactly, and the generator drops
   single-plan and repeated blends.
2. On the 2-zone laptop case with 2 scenarios: plans are solved into an outcome writer's parts, the step
   picks blends of them, solves them and writes Summary rows and outcome entries. Parents/Weights read
   back from the Summary to the blend's capacities, Source is "BoardCal", and each blend's operating
   costs equal a direct subproblem solve at its capacities.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_board_calibration_units()
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

const BC_OPTIMIZER = optimizer_with_attributes(HiGHS.Optimizer, "solver" => "simplex", "output_flag" => false)

# The laptop config's block, with the given keys replaced
bc_settings(overrides::AbstractDict = Dict()) =
    board_calibration_settings(Dict("Board calibration" => merge(Dict{String,Any}(load_settings(joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech"))["Sampling settings"]["Board calibration"]), overrides)))

# N synthetic plans in Z zones and S scenarios, all within a few percent of each other in cost
function bc_toy_plans(rng::AbstractRNG; N = 40, S = 12, Z = 2)
    techs = ["Gas", "Gas turbine", "Wind", "Solar", "Nuclear"]
    var_tech = vcat(repeat(techs, Z), "Line")
    var_zone = vcat(repeat(1:Z; inner = length(techs)), 0)
    X = 1000 .* rand(rng, N, length(var_tech))
    θ = 100 .+ 10 .* rand(rng, S, N)
    by_zone = Dict(m => Float32.(rand(rng, Z, S, N)) for m in BOARDCAL_METRICS)
    by_zone["op_cost"] = Float32.(cat([reshape(θ .* r, 1, S, N) for r in (0.4, 0.6)[1:Z]]...; dims = 1))
    by_zone["load_payment"] .*= 50f0
    gen_tech = repeat(techs, Z)
    gen_zone = repeat(1:Z; inner = length(techs))
    p = rand(rng, S); p ./= sum(p)
    return BoardCalPlans(["Plan_$i" for i in 1:N], X, 100 .+ 5 .* rand(rng, N), θ, p, 0.2, by_zone, fill(1000.0, Z, S),
                         1e5 .* rand(rng, length(gen_tech), N), gen_tech, gen_zone, var_tech, var_zone, Dict{String,Matrix{Float64}}())
end

# The plain blend estimate of quantity q under agg at weights w (over all plans)
function bc_plain(P, w, q, agg)
    y = boardcal_values(P, q) * w
    agg == "" && return y[1]
    agg == "E" && return dot(P.p, y)
    agg == "CVaR" && return dot(cvar_tail_weights(y, P.p, P.α), y) / P.α
    return maximum(y)
end

# A design's objective at weights w, without the tie-break
function bc_objective(P, d, w)
    d.objective == :ev && return bc_plain(P, w, "total", "E")
    d.objective == :score && return (1 - d.λ) * bc_plain(P, w, "total", "E") + d.λ * bc_plain(P, w, "total", "CVaR")
    d.objective == :cv && return bc_plain(P, w, "total", "CVaR")
    d.objective == :regret && return bc_plain(P, w, "regret", "MAX")
    return bc_plain(P, w, "em", "E")
end

meets(v, l; tol = 1e-6) = l.sense == "<=" ? v <= l.rhs + tol * max(1, abs(l.rhs)) : v >= l.rhs - tol * max(1, abs(l.rhs))

@testset "Board calibration blends" begin
    @testset "Settings" begin
        @test bc_settings() === nothing                                     # off on the laptop
        cfg = bc_settings(Dict("Blends" => 5))
        @test cfg.blends == 5 && cfg.tolerance == (1.0, 5.0) && cfg.limits == (1, 3)
        @test sum(values(cfg.objectives)) ≈ 1.0
        @test_throws ErrorException bc_settings(Dict("Blends" => 5, "Objectives" => Dict("Cheapest" => 1.0)))
        @test_throws ErrorException bc_settings(Dict("Blends" => 5, "Limit groups" => Dict("Weather" => 1.0)))
        @test_throws ErrorException bc_settings(Dict("Blends" => 5, "Cost tolerance" => [5, 1]))
        @test board_calibration_settings(Dict{String,Any}()) === nothing   # a settings file from before the block
        @test technology_family("Gas CC new") == "gascc" && technology_family("Gas CT existing") == "gasct" && technology_family("Gas turbine") == "gasct"
        @test technology_family("Offshore floating") == "wind" && technology_family("Distributed") == "solar" && technology_family("Battery existing") == "battery"
    end

    @testset "Vertex blends with linear limits" begin
        rng = Xoshiro(3)
        P = bc_toy_plans(rng)
        quantities = [("p.z1", "E"), ("ocz.z2", "E"), ("em", "E"), ("cap.wind", ""), ("cap.solar.z1", ""), ("gen.gascc", ""), ("cleansh", "")]
        n_blends = 0
        for trial in 1:60
            pool, _, _ = design_pool(P, 0.5, 5.0)
            limits = BoardCalLimit[]
            for (q, agg) in shuffle(rng, quantities)[1:rand(rng, 1:3)]
                sense = rand(rng, ["<=", ">="])
                u = sense == "<=" ? 0.05 + 0.55 * rand(rng) : 0.40 + 0.55 * rand(rng)
                push!(limits, BoardCalLimit("test", q, agg, sense, board_quantile(own_values(P, q, agg)[pool], u), u))
            end
            d = BoardCalDesign(:ev, 0.5, 5.0, limits)
            sol = solve_board_design(P, d, BC_OPTIMIZER)
            sol === nothing && continue
            w, _ = sol
            parts = findall(>(BOARDCAL_MIN_WEIGHT), w)
            @test length(parts) <= length(limits) + 1                       # a basic solution: one row per limit plus Σ w = 1
            n_blends += length(parts) > 1
        end
        @test n_blends >= 5                                                  # the check above saw real blends
    end

    @testset "Designs meet their limits and beat single plans" begin
        rng = Xoshiro(5)
        P = bc_toy_plans(rng; N = 60, S = 15)
        cfg = bc_settings(Dict("Blends" => 1, "Limits per design" => [1, 3]))
        candidates = boardcal_limit_candidates(P)
        @test all(!isempty, values(candidates))
        n_solved = 0
        for _ in 1:80
            d = draw_board_design(rng, P, cfg, candidates)
            sol = solve_board_design(P, d, BC_OPTIMIZER)
            sol === nothing && continue
            w, pool = sol
            n_solved += 1
            @test sum(w) ≈ 1 atol = 1e-8
            @test all(w[setdiff(1:n_plans(P), pool)] .== 0)
            @test all(l -> meets(bc_plain(P, w, l.quantity, l.agg), l), d.limits)
            obj = bc_objective(P, d, w)
            for i in pool
                e = zeros(n_plans(P)); e[i] = 1
                all(l -> meets(bc_plain(P, e, l.quantity, l.agg), l; tol = 0), d.limits) || continue
                @test obj <= bc_objective(P, d, e) + 1e-5 * abs(obj)
            end
        end
        @test n_solved >= 40
    end

    @testset "Written weights read back exactly" begin
        w = zeros(10); w[[2, 5, 9]] = [0.123456789, 0.5, 0.376543211 + 1e-9]
        w[7] = 1e-8                                                          # below the part threshold
        parts, weights = blend_parts(w)
        @test parts == [2, 5, 9]
        @test sum(weights) ≈ 1 atol = 1e-12
        @test parse.(Float64, split(join(string.(weights), ";"), ";")) == weights
        @test all(v -> round(v; digits = BOARDCAL_WEIGHT_DIGITS) == v, weights)
        X = rand(Xoshiro(1), 10, 4)
        @test blend_x(X, parts, weights) ≈ X[parts, :]' * weights
    end

    @testset "Generator: distinct blends of two or more plans" begin
        P = bc_toy_plans(Xoshiro(8); N = 50)
        cfg = bc_settings(Dict("Blends" => 12))
        blends, stats = generate_board_blends(P, cfg, 1234, BC_OPTIMIZER)
        @test length(blends) == 12
        @test [b.name for b in blends] == ["BoardCal_$k" for k in 1:12]
        @test all(b -> length(b.parents) >= 2, blends)
        @test allunique([blend_key(b.parents, b.weights) for b in blends])
        @test stats.tries == 12 + stats.infeasible + stats.single + stats.duplicate
        @test all(b -> b.x ≈ blend_x(P.X, [findfirst(==(n), P.names) for n in b.parents], b.weights), blends)
        again, _ = generate_board_blends(P, cfg, 1234, BC_OPTIMIZER)       # seeded
        @test [blend_key(b.parents, b.weights) for b in again] == [blend_key(b.parents, b.weights) for b in blends]
        mktempdir() do dir
            df = CSV.read(write_boardcal_designs(joinpath(dir, "d.csv"), blends), DataFrame)
            @test nrow(df) == 12 && df.Index == [b.name for b in blends] && df.Parts == length.(getfield.(blends, :parents))
        end
    end

    @testset "2-zone case: blends solved and written like GridFill samples" begin
        folder = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")
        settings = apply_settings_overrides(load_settings(folder), Dict("Solver" => "HiGHS", "Parallel flag" => false,
            "Scenarios" => Dict("Demand" => Dict("Count" => 2), "Gas" => Dict("Count" => 1), "Weather" => Dict("Count" => 1))))
        inputs = load_input_data(folder, settings)
        SPs = build_all_subproblems(inputs, settings)
        R = length(inputs["Resources"])
        d = length(capacity_variable_names(inputs))
        rng = Xoshiro(21)
        plans = [15_000 .* (0.6 .+ 0.8 .* rand(rng, d)) for _ in 1:8]
        names = ["Plan_$i" for i in eachindex(plans)]
        α = settings["Value-at-Risk percent"]
        p = scenario_probabilities(inputs)
        direct_costs(x) = (fs = final_solve_from_sp_outputs("x", x, run_all_subproblems(SPs, inputs, settings, x[1:R], x[R+1:end]; minimal_payload = false), p, 0.0);
                           (solve_ev(fs), solve_cvar(fs, α)))

        mktempdir() do dir
            writer = outcome_writer(inputs, settings, dir, "bc")
            for (name, x) in zip(names, plans)
                record_outcomes!(writer, name, x, run_all_subproblems(SPs, inputs, settings, x[1:R], x[R+1:end]; minimal_payload = false))
            end
            flush_outcomes!(writer)
            paths = outcome_part_paths(writer)
            @test length(paths) == 1

            cfg = bc_settings(Dict("Blends" => 3, "Cost tolerance" => [60, 60]))
            checkpoint(c, s, e, l) = write_exploration_results!(c, s, e, dir, l, "bc")
            c, s, e, labels = run_board_calibration!(paths, SPs, inputs, settings, cfg, 2; outcomes = writer, checkpoint = checkpoint,
                                                     design_path = joinpath(dir, "boardcal_designs_bc.csv"))
            @test labels == ["BoardCal_1", "BoardCal_2", "BoardCal_3"]
            finish_outcomes!(writer)

            summary = CSV.read(joinpath(dir, "Summary_bc.csv"), DataFrame; stringtype = String)
            @test summary.Index == labels
            @test all(==("BoardCal"), summary.Source)
            var_names = capacity_variable_names(inputs)
            for row in eachrow(summary)
                parents = split(row.Parents, ";")
                weights = parse.(Float64, split(row.Weights, ";"))
                @test length(parents) == length(weights) >= 2
                @test sum(weights) ≈ 1 atol = 1e-12
                x_parts = sum(w .* plans[findfirst(==(n), names)] for (n, w) in zip(parents, weights))
                x_row = [Float64(row[v]) for v in var_names]
                @test x_row ≈ x_parts rtol = 1e-9
                ev, cvar = direct_costs(x_parts)
                @test row.EV_OpCost ≈ ev rtol = 1e-6
                @test row.CVaR_OpCost ≈ cvar rtol = 1e-6
            end
            designs = CSV.read(joinpath(dir, "boardcal_designs_bc.csv"), DataFrame; stringtype = String)
            @test designs.Index == labels && all(designs.Parts .>= 2)

            # The outcome file holds the parents and the blends; the blends are not read back as parts
            all_plans = read_boardcal_plans(joinpath(dir, "outcomes_bc.h5"); exclude = id -> false)
            @test sort(all_plans.names) == sort(vcat(names, labels))
            @test read_boardcal_plans(joinpath(dir, "outcomes_bc.h5")).names == names
            # The outcome file's operating cost by zone sums to the blend's own per-scenario cost
            k = findfirst(==("BoardCal_1"), all_plans.names)
            ev1, _ = direct_costs(all_plans.X[k, :])
            @test dot(all_plans.p, all_plans.θ[:, k]) ≈ ev1 rtol = 1e-5
        end
    end
end
