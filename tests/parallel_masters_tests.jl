using Test, Random, Distributed, LinearAlgebra

"""
Tests for parallel masters (src/model/master/parallel_masters.jl), the cut copies between them
(src/model/benders/cut_exchange.jl), the turns on the subproblem workers (SubproblemTurn) and the MGA
layer on top (experiments/mga/parallel_mga.jl).

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/parallel_masters_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))
include("parallel_masters_jobs.jl")

const PM_FOLDER = joinpath(@__DIR__, "..", "inputs", "Inputs_2z_7tech")

function _pm_case(; overrides = Dict())
    settings = load_settings(PM_FOLDER)
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 1
    settings["Workers"] = 2
    settings["Risk aversion flag"] = true
    settings = apply_settings_overrides(settings, overrides)
    return load_input_data(PM_FOLDER, settings), settings
end

# A master with made-up cuts: `rounds` rounds, one cut per subproblem each, some of them archived
function _pm_master(inputs, settings; rounds = 6, seed = 3, case = "made_up")
    rng = MersenneTwister(seed)
    MP, pool = build_planning_model(inputs, settings), CutPool(settings)
    dims, R, L = size(MP[:alpha]), length(MP[:x]), length(MP[:x_line])
    for j in 1:rounds
        add_cuts!(pool, add_optimality_cuts!(MP, 1e9 .* (1 .+ rand(rng, dims...)), -1e4 .* rand(rng, R, dims...), -1e3 .* rand(rng, L, dims...),
                                             500 .* rand(rng, R), 100 .* rand(rng, L), ones(dims...), inputs, settings, j, case))
        separate!(pool, MP, settings, 0.5)
        prune!(pool, MP, j, 2)
    end
    return MP, pool
end

# name => (slopes, which cost estimate, its coefficient, right-hand side)
function _pm_cuts(pool, MP)
    p = pack_cuts(pool, MP, pool_cut_names(pool))
    n_x = length(p.slopes) ÷ n_cuts(p)
    return Dict(p.names[j] => (p.slopes[_slope_range(n_x, j)], p.alpha_of[j], p.alpha_coeff[j], p.b[j]) for j in 1:n_cuts(p))
end
_pm_objective(MP, pool, settings) = (separate!(pool, MP, settings, 0.5); objective_value(MP))

@testset "Parallel masters" begin
    inputs, settings = _pm_case()

    @testset "A copied pool is the same pool" begin
        MP, pool = _pm_master(inputs, settings)
        @test !isempty(pool.live) && n_archived(pool) > 0             # both kinds are copied
        MP2 = build_planning_model(inputs, settings)
        copy = pool_from_snapshot(snapshot_pool(pool, MP), MP2, settings)
        @test isempty(copy.live)
        @test _pm_cuts(copy, MP2) == _pm_cuts(pool, MP)              # exactly, not approximately
        @test copy.stats == pool.stats && copy.clock == pool.clock
        seed!(pool, MP, 1); seed!(copy, MP2, 1)
        @test Set(keys(copy.live)) == Set(keys(pool.live))            # the next solve starts from the same cuts
        @test _pm_objective(MP2, copy, settings) ≈ _pm_objective(MP, pool, settings) rtol = 1e-6
    end

    @testset "Taking in another pool's cuts" begin
        MP, pool = _pm_master(inputs, settings)
        MP2, other = _pm_master(inputs, settings; seed = 9, case = "other")
        mine, theirs, clock, other_clock = _pm_cuts(pool, MP), _pm_cuts(other, MP2), pool.clock, other.clock
        packet = pack_cuts(other, MP2, pool_cut_names(other); clock_start = 2)
        bound = Set(first.(packet.bound))
        @test absorb_cuts!(pool, MP, packet) == length(theirs)
        @test _pm_cuts(pool, MP) == merge(mine, theirs)
        @test absorb_cuts!(pool, MP, pack_cuts(other, MP2, pool_cut_names(other); clock_start = other.clock)) == 0    # already there
        # Stamps: what the other pool did after its clock 2 counts as done right after this pool's own work
        @test pool.clock == clock + other_clock - 2
        for n in keys(theirs)
            @test pool.stats[n] == Tuple(t > 2 ? t - 2 + clock : 0 for t in other.stats[n])
        end
        # Only the cuts that bound
        shared = select_cuts(packet, bound)
        @test Set(shared.names) == intersect(bound, packet.names) && 0 < n_cuts(shared) < n_cuts(packet)
        MP3 = build_planning_model(inputs, settings)
        third = CutPool(settings)
        absorb_cuts!(third, MP3, shared)
        @test _pm_cuts(third, MP3) == filter(((n, _),) -> n in bound, theirs)
    end

    @testset "Handing out jobs and grouping directions" begin
        queues = [[1, 2], [3, 4, 5, 6]]
        @test [next_job!(queues, m) for m in (1, 2, 1, 1, 1, 2, 1)] == [1, 3, 2, 6, 5, 4, nothing]
        rng = MersenneTwister(1)
        base = [randn(rng, 8) for _ in 1:4]
        directions = reduce(vcat, [[d, -d] for d in base])
        for n in 1:3
            q = direction_queues(directions, ones(8), n)
            @test length(q) == n && sort(reduce(vcat, q)) == 1:8 && maximum(length, q) - minimum(length, q) <= 1
        end
        # A huge weight on a capacity the anchors agree on doesn't decide the grouping
        directions = [[1.0, 9.0], [1.0, -9.0], [-1.0, 9.0], [-1.0, -9.0]]
        @test Set.(direction_queues(directions, [1.0, 0.0], 2)) == [Set([1, 2]), Set([3, 4])]
        @test Set.(direction_queues(directions, [0.0, 0.0], 2)) == [Set([1, 3]), Set([2, 4])]
        # Anchors: chains of neighbouring weights, each from its middle outwards, upper side first
        w = ANCHOR_RISK_WEIGHTS
        @test [collect(w[q]) for q in anchor_queues(w, 2)] == [[0.3, 0.2, 0.4, 0.1, 0.5, 0.0], [0.8, 0.9, 0.7, 1.0, 0.6]]
        @test [collect(w[q]) for q in anchor_queues(w, 1)] == [[0.5, 0.6, 0.4, 0.7, 0.3, 0.8, 0.2, 0.9, 0.1, 1.0, 0.0]]
        for n in 1:4
            q = anchor_queues(w, n)
            @test sort(reduce(vcat, q)) == 1:length(w) && maximum(length, q) - minimum(length, q) <= 1
        end
    end

    @testset "Turns don't overlap" begin
        token = RemoteChannel(() -> Channel{Bool}(1)); put!(token, true)
        inside, most, order = Ref(0), Ref(0), Int[]
        turns = [SubproblemTurn(token) for _ in 1:2]
        @sync for m in 1:2
            @async for _ in 1:5
                with_turn(turns[m]) do
                    inside[] += 1; most[] = max(most[], inside[]); push!(order, m)
                    sleep(0.02)
                    inside[] -= 1
                end
                sleep(0.005)                                          # its own master solve
            end
        end
        @test most[] == 1 && order == repeat([1, 2], 5)               # in the order they asked
        @test turns[2].waited > 0.01
        @test_throws ErrorException with_turn(() -> error("x"), turns[1])
        @test with_turn(() -> 7, turns[2]) == 7                       # an error gives the turn back
        close(token)
        @test_throws Exception with_turn(() -> 7, turns[1])           # closed: an error, not a wait
    end

    @testset "Solves on master processes" begin
        added = nworkers() < 2 || workers() == [myid()] ? addprocs(2) : Int[]
        try
            configure_parallel_workers!(settings)
            SPs = build_all_subproblems(inputs, settings)
            before = workers()
            jobs_file = [abspath(joinpath(@__DIR__, "parallel_masters_jobs.jl"))]
            weights = (0.3, 0.5, 0.8)
            solve_here(w) = (results = Channel{Any}(1); MP = build_planning_model(inputs, settings);
                             cost_solve_job!(cost_solve_context(MP, CutPool(settings), SPs, inputs, settings, results), w); take!(results).cost)
            expected = Dict(w => solve_here(w) for w in weights)

            MP, pool = build_planning_model(inputs, settings), CutPool(settings)
            results, finished = RemoteChannel(() -> Channel{Any}(10)), Int[]
            run_jobs_on_masters!(cost_solve_job!, [(w,) for w in weights], [[1, 2], [3]], pool, MP, SPs, inputs, settings;
                                 make_context = cost_solve_context, context_args = (results,), files = jobs_file, on_finished = i -> push!(finished, i))
            outs = [take!(results) for _ in weights]
            tol = settings["Convergence tolerance"]
            @test all(o -> isapprox(o.cost, expected[o.w]; rtol = 3tol), outs)
            @test length(unique(o.pid for o in outs)) == 2 && !any(o.pid in before for o in outs)
            @test sort(finished) == [1, 2, 3] && workers() == before   # the master processes are gone
            @test all(w -> any(startswith("optimality_cut_Test_$(w)_"), pool_cut_names(pool)), weights)
            # With every master's cuts, this process's own solve has next to nothing left to do
            set_objective_bendersMP!(MP, "System_Weighted_CVaR", inputs, settings; obj_weight = 0.5)
            out = benders_algorithm(inputs, settings, MP, SPs, "After"; cut_pool = pool, mga_vector = 99)
            @test length(out["Gaps"]) <= 3

            # The same masters for several batches (the anchors, then the MGA directions): no new processes, and each keeps its pool
            MP2, pool2 = build_planning_model(inputs, settings), CutPool(settings)
            masters = start_masters(2, pool2, MP2, SPs, inputs, settings; make_context = cost_solve_context, context_args = (results,), files = jobs_file)
            try
                pids = copy(masters.pids)
                run_jobs_on_masters!(cost_solve_job!, [(0.3,), (0.8,)], [[1], [2]], masters, pool2, MP2)
                first_batch = [take!(results) for _ in 1:2]
                @test masters.pids == pids && issubset(pids, workers())          # still running between batches
                n_main = length(pool_cut_names(pool2))
                @test n_main > 0
                run_jobs_on_masters!(cost_solve_job!, [(0.5,), (0.3,)], [[1], [2]], masters, pool2, MP2)
                second_batch = [take!(results) for _ in 1:2]
                @test all(o -> isapprox(o.cost, expected[o.w]; rtol = 3tol), [first_batch; second_batch])
                @test Set(o.pid for o in [first_batch; second_batch]) == Set(pids)
                @test any(startswith("optimality_cut_Test_0.5_"), pool_cut_names(pool2))   # the second batch's cuts reach this process
                @test_throws ErrorException run_jobs_on_masters!(cost_solve_job!, [(0.5,)], [[1]], masters, pool2, MP2)   # one queue per master
                # Every master gets the main pool's cuts it doesn't have, once, at its next job
                share_pool!(masters, pool2, MP2)
                @test all(m -> issubset(pool_cut_names(pool2), masters.known[m]), 1:2)
                waiting = length.(masters.incoming)
                share_pool!(masters, pool2, MP2)
                @test length.(masters.incoming) == waiting
                run_jobs_on_masters!(cost_solve_job!, [(0.8,), (0.5,)], [[1], [2]], masters, pool2, MP2)
                @test all(o -> isapprox(o.cost, expected[o.w]; rtol = 3tol), [take!(results) for _ in 1:2])
                # A change to every master's context, after they started
                update_masters!(report_context!, masters, "tag")
                @test sort([take!(results).pid for _ in 1:2]) == sort(pids)
            finally
                stop_masters!(masters)
            end
            @test workers() == before && isempty(masters.pids)
            @test_throws ErrorException run_jobs_on_masters!(cost_solve_job!, [(0.5,)], [[1], Int[]], masters, pool2, MP2)   # stopped

            # A failing job, or a dead process holding the turn, stops the run instead of hanging it
            for (kind, text) in (("error", "fails on purpose"), ("die", "ProcessExitedException"))
                message = ""
                seconds = @elapsed try      # the second master fails, so the error shown has to be its, not the first one's
                    run_jobs_on_masters!(failing_job!, [("solve",), (kind,)], [[1], [2]], CutPool(settings), build_planning_model(inputs, settings), SPs, inputs, settings;
                                         make_context = cost_solve_context, context_args = (results,), files = jobs_file)
                catch e
                    message = sprint(showerror, e)
                end
                @test occursin(text, message)
                @test workers() == before && seconds < 120
            end
            # The anchors on 2 masters, in chains with cuts exchanged, give the anchors of one master, in the same order
            resolved = resolve_all_settings(settings, Dict())
            anchor_run() = (out = mktempdir();
                ExplorationRun(inputs, resolved, build_planning_model(inputs, resolved; risk_aversion_weight = resolved["Risk aversion weight"]), SPs, nothing, false,
                               out, out, "a", CutPool(resolved), FinalSolve[], false, String[], nothing, nothing, [], [], [], [], [], time(), 0, 0, 0.0, 0, myid()))
            weights = ANCHOR_RISK_WEIGHTS
            run1, run2 = anchor_run(), anchor_run()
            values1, plans1 = run_anchors!(run1, weights)
            masters = start_mga_masters(run2, 2)
            try
                values2, plans2 = run_anchors_on_masters!(run2, weights, masters)
                @test run2.run_labels == run1.run_labels == ["Risk_Weight_$w" for w in weights]
                @test size(plans2) == size(plans1)
                objective(v, w) = w*v[w]["System Expected"] + (1 - w)*v[w]["System CVaR"]
                @test all(w -> isapprox(objective(values2, w), objective(values1, w); rtol = 3tol), weights)
                # Then the budget on each master, and the main pool's cuts they lack
                prepare_mga_masters!(run2, masters, values2)
                @test all(m -> issubset(pool_cut_names(run2.cut_pool), masters.known[m]), 1:2)
            finally
                stop_masters!(masters)
            end
            @test workers() == before

            @test run_all_subproblems(SPs, inputs, settings, fill(1000.0, length(inputs["Resources"])), zeros(inputs["Number of lines"]))[1]["coeff"] == 1
        finally
            isempty(added) || rmprocs(added)
        end
    end
end
