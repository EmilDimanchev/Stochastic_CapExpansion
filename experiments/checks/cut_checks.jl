#=========

Cut pool tests (src/model/benders/cut_pool.jl), run against a real laptop-sized MP without a
full Benders loop:

  test_cut_management - archive -> restore round trip reproduces cuts exactly, and trim_cuts!
                        keeps the expected cuts under both rules.
  test_cut_pool       - the vectorised archive check matches JuMP's own evaluation (before
                        and after compaction), most_violated orders and caps correctly,
                        separate! leaves nothing violated, and seed!/prune! manage the
                        per-vector binding sets.

==========#

# Laptop MP with risk terms plus `n_iterations` rounds of random (but realistic-signed) cuts,
# registered in a fresh pool. Shared by the cut tests below.
function _cut_test_setup(n_iterations::Int; case = "cuttest", seed = 1)
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(inputs_folder)
    settings["Risk aversion flag"] = true # so u, ζ and the cvar_tail link rows are in the MP too
    inputs = load_input_data(inputs_folder, settings)
    MP = build_planning_model(inputs, settings)
    pool = CutPool(deepcopy(settings))

    rng = MersenneTwister(seed)
    for it in 1:n_iterations
        add_cuts!(pool, _add_random_cuts!(MP, inputs, settings, it, case, rng))
    end
    return MP, pool, inputs, settings, length(MP[:alpha])   # cuts per iteration: one per subproblem
end

# One Benders iteration's worth of cuts (one per subproblem) from random SP outputs; returns their refs.
function _add_random_cuts!(MP, inputs, settings, it, case, rng)
    S, F, K, B = size(MP[:alpha])
    R = inputs["Number of generation resources"] + inputs["Number of storage resources"]
    L = inputs["Number of lines"]
    sp_obj = settings["Scaling factor cost"] .* (1 .+ rand(rng, S, F, K, B))
    cap_dual = -settings["Scaling factor cost"] .* rand(rng, R, S, F, K, B) ./ 1e3 # op cost falls with capacity
    line_dual = -settings["Scaling factor cost"] .* rand(rng, L, S, F, K, B) ./ 1e3
    x_prev = rand(rng, R) .* inputs["Capacity upper bounds"]
    return add_optimality_cuts!(MP, sp_obj, cap_dual, line_dual, x_prev, rand(rng, L), ones(S, F, K, B), inputs, settings, it, case)
end

_cut_signature(con) = (obj = constraint_object(con); (Dict(obj.func.terms), MOI.constant(obj.set) - obj.func.constant))

function test_cut_management(test_index = "cut_mgmt")
    n_iterations = 6
    MP, pool, inputs, settings, n_sub = _cut_test_setup(n_iterations)
    total_cuts = length(pool.live)
    @assert total_cuts == n_iterations * n_sub "expected $(n_iterations*n_sub) cuts, got $(total_cuts)"
    @assert count_live_cuts(MP) == total_cuts
    @info("Added $(total_cuts) cuts across $(n_iterations) iterations ($(n_sub) subproblems/iteration; CVaR has no cut rows).")

    # --- Correctness: archive + restore round trip ---
    to_archive = sort(collect(keys(pool.live)))[1:50]
    before = Dict(n => _cut_signature(pool.live[n]) for n in to_archive)
    @assert _archive!(pool, MP, to_archive) == length(to_archive)
    @assert n_archived(pool) == length(to_archive) && all(n -> !haskey(pool.live, n), to_archive)
    @assert all(n -> constraint_by_name(MP, n) === nothing, to_archive)
    _restore!(pool, MP, [pool.colof[n] for n in to_archive])
    @assert n_archived(pool) == 0 && count_live_cuts(MP) == total_cuts
    @assert all(n -> _cut_signature(pool.live[n]) == before[n], to_archive) "restored cuts differ from the originals"
    @info("Archived and restored $(length(to_archive)) cuts; coefficients and RHS match exactly.")

    # --- trim_cuts!: trims live + archived cuts together; both rules keep the expected cuts ---
    k = 50
    function make_trim_pool(rule)
        MP_t, pool_t, _, _, _ = _cut_test_setup(1; case = "trimtest")
        names_t = sort(collect(keys(pool_t.live)))
        _archive!(pool_t, MP_t, names_t[1:20]) # 20 archived, rest live
        # created and last_bound both ascend with position, so the rules disagree:
        # recent_binding keeps the last k, earliest keeps the first k
        pool_t.stats = Dict(n => (i, i) for (i, n) in enumerate(names_t))
        pool_t.clock = length(names_t)
        pool_t.cfg["Cuts retained per subproblem"], pool_t.cfg["Trim rule"] = k / n_subproblems(MP_t), rule   # cap of k cuts
        return MP_t, pool_t, names_t
    end
    for (rule, pick) in (("recent_binding", names -> names[end-k+1:end]), ("earliest", names -> names[1:k]))
        MP_t, pool_t, names_t = make_trim_pool(rule)
        n_live_del, n_arch_del = trim_cuts!(MP_t, pool_t)
        live_after = Set(keys(pool_t.live))
        @assert union(live_after, Set(keys(pool_t.colof))) == Set(pick(names_t)) "rule $rule kept the wrong cuts"
        @assert isempty(intersect(live_after, Set(keys(pool_t.colof)))) "a cut ended up both live and archived"
        @assert Set(keys(pool_t.stats)) == Set(pick(names_t)) "stats not trimmed alongside the cuts"
        @assert n_live_del + n_arch_del == length(names_t) - k
        @assert count_live_cuts(MP_t) == length(live_after) && length(pool_t.names) == n_archived(pool_t) "trim should compact the archive"
    end
    MP_t, pool_t, names_t = make_trim_pool("earliest")
    pool_t.cfg["Cuts retained per subproblem"] = 10_000
    @assert trim_cuts!(MP_t, pool_t) == (0, 0) "trim should be a no-op under the cap"
    @info("trim_cuts! trims live + archived cuts and keeps the expected ones for both rules.")

    @info("[$(test_index)] PASSED: archive/restore round trip and trim_cuts! under both rules.")
    return true
end

function test_cut_pool(test_index = "cut_pool")
    MP, pool, inputs, settings, n_scen = _cut_test_setup(4)
    all_names = sort(collect(keys(pool.live)))
    sigs = Dict(n => _cut_signature(pool.live[n]) for n in all_names)

    # Manual violation of cut n at variable values val (VariableRef -> Float64)
    manual_viol(n, val) = ((terms, rhs) = sigs[n]; (rhs - sum(c * val[v] for (v, c) in terms)) / max(1.0, abs(rhs)))
    function check_violations(label)
        rng = MersenneTwister(7)
        v = (randn(rng, length(pool.x_vars)) .* 100, randn(rng, length(pool.alpha_vars)) .* 100)
        val = Dict(zip(vcat(pool.x_vars, pool.alpha_vars), vcat(v...)))
        viol = archive_violations(pool, v...)
        for (n, j) in pool.colof
            @assert isapprox(viol[j], manual_viol(n, val); rtol = 1e-10, atol = 1e-10) "vectorised violation of $n differs ($label)"
        end
        @assert all(isinf, viol[.!pool.alive]) "dead columns must not count as violated ($label)"
        return v, viol
    end

    # --- Vectorised violation check matches a per-cut evaluation, with dead columns present
    # (after a partial restore) and after compaction ---
    _archive!(pool, MP, all_names)
    @assert isempty(pool.live) && n_archived(pool) == length(all_names)
    check_violations("fresh archive")
    _restore!(pool, MP, 1:length(all_names) ÷ 3) # a third restored: dead columns, no compaction yet
    @assert length(pool.names) == length(all_names) "a third dead should not trigger compaction"
    check_violations("with dead columns")
    _restore!(pool, MP, [pool.colof[n] for n in collect(keys(pool.colof))[1:length(all_names) ÷ 4]]) # now dead > half
    @assert length(pool.names) == n_archived(pool) "dead columns past half should trigger compaction"
    v, viol = check_violations("after compaction")
    @info("Vectorised archive check matches per-cut evaluation for $(n_archived(pool)) cuts (with dead columns and after compaction).")

    # --- most_violated: above tol, most violated first, capped ---
    tol, cap = 1e-6, 25
    picked = most_violated(pool, v..., tol, cap)
    n_above = count(>(tol), viol)
    @assert length(picked) == min(cap, n_above)
    @assert issorted(viol[picked]; rev = true) "most_violated is not most-violated-first"
    @assert isempty(picked) || minimum(viol[picked]) >= maximum(viol[setdiff(findall(>(tol), viol), picked)]; init = -Inf) "most_violated skipped a more violated cut"
    @info("most_violated picked $(length(picked)) of $(n_above) violated cuts, in order.")

    # --- separate!: after it returns, no archived cut is violated (unless the round limit hit) ---
    pool.cfg["Max rounds"] = 50
    output, sep = separate!(pool, MP, settings, settings["Risk aversion weight"])
    @assert sep.rounds < pool.cfg["Max rounds"] "separation should finish well inside 50 rounds here"
    @assert maximum(archive_violations(pool, value.(pool.x_vars), value.(pool.alpha_vars)); init = -Inf) <= pool.cfg["Separation tolerance"] "separate! left an archived cut violated"
    @assert all(s -> s.restored <= cuts_per_round(pool, MP) * s.rounds, [sep])
    @info("separate! restored $(sep.restored) cuts in $(sep.rounds) rounds; nothing archived is violated at the final MP solution.")

    # --- prune!: records binding cuts in bound_cur, archives non-binding ones after `window` ---
    window = 2
    prune!(pool, MP, 1, window) # every live cut is new to this solve: grace only
    binding = Set(n for (n, con) in pool.live if dual(con) >= pool.cfg["Binding tolerance"])
    @assert binding ⊆ pool.bound_cur
    @assert !isempty(binding) "expected some cut to bind"
    prune!(pool, MP, 1 + window, window)
    @assert all(n -> n in binding || !haskey(pool.live, n), keys(sigs)) "a cut that never bound survived past the window"
    @assert binding ⊆ Set(keys(pool.live)) "a binding cut was archived"
    @info("prune! kept the $(length(binding)) binding cuts and archived the rest after $window iterations.")

    # --- seed!: live set = this vector's binding set within a vector, previous vector's on a new one ---
    pool.group = 1
    pool.bound_cur = Set(all_names[1:30])
    seed!(pool, MP, 1)
    @assert Set(keys(pool.live)) == Set(all_names[1:30]) "same-vector seed should be the vector's binding set"
    @assert isempty(pool.last_bound_iter) "seed! must reset per-solve grace"
    seed!(pool, MP, 2)
    @assert pool.bound_prev == Set(all_names[1:30]) && isempty(pool.bound_cur) "binding sets did not roll over on a new vector"
    @assert Set(keys(pool.live)) == pool.bound_prev "new-vector seed should be the previous vector's binding set"
    @assert count_live_cuts(MP) == length(pool.live) && length(pool.live) + n_archived(pool) == length(all_names) "a cut was lost or duplicated"
    @info("[$(test_index)] seed! picks the right live set within and across vectors; all cut pool checks passed.")
    return true
end


#=========

Cut trim rule comparison: runs the same laptop risk-pareto + MGA exploration (same seed, so the
same MGA vectors and budget schedule) once with archive trimming effectively off (baseline), then
once per trim rule ("recent_binding", "earliest") with a small cut cap. Objectives/gaps
should agree across configs; the signal for which rule keeps the more useful cuts is the number
of Benders iterations needed (a worse cut set needs more). Solve *times* are reported but are not
meaningful at laptop scale (solves take milliseconds, mostly call overhead), so don't read a performance win from them.

==========#

function test_cut_trim_rules(test_index = "cut_trim"; cuts_retained_small::Int = 20000, n_vectors::Int = 3)
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    base_settings = load_settings(inputs_folder)
    inputs = load_input_data(inputs_folder, base_settings)
    configure_parallel_workers!(base_settings)
    SPs = build_all_subproblems(inputs, base_settings)

    n_sub = length(SPs)   # subproblems, S·F·K·B: cut caps are set per subproblem
    configs = [("baseline", 10^9, "recent_binding"),
               ("recent_binding", cuts_retained_small, "recent_binding"),
               ("earliest", cuts_retained_small, "earliest")]
    summaries = Dict{String, Any}()
    for (label, n_keep, rule) in configs
        settings = deepcopy(base_settings)
        results_folder = joinpath("outputs", "Test_"*string(test_index), label)
        summary_folder = joinpath(results_folder, "Summary")
        mkpath(summary_folder)
        run_log = []
        t = @elapsed run_stochastic_exploration_risk_pareto(SPs, inputs, settings, joinpath(results_folder, "Pareto"), summary_folder;
            budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true),
            mapping_settings = Dict("Mapping" => false),
            run_settings = Dict("Summary name" => "pareto", "Run log" => run_log, "MGA vectors" => n_vectors), # more than one trim event
            cut_settings = Dict("Cuts retained per subproblem" => n_keep / n_sub, "Trim rule" => rule))   # a cap of n_keep cuts
        mga_runs = filter(r -> startswith(r.label, "Random_"), run_log)
        summaries[label] = (total_iterations = sum(r.iterations for r in run_log), mga_iterations = sum(r.iterations for r in mga_runs), mp_time = sum(r.mp_time for r in run_log), wall_time = t, max_archive_at_run_start = maximum(r.archive_before for r in run_log), run_log = run_log)
        # Invariant: trimming happens at vector/risk-weight starts, so the archive going *into*
        # the first run of each vector must already be within the cap.
        if n_keep < 10^9
            first_runs = filter(r -> occursin(r"^Random_\d+(_Budget_1)?$", r.label) || startswith(r.label, "Risk_Weight_"), run_log)
            @assert all(r -> r.archive_before <= n_keep, first_runs) "live + archived cuts exceeded the cut cap at a vector boundary for $label"
        end
    end

    for (label, s) in summaries
        @info("[$(test_index)] $label: total Benders iterations = $(s.total_iterations), MGA iterations = $(s.mga_iterations), MP time = $(round(s.mp_time; digits=3))s, wall = $(round(s.wall_time; digits=1))s, max archive at run start = $(s.max_archive_at_run_start)")
    end
    return summaries
end


#=========

Cut cap scaling test (cut_pool.jl): "Cuts retained per subproblem" and "Cuts per round per
subproblem" are multiplied by the master's number of subproblems (S·F·K·B), so they keep the same
meaning whatever "Subproblems per scenario" is. Checks the totals at 1 and 5 subproblems per
scenario, that trim_cuts! uses the scaled cap, and that the old absolute keys are rejected.

==========#

function test_cut_cap_scaling(test_index = "cut_cap_scaling")
    folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 2
    inputs = load_input_data(folder, settings)
    n_scenarios = inputs["Number of demand scenarios"] * inputs["Number of gas price scenarios"] * inputs["Number of weather scenarios"]
    cfg = settings["Cut settings"]
    for B in (1, 5)
        s = merge(settings, Dict("Subproblems per scenario" => B))
        MP = build_planning_model(inputs, s)
        pool = CutPool(s)
        @assert n_subproblems(MP) == n_scenarios * B
        @assert cuts_retained(pool, MP) == round(Int, cfg["Cuts retained per subproblem"] * n_scenarios * B)
        @assert cuts_per_round(pool, MP) == round(Int, cfg["Cuts per round per subproblem"] * n_scenarios * B)
    end

    # trim_cuts! keeps exactly the scaled cap: 3 iterations of cuts, cap of 2 iterations' worth
    MP = build_planning_model(inputs, settings)
    pool = CutPool(deepcopy(settings))
    rng = MersenneTwister(2)
    for it in 1:3
        add_cuts!(pool, _add_random_cuts!(MP, inputs, settings, it, "scaling", rng))
    end
    pool.cfg["Cuts retained per subproblem"] = 2
    deleted = trim_cuts!(MP, pool)
    @assert sum(deleted) == n_subproblems(MP) && length(pool.live) + n_archived(pool) == 2 * n_subproblems(MP) "trim should keep 2 cuts per subproblem"

    # The old absolute keys are rejected, so a stale profile override can't be silently ignored
    for old in ("Cuts retained", "Cuts per round")
        stale = deepcopy(settings)
        stale["Cut settings"][old] = 500000
        rejected = try
            CutPool(stale); false
        catch e
            occursin("per subproblem", sprint(showerror, e))
        end
        @assert rejected "CutPool should reject the old \"$old\" key"
    end
    @info("[$(test_index)] PASSED: cut caps scale with the subproblem count ($(n_scenarios) scenarios × 1 and 5 blocks), trim uses the scaled cap, old keys are rejected.")
    return true
end
