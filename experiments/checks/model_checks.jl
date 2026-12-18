#=========

Capacity bound tightening test: build_planning_model previously bounded every resource's
capacity variable by an arbitrary global x_ub = 1e6, unrelated to the input data (every
resource's own real Capacity_UB in Resources.csv/Resources_storage.csv is far smaller,
~1e5-2e5 for the laptop inputs) and needlessly widened the master problem's RHS/bound
coefficient range. build_planning_model now bounds each x[r] by its own
inputs["Capacity upper bounds"][r] instead. This test checks that binding is actually
wired up correctly (JuMP's upper_bound matches the real per-resource data, not 1e6) and
that the master problem still solves normally under a realistic synthetic cut with the
tighter bounds in place.

Note: an earlier version of this fix tried to additionally rescale the x/x_line
variables themselves (dividing their values while multiplying every cost coefficient
that touches them back up to compensate) to bring their magnitude closer to the
already-scaled cost terms. That was reverted: compensating a coefficient by exactly the
factor used to shrink the variable is a wash for any row that also contains other,
differently-scaled terms (e.g. probability-weighted alpha/cvar terms in budget
constraints and cuts) - it does not shrink the row's coefficient range, and in some rows
widens it. It also introduced a real bug (the small "avoid exact zero" lower bound on x
got divided down to 1e-8, which is exactly what HiGHS's "excessively small column
bounds" warning was flagging). Bound-tightening against real data has none of those
failure modes since it never touches a matrix coefficient, only a box bound.

==========#

function test_capacity_bound_tightening(test_index = "cap_bound")
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(inputs_folder)
    inputs = load_input_data(inputs_folder, settings)

    P_s = inputs["Demand scenario probabilities"]
    P_f = inputs["Gas price scenario probabilities"]
    P_k = inputs["Weather scenario probabilities"]
    S, F, K = length(P_s), length(P_f), length(P_k)
    G = inputs["Number of generation resources"]
    O = inputs["Number of storage resources"]
    R = G + O
    L = inputs["Number of lines"]
    cost_inv = inputs["Investment costs"]
    x_ub_real = inputs["Capacity upper bounds"]

    MP = build_planning_model(inputs, settings)

    bounds = [normalized_rhs(MP[:max_capacity][r]) for r in 1:R]
    @assert bounds == x_ub_real "max_capacity bound does not match inputs[\"Capacity upper bounds\"]: $(bounds) vs $(x_ub_real)"
    @assert all(bounds .< 1e6) "Expected every per-resource bound to be tighter than the old arbitrary 1e6 constant, got $(bounds)"
    @info("[$(test_index)] Confirmed max_capacity bounds match real per-resource Capacity_UB data (max $(maximum(bounds)), previously a flat 1e6 for every resource).")

    Random.seed!(1234)
    # Synthetic cut shaped like a real Benders cut: capacity duals centered on investment
    # cost (economically meaningful rather than degenerate) plus a baseline dispatch cost,
    # so the master problem actually trades off inv_cost against alpha instead of just
    # collapsing to a bound.
    x_prev = zeros(R)
    x_prev_line = zeros(L)
    B = size(MP[:alpha], 4)
    cap_dual = (cost_inv .* (0.9 .+ 0.2 .* rand(R))) .* ones(R, S, F, K, B)
    line_dual = 100 .* rand(L, S, F, K, B)
    SP_obj = 1e6 .* (0.9 .+ 0.2 .* rand(S, F, K, B))
    coeffs = fill(1.0, S, F, K, B)

    add_optimality_cuts!(MP, SP_obj, cap_dual, line_dual, x_prev, x_prev_line, coeffs, inputs, settings, 1, "boundtest")
    output = run_planning_model(MP, settings, 0.5)

    @assert all(output["Capacity"] .<= x_ub_real .+ 1e-6) "Solved capacity exceeds the tightened per-resource bound"
    @info("[$(test_index)] PASSED: master problem solves normally with data-driven per-resource bounds.")

    return (bounds = bounds, capacity = output["Capacity"])
end

# Checks that wing_caps places every cap strictly inside the wing (never at the central
# edge or the lens end). Uses the CVaR-wing values from the test (14) cluster run: the
# central edge (13929.06) and the budget 1 / budget 3 lens ends recovered from that run's caps.
function test_wing_caps(test_index = "wing_caps")
    edge = 13929.05591446445
    span = 20000.0
    min_gap_frac = 0.03
    for (label, tight_end, expected) in (("Budget 1", 7686.983378547586, [11848.365069158828, 9767.674223853207]),
                                         ("Budget 3", 9186.767128728072, [12348.292985885657, 10767.530057306865]))
        caps = wing_caps(tight_end, edge, span, 2, min_gap_frac)
        @assert length(caps) == 2 "$label: expected 2 caps, got $(length(caps))"
        @assert all(isapprox.(caps, expected; rtol = 1e-9)) "$label: caps $caps do not match expected $expected"
        @assert all(tight_end .< caps .< edge) "$label: a cap lies on or outside the wing boundary"
        @assert issorted(caps; rev = true) "$label: caps not ordered loose -> tight"
        @info("[$(test_index)] $label: caps = $(round.(caps; digits=2)), all strictly inside ($(round(tight_end; digits=2)), $(round(edge; digits=2))).")
    end

    # Narrow wing: room for 3 gaps of min_gap_frac*span (=600) means only 2 caps fit even with n_max = 5
    caps = wing_caps(0.0, 1900.0, span, 5, min_gap_frac)
    @assert length(caps) == 2 "narrow wing: expected 2 caps, got $(length(caps))"
    @assert minimum(diff(vcat(1900.0, caps, 0.0)) .* -1) >= min_gap_frac * span - 1e-9 "narrow wing: gap smaller than minimum spacing"

    # Too narrow for any interior cap (fewer than 2 minimum gaps)
    @assert isempty(wing_caps(0.0, 1100.0, span, 2, min_gap_frac)) "too-narrow wing should return no caps"

    @info("[$(test_index)] PASSED: wing caps lie strictly inside the wing and respect the minimum spacing.")
    return true
end

#=========

Settings groups test (experiments/mga/run_settings.jl): every group block is present in the
base settings and the Della profile, overrides replace only the keys they name (a nested block such as
Cut settings' "Prune window" merges), unknown keys and groups error out, and resolving never
touches the caller's settings.

==========#

function test_settings_groups(test_index = "settings_groups")
    for profile in (nothing, "della")
        settings = load_settings(joinpath("inputs", "Inputs_2z_7tech"); profile = profile)
        @assert all(g -> haskey(settings, g), SETTINGS_GROUPS) "profile $profile is missing a settings group"
        CutPool(resolve_all_settings(settings)) # every Cut settings key is present
    end
    settings = load_settings(joinpath("inputs", "Inputs_2z_7tech"))
    before = deepcopy(settings)

    resolved = resolve_all_settings(settings, Dict("Budget settings" => Dict("Tighten budget" => true),
                                                   "Cut settings" => Dict("Prune window" => Dict("Budget" => 5), "Max rounds" => 9)))
    @assert resolved["Budget settings"]["Tighten budget"] == true
    @assert resolved["Budget settings"]["Budget type"] == settings["Budget settings"]["Budget type"] "non-overridden key changed"
    @assert resolved["Cut settings"]["Max rounds"] == 9
    window = resolved["Cut settings"]["Prune window"]
    @assert window["Budget"] == 5 && window["Anchor"] == settings["Cut settings"]["Prune window"]["Anchor"] "nested block should merge, not replace"
    @assert CutPool(resolved).cfg["Max rounds"] == 9 "the pool should see the resolved cut settings"
    @assert settings == before "resolving modified the caller's settings"

    errors(f) = try f(); false catch e; e isa ErrorException end
    @assert errors(() -> resolve_settings(settings, "Budget settings", Dict("Tighten budgte" => true))) "a misspelled key should error"
    @assert errors(() -> resolve_all_settings(settings, Dict("Budget setings" => Dict()))) "a misspelled group should error"
    @assert errors(() -> resolve_settings(settings, "Missing settings")) "a missing group should error"

    # Sampling settings: method sub-blocks merge, misspelled nested keys and the retired
    # Mapping / Boundary / Delaunay keys error out
    sampling = resolve_settings(settings, "Sampling settings", Dict("Method" => "GridFill", "GridFill" => Dict("Cell size" => 0.1)))
    @assert sampling["GridFill"]["Cell size"] == 0.1 && sampling["GridFill"]["Per cell"] == settings["Sampling settings"]["GridFill"]["Per cell"] "GridFill block should merge"
    @assert sampling["Method"] in SAMPLING_METHODS
    @assert errors(() -> resolve_settings(settings, "Sampling settings", Dict("Boundary" => Dict()))) "the retired Boundary sampler block should error"
    @assert errors(() -> resolve_settings(settings, "Sampling settings", Dict("Delaunay" => Dict()))) "the retired Delaunay sampler block should error"
    @assert errors(() -> resolve_settings(settings, "Sampling settings", Dict("GridFill" => Dict("Cell sise" => 0.1)))) "a misspelled nested key should error"
    @assert errors(() -> resolve_settings(settings, "Mapping settings", Dict("Sampling" => true))) "the retired Mapping \"Sampling\" key should error"
    @assert errors(() -> resolve_settings(settings, "Mapping settings", Dict("Interior samples" => 5))) "the retired \"Interior samples\" key should error"
    @assert errors(() -> resolve_all_settings(settings, Dict("Boundary settings" => Dict()))) "the retired Boundary settings group should error"
    @info("[$(test_index)] settings groups resolve and validate as expected for both input sets.")
    return true
end

#=========

"Write case files" (Run settings): off skips each case's own folder, and leaves what feeds the
Summary unchanged. Solver-free: the solve results are a small synthetic dict, with eval SPs so
the *_eval files are covered too.

==========#

function test_case_file_flag(test_index = "case_file_flag")
    probs = [0.5, 0.5]
    outcomes(x) = reduce(hcat, [name == "price_avg" ? [2x] : [x] for name in outcome_names()])   # price sum over 2 hours
    sp(x) = Dict{String,Any}("Power price" => fill(x, 2, 1), "Outcomes by zone" => outcomes(x), "Hours" => 2.0, "Cost by zone" => [x], "Emissions by zone" => [x], "Emissions" => x,
                             "SP objective" => x, "Generation" => fill(x, 1, 2), "Load shedding" => fill(0.0, 2, 1), "Non-served energy" => 10x)
    SPs = reshape([sp(1.0), sp(2.0)], 2, 1, 1)
    inputs = Dict{String,Any}("Demand scenario probabilities" => probs, "Gas price scenario probabilities" => [1.0], "Weather scenario probabilities" => [1.0],
                              "Full Demand scenario probabilities" => probs, "Full Gas price scenario probabilities" => [1.0], "Full Weather scenario probabilities" => [1.0],
                              "Number of periods" => 2, "Number of lines" => 1, "Number of zones" => 1, "Resources" => ["Gas"], "Generation resources" => ["Gas"], "Time index" => 1:2)
    results = Dict{String,Any}("MP" => Dict{String,Any}("Capacity" => [10.0], "Line expansion" => [1.0], "Inv_cost" => 5.0, "Inv cost by zone" => [5.0]),
                               "SPs" => SPs, "CVaR" => 2.0, "Expected Value" => 1.5, "SPs_eval" => SPs, "CVaR_Eval" => 2.0, "Expected Value Eval" => 1.5,
                               "Gaps" => [0.1, 0.01], "Capacity per iteration" => [[9.0], [10.0]], "Time MP hist" => [0.1, 0.1], "Time SP hist" => [0.2, 0.2])
    settings(on) = Dict{String,Any}("Risk aversion weight" => 0.5, "Write all scenarios flag" => true, "Per-scenario Summary columns" => true, "Run settings" => Dict{String,Any}("Write case files" => on))

    root = mktempdir()
    folder_on, folder_off = joinpath(root, "on", "Case"), joinpath(root, "off", "Case")
    dfs_on = write_results_benders(results, inputs, settings(true), folder_on)
    dfs_off = write_results_benders(results, inputs, settings(false), folder_off)

    expected = ["Convergence.csv", "generation.csv", "generation_eval.csv", "nse.csv", "nse_eval.csv", "price.csv", "price_eval.csv"]
    @assert sort(readdir(folder_on)) == expected "on should write every case file, got $(readdir(folder_on))"
    @assert !isdir(folder_off) "off should not create the case folder"
    @assert all(a == b for (a, b) in zip(dfs_on, dfs_off)) "the flag should not change what feeds the Summary"
    @assert count(startswith("OperatingCost_D_"), names(dfs_off[2])) == 2 "per-scenario Summary columns follow their own setting, not this flag"
    @assert dfs_off[2][1, "Price_by_zone_baseZone1"] ≈ sum(probs .* [1.0, 2.0]) "the average price should be the hourly price, which is flat here"

    for prefix in ("NSE_D_", "NSE_Eval_D_"), s in 1:2
        @assert dfs_off[2][1, "$(prefix)$(s)_F_1_W_1"] == SPs[s,1,1]["Non-served energy"] "$(prefix)$(s)_F_1_W_1 should hold its scenario's NSE"
    end

    # Gradients.csv lives in the case folders, so the flag also turns it off, without touching the caller's settings
    base = load_settings(joinpath("inputs", "Inputs_2z_7tech"))
    @assert base["Cut export settings"]["Export cuts"] == resolve_all_settings(base, Dict("Run settings" => Dict("Write case files" => false)))["Cut export settings"]["Export cuts"] "the flag should not change the cut export"
    gradients_on = Dict("Sampling settings" => Dict("Write gradients" => true))
    @assert resolve_all_settings(base, merge(gradients_on, Dict("Run settings" => Dict("Write case files" => true))))["Sampling settings"]["Write gradients"] "gradients stay on while case files are on"
    resolved = resolve_all_settings(base, merge(gradients_on, Dict("Run settings" => Dict("Write case files" => false))))
    @assert !resolved["Sampling settings"]["Write gradients"] "gradients should follow the case-file switch"
    @assert base["Sampling settings"]["Write gradients"] == false "resolving modified the caller's settings"

    @info("[$(test_index)] PASSED: case files follow the flag; Summary data and the cut export setting don't.")
    return true
end

#=========

Subproblem payload (write_subproblem_results): the hourly series are only
built when the case files' time series get written ("Write case files" and "Write all scenarios
flag"). Without them the Summary rows (make_results_mapping_dfs) and the cut terms are unchanged.
Serial subproblems, so each solve reads the settings passed to it.

==========#

function test_summary_payload(test_index = "summary_payload")
    folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 2
    settings["Parallel flag"] = false
    inputs = load_input_data(folder, settings)
    with_series(on) = merge(settings, Dict{String,Any}("Write all scenarios flag" => true, "Run settings" => merge(settings["Run settings"], Dict{String,Any}("Write case files" => on))))
    SPs = build_all_subproblems(inputs, with_series(false))
    R, L = length(inputs["Resources"]), inputs["Number of lines"]
    cap, line = 0.2 .* inputs["Capacity upper bounds"] .* rand(Xoshiro(3), R), 100 .* rand(Xoshiro(4), L)
    full = run_all_subproblems(SPs, inputs, with_series(true), cap, line; minimal_payload = false)
    lean = run_all_subproblems(SPs, inputs, with_series(false), cap, line; minimal_payload = false)
    hourly = ("Power price", "Generation", "Storage charging", "Storage discharging", "Load shedding", "Net Flow", "CRM dual", "CRM slack")
    @assert all(haskey(full[1], k) for k in ("Generation", "Load shedding", "Net Flow")) "with the time series on, the hourly outputs should be there"
    @assert !any(haskey(o, k) for o in lean for k in hourly) "with the time series off, nothing should be hourly"
    for k in ("SP objective", "capacity dual", "line dual", "Block SP objective", "Block capacity dual", "Cost by zone", "Emissions by zone", "Emissions", "Non-served energy", "Outcomes by zone", "Annual generation", "Hours")
        @assert all(a[k] == b[k] for (a, b) in zip(full, lean)) "$k differs with the time series off"
    end
    inv, inv_zone = investment_cost(vcat(cap, line), inputs)
    rows(sps) = make_results_mapping_dfs(cap, line, sps, inv, inv_zone, 1.0, 1.0, inputs, with_series(false))
    @assert all(isequal(a, b) for (a, b) in zip(rows(full), rows(lean))) "Summary rows differ with the time series off"
    mb(x) = Base.summarysize(x) / 2^20
    @info("[$(test_index)] PASSED: same Summary rows and cut terms; payload $(round(mb(full); digits = 2)) MB -> $(round(mb(lean); digits = 2)) MB for $(length(full)) scenarios.")
    return true
end

#=========

Batched subproblem test (src/model/benders/worker_functions.jl): run_subproblems_batch solves
several capacity points with one call per worker over its own scenarios. Its objectives and
duals must match run_all_subproblems point by point (one gas and weather scenario: 5 scenarios).

==========#

function test_subproblems_batch(test_index = "sp_batch")
    settings = load_settings(joinpath("inputs", "Inputs_2z_7tech"))
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 1
    inputs = load_input_data(joinpath("inputs", "Inputs_2z_7tech"), settings)
    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)
    R, L = length(inputs["Resources"]), inputs["Number of lines"]
    ub = inputs["Capacity upper bounds"]
    rng = Xoshiro(3)
    caps = [0.2 .* ub .* rand(rng, R) for _ in 1:3]
    lines = [100 .* rand(rng, L) for _ in 1:3]
    batch = run_subproblems_batch(SPs, inputs, settings, caps, lines; minimal_payload = false)
    for i in 1:3
        single = run_all_subproblems(SPs, inputs, settings, caps[i], lines[i]; minimal_payload = false)
        for I in CartesianIndices(single)
            a, b = batch[i][I], single[I]
            @assert isapprox(a["SP objective"], b["SP objective"]; rtol = 1e-6) "point $i scenario $(Tuple(I)): objective $(a["SP objective"]) vs $(b["SP objective"])"
            @assert isapprox(a["capacity dual"], b["capacity dual"]; rtol = 1e-5, atol = 1e-3) "point $i scenario $(Tuple(I)): capacity duals differ"
            @assert haskey(a, "Outcomes by zone") "full payload expected"
        end
    end
    @info("[$(test_index)] PASSED: run_subproblems_batch matches run_all_subproblems on 3 points × $(length(SPs)) scenarios.")
    return true
end

#=========

Design CSV evaluation test:
  - read_design_csv maps the planner CSVs' <Tech>_Z<z>/Transmission columns (GW) onto
    capacity_variable_names (MW) and rejects a CSV with a missing or
    unknown capacity column.
  - evaluate_design_csv (batched, with a partial last batch) writes one Summary row per design
    with the Design_ metadata, and its EV/CVaR match a direct run_all_subproblems solve.
One gas and one weather scenario (5 demand scenarios). Investment_B in these CSVs reflects the
costs they were designed under, so it is not compared with current costs.

==========#

function test_design_csv_evaluation(test_index = "design_csv")
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(inputs_folder)
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 1
    inputs = load_input_data(inputs_folder, settings)
    R = length(inputs["Resources"])
    # The run13 designs predate zone 2's battery, so they get a Battery_Z2 column of 0 (in a temporary copy,
    # same file names). Their Investment_B values reflect the old costs; only parsing and evaluation are checked.
    copies = mktempdir()
    planner_file, ra_file = map(("run13_planner_designs.csv", "run13_RA_planner_designs.csv")) do name
        df = CSV.read(joinpath("experiments", "designs", name), DataFrame)
        "Battery_Z2" in names(df) || insertcols!(df, findfirst(==("Battery_Z1"), names(df)) + 1, "Battery_Z2" => 0.0)
        CSV.write(joinpath(copies, name), df)
    end

    # Parsing
    for (file, n) in ((planner_file, 500), (ra_file, 100))
        df = CSV.read(file, DataFrame)
        labels, X, meta = read_design_csv(df, inputs)
        @assert length(X) == n && all(length(x) == R + inputs["Number of lines"] for x in X) "$file: $(length(X)) designs"
        @assert labels == string.(df.point_id)
        @assert all("Design_" * c in names(meta) for c in ("Investment_B", "EV_Op_ceil_B", "CVaR_Op_ceil_B"))
    end
    labels, X, _ = read_design_csv(planner_file, inputs)
    names_x = capacity_variable_names(inputs)
    @assert labels[1] == "P0001"
    @assert X[1][findfirst(==("Gas-z1"), names_x)] ≈ 2840.5
    @assert X[1][findfirst(==("Line 1"), names_x)] ≈ 2041.6
    df = CSV.read(ra_file, DataFrame)
    for bad in (select(df, Not("Coal_Z2")), rename(df, "Wind_Z1" => "Wind_Z9"))
        threw = try read_design_csv(bad, inputs); false catch; true end
        @assert threw "a design CSV with a missing/unknown capacity column should error"
    end

    # Batched evaluation of 3 designs, batch size 2
    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)
    folder = joinpath("outputs", "Test_"*string(test_index), "Design_Evaluation", "Summary")
    done = evaluate_design_csv(SPs, inputs, settings, ra_file, folder; batch_size = 2, rows = 1:3)
    summary = CSV.read(joinpath(folder, "Summary_run13_RA_planner_designs.csv"), DataFrame)
    @assert done == ["RA0001", "RA0002", "RA0003"] && nrow(summary) == 3 && string.(summary.Index) == done
    @assert all(c in names(summary) for c in ("Design_Investment_B", "Design_ELCC_GasCC", "Design_Solve_OK"))
    _, X_ra, _ = read_design_csv(ra_file, inputs)
    for i in 1:3
        sp = run_all_subproblems(SPs, inputs, settings, X_ra[i][1:R], X_ra[i][R+1:end]; minimal_payload = false)
        ev, cvar = evaluate_subproblems(sp, inputs["Demand scenario probabilities"], inputs["Gas price scenario probabilities"],
                                        inputs["Weather scenario probabilities"], settings["Value-at-Risk percent"])
        @assert isapprox(summary[i, "EV_OpCost"], ev; rtol = 1e-6) "$(done[i]): EV $(summary[i, "EV_OpCost"]) vs direct $ev"
        @assert isapprox(summary[i, "CVaR_OpCost"], cvar; rtol = 1e-6) "$(done[i]): CVaR $(summary[i, "CVaR_OpCost"]) vs direct $cvar"
    end
    @info("[$(test_index)] PASSED: design CSVs parse (600 designs) and 3 batched evaluations match direct solves.")
    return true
end

#=========

Zonal cost test (src/model/benders/worker_functions.jl): "Cost by zone" must be weighted like the
objective, so the zones sum to "SP objective". Capacity is set low enough that generation,
non-served energy and CRM slack costs are all non-zero, and repeated with the CRM off.

==========#

function test_cost_by_zone(test_index = "cost_by_zone")
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    for crm_flag in (true, false)
        settings = load_settings(inputs_folder)
        settings["CRM flag"] = crm_flag
        settings["Run settings"]["Write case files"] = true   # so the hourly series come back
        inputs = load_input_data(inputs_folder, settings)
        SP = build_subproblem(inputs, settings, [5, 1, 1])
        set_subproblem_capacity!(SP, fill(1500.0, length(inputs["Resources"])), fill(500.0, inputs["Number of lines"]))
        output = run_subproblem(SP, inputs, settings; minimal_payload = false)

        @assert output["coeff"] == 1 "subproblem did not solve to optimality"
        @assert sum(output["Load shedding"]) > 0 "test point should shed load"
        hourly_nse = sum(inputs["Period weights"][:, 1] .* output["Load shedding"])
        @assert isapprox(output["Non-served energy"], hourly_nse; rtol = 1e-9) "annual NSE is $(output["Non-served energy"]), hourly series sum to $hourly_nse"
        @assert sum(value.(SP[:g])) > 0 "test point should generate"
        crm_flag && @assert sum(output["CRM slack"]) > 0 "test point should use CRM slack"
        total = sum(output["Cost by zone"])
        @assert isapprox(total, output["SP objective"]; rtol = 1e-6) "CRM $crm_flag: zones sum to $total, objective is $(output["SP objective"])"
    end
    @info("[$(test_index)] PASSED: Cost by zone sums to the SP objective with the CRM on and off.")
    return true
end

#=========

Temporal decomposition test (src/model/benders/worker_functions.jl): "Subproblems per scenario"
splits each scenario evenly into blocks of whole representative periods. Periods don't interact, so
the merged per-scenario results must match one subproblem per scenario:
  - objectives match, cost by zone sums to the objective, and time series keep their full-T
    shapes. The zonal split and emissions aren't unique (equally cheap flows), so their
    differences are only reported
    (30 subproblems of 1 day, and 5 of 6 days)
  - the summed duals give valid cuts. The LP can be degenerate, so duals are checked as
    subgradients (theta(x') >= theta(x) + beta'(x' - x)) rather than for equality
  - a parallel build gives the same results as the serial one, through run_all_subproblems
    and run_subproblems_batch
  - a count that doesn't divide the periods, and a block that cuts through a period, are rejected

==========#

function test_temporal_blocks(test_index = "temporal_blocks")
    folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 2
    settings["Scenarios"]["Demand"]["Count"] = 3
    settings["Run settings"]["Write case files"] = true   # so the hourly series come back
    inputs = load_input_data(folder, settings)
    R, L = length(inputs["Resources"]), inputs["Number of lines"]
    ub = inputs["Capacity upper bounds"]
    rng = Xoshiro(7)
    caps = [0.2 .* ub .* rand(rng, R) for _ in 1:3]
    lines = [100 .* rand(rng, L) for _ in 1:3]

    with_blocks(n_blocks, parallel) = merge(settings, Dict("Subproblems per scenario" => n_blocks, "Parallel flag" => parallel))
    solve_points(SPs, s) = [run_all_subproblems(SPs, inputs, s, caps[i], lines[i]; minimal_payload = false) for i in 1:3]
    rel(a, b) = abs(a - b) / max(1.0, abs(b))

    # Every cut from point i, evaluated at point j, must stay below the solved objective at j
    function check_cuts(results, label)
        worst = 0.0
        for i in 1:3, j in 1:3, I in CartesianIndices(results[i])
            i == j && continue
            o = results[i][I]
            predicted = o["SP objective"] + o["capacity dual"]' * (caps[j] - caps[i]) + o["line dual"]' * (lines[j] - lines[i])
            worst = max(worst, (predicted - results[j][I]["SP objective"]) / max(1.0, abs(results[j][I]["SP objective"])))
        end
        @assert worst <= 1e-4 "$label: a cut overestimates the objective at another point by $(worst) (relative)"
        return worst
    end

    serial = with_blocks(1, false)
    reference = solve_points(build_all_subproblems(inputs, serial), serial)
    n_periods = inputs["Number of representative periods"]

    for n_blocks in (n_periods, 5)
        s = with_blocks(n_blocks, false)
        blocks = subproblem_blocks(inputs, s)
        @assert length(blocks) == n_blocks "expected $(n_blocks) blocks, got $(length(blocks))"
        @assert allequal(length.(blocks)) "blocks should all be the same length"
        @assert reduce(vcat, collect.(blocks)) == collect(1:inputs["Number of periods"]) "blocks don't cover every hour once, in order"
        SPs = build_all_subproblems(inputs, s)
        @assert size(SPs, 4) == length(blocks)
        results = solve_points(SPs, s)
        max_dual_gap, max_split_gap, max_emissions_gap = 0.0, 0.0, 0.0
        for i in 1:3, I in CartesianIndices(reference[i])
            a, b = results[i][I], reference[i][I]
            where_ = "$n_blocks subproblems per scenario, point $i, scenario $(Tuple(I))"
            @assert a["coeff"] == 1 "$where_: a block did not solve to optimality"
            @assert rel(a["SP objective"], b["SP objective"]) <= 1e-6 "$where_: objective $(a["SP objective"]) vs $(b["SP objective"])"
            # Zonal splits and emissions aren't unique (e.g. equally cheap flows), so only the total is exact
            @assert rel(sum(a["Cost by zone"]), a["SP objective"]) <= 1e-6 "$where_: cost by zone doesn't sum to the objective"
            hourly_nse = sum(inputs["Period weights"][:, I[3]] .* a["Load shedding"])
            @assert rel(a["Non-served energy"], hourly_nse) <= 1e-9 "$where_: annual NSE is $(a["Non-served energy"]), hourly series sum to $hourly_nse"
            max_split_gap = max(max_split_gap, maximum(abs.(a["Cost by zone"] - b["Cost by zone"])) / max(1.0, b["SP objective"]))
            max_emissions_gap = max(max_emissions_gap, rel(a["Emissions"], b["Emissions"]))
            for key in ("Generation", "Power price", "Load shedding", "Net Flow", "CRM dual", "CRM slack", "Storage charging", "Storage discharging")
                haskey(b, key) && @assert size(a[key]) == size(b[key]) "$where_: $key has shape $(size(a[key])), expected $(size(b[key]))"
            end
            max_dual_gap = max(max_dual_gap, maximum(abs.(a["capacity dual"] - b["capacity dual"])) / max(1.0, maximum(abs.(b["capacity dual"]))))
        end
        worst = check_cuts(results, "$n_blocks subproblems per scenario")
        @info("[$(test_index)] $n_blocks subproblems per scenario ($(length(blocks[1])) hours each): objectives match; worst cut overestimate $(worst). Differences from one block per scenario, which degeneracy allows: capacity duals $(max_dual_gap), zonal cost split $(max_split_gap), emissions $(max_emissions_gap) (relative)")
    end
    check_cuts(reference, "one block per scenario")

    # Parallel build: same blocks spread over the workers
    parallel = with_blocks(5, true)
    configure_parallel_workers!(parallel)
    serial_5 = solve_points(build_all_subproblems(inputs, with_blocks(5, false)), with_blocks(5, false))
    SPs_par = build_all_subproblems(inputs, parallel)
    on_workers = solve_points(SPs_par, parallel)
    batch = run_subproblems_batch(SPs_par, inputs, parallel, caps, lines; minimal_payload = false)
    for i in 1:3, I in CartesianIndices(serial_5[i]), (label, res) in (("run_all_subproblems", on_workers), ("run_subproblems_batch", batch))
        @assert rel(res[i][I]["SP objective"], serial_5[i][I]["SP objective"]) <= 1e-6 "parallel $label, point $i, scenario $(Tuple(I)): objective differs from serial"
        @assert keys(res[i][I]) == keys(serial_5[i][I]) "parallel $label: output keys differ from serial"
        haskey(serial_5[i][I], "Generation") && @assert size(res[i][I]["Generation"]) == size(serial_5[i][I]["Generation"]) "parallel $label: Generation shape differs"
    end
    check_cuts(on_workers, "parallel run_all_subproblems")
    check_cuts(batch, "parallel run_subproblems_batch")

    # Counts that don't split the periods evenly, or aren't positive integers, are rejected with the valid values
    for bad in (7, 0, n_periods + 1, 2.5, nothing, "12")
        message = try
            subproblem_blocks(inputs, with_blocks(bad, false))
            ""
        catch e
            sprint(showerror, e)
        end
        @assert occursin("Valid values: 1, 2, 3, 5, 6, 10, 15, 30", message) "Subproblems per scenario = $(repr(bad)) should be rejected with the valid values, got: $(message)"
    end
    @assert length(subproblem_blocks(inputs, delete!(copy(settings), "Subproblems per scenario"))) == 1 "a missing setting should mean one subproblem per scenario"

    # A block must start and end on period boundaries
    period_length = inputs["Set of last periods"][1]
    rejected = try
        build_subproblem(inputs, serial, [1, 1, 1]; hours = 2:(period_length + 1))
        false
    catch e
        occursin("period boundaries", sprint(showerror, e))
    end
    @assert rejected "a block cutting through a period should be rejected"

    @info("[$(test_index)] PASSED: temporal blocks reproduce one subproblem per scenario (30 and 5 subproblems per scenario, serial and parallel).")
    return true
end

#=========

Worker-only subproblem test (src/model/benders/worker_functions.jl): a parallel build keeps its
models on the workers only, so the main process holds no copies. Checks that
  - the parallel set has no main-process models, and a serial build of the same inputs does
  - both give the same objectives and cuts (run_all_subproblems and run_subproblems_batch)
  - a parallel set replaced by a later parallel build errors instead of solving the new models
  - set_capacity_parameters! refuses a worker set (its capacities are set on the workers)

==========#

function test_worker_only_subproblems(test_index = "worker_only_sps")
    folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 2
    settings["Subproblems per scenario"] = 5
    inputs = load_input_data(folder, settings)
    configure_parallel_workers!(settings)
    R, L = length(inputs["Resources"]), inputs["Number of lines"]
    rng = Xoshiro(11)
    caps = [0.2 .* inputs["Capacity upper bounds"] .* rand(rng, R) for _ in 1:2]
    lines = [100 .* rand(rng, L) for _ in 1:2]

    serial_settings = merge(settings, Dict("Parallel flag" => false))
    serial = build_all_subproblems(inputs, serial_settings)
    parallel = build_all_subproblems(inputs, settings)
    @assert !on_workers(serial) && serial.models isa Array "a serial build should keep its models on the main process"
    @assert on_workers(parallel) && parallel.models === nothing "a parallel build should keep no models on the main process"
    @assert size(parallel) == size(serial) "shapes differ: $(size(parallel)) vs $(size(serial))"

    expected = [run_all_subproblems(serial, inputs, serial_settings, caps[i], lines[i]; minimal_payload = true) for i in 1:2]
    batch = run_subproblems_batch(parallel, inputs, settings, caps, lines; minimal_payload = true)
    for i in 1:2
        single = run_all_subproblems(parallel, inputs, settings, caps[i], lines[i]; minimal_payload = true)
        for I in CartesianIndices(expected[i]), (label, res) in (("run_all_subproblems", single), ("run_subproblems_batch", batch[i]))
            a, b = res[I], expected[i][I]
            @assert isapprox(a["SP objective"], b["SP objective"]; rtol = 1e-6) "$label, point $i, scenario $(Tuple(I)): objective $(a["SP objective"]) vs $(b["SP objective"])"
            @assert isapprox(a["capacity dual"], b["capacity dual"]; rtol = 1e-5, atol = 1e-3) "$label, point $i, scenario $(Tuple(I)): capacity duals differ"
        end
    end

    errors_with(f, text) = try
        f()
        false
    catch e
        occursin(text, sprint(showerror, e))
    end
    @assert errors_with(() -> set_capacity_parameters!(parallel, caps[1], lines[1]), "live on the workers") "set_capacity_parameters! should refuse a worker set"

    # A later parallel build replaces the workers' models, so the first set must refuse to solve
    replacement = build_all_subproblems(inputs, settings)
    @assert errors_with(() -> run_all_subproblems(parallel, inputs, settings, caps[1], lines[1]), "has replaced them") "a replaced set should error in run_all_subproblems"
    @assert errors_with(() -> run_subproblems_batch(parallel, inputs, settings, caps, lines), "has replaced them") "a replaced set should error in run_subproblems_batch"
    run_all_subproblems(replacement, inputs, settings, caps[1], lines[1])

    @info("[$(test_index)] PASSED: parallel subproblems live only on the workers, match a serial build, and a replaced set errors.")
    return true
end

#=========

Per-subproblem cut test (master_planning.jl, docs/benders_block_cuts.pdf): one optimality cut per
(scenario, time block) and CVaR tied to the block cost estimates by u >= Σ_b alpha − ζ. With
real laptop subproblems (5 per scenario, risk on, Ω = 0.5) solved at 3 capacity points:
  1. cut validity: every block cut stays below that block's solved cost at the other points
  2. reduced objective (Prop. 1): with x fixed at a 4th point, the master's objective equals
     Inv + Ω·E[L̂] + (1−Ω)·CVaR(L̂), L̂_ω = Σ_b max(0, max_j ℓ_{ω,b}^j), computed by hand
  3. tighter and valid (Prop. 2): that value is >= the one-cut-per-scenario master's (built from
     the summed results, with its own L̃ checked the same way) and <= the true objective at x
  4. one block per scenario (Cor. 1): with x free, the linked master and today's formulation
     (CVaR cut rows u >= ℓ − ζ and u >= −ζ) reach the same optimal value

==========#

function test_block_cuts(test_index = "block_cuts")
    folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 2
    settings["Scenarios"]["Demand"]["Count"] = 3
    settings["Risk aversion flag"] = true
    settings["Parallel flag"] = false
    settings["Subproblems per scenario"] = 5
    Ω, Ψ, scale = 0.5, settings["Value-at-Risk percent"], settings["Scaling factor cost"]
    inputs = load_input_data(folder, settings)
    P, P_f, P_k = inputs["Demand scenario probabilities"], inputs["Gas price scenario probabilities"], inputs["Weather scenario probabilities"]
    R, L = length(inputs["Resources"]), inputs["Number of lines"]
    lb, ub = inputs["Capacity lower bounds"], inputs["Capacity upper bounds"]
    SPs = build_all_subproblems(inputs, settings)
    S, F, K = scenario_dims(SPs)
    B = size(SPs, 4)
    rng = Xoshiro(13)
    point() = (clamp.(0.3 .* ub .* rand(rng, R), lb, ub), 300 .* rand(rng, L))
    points = [point() for _ in 1:4]
    outs = [run_all_subproblems(SPs, inputs, settings, cap, line; minimal_payload = true) for (cap, line) in points]
    terms = [block_cut_terms(o) for o in outs]
    rel(a, b) = abs(a - b) / max(1.0, abs(b))

    # Block tangent j at (cap, line), S × F × K × B
    tangent(t, (cj, lj), (cap, line)) = t.objective .+ dropdims(sum(t.capacity_dual .* (cap .- cj); dims = 1); dims = 1) .+
                                        dropdims(sum(t.line_dual .* (line .- lj); dims = 1); dims = 1)

    # 1. Validity of every block cut at the other points
    worst = 0.0
    for j in 1:3, i in 1:4
        i == j && continue
        excess = tangent(terms[j], points[j], points[i]) .- terms[i].objective
        worst = max(worst, maximum(excess ./ max.(1.0, abs.(terms[i].objective))))
    end
    @assert worst <= 1e-6 "a block cut overestimates its block's cost at another point by $(worst) (relative)"

    # Masters from the first 3 points: per block, and one cut per scenario from the summed results
    function master(n_blocks)
        s = merge(settings, Dict("Subproblems per scenario" => n_blocks))
        return build_planning_model(inputs, s; risk_aversion_weight = Ω), s
    end
    MP_blk, s_blk = master(B)
    MP_agg, s_agg = master(1)
    summed(t) = (objective = sum(t.objective; dims = 4), capacity_dual = sum(t.capacity_dual; dims = 5),
                 line_dual = sum(t.line_dual; dims = 5), coeff = minimum(t.coeff; dims = 4))
    for j in 1:3
        cap, line = points[j]
        t, ta = terms[j], summed(terms[j])
        add_optimality_cuts!(MP_blk, t.objective, t.capacity_dual, t.line_dual, cap, line, t.coeff, inputs, s_blk, j, "blk")
        add_optimality_cuts!(MP_agg, ta.objective, ta.capacity_dual, ta.line_dual, cap, line, ta.coeff, inputs, s_agg, j, "agg")
    end

    # 2 and 3. Fix x at the 4th point and compare with the hand-computed reduced objectives
    cap4, line4 = points[4]
    inv4 = investment_cost(vcat(cap4, line4), inputs)[1]
    reduced(Lest) = inv4 + Ω * sum(P[s]*P_f[f]*P_k[k]*Lest[s,f,k] for s in 1:S, f in 1:F, k in 1:K) + (1 - Ω) * compute_cvar(Lest, P, P_f, P_k, Ψ)
    ℓ = [tangent(terms[j], points[j], points[4]) for j in 1:3]
    L̂ = dropdims(sum(max.(0.0, reduce((a, b) -> max.(a, b), ℓ)); dims = 4); dims = 4)
    L̃ = max.(0.0, reduce((a, b) -> max.(a, b), [dropdims(sum(l; dims = 4); dims = 4) for l in ℓ]))
    θ4 = reshape([outs[4][s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K], (S, F, K))
    true4 = reduced(θ4)
    function fixed_value(MP)
        fix.(MP[:x], cap4; force = true); fix.(MP[:x_line], line4; force = true)
        return run_planning_model(MP, settings, Ω)["Planning objective"]
    end
    V_blk, V_agg = fixed_value(MP_blk), fixed_value(MP_agg)
    @assert rel(V_blk, reduced(L̂)) <= 1e-5 "block master at fixed x: $(V_blk), hand-computed Inv + Ω·E[L̂] + (1−Ω)·CVaR(L̂) = $(reduced(L̂))"
    @assert rel(V_agg, reduced(L̃)) <= 1e-5 "summed master at fixed x: $(V_agg), hand-computed with L̃ = $(reduced(L̃))"
    @assert all(L̂ .>= L̃ .- 1e-6 .* abs.(L̃)) "L̂ should be >= L̃ in every scenario"
    @assert V_agg <= V_blk * (1 + 1e-6) && V_blk <= true4 * (1 + 1e-6) "expected V_agg <= V_blk <= true objective, got $(V_agg), $(V_blk), $(true4)"
    @info("[$(test_index)] at a fixed 4th point: summed-cut master $(round(V_agg; sigdigits = 7)) <= block-cut master $(round(V_blk; sigdigits = 7)) <= true $(round(true4; sigdigits = 7)); gap closed by block cuts $(round(100 * (V_blk - V_agg) / (true4 - V_agg); digits = 1))%")

    # 4. One block per scenario, x free: linked master vs today's formulation (CVaR cut rows)
    MP_link, s1 = master(1)
    MP_old, _ = master(1)
    delete.(MP_old, vec(MP_old[:cvar_tail])); unregister(MP_old, :cvar_tail)
    @constraint(MP_old, [s in 1:S, f in 1:F, k in 1:K], MP_old[:u][s,f,k] >= -MP_old[:ζ])
    for j in 1:3
        cap, line = points[j]
        ta = summed(terms[j])
        add_optimality_cuts!(MP_link, ta.objective, ta.capacity_dual, ta.line_dual, cap, line, ta.coeff, inputs, s1, j, "link")
        add_optimality_cuts!(MP_old, ta.objective, ta.capacity_dual, ta.line_dual, cap, line, ta.coeff, inputs, s1, j, "old")
        lt = ta.objective ./ scale
        @constraint(MP_old, [s in 1:S, f in 1:F, k in 1:K], MP_old[:u][s,f,k] >= lt[s,f,k,1] +
            sum(ta.capacity_dual[r,s,f,k,1] / scale * (MP_old[:x][r] - cap[r]) for r in 1:R) +
            sum(ta.line_dual[l,s,f,k,1] / scale * (MP_old[:x_line][l] - line[l]) for l in 1:L) - MP_old[:ζ])
    end
    V_link, V_old = run_planning_model(MP_link, settings, Ω)["Planning objective"], run_planning_model(MP_old, settings, Ω)["Planning objective"]
    @assert rel(V_link, V_old) <= 1e-5 "one block per scenario: linked master $(V_link) vs CVaR-cut formulation $(V_old)"

    @info("[$(test_index)] PASSED: block cuts valid (worst $(worst)), reduced objectives match by hand, block master between summed and true, and B = 1 matches the CVaR-cut formulation ($(round(V_link; sigdigits = 8)) vs $(round(V_old; sigdigits = 8))).")
    return true
end
