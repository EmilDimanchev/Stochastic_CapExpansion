import HDF5

#============================

Single-scenario optima: the least-cost plan if one scenario ω were certain,

  C*(ω) = min over plans x of Inv(x) + θ_ω(x),

with Inv the investment cost and θ_ω the operating cost in scenario ω, and how many plans of a saved
run fall outside each scenario's near-optimal set {x : Inv(x) + θ_ω(x) <= (1 + ε)·C*(ω)}.

  Solving     single_scenario_inputs   the inputs with one scenario left
              solve_single_scenario    one scenario: builds its models, checks them, runs Benders
              solve_single_scenarios   all of them, one scenario per worker, each result in its own file
  Reference   read_reference           what is known from the saved run: for each scenario a lower bound on
                                       C*(ω) and the cheapest saved plan, used for checks 1-3
  Analysis    analyze_missed_plans     which saved plans each scenario's set leaves out (no solves)

Benders stops at a small gap, so it gives a range for C*(ω): LB(ω), its lower bound, and UB(ω), the
cheaper of its best plan and the cheapest saved plan.

The workers include this file too (load_model_code!), so it only uses functions from src/.

==============================#

#---- One scenario's inputs and settings -----------------------------------------------------

# Every scenario as (label, s, f, k, probability), demand varying fastest: the order of
# scenario_probabilities(inputs) and of scenarios/label in the outcome file
function scenario_table(inputs::Dict)
    S, F, K = inputs["Number of demand scenarios"], inputs["Number of gas price scenarios"], inputs["Number of weather scenarios"]
    levels = vec([(s, f, k) for s in 1:S, f in 1:F, k in 1:K])
    return [(label = "D_$(s)_F_$(f)_W_$(k)", s = s, f = f, k = k, probability = p)
            for ((s, f, k), p) in zip(levels, scenario_probabilities(inputs))]
end

"""
    single_scenario_inputs(inputs, s, f, k)

A copy of `inputs` holding only demand scenario s, gas scenario f and weather scenario k, with
probability 1. Setting the scenario "Count"s to 1 doesn't do this: it gives the mean demand and gas price
and the most central weather year, which are not scenarios of the full set.

`inputs` isn't changed. Entries that don't depend on the scenario are shared with it, not copied.
"""
function single_scenario_inputs(inputs::Dict, s::Int, f::Int, k::Int)
    one = copy(inputs)
    # [k] rather than k keeps the scenario dimension, with length 1
    one["Demand"] = inputs["Demand"][:, :, [k]]                                      # T × Z × K
    one["Generation availability"] = inputs["Generation availability"][:, :, [k]]    # T × G × K
    one["Period weights"] = inputs["Period weights"][:, [k]]                         # T × K
    one["Variable costs"] = inputs["Variable costs"][:, [f]]                         # G × F
    one["Demand adders"] = inputs["Demand adders"][[s], :]                           # S × Z
    for (uncertainty, name, i) in (("Demand", "demand", s), ("Gas price", "gas price", f), ("Weather", "weather", k))
        one["$uncertainty scenario probabilities"] = [1.0]
        one["Number of $name scenarios"] = 1
    end
    selection = inputs["Scenario selection"]
    one["Scenario selection"] = Dict(name => Dict("Values" => selection[name]["Values"][[i]], "Probabilities" => [1.0])
                                     for (name, i) in (("Demand", s), ("Gas", f), ("Weather", k)))
    one["Scenario selection"]["Weather"]["Source files"] = selection["Weather"]["Source files"][[k]]
    return one
end

# The settings of one scenario's solve: the run's own, but on one process with one thread. Every worker
# has its own master here, so "Threads" from settings_della.yaml would start 32 threads on each of them.
single_scenario_settings(settings::Dict) =
    merge_settings_profile(settings, Dict("Parallel flag" => false, MASTER_SETTINGS => Dict("Threads" => 1)))

#---- Solving one scenario ---------------------------------------------------------------------

# Tolerances of the checks against the saved run, all relative
const CHECK_INVESTMENT_TOL = 1e-6   # check 1: investment cost of the saved plan
const CHECK_OPERATING_TOL = 2e-4    # check 1: its operating cost (64 plans solved twice in Dec 2026 differed by up to 6.3e-5)
const CHECK_LOWER_TOL = 1e-4        # check 3: rounding in the saved run's exported cuts

relative_difference(a, b) = abs(a - b) / abs(b)

# θ, the operating cost ($) of plan x (MW, resources then lines) in the one scenario of SPs
function single_scenario_operating_cost(SPs::SubproblemSet, inputs::Dict, settings::Dict, x::Vector{Float64})
    R = length(inputs["Resources"])
    out = only(run_all_subproblems(SPs, inputs, settings, x[1:R], x[R+1:end]; minimal_payload = true))
    out["coeff"] == 1 || error("A subproblem didn't solve at the saved plan.")
    return out["SP objective"]
end

"""
    solve_single_scenario(label, inputs, settings, reference)

Solves min Inv(x) + θ(x) by Benders for the only scenario in `inputs` (single_scenario_inputs), named
`label`. `reference` is what the saved run says about this scenario (an entry of read_reference), or
nothing to skip the checks:

  Check 1, before solving: its cheapest saved plan costs the same here as in the saved run. If not, the
           model differs from the saved run's and comparing costs would mean nothing, so it isn't solved.
  Check 2: LB <= the cheapest saved plan's cost, and the best plan found costs no more than that plan
           plus the convergence tolerance.
  Check 3: the best plan found costs at least the lower bound from the saved run's cuts.

Returns (result, x): a NamedTuple of costs in \$ and check outcomes, and the best plan found in MW, or
nothing for x if check 1 failed.
"""
function solve_single_scenario(label::String, inputs::Dict, settings::Dict, reference)
    start = time()
    MP = build_planning_model(inputs, settings)
    set_objective_bendersMP!(MP, "System_Expected", inputs, settings)   # Inv + expected θ, and with one scenario expected θ is θ
    SPs = build_all_subproblems(inputs, settings)
    on_workers(SPs) && error("The subproblems should be on the process that solves the scenario.")

    check_1, θ_difference = missing, missing
    if reference !== nothing
        inv, _ = investment_cost(reference.x, inputs)
        θ = single_scenario_operating_cost(SPs, inputs, settings, reference.x)
        inv_difference = relative_difference(inv, reference.investment)
        θ_difference = relative_difference(θ, reference.operating)
        @info("Check 1: $(reference.plan) differs from the saved run by $(fmt_pct(inv_difference)) in investment and $(fmt_pct(θ_difference)) in operating cost")
        check_1 = inv_difference <= CHECK_INVESTMENT_TOL && θ_difference <= CHECK_OPERATING_TOL
        check_1 || return (Check_1_same_model = false, Check_1_operating_difference = θ_difference), nothing
        # The check used up one of the "Cold subproblem rounds"; give Benders all of them (prepare_subproblem_start!)
        foreach(SP -> SP.ext[:Solve_count] = 0, SPs.models)
    end

    cut_pool = CutPool(settings)
    out = benders_algorithm(inputs, settings, MP, SPs, label; cut_pool = cut_pool)
    @info(solve_line("Single scenario", label, out; pool_size = length(cut_pool.live) + n_archived(cut_pool)))
    only(out["SPs"])["coeff"] == 1 || error("A subproblem didn't solve at the best plan.")

    best = out["MP"]["Inv_cost"] + out["Expected Value"]
    # LB from the final gap = (UB - LB)/LB. LB_hist leaves out the first master solve, so it has no bound
    # for a solve that converges at once.
    gap = out["Gaps"][end]
    LB = out["UB_hist"][end] * settings["Scaling factor cost"] / (1 + gap)

    UB, check_2, check_3 = best, missing, missing
    if reference !== nothing
        saved = reference.investment + reference.operating
        UB = min(best, saved)
        check_2 = LB <= saved && best <= saved * (1 + settings["Convergence tolerance"])
        check_3 = best >= reference.lower_bound * (1 - CHECK_LOWER_TOL)
    end
    result = (LB_USD = LB, UB_USD = UB, Gap = gap, Best_plan_USD = best, Investment_USD = out["MP"]["Inv_cost"], Operating_USD = out["Expected Value"],
              Iterations = length(out["Time SP hist"]), Wall_s = time() - start, MP_s = sum(out["Time MP hist"]) + sum(out["Time Reg hist"]), SP_s = sum(out["Time SP hist"]),
              Check_1_same_model = check_1, Check_2_upper = check_2, Check_3_lower = check_3, Check_1_operating_difference = θ_difference)
    return result, vcat(out["MP"]["Capacity"], out["MP"]["Line expansion"])
end

#---- Solving many -------------------------------------------------------------------------------

scenario_result_path(folder, label) = joinpath(folder, "$label.csv")

# One row: the scenario, how it went, and with a solved one its result and plan (capacities in columns named as in
# the Summary). Written under a temporary name first, so a killed run never leaves half a file.
function write_scenario_result(path::String, scenario, status::String, message::String, result::NamedTuple, capacities::DataFrame)
    row = DataFrame([merge((Scenario = scenario.label, Probability = scenario.probability, Status = status, Error = message), result)])
    CSV.write(path * ".tmp", hcat(row, capacities))
    mv(path * ".tmp", path; force = true)
    return nothing
end

"""
    run_scenario_job(job)

One scenario from start to finish, on the process that calls it: solves it and writes its result file. An
error is written to the file instead of thrown, so the other scenarios go on. Its models are freed before
returning, since the worker's next scenario builds 12 more.
"""
function run_scenario_job(job::NamedTuple)
    status = "failed"
    with_logger(job.logger) do
        try
            result, x = solve_single_scenario(job.scenario.label, job.inputs, job.settings, job.reference)
            result = merge(result, (Peak_memory_GB = gigabytes(process_memory().peak_rss),))   # of this process so far, earlier scenarios included
            if x === nothing
                @warn("$(job.scenario.label) not solved: check 1 failed")
                write_scenario_result(job.path, job.scenario, status, "Check 1: the saved plan's cost isn't reproduced", result, DataFrame())
            else
                status = "solved"
                write_scenario_result(job.path, job.scenario, status, "", result, DataFrame(permutedims(x), capacity_variable_names(job.inputs)))
            end
        catch e
            e isa InterruptException && rethrow()
            status = "failed"
            @warn("Scenario $(job.scenario.label) failed", exception = (e, catch_backtrace()))
            write_scenario_result(job.path, job.scenario, "failed", sprint(showerror, e), (;), DataFrame())
        end
    end
    # The models are out of scope here, so this frees them and gives the memory back to the system
    _collect_and_trim()
    return nothing
end

is_solved(path::String) = isfile(path) && only(CSV.read(path, DataFrame; select = ["Status"], stringtype = String).Status) == "solved"

"""
    solve_single_scenarios(inputs, settings, folder; reference, scenarios)

Finds the least-cost plan of every scenario of `inputs` (or of the labels in `scenarios`), and writes
folder/<label>.csv for each as it finishes. Scenarios already solved in `folder` are skipped, and failed ones
are tried again, so calling this again continues an interrupted run.

With "Parallel flag" on, each worker solves whole scenarios on its own (master and subproblems), and is
sent only the inputs of the scenario it's solving. The workers need this file: see single_scenario_optima.
`reference` (read_reference) turns on checks 1-3.
"""
function solve_single_scenarios(inputs::Dict, settings::Dict, folder::String; reference = nothing, scenarios = nothing)
    mkpath(folder)
    table = scenario_table(inputs)
    if scenarios !== nothing
        unknown = setdiff(scenarios, [scenario.label for scenario in table])
        isempty(unknown) || error("No scenario(s) named $(unknown).")
        table = filter(scenario -> scenario.label in scenarios, table)
    end
    todo = filter(scenario -> !is_solved(scenario_result_path(folder, scenario.label)), table)
    @info("=== Single-scenario optima: $(length(todo)) to solve, $(length(table) - length(todo)) already done")

    parallel = settings["Parallel flag"]
    worker_settings = single_scenario_settings(settings)
    make_job(scenario) = (scenario = scenario,
        inputs = single_scenario_inputs(inputs, scenario.s, scenario.f, scenario.k),
        settings = worker_settings,
        reference = reference === nothing ? nothing : reference[scenario.label],
        path = abspath(scenario_result_path(folder, scenario.label)),
        # A worker's messages go to this process's log, tagged with the scenario, as the parallel masters' do.
        # Without the PHASE| lines (last argument): several per iteration from every worker would bury the rest.
        logger = parallel ? ForwardingLogger(scenario.label, Logging.min_enabled_level(current_logger()), false) : current_logger())

    if parallel
        # What pmap does (one scenario per call, to the next free worker), but with the errors caught on this process.
        # pmap's on_error runs on the worker, so if a worker died (e.g. out of memory) it would drop every scenario left.
        # run_scenario_job catches its own errors, so only a lost worker gets here.
        pool = default_worker_pool()
        asyncmap(todo; ntasks = () -> nworkers(pool)) do scenario
            try
                remotecall_fetch(run_scenario_job, pool, make_job(scenario))
            catch e
                @warn("The worker solving $(scenario.label) stopped", exception = e)
                write_scenario_result(scenario_result_path(folder, scenario.label), scenario, "failed", sprint(showerror, e), (;), DataFrame())
            end
        end
    else
        foreach(scenario -> run_scenario_job(make_job(scenario)), todo)
    end
    return read_scenario_results(inputs, folder)
end

# Every result file in `folder`, one row per scenario in the order of scenario_table
function read_scenario_results(inputs::Dict, folder::String)
    paths = filter(isfile, [scenario_result_path(folder, scenario.label) for scenario in scenario_table(inputs)])
    isempty(paths) && error("No scenario results in $folder.")
    return reduce((a, b) -> vcat(a, b; cols = :union), [CSV.read(path, DataFrame; stringtype = String) for path in paths])   # a failed scenario has fewer columns
end

"""
    write_single_scenario_summary(results, inputs, summary_folder)

Writes, from solve_single_scenarios' results:
- Single_scenario_optima.csv: one row per scenario, without the capacities.
- Summary_SingleScenario.csv: the solved scenarios' best plans in the format read_summary_plans takes, so
  reevaluate_plans_della can run them on every scenario. EV_OpCost and CVaR_OpCost are both the plan's
  operating cost in its own scenario, not an expected value or CVaR over all of them.
"""
function write_single_scenario_summary(results::DataFrame, inputs::Dict, summary_folder::String)
    mkpath(summary_folder)
    capacities = intersect(capacity_variable_names(inputs), names(results))     # none if every scenario failed
    CSV.write(joinpath(summary_folder, "Single_scenario_optima.csv"), select(results, Not(capacities)))
    isempty(capacities) && return nothing
    solved = filter(row -> row.Status == "solved", results)
    CSV.write(joinpath(summary_folder, "Summary_SingleScenario.csv"),
              select(solved, "Scenario" => "Index", capacities, "Operating_USD" => "EV_OpCost", "Operating_USD" => "CVaR_OpCost"))
    return nothing
end

#---- What the saved run says about each scenario --------------------------------------------------

"""
    read_saved_plans(path)

The plans of a finished run, from its outcome file (Write_outcomes.jl): their names `id`, capacities `x`
(capacities × plans, MW), `investment` (one per plan) and `operating` cost (scenarios × plans), both in \$, and
the scenarios' `labels` and `probability`.
"""
function read_saved_plans(path::String)
    return HDF5.h5open(path, "r") do file
        x = read(file["plans/x"])                                    # capacities × plans
        op_cost = Float64.(read(file["by_zone/op_cost"]))            # zones × scenarios × plans
        (id = read(file["plans/id"]), x = x, names = read(file["vars/name"]),
         investment = vec(sum(x .* read(file["vars/investment_cost_per_mw"]); dims = 1)),
         operating = dropdims(sum(op_cost; dims = 1); dims = 1),
         labels = read(file["scenarios/label"]), probability = read(file["scenarios/probability"]))
    end
end

# Cost of every saved plan in every scenario (scenarios × plans, $)
plan_costs(saved) = saved.operating .+ saved.investment'

# Writes each scenario's cheapest saved plan to a small file, so check 1 doesn't need the 110 MB outcome file on Della
function write_reference_plans(saved, path::String)
    cheapest = vec(getindex.(argmin(plan_costs(saved); dims = 2), 2))    # plan number, per scenario
    table = DataFrame(Scenario = saved.labels, Plan = saved.id[cheapest], Investment_USD = saved.investment[cheapest],
                      Operating_USD = [saved.operating[ω, i] for (ω, i) in enumerate(cheapest)])
    CSV.write(path, hcat(table, DataFrame(permutedims(saved.x[:, cheapest]), saved.names)))
    return nothing
end

"""
    read_reference(folder, inputs)

Scenario label => (plan, x, investment, operating, lower_bound): its cheapest saved plan (reference_plans.csv, from
write_reference_plans) and the lower bound on C*(ω) from the saved run's cuts (reference_bounds.csv).
"""
function read_reference(folder::String, inputs::Dict)
    plans = CSV.read(joinpath(folder, "reference_plans.csv"), DataFrame; stringtype = String)
    bounds = CSV.read(joinpath(folder, "reference_bounds.csv"), DataFrame; stringtype = String)
    plans.Scenario == bounds.Scenario == [scenario.label for scenario in scenario_table(inputs)] ||
        error("The scenarios in $folder aren't those of the inputs, in the same order.")
    plans.Plan == bounds.CheapestSaved_plan || error("reference_plans.csv and reference_bounds.csv name different plans.")
    columns = capacity_variable_names(inputs)
    return Dict(row.Scenario => (plan = row.Plan, x = Float64[row[c] for c in columns], investment = row.Investment_USD,
                                 operating = row.Operating_USD, lower_bound = bound)
                for (row, bound) in zip(eachrow(plans), bounds.LowerBound_from_cuts_USD))
end

#---- Which saved plans each scenario's near-optimal set leaves out ----------------------------------

"""
    plan_status(cost, LB, UB, ε)

Whether a plan costing `cost` in a scenario is in that scenario's near-optimal set, cost <= (1 + ε)·C*, when
all that is known of C* is LB <= C* <= UB: "outside" if it's too expensive even for C* = UB, "inside" if it's cheap
enough even for C* = LB, else "undecided".
"""
plan_status(cost, LB, UB, ε) = cost > (1 + ε)*UB ? "outside" : cost <= (1 + ε)*LB ? "inside" : "undecided"

const SLACKS = (0.05, 0.10, 0.15, 0.20)

# Which stage of the saved run a plan came from, by its name
plan_group(id) = startswith(id, "Risk_Weight_") ? "Anchors" : startswith(id, "Random_") ? "MGA" : startswith(id, "GridFill_") ? "GridFill" : "Other"

"""
    analyze_missed_plans(saved, LB, UB, folder; slacks)

Compares every saved plan's cost in every scenario with that scenario's range [LB, UB] for C* (one entry per
scenario of `saved`; NaN leaves a scenario out). Writes to `folder` and returns:

- `by_scenario` (Missed_by_scenario.csv): share of plans in each status, per scenario, slack and group of plans.
- `by_plan` (Missed_by_plan.csv): per plan and slack, the number of scenarios in each status, and the total
  probability of those it's outside of.
- `thresholds` (Slack_thresholds.csv): per scenario, the smallest slack at which its set holds any saved plan,
  the CVaR-optimal anchor and all saved plans. Two values each: the true one is between them (C* = UB and C* = LB).
- `premiums` (Premiums.csv): cost over UB, minus 1, plans × scenarios.

The shares count saved plans. They aren't shares of the near-optimal set's volume, and depend on how the
plans were sampled. MGA on one scenario can't return a plan that is outside its set at that slack; one that is
inside it could be found, but wouldn't necessarily be.
"""
function analyze_missed_plans(saved, LB::AbstractVector{<:Real}, UB::AbstractVector{<:Real}, folder::String; slacks = SLACKS)
    mkpath(folder)
    kept = findall(ω -> isfinite(LB[ω]) && isfinite(UB[ω]), eachindex(LB))
    cost = plan_costs(saved)
    groups = plan_group.(saved.id)
    members = vcat("All" => collect(eachindex(groups)), [g => findall(==(g), groups) for g in unique(groups)])

    by_scenario = DataFrame(Scenario = String[], Probability = Float64[], Slack = Float64[], Group = String[], Plans = Int[],
                            Share_outside = Float64[], Share_inside = Float64[], Share_undecided = Float64[])
    by_plan = DataFrame(Plan = String[], Group = String[], Slack = Float64[], Scenarios_inside = Int[], Scenarios_outside = Int[],
                        Scenarios_undecided = Int[], Probability_outside = Float64[])
    for ε in slacks
        status = [plan_status(cost[ω, i], LB[ω], UB[ω], ε) for ω in kept, i in eachindex(saved.id)]    # kept scenarios × plans
        for (row, ω) in enumerate(kept), (group, plans) in members
            share(s) = count(==(s), view(status, row, plans)) / length(plans)
            push!(by_scenario, (saved.labels[ω], saved.probability[ω], ε, group, length(plans), share("outside"), share("inside"), share("undecided")))
        end
        for i in eachindex(saved.id)
            n(s) = count(==(s), view(status, :, i))
            push!(by_plan, (saved.id[i], groups[i], ε, n("inside"), n("outside"), n("undecided"),
                            sum(saved.probability[kept[status[:, i] .== "outside"]])))
        end
    end

    thresholds = DataFrame(Scenario = saved.labels[kept], Probability = saved.probability[kept])
    cvar_anchor = findfirst(==("Risk_Weight_0.0"), saved.id)
    for (name, plan_cost) in ("any_plan" => vec(minimum(cost; dims = 2)), "CVaR_anchor" => cvar_anchor === nothing ? nothing : cost[:, cvar_anchor],
                              "all_plans" => vec(maximum(cost; dims = 2)))
        plan_cost === nothing && continue
        thresholds[!, "Slack_$(name)_low"] = max.(plan_cost[kept] ./ UB[kept] .- 1, 0.0)
        thresholds[!, "Slack_$(name)_high"] = max.(plan_cost[kept] ./ LB[kept] .- 1, 0.0)
    end
    premiums = hcat(DataFrame(Plan = saved.id), DataFrame(permutedims(cost[kept, :] ./ UB[kept] .- 1), saved.labels[kept]))

    CSV.write(joinpath(folder, "Missed_by_scenario.csv"), by_scenario)
    CSV.write(joinpath(folder, "Missed_by_plan.csv"), by_plan)
    CSV.write(joinpath(folder, "Slack_thresholds.csv"), thresholds)
    CSV.write(joinpath(folder, "Premiums.csv"), premiums)
    return (by_scenario = by_scenario, by_plan = by_plan, thresholds = thresholds, premiums = premiums)
end
