#=========

Outcome export checks (src/model/benders/subproblem_outcomes.jl, src/results/Write_outcomes.jl)

  test_outcomes("outcomes")                    - every zonal metric against the hourly solution
  test_outcome_file("outcome_file")            - parts, merge, plan and scenario order, failed writes
  test_reevaluate_plans("reevaluate_plans")    - a small GridFill run, then its plans re-evaluated (needs several minutes)

tests/check_outcomes_h5py.py checks a written file from Python, sharing no code with the writer.

==========#

# Serial 2-zone case. Weather and demand stay stochastic.
function _outcome_check_setup(; crm_flag = true, n_blocks = 1, with_series = true)
    folder = joinpath("inputs", "Inputs_2z_7tech")
    settings = load_settings(folder)
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 2
    settings["Scenarios"]["Demand"]["Count"] = 3
    settings["Parallel flag"] = false
    settings["CRM flag"] = crm_flag
    settings["Subproblems per scenario"] = n_blocks
    settings["Run settings"]["Write case files"] = with_series   # whether the hourly series come back
    inputs = load_input_data(folder, settings)
    return inputs, settings
end

# The metrics of scenario I = (s, f, k), recomputed from the hourly series
function _outcomes_from_hourly(output, inputs, settings, I)
    s, f, k = Tuple(I)
    w = inputs["Period weights"][:, k]
    G, Z = inputs["Number of generation resources"], inputs["Number of zones"]
    zone_of = [findfirst(==(1), inputs["Resource zone map"][g, :]) for g in 1:G]
    zone_total(hourly) = [sum(w[t]*hourly[t, z] for t in eachindex(w)) for z in 1:Z]
    demand = inputs["Demand"][:, :, k] .+ inputs["Demand adders"][s, :]'
    unserved, price, generation = output["Load shedding"], output["Power price"], output["Generation"]
    annual_generation = generation * w
    by_zone(per_generator) = [sum(per_generator[zone_of .== z]) for z in 1:Z]
    return (annual_generation = annual_generation,
            generation_cost = by_zone(annual_generation .* inputs["Variable costs"][:, f]),
            crm_slack_cost = haskey(output, "CRM slack") ? zone_total(output["CRM slack"]) .* inputs["CRM Price Cap"] : zeros(Z),
            unserved = zone_total(unserved),
            price_avg = zone_total(price) ./ sum(w),
            plain_mean_price = vec(sum(price; dims = 1)) ./ length(w),
            load_payment = zone_total(price .* (demand .- unserved)),
            emissions = by_zone(annual_generation .* inputs["CO2 emission intensities"]),
            net_imports = zone_total(output["Net Flow"] * inputs["Zone map"]),
            # Segment 1 is the most expensive, so it's used only once the others are full
            emergency = max.(unserved .- sum(settings["Max nse"][2:end]) .* demand, 0.0), w = w)
end

function test_outcomes(test_index = "outcomes")
    close_to(a, b) = all(abs.(a .- b) .<= 1e-6 .* max.(1.0, abs.(b)))
    # scale: multiple of the capacities below. At 1 every hour is short, so prices barely vary; at 3
    # they do, which is what the weighted price needs.
    for (crm_flag, n_blocks, scale) in ((true, 1, 1), (true, 5, 1), (false, 1, 1), (true, 1, 3))
        inputs, settings = _outcome_check_setup(; crm_flag = crm_flag, n_blocks = n_blocks)
        SPs = build_all_subproblems(inputs, settings)
        R, L = length(inputs["Resources"]), inputs["Number of lines"]
        # Little enough capacity to shed load in both zones, and more in zone 1 so zone 2 imports
        zone_1 = inputs["Resource zone map"][:, 1] .== 1
        capacity = scale .* [zone_1[r] ? 1500.0 : 400.0 for r in 1:R]
        results = run_all_subproblems(SPs, inputs, settings, capacity, fill(500.0, L); minimal_payload = false)
        price_gap = 0.0
        for I in CartesianIndices(results)
            o = results[I]
            hourly = _outcomes_from_hourly(o, inputs, settings, I)
            got = NamedTuple(Symbol(name) => zonal_outcome(o, name) for name in outcome_names())
            say(text) = "Scale $scale, CRM $crm_flag, $n_blocks block(s), scenario $(Tuple(I)): $text"

            @assert close_to(sum(got.op_cost), o["SP objective"]) say("op_cost doesn't sum to the objective")
            @assert close_to(got.op_cost, hourly.generation_cost .+ got.nse_cost .+ got.crm_slack_cost) say("op_cost isn't the sum of its parts")
            @assert close_to(got.crm_slack_cost, hourly.crm_slack_cost) say("crm_slack_cost")
            @assert close_to(got.nse_emergency .+ got.nse_voluntary, hourly.unserved) say("NSE segments don't add up to the total")
            @assert close_to(sum(got.nse_emergency .+ got.nse_voluntary), o["Non-served energy"]) say("NSE doesn't sum to the system total")
            @assert close_to(got.nse_emergency, vec(sum(hourly.w .* hourly.emergency; dims = 1))) say("nse_emergency")
            @assert close_to(got.nse_hours, vec(sum(hourly.w .* (hourly.emergency .> NSE_HOUR_THRESHOLD_MW); dims = 1))) say("nse_hours")
            @assert all(got.nse_cost .>= got.nse_emergency .* settings["Cost of nonserved energy"][1] .- 1e-3) say("nse_cost is below the emergency energy's cost")
            @assert close_to(average_prices(o), hourly.price_avg) say("price_avg isn't the weighted average")
            @assert close_to(got.load_payment, hourly.load_payment) say("load_payment")
            @assert close_to(got.emissions, hourly.emissions) && close_to(sum(got.emissions), o["Emissions"]) say("emissions")
            @assert close_to(got.net_imports, hourly.net_imports) say("net_imports")
            @assert abs(sum(got.net_imports)) <= 1e-6 * sum(abs, got.net_imports) + 1e-6 say("net imports don't cancel")
            @assert close_to(o["Annual generation"], hourly.annual_generation) say("Annual generation")
            @assert o["Hours"] ≈ sum(hourly.w) say("Hours")
            # The zone's energy adds up: what isn't generated, imported or shed is storage losses
            generated = [sum(hourly.annual_generation[g] for g in eachindex(hourly.annual_generation) if inputs["Resource zone map"][g, z] == 1) for z in 1:inputs["Number of zones"]]
            demand = vec(sum(hourly.w .* (inputs["Demand"][:, :, I[3]] .+ inputs["Demand adders"][I[1], :]'); dims = 1))
            losses = generated .+ got.net_imports .+ hourly.unserved .- demand
            @assert all(losses .>= -1e-6 .* demand) say("a zone uses more energy than it has")
            price_gap = max(price_gap, maximum(abs.(hourly.price_avg ./ hourly.plain_mean_price .- 1)))
        end
        # The test only means something if every metric is in play at this point
        totals = sum(o["Outcomes by zone"] for o in results)
        for name in outcome_names()
            name == "crm_slack_cost" && !crm_flag && (@assert all(iszero, totals[:, outcome_column(name)]); continue)
            @assert maximum(abs, totals[:, outcome_column(name)]) > 1 "$name is zero everywhere, so it isn't tested"
        end
        scale == 1 || @assert price_gap > 0.01 "the weighted price should differ from a plain mean over hours here"
        @info("[$(test_index)] Scale $scale, CRM $crm_flag, $n_blocks block(s): all metrics match the hourly solution; weighted price differs from the plain mean by up to $(round(100price_gap; digits = 1))%.")
    end

    # Benders iterations don't pay for any of this
    inputs, settings = _outcome_check_setup(with_series = false)
    SPs = build_all_subproblems(inputs, settings)
    capacity, line = fill(1500.0, length(inputs["Resources"])), fill(500.0, inputs["Number of lines"])
    minimal = run_all_subproblems(SPs, inputs, settings, capacity, line; minimal_payload = true)
    @assert !any(haskey(minimal[1], k) for k in ("Outcomes by zone", "Annual generation", "Hours")) "a minimal payload shouldn't carry outcomes"
    lean = run_all_subproblems(SPs, inputs, settings, capacity, line; minimal_payload = false)
    price_bytes = 8 * inputs["Number of periods"] * inputs["Number of zones"]
    added = sum(Base.summarysize(lean[1][k]) for k in ("Outcomes by zone", "Annual generation", "Hours"))
    @info("[$(test_index)] PASSED. Per scenario, outcomes add $(added) bytes to a full payload and dropping the hourly price saves $(price_bytes).")
    return true
end

# Writer, parts and merge with hand-made results, so every number in the file is known
function test_outcome_file(test_index = "outcome_file")
    inputs, settings = _outcome_check_setup(with_series = false)
    S, F, K = length(inputs["Demand scenario probabilities"]), length(inputs["Gas price scenario probabilities"]), length(inputs["Weather scenario probabilities"])
    Z, M, G = inputs["Number of zones"], length(OUTCOME_METRICS), inputs["Number of generation resources"]
    R, L = length(inputs["Resources"]), inputs["Number of lines"]
    hours = 8736.0
    price = outcome_column("price_avg")
    value(n, s, f, k, z, m) = 1000n + 100s + 30f + 10k + z + m/100   # different everywhere
    function plan_outputs(n)
        map(CartesianIndices((S, F, K))) do I
            s, f, k = Tuple(I)
            zonal = [value(n, s, f, k, z, m) * (m == price ? hours : 1) for z in 1:Z, m in 1:M]
            Dict{String,Any}("Outcomes by zone" => zonal, "Hours" => hours, "Annual generation" => [n + 10s + g for g in 1:G], "coeff" => n == 3 ? 0 : 1)
        end
    end
    x(n) = collect(1.0:(R + L)) .+ n
    expected_by_zone(N) = [value(n, s, f, k, z, m) for z in 1:Z, s in 1:S, f in 1:F, k in 1:K, n in 1:N, m in 1:M]

    function check_file(path, N; by_scenario)
        p = scenario_probabilities(inputs)
        HDF5.h5open(path, "r") do file
            @assert read(file["plans/id"]) == ["Plan_$n" for n in 1:N]
            @assert read(file["plans/x"]) == reduce(hcat, [x(n) for n in 1:N])
            @assert read(file["plans/ok"]) == [n == 3 ? 0 : 1 for n in 1:N]
            truth = reshape(expected_by_zone(N), Z, S*F*K, N, M)
            for (m, metric) in enumerate(OUTCOME_METRICS)
                data = read(file["by_zone/$(metric.name)"])
                @assert data ≈ Float32.(truth[:, :, :, m]) "$(metric.name)"
                @assert read(file["expected/$(metric.name)"]) ≈ reduce(hcat, [truth[:, :, n, m] * p for n in 1:N]) "expected $(metric.name)"
                @assert read(HDF5.attributes(file["by_zone/$(metric.name)"])["units"]) == metric.units
            end
            generation = [n + 10s + g for g in 1:G, s in 1:S, f in 1:F, k in 1:K, n in 1:N]
            @assert read(file["generation/expected"]) ≈ reduce(hcat, [reshape(generation[:, :, :, :, n], G, :) * p for n in 1:N])
            @assert haskey(file["generation"], "by_scenario") == by_scenario
            by_scenario && @assert read(file["generation/by_scenario"]) ≈ reshape(generation, G, S*F*K, N)
            # Scenario metadata, in the order of the scenario dimension
            @assert read(file["scenarios/label"])[2] == "D_2_F_1_W_1" "demand should vary fastest, as in the cut archive"
            @assert read(file["scenarios/probability"]) ≈ p
            @assert read(file["scenarios/demand_level"])[1:3] == [1, 2, 3] && read(file["scenarios/weather_level"])[[1, end]] == [1, K]
            demand = read(file["scenarios/demand_mwh"])
            @assert size(demand) == (Z, S*F*K)
            @assert demand[1, 2] - demand[1, 1] ≈ sum(inputs["Period weights"][:, 1]) * (inputs["Demand adders"][2, 1] - inputs["Demand adders"][1, 1])
            # Investment cost from the file, in total and by zone
            cost, zones = read(file["vars/investment_cost_per_mw"]), read(file["vars/zone"])
            total, by_zone = investment_cost(x(2), inputs)
            @assert cost' * x(2) ≈ total
            @assert [sum((cost .* x(2))[zones .== "z$z"]) for z in 1:Z] ≈ by_zone
            @assert all(read(file["vars/fixed_om_per_mw"]) .<= cost .+ 1e-9)
        end
    end

    for by_scenario in (false, true)
        folder = mktempdir()
        s = merge(settings, Dict("Outcome export settings" => Dict("Export outcomes" => true, "Generation by scenario" => by_scenario)))
        writer = outcome_writer(inputs, s, folder, "t")
        N = OUTCOME_BUFFER_PLANS + 5
        for n in 1:N
            record_outcomes!(writer, "Plan_$n", x(n), plan_outputs(n))
            n == 3 && flush_outcomes!(writer)                  # an uneven part
        end
        @assert length(writer.buffer) <= OUTCOME_BUFFER_PLANS "plans should be flushed before they pile up"
        parts = parts_folder(writer)
        check_file(joinpath(parts, "part_0001.h5"), 3; by_scenario = by_scenario)   # a part reads like the final file

        # As if the run were killed while writing a part: the .tmp is ignored
        write(joinpath(parts, "part_9999.h5.tmp"), "half-written")
        n_flushed = N - length(writer.buffer)
        check_file(merge_outcome_parts(parts, joinpath(folder, "recovered.h5")), n_flushed; by_scenario = by_scenario)

        path = finish_outcomes!(writer)
        check_file(path, N; by_scenario = by_scenario)
        @assert !isdir(parts) && sort(readdir(folder)) == ["outcomes_t.h5", "recovered.h5"] "parts should be gone"
    end

    # A part that can't be written keeps its plans; they go out with the next flush
    folder = mktempdir()
    writer = outcome_writer(inputs, settings, folder, "t")
    write(parts_folder(writer), "in the way")
    record_outcomes!(writer, "Plan_1", x(1), plan_outputs(1))
    flush_outcomes!(writer)
    @assert length(writer.buffer) == 1 && writer.n_parts == 0 "a failed flush should keep its plans"
    rm(parts_folder(writer))
    record_outcomes!(writer, "Plan_2", x(2), plan_outputs(2))
    check_file(finish_outcomes!(writer), 2; by_scenario = false)

    # Off: nothing is written
    off = outcome_writer(inputs, merge(settings, Dict("Outcome export settings" => Dict("Export outcomes" => false, "Generation by scenario" => false))), folder, "off")
    @assert off === nothing
    record_outcomes!(off, "Plan_1", x(1), plan_outputs(1)); flush_outcomes!(off)
    @assert finish_outcomes!(off) === nothing && readdir(folder) == ["outcomes_t.h5"]
    @info("[$(test_index)] PASSED: parts, merge, recovery, order, failed writes and the off switch.")
    return true
end

# End to end: a small GridFill run writes the file, and re-evaluating its Summary gives the same
# values for the GridFill plans (whose Summary costs are from the same solves)
function test_reevaluate_plans(test_index = "reevaluate_plans")
    gridfill_test_laptop(test_index; n_samples = 8, cut_export_overrides = Dict("Export cuts" => true))
    summary_csv = joinpath("outputs", "Test_$(test_index)", "Summary", "Summary_pareto.csv")
    summary = CSV.read(summary_csv, DataFrame)
    @assert !any(startswith.(names(summary), "OperatingCost_D_")) "per-scenario columns are off by default"
    rows = vcat(1:2, findall(startswith.(string.(summary.Index), "GridFill_")))
    inputs, settings, SPs = _sampling_laptop_setup(; fast = true)
    folder = joinpath("outputs", "Test_$(test_index)", "Reevaluated")
    reevaluate_summary_plans(SPs, inputs, settings, summary_csv, folder, "again"; rows = rows, batch_size = 4)
    read_costs(path) = HDF5.h5open(f -> Dict(id => c for (id, c) in zip(read(f["plans/id"]), eachslice(read(f["by_zone/op_cost"]); dims = 3))), path, "r")
    original = read_costs(joinpath(dirname(summary_csv), "outcomes_pareto.h5"))
    again = read_costs(joinpath(folder, "outcomes_again.h5"))
    @assert Set(keys(original)) == Set(string.(summary.Index)) "the outcome file and the Summary should hold the same plans"
    @assert Set(keys(again)) == Set(string.(summary.Index[rows]))
    for (id, cost) in again
        totals(c) = vec(sum(c; dims = 1))
        @assert isapprox(totals(cost), totals(original[id]); rtol = 1e-4) "$id: operating cost differs when re-evaluated"
    end
    @info("[$(test_index)] PASSED: $(length(original)) plans in the run's outcome file; $(length(again)) re-evaluated to the same costs.")
    return true
end
