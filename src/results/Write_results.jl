#=====================================================================

Shared results schema for the Benders / MGA / mapping pipeline

`make_results_dfs` is the single source of truth for how a solved
capacity vector (whether it comes from a live MP/SP solve, an
interior-sampled point, or an interpolated point) gets turned into the
three summary dataframes (`df_cap`, `df_syscost`, `df_emissions`) that
feed both the per-run CSVs (`write_results_benders`) and the
cross-run summary (`write_exploration_results!`). Everything downstream
depends on these three dataframes always sharing the same columns
regardless of whether `mapping` is true or false, or whether
out-of-sample evaluation subproblems (`eval_SPs`) are supplied.

======================================================================#

function make_results_dfs(cap::AbstractVector, line_cap::AbstractVector, tot_inv_cost, inv_cost_by_zone::AbstractVector,
                           SPs_output, cvar, ev, inputs::Dict, settings::Dict;
                           eval_SPs = [], cvar_eval = nothing, ev_eval = nothing)

    # Parameters
    scenarios = inputs["Scenarios"]
    w = settings["Risk aversion weight"]

    # Sets
    L = inputs["Number of lines"]
    Z = inputs["Number of zones"]
    line_names = collect("Line " .* string.(1:L))
    all_names = vcat(inputs["Resources"], line_names)

    # ----- Capacity (wide format: resources + lines as columns) -----
    all_cap = vcat(cap, line_cap)
    df_cap = DataFrame(all_cap', all_names)

    # ----- Base (in-sample) system cost / emissions / prices -----
    system_cost = ev + tot_inv_cost
    sys_cost_risk = tot_inv_cost + w*ev + (1-w)*cvar

    # Average price in each zone, weighted by representative period
    prices_by_zone_exp, cost_by_zone_exp, co2_by_zone_exp, co2_exp = expected_results(SPs_output, scenarios.p)
    prices_exp = sum(prices_by_zone_exp)/Z   # simple average of the zones

    df_syscost = DataFrame(Investment_Cost = tot_inv_cost, EV_SystemCost = system_cost, CVaR_SystemCost = sys_cost_risk,
                            CVaR_OpCost = cvar, EV_OpCost = ev, Expected_Power_Price = prices_exp)
    df_emissions = DataFrame(Expected_emissions = co2_exp)

    for z in 1:Z
        insertcols!(df_syscost, string("Cost_by_zone_base", "Zone", z) => cost_by_zone_exp[z])
        insertcols!(df_emissions, string("CO2_by_zone_base", "Zone", z) => co2_by_zone_exp[z])
        insertcols!(df_syscost, string("Price_by_zone_base", "Zone", z) => prices_by_zone_exp[z])
    end

    # One column per scenario (and zone, for prices): off by default, since the outcome file
    # (Write_outcomes.jl) holds the same data and more in a fraction of the space
    if settings["Per-scenario Summary columns"]
        add_scenario_columns!(df_syscost, df_emissions, SPs_output, scenarios.label, "", Z)
    end

    # ----- Out-of-sample eval columns, only when eval_SPs is supplied -----
    if eval_SPs != []
        cvar_eval === nothing && error("cvar_eval must be provided when eval_SPs is non-empty")
        ev_eval === nothing && error("ev_eval must be provided when eval_SPs is non-empty")

        eval_scenarios = inputs["Evaluation scenarios"]

        system_cost_eval = ev_eval + tot_inv_cost
        sys_cost_risk_eval = tot_inv_cost + w*ev_eval + (1-w)*cvar_eval

        prices_by_zone_eval_exp, cost_by_zone_eval_exp, co2_by_zone_eval_exp, co2_exp_eval = expected_results(eval_SPs, eval_scenarios.p)
        prices_exp_eval = sum(prices_by_zone_eval_exp)/Z

        insertcols!(df_syscost, :EV_SystemCost_Eval => system_cost_eval)
        insertcols!(df_syscost, :CVaR_SystemCost_Eval => sys_cost_risk_eval)
        insertcols!(df_syscost, :CVaR_OpCost_Eval => cvar_eval)
        insertcols!(df_syscost, :EV_OpCost_Eval => ev_eval)
        insertcols!(df_syscost, :Expected_Power_Price_Eval => prices_exp_eval)
        insertcols!(df_emissions, :Expected_emissions_Eval => co2_exp_eval)

        for z in 1:Z
            insertcols!(df_syscost, string("Cost_by_zone_eval", "Zone", z) => cost_by_zone_eval_exp[z])
            insertcols!(df_emissions, string("CO2_by_zone_eval", "Zone", z) => co2_by_zone_eval_exp[z])
            insertcols!(df_syscost, string("Price_by_zone_eval", "Zone", z) => prices_by_zone_eval_exp[z])
        end

        if settings["Per-scenario Summary columns"]
            add_scenario_columns!(df_syscost, df_emissions, eval_SPs, eval_scenarios.label, "Eval_", Z)
        end
    end

    return df_cap, df_syscost, df_emissions
end

# Expected values over scenarios with probabilities p: average price, operating cost and emissions by zone, and
# total emissions
function expected_results(outputs, p)
    expected(value) = sum(p[ω]*value(outputs[ω]) for ω in eachindex(p))
    return expected(average_prices), expected(o -> o["Cost by zone"]), expected(o -> o["Emissions by zone"]), expected(o -> o["Emissions"])
end

# Adds one emissions, operating cost and unserved energy column per scenario, and one price column per scenario and zone
function add_scenario_columns!(df_syscost, df_emissions, outputs, labels, prefix::String, Z::Int)
    for (label, output) in zip(labels, outputs)
        insertcols!(df_emissions, "Emissions_$(prefix)$(label)" => output["Emissions"])
        insertcols!(df_syscost, "OperatingCost_$(prefix)$(label)" => output["SP objective"])
        insertcols!(df_syscost, "NSE_$(prefix)$(label)" => output["Non-served energy"])
        for z in 1:Z
            insertcols!(df_syscost, "avgPowerPrice_by_zone_$(prefix)$(label)_Zone$(z)" => average_prices(output)[z])
        end
    end
end

function make_results_mapping_dfs(MP_output::Dict, SPs_output, cvar, ev, inputs::Dict, settings::Dict;
                                   eval_SPs = [], cvar_eval = nothing, ev_eval = nothing)
    return make_results_dfs(MP_output["Capacity"], MP_output["Line expansion"], MP_output["Inv_cost"], MP_output["Inv cost by zone"],
                             SPs_output, cvar, ev, inputs, settings; eval_SPs = eval_SPs, cvar_eval = cvar_eval, ev_eval = ev_eval)
end

function make_results_mapping_dfs(capacities::AbstractVector, line_capacities::AbstractVector, SPs_output,
        tot_inv_cost, inv_cost_zone, cvar, ev, inputs::Dict, settings::Dict;
        eval_SPs = [], cvar_eval = nothing, ev_eval = nothing)
    return make_results_dfs(capacities, line_capacities, tot_inv_cost, inv_cost_zone,
                             SPs_output, cvar, ev, inputs, settings; eval_SPs = eval_SPs, cvar_eval = cvar_eval, ev_eval = ev_eval)
end

function write_results_benders(results::Dict, inputs::Dict, settings::Dict, results_folder::String; budgets = nothing)

    eval_SPs = haskey(results, "SPs_eval") ? results["SPs_eval"] : []
    cvar_eval = haskey(results, "CVaR_Eval") ? results["CVaR_Eval"] : nothing
    ev_eval = haskey(results, "Expected Value Eval") ? results["Expected Value Eval"] : nothing

    # Standard summary dataframes, identical in structure to the mapping=true pipeline
    df_cap, df_syscost, df_emissions = make_results_mapping_dfs(results["MP"], results["SPs"], results["CVaR"], results["Expected Value"], inputs, settings;
                                                                  eval_SPs = eval_SPs, cvar_eval = cvar_eval, ev_eval = ev_eval)

    if settings["Run settings"]["Write case files"]
        write_case_files(results, inputs, settings, results_folder, eval_SPs; budgets = budgets)
    end

    return df_cap, df_syscost, df_emissions

end

# The files for one case, in its own folder: Convergence.csv and, under "Write all scenarios
# flag", the raw time series. Everything the Summary needs comes back from write_results_benders
# instead, so this can be skipped without changing the Summary.
function write_case_files(results::Dict, inputs::Dict, settings::Dict, results_folder::String, eval_SPs; budgets = nothing)

    if !isdir(results_folder)
        mkpath(results_folder)
    end

    SPs_output = results["SPs"]

    # Parameters needed for the raw scenario time-series output below
    time_index = inputs["Time index"]
    resources = inputs["Generation resources"]

    Z = inputs["Number of zones"]

    if Sys.isunix()
        sep = "/"
    elseif Sys.iswindows()
        sep = "\U005c"
    end

    names = inputs["Resources"]
    gaps = results["Gaps"]
    if (typeof(gaps[1]) == Vector{Float64}) && !isnothing(budgets)
        budget_keys = collect(key for key in keys(budgets))
        names = vcat(budget_keys, names)
    else
        names = ["Gap"; names]
    end
    names = haskey(results, "Time Reg hist") ? [names; "MP Solve Time"; "SP Solve Time"; "Reg Solve Time"] : [names; "MP Solve Time"; "SP Solve Time"]
    columns = [stack(gaps, dims=1), stack(results["Capacity per iteration"], dims=1), stack(results["Time MP hist"], dims=1),
               stack(results["Time SP hist"], dims=1)]
    haskey(results, "Time Reg hist") && push!(columns, stack(results["Time Reg hist"], dims=1))
    data = hcat(columns...)
    CSV.write(joinpath(results_folder, "Convergence.csv"), DataFrame(data, names))

    if settings["Write all scenarios flag"]
        write_raw_scenario_results(results_folder, sep, "", SPs_output, inputs["Scenarios"].label, Z, time_index, resources)

        # Written to separate, suffixed files rather than reusing generation.csv/price.csv/nse.csv
        # so the out-of-sample eval-SP results never overwrite the in-sample single/base-scenario ones.
        if eval_SPs != []
            write_raw_scenario_results(results_folder, sep, "_eval", eval_SPs, inputs["Evaluation scenarios"].label, Z, time_index, resources)
        end
    end

end

function write_raw_scenario_results(results_folder::String, sep::String, suffix::String, scenario_source,
        labels::Vector{String}, Z::Int, time_index, resources)
    df_gen = DataFrame()
    insertcols!(df_gen, 1, :Time => time_index)
    df_price = DataFrame()
    insertcols!(df_price, 1, :Time => time_index)
    df_nse = DataFrame()
    insertcols!(df_nse, 1, :Time => time_index)

    for (scenario, output) in zip(labels, scenario_source)
        short = replace(scenario, "_" => "")     # D1F2W3
        col_names = [string(i,"_",short) for i in resources]
        df_gen = hcat(df_gen, DataFrame(transpose(output["Generation"]), col_names))
        for z in 1:Z
            col_name = string(short,"Z",z)
            insertcols!(df_price, col_name => output["Power price"][:,z])
            insertcols!(df_nse, col_name => output["Load shedding"][:,z])
        end
    end

    CSV.write(string(results_folder,sep,"generation",suffix,".csv"), df_gen)
    CSV.write(string(results_folder,sep,"price",suffix,".csv"), df_price)
    CSV.write(string(results_folder,sep,"nse",suffix,".csv"), df_nse)
end

function remove_undefs(x)
    x_new = []
    for i in eachindex(x)
        if !isassigned(x, i)
            break
        end
        push!(x_new, x[i])
    end
    return x_new
end

function write_mapping_results(results::Dict, inputs, settings)
    mp_by_iteration = remove_undefs(results["All MP outputs per iteration"])
    sp_by_iteration = remove_undefs(results["All SP outputs per iteration"])
    cvars = remove_undefs(results["CVaR_hist"])
    evs = remove_undefs(results["Expected Value hist"])

    n_iterations = length(mp_by_iteration)

    mp_output = mp_by_iteration[1]
    sp_output = sp_by_iteration[1]
    cvar = cvars[1]
    ev = evs[1]

    df_cap, df_syscost, df_emissions = make_results_mapping_dfs(mp_output, sp_output, cvar, ev, inputs, settings)

    for i in 2:n_iterations
        mp_output = mp_by_iteration[i]
        sp_output = sp_by_iteration[i]
        cvar = cvars[i]
        ev = evs[i]
        temp_df_cap, temp_df_syscost, temp_df_emissions = make_results_mapping_dfs(mp_output, sp_output, cvar, ev, inputs, settings)
        append!(df_cap, temp_df_cap)
        append!(df_syscost, temp_df_syscost)
        append!(df_emissions, temp_df_emissions)
    end

    return df_cap, df_syscost, df_emissions
end

function write_gaps!(gaps::AbstractVector, labels::AbstractVector,results_folder::String)
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    df_gaps = DataFrame(gaps, labels)
    CSV.write(joinpath(results_folder, "Gaps.csv"), df_gaps)
end

function write_exploration_results!(results_cap::AbstractVector, results_syscost::AbstractVector,
        results_emissions::AbstractVector, results_folder::String, run_labels::AbstractVector = [],
        summary_name::String = ""; mapping = false)

    if !isdir(results_folder)
        mkpath(results_folder)
    end

    # df_cap/df_syscost/df_emissions share the same wide-format schema regardless of
    # whether they came from write_results_benders or make_results_mapping_dfs (mapping=true
    # or mapping=false), so a single vcat + join works for every caller.
    # cols = :union so rows with extra columns (e.g. the lineage/bound columns on
    # GridFill_k rows) can be stacked with MGA rows; absent entries are missing.
    dfs_cap = vcat(results_cap...; cols = :union)
    dfs_syscost = vcat(results_syscost...; cols = :union)
    dfs_emissions = vcat(results_emissions...; cols = :union)

    total_length = nrow(dfs_cap)
    # Each entry of results_cap is one pushed result, and run_labels holds one label per
    # labeled run, in push order. With mapping=true a single run can contribute several rows
    # (one per Benders iteration), and unlabeled interior samples are appended after all the
    # labeled runs. So label rows per entry: a one-row entry keeps its run label, a multi-row
    # entry gets "<label>_iter_<k>", and any entries beyond the labeled runs are "Sample <i>".
    labels = String[]
    n_labeled = min(length(run_labels), length(results_cap))
    n_samples_labeled = 0
    for (j, df) in enumerate(results_cap)
        n_rows = nrow(df)
        if j <= n_labeled
            lab = string(run_labels[j])
            append!(labels, n_rows == 1 ? [lab] : [lab*"_iter_"*string(k) for k in 1:n_rows])
        else
            append!(labels, ["Sample "*string(n_samples_labeled + k) for k in 1:n_rows])
            n_samples_labeled += n_rows
        end
    end
    length(labels) == total_length || error("Built $(length(labels)) row labels for $total_length result rows.")

    # Join on a unique row id rather than the label, so duplicate labels cannot cross-multiply rows.
    dfs_cap.RowID = 1:total_length
    dfs_syscost.RowID = 1:total_length
    dfs_emissions.RowID = 1:total_length
    dfs_cap.Index = labels

    df_exploration = innerjoin(dfs_cap, dfs_syscost, on = :RowID)
    df_exploration = innerjoin(df_exploration, dfs_emissions, on = :RowID)
    select!(df_exploration, Not(:RowID))

    # Write to a temp file and only swap it in once it is verified non-empty. On quota-limited
    # filesystems a failed flush can leave a 0-byte file without throwing, and writing in place
    # would also clobber the previous (good) checkpoint of the summary.
    final_path = joinpath(results_folder, "Summary_"*summary_name*".csv")
    tmp_path = final_path * ".tmp"
    written = false
    for attempt in 1:2
        try
            CSV.write(tmp_path, df_exploration)
            if isfile(tmp_path) && filesize(tmp_path) > 0
                mv(tmp_path, final_path; force = true)
                written = true
                break
            end
            @warn("Summary write attempt $attempt produced an empty file (disk quota?)", path = tmp_path)
        catch e
            @warn("Summary write attempt $attempt failed", exception = (e, catch_backtrace()))
        end
    end
    written || @error("Could not write $final_path; any earlier checkpoint is left in place")
    return written
end
