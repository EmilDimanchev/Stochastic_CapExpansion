#=================

Risk-pareto, wing-cap and warm-start runs - laptop and Della entry points for run_stochastic_exploration_risk_pareto / run_base_mga

===================#

function risk_pareto_test_della(test_index, budget_type; budget_multiplier = 1.0)

    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    if !isdir(summary_folder)
        mkpath(summary_folder)
    end
    settings = load_settings(inputs_folder; profile = "della")
    inputs = load_input_data(inputs_folder, settings)

    configure_parallel_workers!(settings)

    
    # Build SPs ------ note that this function set up maintains same SPs across all setups, but each creates its own MP
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "Pareto5")
    #budget_multiplier = 1.00
    vector_set = nothing
    summary_name = "pareto"
    Eval_SPs = nothing
    mapping=false
    vectors = run_stochastic_exploration_risk_pareto(SPs, inputs, settings, results_folder, summary_folder;
        budget_settings = Dict("Budget type" => budget_type, "Budget multiplier" => budget_multiplier),
        mapping_settings = Dict("Mapping" => false),
        run_settings = Dict("Summary name" => "pareto"))

end

function risk_pareto_test_della_deterministic(test_index, budget_type; budget_multiplier=1.0)

    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    if !isdir(summary_folder)
        mkpath(summary_folder)
    end
    settings = load_settings(inputs_folder; profile = "della")
    inputs = load_input_data(inputs_folder, settings)

    configure_parallel_workers!(settings)

    
    # Build SPs ------ note that this function set up maintains same SPs across all setups, but each creates its own MP
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "Pareto5")
    #budget_multiplier = 1.00
    vector_set = nothing
    summary_name = "pareto"
    Eval_SPs = nothing
    mapping=false
    vectors = run_stochastic_exploration_risk_pareto(SPs, inputs, settings, results_folder, summary_folder;
        budget_settings = Dict("Budget type" => budget_type, "Budget multiplier" => budget_multiplier),
        mapping_settings = Dict("Mapping" => false),
        run_settings = Dict("Summary name" => "pareto"))

end

function risk_pareto_test_laptop_5(test_index)

    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    if !isdir(summary_folder)
        mkpath(summary_folder)
    end
    settings = load_settings(inputs_folder)
    inputs = load_input_data(inputs_folder, settings)

    configure_parallel_workers!(settings)

    
    # Build SPs ------ note that this function set up maintains same SPs across all setups, but each creates its own MP
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "Pareto5")
    budget_multiplier = 0.00
    vector_set = nothing
    summary_name = "pareto"
    Eval_SPs = nothing
    mapping=true
    vectors = run_stochastic_exploration_risk_pareto(SPs, inputs, settings, results_folder, summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Budget multiplier" => budget_multiplier),
        mapping_settings = Dict("Mapping" => mapping),
        run_settings = Dict("Summary name" => "pareto"))

end

function risk_pareto_tighten_test_laptop(test_index)

    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    if !isdir(summary_folder)
        mkpath(summary_folder)
    end
    settings = load_settings(inputs_folder)
    inputs = load_input_data(inputs_folder, settings)

    configure_parallel_workers!(settings)

    # Build SPs ------ note that this function set up maintains same SPs across all setups, but each creates its own MP
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "Pareto5")
    vectors = run_stochastic_exploration_risk_pareto(SPs, inputs, settings, results_folder, summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true),
        mapping_settings = Dict("Mapping" => true),
        run_settings = Dict("Summary name" => "pareto"))

end

function risk_pareto_tighten_test_della(test_index)

    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    if !isdir(summary_folder)
        mkpath(summary_folder)
    end
    settings = load_settings(inputs_folder; profile = "della")
    inputs = load_input_data(inputs_folder, settings)

    configure_parallel_workers!(settings)

    # Build SPs ------ note that this function set up maintains same SPs across all setups, but each creates its own MP
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "Pareto5")
    vectors = run_stochastic_exploration_risk_pareto(SPs, inputs, settings, results_folder, summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true),
        mapping_settings = Dict("Mapping" => true),
        run_settings = Dict("Summary name" => "pareto"))

end

function risk_pareto_test_no_tighten_della(test_index)

    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    if !isdir(summary_folder)
        mkpath(summary_folder)
    end
    settings = load_settings(inputs_folder; profile = "della")
    inputs = load_input_data(inputs_folder, settings)

    configure_parallel_workers!(settings)

    # Build SPs ------ note that this function set up maintains same SPs across all setups, but each creates its own MP
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "Pareto5")
    vectors = run_stochastic_exploration_risk_pareto(SPs, inputs, settings, results_folder, summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => false),
        mapping_settings = Dict("Mapping" => false),
        run_settings = Dict("Summary name" => "pareto"))

end

function wing_caps_test_della(test_index)

    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    if !isdir(summary_folder)
        mkpath(summary_folder)
    end
    settings = load_settings(inputs_folder; profile = "della")
    inputs = load_input_data(inputs_folder, settings)

    configure_parallel_workers!(settings)

    # Build SPs ------ note that this function set up maintains same SPs across all setups, but each creates its own MP
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "Pareto5")
    vectors = run_stochastic_exploration_risk_pareto(SPs, inputs, settings, results_folder, summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true),
        cap_settings = Dict("Cap wings" => true),
        mapping_settings = Dict("Mapping" => true),
        sampling_settings = Dict("Method" => "None"),
        run_settings = Dict("Summary name" => "pareto"))

end



function wing_caps_test_laptop(test_index)

    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    if !isdir(summary_folder)
        mkpath(summary_folder)
    end
    settings = load_settings(inputs_folder)
    inputs = load_input_data(inputs_folder, settings)

    configure_parallel_workers!(settings)

    # Build SPs ------ note that this function set up maintains same SPs across all setups, but each creates its own MP
    SPs = build_all_subproblems(inputs, settings)
    results_folder = joinpath(results_folder, "Pareto5")
    vectors = run_stochastic_exploration_risk_pareto(SPs, inputs, settings, results_folder, summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true),
        cap_settings = Dict("Cap wings" => true),
        mapping_settings = Dict("Mapping" => false),
        run_settings = Dict("Summary name" => "pareto"))

end


# Minimal diagnostic run for comparing solver warm-start behavior before/after changes to
# Method/Crossover settings (see src/model/master/master_planning.jl,
# subproblems_economic_dispatch.jl). Skips the full MGA/budget-tightening wrapper - one
# fixed objective, one straight-through benders_algorithm call - so it's fast to re-run
# after each settings change, unlike the full pareto/tighten harness above. Turns on
# "Warmstart debug flag" so each master/subproblem solve logs its simplex/barrier
# iteration count via _log_solver_work! (algorithm.jl) - a more direct signal that warm
# starting is reducing solver work than wall-clock time alone, which is noisy on a laptop.
function warmstart_verification_laptop(test_index)
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    settings = load_settings(inputs_folder)
    inputs = load_input_data(inputs_folder, settings)
    settings["Warmstart debug flag"] = true

    configure_parallel_workers!(settings)

    MP = build_planning_model(inputs, settings)
    set_objective_bendersMP!(MP, "System_Expected", inputs, settings)
    SPs = build_all_subproblems(inputs, settings)

    elapsed = @elapsed output = benders_algorithm(inputs, settings, MP, SPs, "Warmstart_verification")

    @info("Warmstart verification run complete in $(round(elapsed; digits=2)) seconds")
    @info("Final planning objective: $(output["MP"]["Planning objective"])")
    @info("Final gap: $(output["Gaps"][end])")
    @info("Time MP hist: $(output["Time MP hist"])")
    @info("Time SP hist: $(output["Time SP hist"])")
    @info("Time Reg hist: $(output["Time Reg hist"])")

    return output
end


function simple_comp(test_index)
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    if !isdir(results_folder)
        mkpath(results_folder)
    end
    if !isdir(summary_folder)
        mkpath(summary_folder)
    end
    settings = load_settings(inputs_folder)
    inputs = load_input_data(inputs_folder, settings)
    
    inputs["Output Demand scenario probabilities"] = inputs["Demand scenario probabilities"] #Establish base weights ahead of time
    inputs["Output Gas price scenario probabilities"] = inputs["Gas price scenario probabilities"]
    inputs["Output Weather scenario probabilities"] = inputs["Weather scenario probabilities"]

    configure_parallel_workers!(settings)

    # Build SPs ------ note that this function set up maintains same SPs across all setups, but each creates its own MP
    SPs = build_all_subproblems(inputs, settings)

    #outputs_mixed, vectors = run_stochastic_exploration(SPs, inputs, settings, joinpath(results_folder, "Both_Flipped"), summary_folder; budget_multiplier=1.10, vector_set=nothing)#vectors
    #outputs_exp, vectors = run_stochastic_exploration_single_type(SPs, inputs, settings, joinpath(results_folder, "Expected"), summary_folder; type = "System_Expected", vector_set = nothing, budget_multiplier=1.10)
    #outputs_cvar, vectors = run_stochastic_exploration_single_type(SPs, inputs, settings, joinpath(results_folder, "CVaR"), summary_folder; type ="System_Weighted_CVaR",vector_set = nothing, budget_multiplier=1.10)
    
    @info("Running base MGA test for mean scenario")
    
    # set all uncertainties to false and risk aversion to false for this test, since we are just running with one scenario selected
    settings["Risk aversion flag"] = false
    settings["Scenarios"]["Demand"]["Count"] = 1
    settings["Scenarios"]["Gas"]["Count"] = 1
    settings["Scenarios"]["Weather"]["Count"] = 1
    new_inputs = load_input_data(inputs_folder, settings)
    new_inputs["Full Demand scenario probabilities"] = inputs["Demand scenario probabilities"]
    new_inputs["Full Gas price scenario probabilities"] = inputs["Gas price scenario probabilities"]
    new_inputs["Full Weather scenario probabilities"] = inputs["Weather scenario probabilities"]

    i = 0
    results_path = joinpath(results_folder, "Results_Base_MGA", "Scenario_"*string(i))
    _ = run_base_mga(SPs, new_inputs, settings, results_path, summary_folder; budget_multiplier=1.20, vector_set=nothing, scenario=i)

end

# Anchors, then `vectors` MGA directions with budget tightening and wing caps, on `masters` MGA masters and
# `workers` subproblem workers (laptop inputs; `gas` and `weather` scenario counts, demand keeps its own).
# One process per core: masters + workers + the main process. With `masters = 1` the main process solves
# the masters itself, as before. For timing, start Julia without -p and compare "=== MGA done" lines.
function parallel_masters_test_laptop(test_index; masters::Int = 2, workers::Int = 5, vectors::Int = 6, gas::Int = 1, weather::Int = 1,
        settings_overrides::AbstractDict = Dict())
    inputs_folder = joinpath("inputs", "Inputs_2z_7tech")
    results_folder = joinpath("outputs", "Test_"*string(test_index))
    summary_folder = joinpath(results_folder, "Summary")
    mkpath(summary_folder)
    settings = load_settings(inputs_folder)
    settings["Workers"] = workers
    settings["Scenarios"]["Gas"]["Count"] = gas
    settings["Scenarios"]["Weather"]["Count"] = weather
    settings = apply_settings_overrides(settings, merge(Dict{String,Any}(MASTER_SETTINGS => Dict("MGA masters" => masters)), settings_overrides))
    inputs = load_input_data(inputs_folder, settings)
    configure_parallel_workers!(settings)
    SPs = build_all_subproblems(inputs, settings)
    return run_stochastic_exploration_risk_pareto(SPs, inputs, settings, joinpath(results_folder, "Pareto5"), summary_folder;
        budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true),
        run_settings = Dict("Summary name" => "pareto", "MGA vectors" => vectors))
end

# How far each MGA solve of one run got along its direction, next to another run of the same directions
# (`vectors`, as the runs return them). Objective of a solve: direction × capacity, the quantity it
# minimizes. `change` is relative to the first run, positive when the second run got further.
function compare_mga_objectives(summary_a::AbstractString, summary_b::AbstractString, vectors, inputs::Dict)
    a, b = CSV.read(summary_a, DataFrame), CSV.read(summary_b, DataFrame)
    names_x = capacity_variable_names(inputs)
    rows = DataFrame(run = String[], objective_a = Float64[], objective_b = Float64[], change = Float64[])
    for row in eachrow(a)
        m = match(r"^Random_(\d+)_", row.Index)
        m === nothing && continue
        other = b[b.Index .== row.Index, :]
        isempty(other) && (push!(rows, (row.Index, NaN, NaN, NaN)); continue)
        d = vectors[parse(Int, m[1])]
        obj(r) = sum(d[i]*r[n] for (i, n) in enumerate(names_x))
        oa, ob = obj(row), obj(other[1, :])
        push!(rows, (row.Index, oa, ob, (oa - ob)/abs(oa)))
    end
    return rows
end

# Unit tests of parallel masters, the cut copies between them and the turns on the workers
test_parallel_masters_units(test_index = "parallel_masters_units") = include(joinpath(@__DIR__, "..", "..", "tests", "parallel_masters_tests.jl"))
