import HDF5

#==========================================================================================

Outcome file: annual results by plan, scenario and zone, for the grid planning dashboard

The Summary CSV has one row per plan and only system-wide or expected values. This file has the
rest: every metric in OUTCOME_METRICS (subproblem_outcomes.jl) for every plan × scenario × zone.

Flow (OutcomeWriter):
  record_outcomes!   once per plan, where its Summary row is built; kept in memory
  flush_outcomes!    writes the plans recorded since the last flush to a part file
                     (<stem>_parts/part_0001.h5, ...) and drops them from memory. Parts are written
                     under a temporary name and then renamed, so a killed run keeps every plan
                     flushed before it died, and nothing is ever rewritten
  finish_outcomes!   merges the parts into <stem>.h5, one part at a time, and deletes them

Parts and the final file have the same layout, so a crashed run's parts read the same way, or
merge_outcome_parts(parts_folder, path) finishes the job.

File layout, as h5py shows it (N plans, S scenarios, Z zones, G generators, n capacity variables).
Julia stores arrays column-major, so a Julia Z×S×N array reads as N×S×Z in h5py.
  plans/id                  N strings, the Index column of the Summary CSV
  plans/x                   N×n, float64, MW, columns as vars/name
  plans/ok                  N, 1 if every subproblem solved to optimality, else 0
  by_zone/<metric>          N×S×Z, float32; attributes: units, description
  expected/<metric>         N×Z, float32, the probability-weighted average over scenarios
  generation/expected       N×G, float32, MWh a year, columns as generation/resource
  generation/by_scenario    N×S×G, float32, only with "Generation by scenario" on
  scenarios/label           S strings in the cut archive's order: D_<s>_F_<f>_W_<k> with demand varying fastest,
                            or the names in Scenarios.csv
  scenarios/{probability, hours}                 S: hours is the length of the modeled year
  Only when the scenarios are a grid:
  scenarios/{demand, gas, weather}_level         S, int, 1-based
  scenarios/{demand, gas, weather}_value         S: fraction of peak, \$/MMBtu, weather library scenario
  Only when they come from Scenarios.csv:
  scenarios/weather_year    S, int, calendar year of the weather
  scenarios/gas_price       S×Z, \$/MMBtu
  scenarios/demand_twh      S, the system's annual demand
  Always:
  scenarios/demand_mwh      S×Z, annual demand before any load shedding
  vars/{name, resource, zone, units}             n strings, as in the cut archive
  vars/{investment_cost_per_mw, fixed_om_per_mw} n, \$/MW-yr; investment includes the fixed O&M. A plan's
                            investment cost by zone is plans/x × investment_cost_per_mw, summed over the zone's columns
  meta/{run_id, cvar_alpha}

Which values bound a blend of plans: only the system-wide operating cost is convex in capacity, so
it is the only one a blend's weighted average bounds. Zonal values of a blend are estimates. How cost
splits between zones isn't unique either, when several dispatches or flows cost the same.

==========================================================================================#

const OUTCOME_BUFFER_PLANS = 64          # plans held in memory before they're flushed
const OUTCOME_CHUNK_BYTES = 4 * 2^20     # largest HDF5 chunk, so reading one plan stays cheap

struct PlanOutcomes
    id::String
    x::Vector{Float64}                   # MW, resources then lines
    ok::Bool
    by_zone::Array{Float32,3}            # zones × scenarios × metrics
    generation::Matrix{Float32}          # generators × scenarios, or × 1 (the expected value)
end

mutable struct OutcomeWriter
    folder::String
    stem::String                         # the final file is <folder>/<stem>.h5
    run_id::String
    inputs::Dict
    cvar_alpha::Float64
    generation_by_scenario::Bool
    buffer::Vector{PlanOutcomes}
    n_parts::Int
end

# Where the writer's part files (one per flush) go until finish_outcomes! joins them
parts_folder(writer::OutcomeWriter) = joinpath(writer.folder, writer.stem * "_parts")

# A writer, or nothing with "Export outcomes" off. Every function below accepts nothing and does
# nothing with it. Leftover parts from an earlier run under the same name are deleted, as its
# Summary will be.
function outcome_writer(inputs::Dict, settings::Dict, folder::AbstractString, name::AbstractString; run_id::AbstractString = name)
    config = settings["Outcome export settings"]
    config["Export outcomes"] || return nothing
    mkpath(folder)
    writer = OutcomeWriter(folder, "outcomes_" * name, run_id, inputs, settings["Value-at-Risk percent"], config["Generation by scenario"], PlanOutcomes[], 0)
    if isdir(parts_folder(writer))
        @warn("Deleting outcome parts left by an earlier run", folder = parts_folder(writer))
        rm(parts_folder(writer); recursive = true)
    end
    return writer
end

# sp_outputs: the plan's full-payload results, one per scenario. x: capacities in MW, resources then lines.
function record_outcomes!(writer::OutcomeWriter, id::AbstractString, x::AbstractVector, sp_outputs)
    outs = sp_outputs
    p = scenario_probabilities(writer.inputs)
    zonal = [o["Outcomes by zone"] for o in outs]
    by_zone = Array{Float32,3}(undef, size(zonal[1], 1), length(outs), length(OUTCOME_METRICS))
    price = outcome_column("price_avg")
    for (ω, o) in enumerate(outs)
        by_zone[:, ω, :] = zonal[ω]
        by_zone[:, ω, price] = average_prices(o)
    end
    generation = reduce(hcat, [o["Annual generation"] for o in outs])
    writer.generation_by_scenario || (generation = generation * reshape(p, :, 1))
    push!(writer.buffer, PlanOutcomes(id, collect(Float64, x), all(o["coeff"] == 1 for o in outs), by_zone, Float32.(generation)))
    length(writer.buffer) >= OUTCOME_BUFFER_PLANS && flush_outcomes!(writer)
    return nothing
end

# The plan a Benders or MGA solve converged to
record_outcomes!(writer, id::AbstractString, benders_output::AbstractDict) = writer === nothing ? nothing :
    record_outcomes!(writer, id, vcat(benders_output["MP"]["Capacity"], benders_output["MP"]["Line expansion"]), benders_output["SPs"])

# Never throws: the run's results matter more than a part file. A failed flush (e.g. disk quota)
# keeps its plans in memory for the next one.
function flush_outcomes!(writer::OutcomeWriter)
    isempty(writer.buffer) && return nothing
    path = joinpath(parts_folder(writer), "part_$(lpad(writer.n_parts + 1, 4, '0')).h5")
    try
        mkpath(dirname(path))
        write_outcome_part(path * ".tmp", writer)
        mv(path * ".tmp", path; force = true)
        writer.n_parts += 1
        empty!(writer.buffer)
    catch e
        isfile(path * ".tmp") && rm(path * ".tmp")
        @warn("Writing outcomes failed; keeping $(length(writer.buffer)) plans in memory to retry", exception = (e, catch_backtrace()))
    end
    return nothing
end

# Flush, merge the parts into the final file and delete them. Returns the file's path, or nothing if
# nothing was recorded. Throws if it can't, leaving the parts in place.
function finish_outcomes!(writer::OutcomeWriter)
    flush_outcomes!(writer)
    isempty(writer.buffer) || error("Outcome export: $(length(writer.buffer)) plans couldn't be written; the rest are in $(parts_folder(writer)).")
    writer.n_parts == 0 && return nothing
    path = joinpath(writer.folder, writer.stem * ".h5")
    merge_outcome_parts(parts_folder(writer), path)
    rm(parts_folder(writer); recursive = true)
    @info("Outcome file: $path ($(round(filesize(path) / 1e6; digits = 1)) MB)")
    return path
end

# With "Export outcomes" off
record_outcomes!(::Nothing, id::AbstractString, x::AbstractVector, sp_outputs) = nothing
flush_outcomes!(::Nothing) = nothing
finish_outcomes!(::Nothing) = nothing

#---- HDF5 ----------------------------------------------------------------------------------

# Dataset whose last dimension is plans, compressed in chunks of whole plans of at most
# OUTCOME_CHUNK_BYTES (a read decompresses every chunk it touches).
function create_plan_dataset(file, name::AbstractString, T::Type, dims::Tuple)
    plan_bytes = prod(dims[1:end-1]) * sizeof(T)
    chunk = (dims[1:end-1]..., clamp(OUTCOME_CHUNK_BYTES ÷ max(plan_bytes, 1), 1, min(OUTCOME_BUFFER_PLANS, dims[end])))
    return HDF5.create_dataset(file, name, HDF5.datatype(T), HDF5.dataspace(dims); chunk = chunk, shuffle = true, deflate = 4)
end

# Stores a metric's units and description (from OUTCOME_METRICS) as attributes of its dataset
function describe_metric!(dataset, metric)
    HDF5.attributes(dataset)["units"] = metric.units
    HDF5.attributes(dataset)["description"] = metric.description
end

# Writes the buffered plans to one part file at `path`: their ids, ok flags and capacities, every
# metric by zone (zones × scenarios × plans) and its expectation over scenarios, and generation
function write_outcome_part(path::AbstractString, writer::OutcomeWriter)
    plans = writer.buffer
    p = scenario_probabilities(writer.inputs)
    stack_plans(f) = cat((f(plan) for plan in plans)...; dims = ndims(f(plans[1])) + 1)
    HDF5.h5open(path, "w") do file
        write_outcome_metadata(file, writer)
        file["plans/id"] = [plan.id for plan in plans]
        file["plans/ok"] = Int8[plan.ok for plan in plans]
        write_plan_dataset(name, data) = create_plan_dataset(file, name, eltype(data), size(data))[ntuple(_ -> Colon(), ndims(data))...] = data
        write_plan_dataset("plans/x", stack_plans(plan -> plan.x))
        for (m, metric) in enumerate(OUTCOME_METRICS)
            write_plan_dataset("by_zone/$(metric.name)", stack_plans(plan -> plan.by_zone[:, :, m]))
            write_plan_dataset("expected/$(metric.name)", stack_plans(plan -> Float32.(plan.by_zone[:, :, m] * p)))
            foreach(group -> describe_metric!(file["$group/$(metric.name)"], metric), ("by_zone", "expected"))
        end
        if writer.generation_by_scenario
            write_plan_dataset("generation/by_scenario", stack_plans(plan -> plan.generation))
            write_plan_dataset("generation/expected", stack_plans(plan -> Float32.(plan.generation * p)))
        else
            write_plan_dataset("generation/expected", stack_plans(plan -> vec(plan.generation)))
        end
        HDF5.attributes(file["generation/expected"])["units"] = "MWh"
    end
    return path
end

# Everything that is the same for every plan
function write_outcome_metadata(file, writer::OutcomeWriter)
    inputs = writer.inputs
    scenarios = inputs["Scenarios"]
    weights = inputs["Period weights"]           # T × K

    file["scenarios/label"] = scenarios.label
    file["scenarios/probability"] = scenarios.p
    demand_mwh = reduce(hcat, [annual_scenario_demand(inputs, ω) for ω in eachindex(scenarios)])
    if scenarios.levels === nothing
        file["scenarios/weather_year"] = inputs["Weather years"][scenarios.weather]
        file["scenarios/gas_price"] = scenarios.gas_price
        file["scenarios/demand_twh"] = vec(sum(demand_mwh; dims = 1)) ./ 1e6
    else
        for (i, name) in enumerate(("Demand", "Gas", "Weather"))
            level = getindex.(scenarios.levels, i)
            file["scenarios/$(lowercase(name))_level"] = level
            file["scenarios/$(lowercase(name))_value"] = Float64.(inputs["Scenario selection"][name]["Values"][level])
        end
    end
    file["scenarios/hours"] = [sum(weights[:, k]) for k in scenarios.weather]
    file["scenarios/demand_mwh"] = demand_mwh

    vars = capacity_variable_metadata(inputs)
    file["vars/name"], file["vars/resource"], file["vars/zone"], file["vars/units"] = vars.name, vars.resource, vars.zone, vars.units
    L = inputs["Number of lines"]
    file["vars/investment_cost_per_mw"] = vcat(Float64.(inputs["Investment costs"]), Float64.(inputs["CAPEX per MW"]))
    file["vars/fixed_om_per_mw"] = vcat(Float64.(inputs["Fixed O&M costs"]), zeros(L))
    file["generation/resource"] = String.(inputs["Generation resources"])

    file["meta/run_id"] = writer.run_id
    file["meta/cvar_alpha"] = writer.cvar_alpha
end

# Merge every part_*.h5 in `folder` into one file at `path`, holding one part in memory at a time.
# Also finishes the job for a run that died before finish_outcomes!.
function merge_outcome_parts(folder::AbstractString, path::AbstractString)
    parts = sort(filter(f -> occursin(r"^part_\d+\.h5$", f), readdir(folder)))
    isempty(parts) && error("No outcome parts in $folder.")
    part_paths = joinpath.(folder, parts)
    counts = [HDF5.h5open(f -> length(f["plans/id"]), part, "r") for part in part_paths]
    ends = cumsum(counts)
    N = ends[end]
    tmp_path = path * ".tmp"
    try
        HDF5.h5open(tmp_path, "w") do file
            HDF5.h5open(part_paths[1], "r") do first_part
                for name in outcome_dataset_names(first_part)
                    if is_plan_dataset(name)
                        source = first_part[name]
                        target = create_plan_dataset(file, name, eltype(source), (size(source)[1:end-1]..., N))
                        foreach(key -> HDF5.attributes(target)[key] = read(HDF5.attributes(source)[key]), keys(HDF5.attributes(source)))
                    elseif name != "plans/id"
                        file[name] = read(first_part[name])
                    end
                end
            end
            ids = String[]
            for (part_path, count, last_plan) in zip(part_paths, counts, ends)
                HDF5.h5open(part_path, "r") do part
                    append!(ids, read(part["plans/id"]))
                    for name in filter(is_plan_dataset, outcome_dataset_names(part))
                        target = file[name]
                        target[ntuple(_ -> Colon(), ndims(target) - 1)..., (last_plan - count + 1):last_plan] = read(part[name])
                    end
                end
            end
            file["plans/id"] = ids
        end
        mv(tmp_path, path; force = true)
    catch
        rm(tmp_path; force = true)
        rethrow()
    end
    return path
end

# "group/name" of every dataset in an outcome file
outcome_dataset_names(file) = ["$group/$name" for group in keys(file) for name in keys(file[group])]

# Datasets with one entry per plan, other than the ids
is_plan_dataset(name::AbstractString) = name in ("plans/x", "plans/ok", "generation/expected", "generation/by_scenario") || startswith(name, "by_zone/") || startswith(name, "expected/")
