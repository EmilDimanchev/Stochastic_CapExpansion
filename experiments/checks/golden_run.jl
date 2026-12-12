#=========================

Golden run: a fixed laptop case whose outputs must not change under a refactor.

Usage, from the repo root (stderr is the run log, which the comparison reads):
  julia --project=. experiments/checks/golden_run.jl <out_dir> 2> <out_dir>.log
  julia --project=. experiments/checks/golden_compare.jl <baseline_dir> <out_dir>

Run it twice on untouched code first: golden_compare.jl ignores what varies between identical runs
(timings, paths, run stamps); everything else must match exactly. Keep baselines outside the repo.

What <out_dir> holds, all from Inputs_2z_7tech with HiGHS and 2 gas × 2 weather × 1 demand scenarios:
  lp/        the master LP (write_to_file) after the build, after each objective, after every budget
             type is added and updated, and after the direct solves below (cut rows included)
  vectors.txt   generate_weights output (MGA directions) for the fixed Seed
  direct/    every key of the results Dict returned by benders_algorithm (w = 0.5, 1.0, 0.0, and
             0.5 with mapping) and mga_benders (Transformed budget, with and without mapping), with
             timing keys left out; arrays over 50 entries are written as size + hash
  driver/    run_stochastic_exploration_risk_pareto: anchors, 3 MGA vectors with budget tightening
             and wing caps, GridFill (12 samples), the cut export and the outcome file. Case files on.
             h5/*.txt are text dumps (path, type, size, hash) of each HDF5 file.
  base_mga/  run_base_mga: one-scenario cost-optimal solve and 1 MGA vector, with the stochastic
             set as Eval SPs
  <out_dir>.log  the run log; the comparison keeps its ITER| and SOLVE| lines, timings stripped

=========================#

using Distributed
const REPO_ROOT = abspath(joinpath(@__DIR__, "..", ".."))
cd(REPO_ROOT)
include(joinpath(REPO_ROOT, "experiments", "MGA_Tests.jl"))
import HDF5, SHA

length(ARGS) == 1 || error("usage: golden_run.jl <out_dir>")
const OUT = abspath(ARGS[1])
isdir(OUT) && !isempty(readdir(OUT)) && error("$OUT already exists and is not empty")
mkpath(OUT)

const INPUTS_FOLDER = joinpath("inputs", "Inputs_2z_7tech")

# Base laptop settings, reduced to 4 scenarios (2 gas × 2 weather × 1 demand), 2 workers, case files on
function golden_settings()
    settings = load_settings(INPUTS_FOLDER)
    settings["Scenarios"]["Gas"]["Count"] = 2
    settings["Scenarios"]["Weather"]["Count"] = 2
    settings["Scenarios"]["Demand"]["Count"] = 1
    settings["Parallel flag"] = true
    settings["Workers"] = 2
    settings["Run settings"]["Write case files"] = true
    return settings
end

#---------------------------------------------------------------------------------------------
# Text dumps
#---------------------------------------------------------------------------------------------

hash_of(x) = bytes2hex(SHA.sha1(repr(x)))

is_timing_key(k) = occursin(r"Time|Elapsed", string(k))

# One line per leaf: path = value (exact repr), or path = size + hash for long arrays
function dump_value(io, path, x)
    if x isa AbstractDict
        for k in sort!(collect(keys(x)); by = string)
            is_timing_key(k) && continue
            dump_value(io, "$path/$k", x[k])
        end
    elseif x isa NamedTuple
        for k in keys(x)
            startswith(string(k), "t_") && continue   # separate! timings
            dump_value(io, "$path.$k", x[k])
        end
    elseif x isa AbstractArray && eltype(x) <: Union{Number, Missing}
        if length(x) <= 50
            println(io, path, " = ", repr(x))
        else
            println(io, path, " = ", size(x), " ", hash_of(x))
        end
    elseif x isa AbstractArray
        println(io, path, " :: ", size(x))
        for (i, v) in pairs(IndexCartesian(), x)
            dump_value(io, "$path[$(join(Tuple(i), ","))]", v)
        end
    else
        println(io, path, " = ", repr(x))
    end
end

dump_results(file, results) = open(io -> dump_value(io, "", results), joinpath(OUT, "direct", file), "w")

# path, type, size and hash of every dataset and attribute in an HDF5 file
function dump_h5(h5path, txtpath)
    open(txtpath, "w") do io
        HDF5.h5open(h5path, "r") do f
            walk(obj, path) = begin
                for (k, v) in sort!(collect(pairs(HDF5.attrs(obj))); by = first)
                    println(io, path, "@", k, " = ", repr(v))
                end
                obj isa HDF5.Dataset && return
                for k in sort!(collect(keys(obj)))
                    child = obj[k]
                    if child isa HDF5.Dataset
                        data = read(child)
                        # Text (reports, ids) in full, so the comparison can strip timings from it
                        shown = (data isa AbstractString || eltype(data) <: AbstractString) ? repr(data) : hash_of(data)
                        println(io, path, "/", k, " :: ", typeof(data), " ", data isa AbstractArray ? size(data) : (), " ", shown)
                        for (a, v) in sort!(collect(pairs(HDF5.attrs(child))); by = first)
                            println(io, path, "/", k, "@", a, " = ", repr(v))
                        end
                    else
                        walk(child, "$path/$k")
                    end
                end
            end
            walk(f, "")
        end
    end
end

# Text dumps of every .h5 under `folder`, into `folder`/h5
function dump_all_h5(folder)
    mkpath(joinpath(folder, "h5"))
    for (root, _, files) in walkdir(folder), file in files
        endswith(file, ".h5") || continue
        dump_h5(joinpath(root, file), joinpath(folder, "h5", replace(relpath(joinpath(root, file), folder), "/" => "__") * ".txt"))
    end
end

write_lp(MP, name) = write_to_file(MP, joinpath(OUT, "lp", name * ".lp"))

#---------------------------------------------------------------------------------------------
# 1. Master LP snapshots, MGA vectors, direct solves
#---------------------------------------------------------------------------------------------

mkpath(joinpath(OUT, "lp")); mkpath(joinpath(OUT, "direct"))
settings = golden_settings()
inputs = load_input_data(INPUTS_FOLDER, settings)
configure_parallel_workers!(settings)
SPs = build_all_subproblems(inputs, settings)
settings["Risk aversion flag"] = true   # as the pareto driver sets it before building its master

@info("GOLDEN| LP snapshots")
MP = build_planning_model(inputs, settings; risk_aversion_weight = 0.5)
write_lp(MP, "01_build")
set_objective_bendersMP!(MP, "System_Weighted_CVaR", inputs, settings; obj_weight = 0.3)
write_lp(MP, "02_weighted_cvar_0.3")
set_objective_bendersMP!(MP, "System_Expected", inputs, settings)
write_lp(MP, "03_system_expected")
extreme = Dict(1.0 => Dict("CVaR" => 30.0, "System Expected" => 20.0), 0.0 => Dict("CVaR" => 25.0, "System Expected" => 24.0))
budgets, constraint_dict = Dict(), Dict()
for (type, value) in (("Investment", 11.0), ("Expected", 12.0), ("CVaR", 13.0), ("System_CVaR", 14.0), ("System_Expected", 15.0), ("Transformed", 16.0))
    global budgets, constraint_dict
    budgets, constraint_dict = add_budget_constraint_bendersMP(MP, value, type, budgets; extreme_values = extreme, constraint_dict = constraint_dict)
end
budgets, constraint_dict = add_budget_constraint_bendersMP(MP, 17.0, "System_Weighted_CVaR", budgets; risk_aversion = 0.4, constraint_dict = constraint_dict)
write_lp(MP, "04_all_budgets")
for (i, type) in enumerate(("Investment", "Expected", "CVaR", "System_CVaR", "System_Expected", "Transformed", "System_Weighted_CVaR"))
    global budgets
    budgets = update_budget_constraint_bendersMP!(MP, 20.0 + i, type, budgets)
end
write_lp(MP, "05_budgets_updated")
open(io -> dump_value(io, "budgets", budgets), joinpath(OUT, "direct", "budgets.txt"), "w")
open(io -> println(io, sort(collect(keys(constraint_dict))), " ", sort([name(c) for c in values(constraint_dict)])), joinpath(OUT, "direct", "constraint_names.txt"), "w")

vectors = generate_weights(4, length(MP[:x]) + length(MP[:x_line]), "random", settings)
open(io -> foreach(v -> println(io, repr(v)), vectors), joinpath(OUT, "vectors.txt"), "w")
open(io -> foreach(v -> println(io, repr(v)), generate_weights(3, 5, "min/max", settings)), joinpath(OUT, "vectors.txt"), "a")
set_objective_bendersMP!(MP, "Capacity", inputs, settings; set_coeffs = vectors[1])
write_lp(MP, "06_capacity_objective")

@info("GOLDEN| direct solves")
MP = build_planning_model(inputs, settings; risk_aversion_weight = 0.5)
cut_pool = CutPool(settings)
anchors = Dict{Float64,Any}()
for (label, w, mapping) in (("Direct_w05", 0.5, false), ("Direct_w10", 1.0, false), ("Direct_w00", 0.0, false), ("Direct_w05_map", 0.5, true))
    set_objective_bendersMP!(MP, "System_Weighted_CVaR", inputs, settings; obj_weight = w)
    trim_cuts!(MP, cut_pool)
    out = benders_algorithm(inputs, settings, MP, SPs, label; mapping = mapping, risk_aversion_weight = w, cut_pool = cut_pool, solve_type = "Anchor", mga_vector = 0)
    @info(solve_line("Direct", label, out; pool_size = length(cut_pool.live) + n_archived(cut_pool), weight = w))
    dump_results(label * ".txt", out)
    mapping || (anchors[w] = out)
end
write_lp(MP, "07_after_anchors")
scale = settings["Scaling factor cost"]
extreme = Dict(w => Dict("CVaR" => o["CVaR"] / scale, "System Expected" => (o["Expected Value"] + o["MP"]["Inv_cost"]) / scale) for (w, o) in anchors)
transform_cvar = 1 / (extreme[1.0]["CVaR"] - extreme[0.0]["CVaR"])
transform_sys = 1 / (extreme[0.0]["System Expected"] - extreme[1.0]["System Expected"])
budget = transform_cvar * extreme[0.0]["CVaR"] + transform_sys * extreme[1.0]["System Expected"] + 1.0
budgets, _ = add_budget_constraint_bendersMP(MP, budget, "Transformed", Dict(); extreme_values = extreme)
for (i, (label, mapping)) in enumerate((("Direct_mga", false), ("Direct_mga_map", true)))
    set_objective_bendersMP!(MP, "Capacity", inputs, settings; set_coeffs = vectors[i])
    out = mga_benders(inputs, settings, MP, SPs, budgets, label; mapping = mapping, cut_pool = cut_pool, solve_type = "Budget", mga_vector = i)
    @info(solve_line("Direct", label, out; pool_size = length(cut_pool.live) + n_archived(cut_pool), budgets = budgets))
    dump_results(label * ".txt", out)
end
write_lp(MP, "08_after_mga")

#---------------------------------------------------------------------------------------------
# 2. The pareto driver: anchors, MGA with tightening and wing caps, GridFill, cut export
#---------------------------------------------------------------------------------------------

@info("GOLDEN| pareto driver")
settings = golden_settings()
inputs = load_input_data(INPUTS_FOLDER, settings)
SPs = build_all_subproblems(inputs, settings)
driver = joinpath(OUT, "driver")
summary = joinpath(driver, "Summary")
mkpath(summary)
returned_vectors = run_stochastic_exploration_risk_pareto(SPs, inputs, settings, joinpath(driver, "Cases"), summary;
    budget_settings = Dict("Budget type" => "Transformed", "Tighten budget" => true, "Tighten step size" => 0.25),
    cap_settings = Dict("Cap wings" => true, "Cap levels" => [1, 2]),
    mapping_settings = Dict("Mapping" => false),
    run_settings = Dict("Summary name" => "golden", "MGA vectors" => 3),
    sampling_settings = Dict("Method" => "GridFill", "Samples" => 12, "Batch size" => 4, "GridFill" => Dict("Cell size" => 0.1)),
    cut_export_settings = Dict("Export cuts" => true))
open(io -> foreach(v -> println(io, repr(v)), returned_vectors), joinpath(driver, "returned_vectors.txt"), "w")
dump_all_h5(driver)

#---------------------------------------------------------------------------------------------
# 3. run_base_mga: one-scenario cost-optimal solve and 1 MGA vector, scored on the stochastic set
#---------------------------------------------------------------------------------------------

@info("GOLDEN| base MGA")
settings["Risk aversion flag"] = false
base_settings = deepcopy(settings)
base_settings["Run settings"]["MGA vectors"] = 1
for source in ("Demand", "Gas", "Weather")
    base_settings["Scenarios"][source]["Count"] = 1
end
new_inputs = load_input_data(INPUTS_FOLDER, base_settings)
new_inputs["Full Demand scenario probabilities"] = inputs["Demand scenario probabilities"]
new_inputs["Full Gas price scenario probabilities"] = inputs["Gas price scenario probabilities"]
new_inputs["Full Weather scenario probabilities"] = inputs["Weather scenario probabilities"]
base = joinpath(OUT, "base_mga")
mkpath(joinpath(base, "Summary"))
run_base_mga(SPs, new_inputs, base_settings, joinpath(base, "Cases"), joinpath(base, "Summary"); budget_multiplier = 1.2, scenario = 0)
dump_all_h5(base)

@info("GOLDEN| done")
