export configure_parallel_workers!

#=========================

Starting the parallel processes and loading the model code on them

=========================#

# Loads the model code and the packages it uses on the processes `pids` (a no-op where it's loaded), then
# includes `files` (absolute paths) there
function load_model_code!(pids; files::Vector{String} = String[])
    project_root = abspath(joinpath(@__DIR__, "..", "..", ".."))
    init_expr = quote
        if !isdefined(Main, :Stochastic_CapExpansion)
            include(joinpath($project_root, "src", "Stochastic_CapExpansion.jl"))
        end
        using .Stochastic_CapExpansion
        using Revise, JuMP, Gurobi, HiGHS, Clarabel, DataFrames, CSV, YAML, Random, LinearAlgebra, Combinatorics, Dates, Distributions
        # One BLAS thread per worker: the workers already fill the cores, so a BLAS pool
        # in each one only adds threads that spin while waiting (seen as system CPU time).
        LinearAlgebra.BLAS.set_num_threads(1)
        nothing
    end
    @sync for pid in pids
        @async begin
            remotecall_wait(Core.eval, pid, Main, init_expr)
            isempty(files) || remotecall_wait(Core.eval, pid, Main, :(foreach(include, $files)))
        end
    end
end

# Cores the job was given: SLURM_CPUS_PER_TASK in a Slurm job, else nothing. Sys.CPU_THREADS isn't the job's
# share on Della: it sees the whole node (192 threads), whatever the job asked for.
function allocated_cores(env = ENV)
    cores = tryparse(Int, get(env, "SLURM_CPUS_PER_TASK", ""))
    return cores === nothing || cores < 1 ? nothing : cores
end

# Workers to run with: "Workers" (else one fewer than the threads seen), capped at the job's cores. Without the cap,
# Workers: 64 (settings_della.yaml) put two workers on each core of the 32-core blend evaluations.
function target_workers(settings::Dict, env = ENV)
    cores = allocated_cores(env)
    wanted = haskey(settings, "Workers") ? settings["Workers"] : max(something(cores, Sys.CPU_THREADS) - 1, 1)
    (cores === nothing || wanted <= cores) && return wanted
    log_detail("Workers: $wanted, but the job has $cores cores; running with $cores workers.")
    return cores
end

# Every experiment entry point calls this first, so it also sets up the run's log output
# ("Log style", see src/results/Run_log.jl) before anything else prints.
function configure_parallel_workers!(settings::Dict)
    configure_run_output!(settings)
    if settings["Parallel flag"]
        desired_workers = target_workers(settings)
        wkers = nworkers() == 1 ? 0 : nworkers()
        cores = allocated_cores()
        cores !== nothing && wkers > cores && @warn("$wkers workers were started (julia -p) on a job with $cores cores; " *
                                                    "lower -p to $cores or drop it, so each worker has a core.")
        if wkers < desired_workers
            println("Current workers: ", wkers, ". Adding ", desired_workers - wkers, " workers for parallel processing...")
            addprocs(desired_workers - wkers)
        end

        load_model_code!(workers())

        settings["Workers"] = nworkers()
        worker_blas = remotecall_fetch(() -> LinearAlgebra.BLAS.get_num_threads(), first(workers()))
        @info("Running with parallelization using $(nworkers()) distributed workers; BLAS threads: main $(LinearAlgebra.BLAS.get_num_threads()), worker $(worker_blas); CPU threads seen: $(Sys.CPU_THREADS)")
    else
        @info("Running without parallelization")
    end
end

