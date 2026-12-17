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
        # One BLAS thread per worker: the workers already outnumber the cores, so a BLAS pool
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

# Every experiment entry point calls this first, so it also sets up the run's log output
# ("Log style", see src/results/Run_log.jl) before anything else prints.
function configure_parallel_workers!(settings::Dict)
    configure_run_output!(settings)
    if settings["Parallel flag"]
        desired_workers = haskey(settings, "Workers") ? settings["Workers"] : max(Sys.CPU_THREADS - 1, 1)
        wkers = nworkers() == 1 ? 0 : nworkers()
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

