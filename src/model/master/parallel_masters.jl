export run_jobs_on_masters!

#============================

Parallel masters: several Benders solves at once, on one set of subproblem workers

  main process     hands out jobs (a job is one or more solves done in a row), collects their cuts
  N masters        one extra process each, with its own master problem and cut pool, running whole jobs
  subproblem       the same workers as always, holding the same models. The masters take turns: one
  workers          master's whole round (every worker on that master's plan) at a time (SubproblemTurn)

The gain is overlap: while one master solves its master problem, the workers run another master's round.
A solve's own iterations aren't any faster, and when subproblem rounds take much longer than master
solves the masters mostly wait for each other.

This file knows nothing about what a job does. The caller passes a function that runs one and one that
prepares a master process for it; the MGA directions (experiments/mga/parallel_mga.jl) are the only use so far.

Cuts stay valid whatever the master's objective or budget is. Each master starts from a copy of the main
process's pool, with the same seed set. After each job its new cuts go to the main process's pool, and
those that bound also go to the other masters, at the start of their next job (cut_exchange.jl).

Flow, with the process each function runs on:
  run_jobs_on_masters!     main     start the processes, hand out jobs, collect cuts, stop the processes
  start_parallel_master!   master   build the master problem, its cut pool and the caller's context
  run_parallel_job!        master   take in the others' cuts, run one job, return its new cuts

Communication. A round goes straight between a master and the workers, one call and one reply per worker;
the main process isn't involved. Only the turn itself is a RemoteChannel, holding a single flag, and it lives
on a subproblem worker: on the main process it would wait whenever that one is writing the Summary or
taking in cuts. Sending results through a RemoteChannel would move each one twice (to the process that
owns the channel, then to the master). tests/parallel_communication_benchmark.jl measures all of this.

The master processes exist only during run_jobs_on_masters!, so everywhere else workers() is the
subproblem workers.

==============================#

# What a master process keeps between jobs
struct ParallelMaster
    MP::Model
    cut_pool::CutPool
    context                         # whatever the caller's make_context returned
    shared_names::Set{String}       # cuts the main process already has
end
const PARALLEL_MASTER = Ref{Union{ParallelMaster, Nothing}}(nothing)

#---- On a master process -------------------------------------------------------------------

# logger: a ForwardingLogger (Run_log.jl, loaded after this file, so not annotated)
function start_parallel_master!(number::Int, logger, inputs::Dict, settings::Dict, SPs::SubproblemSet, snapshot::PoolSnapshot, make_context, context_args)
    global_logger(logger)
    LinearAlgebra.BLAS.set_num_threads(max(master_settings(settings)["Threads"], 1))     # for checking the cut archive, between master solves
    MP = build_planning_model(inputs, settings; risk_aversion_weight = settings["Risk aversion weight"])
    pool = pool_from_snapshot(snapshot, MP, settings)
    context = make_context(MP, pool, SPs, inputs, settings, context_args...)
    PARALLEL_MASTER[] = ParallelMaster(MP, pool, context, Set(snapshot.cuts.names))
    @info("Master $number ready: $(n_archived(pool)) cuts to start from, $(master_settings(settings)["Threads"]) solver thread(s)")
    return nothing
end

# Runs one job. `incoming`: packets of other masters' cuts. Returns a packet with the job's new cuts, and
# the names of those that bound during it.
function run_parallel_job!(run_job, job::Tuple, incoming::Vector{CutPacket})
    master = PARALLEL_MASTER[]
    pool, MP = master.cut_pool, master.MP
    for packet in incoming
        n_added = absorb_cuts!(pool, MP, packet)
        union!(master.shared_names, packet.names)
        log_detail("Took in $n_added cuts from another master")
    end
    clock_start = pool.clock
    run_job(master.context, job...)
    packet = pack_cuts(pool, MP, filter(!in(master.shared_names), pool_cut_names(pool)); clock_start = clock_start)
    union!(master.shared_names, packet.names)
    bound = Set(n for (n, _) in packet.bound)
    return packet, filter(in(bound), packet.names)
end

#---- On the main process -------------------------------------------------------------------

# The next job for master m: the first in its own queue, else the last in the longest one, else nothing
function next_job!(queues::Vector{Vector{Int}}, m::Int)
    isempty(queues[m]) || return popfirst!(queues[m])
    longest = argmax(length.(queues))
    return isempty(queues[longest]) ? nothing : pop!(queues[longest])
end

"""
    run_jobs_on_masters!(run_job, jobs, queues, cut_pool, MP, SPs, inputs, settings; make_context, context_args, files, on_finished)

Runs every job in `jobs` on length(queues) new master processes, sharing the subproblem workers that hold
SPs, and adds the cuts they find to `cut_pool`, the main process's pool on `MP`.

- `queues`: one list of positions in `jobs` per master. A master whose own list is done takes jobs from the
  end of the longest one left.
- `make_context(MP, cut_pool, SPs, inputs, settings, context_args...)`: called once on each master process,
  on its own MP, pool and (shared) SPs.
- `run_job(context, job...)`: runs a job (a Tuple) on a master process, solving on the context's MP, pool
  and SPs. Its return value is dropped, so it has to send its results where they belong.
- `files`: absolute paths to include on the master processes, for functions that aren't in src/.
- `on_finished(position)`: called on the main process after each job, once its cuts are in `cut_pool`.

The functions have to be named ones the master processes have too (from src/ or `files`). Each master solves
with "Threads per MGA master" threads. If a job throws or a process dies, no new jobs are handed out, the
other masters stop at their next subproblem round, and the error is thrown here.
"""
function run_jobs_on_masters!(run_job, jobs::AbstractVector{<:Tuple}, queues::Vector{Vector{Int}}, cut_pool::CutPool, MP::Model, SPs::SubproblemSet,
        inputs::Dict, settings::Dict; make_context, context_args::Tuple = (), files::Vector{String} = String[], on_finished = _ -> nothing)
    on_workers(SPs) || error("\"MGA masters\" > 1 needs the subproblems on workers: turn \"Parallel flag\" on and use more than one scenario.")
    queues = deepcopy(queues)
    sort(reduce(vcat, queues)) == 1:length(jobs) || error("run_jobs_on_masters!: the queues must hold every job exactly once.")
    threads = master_settings(settings)["Threads per MGA master"]
    master_process_settings = merge_settings_profile(settings, Dict(MASTER_SETTINGS => Dict("Threads" => threads)))
    token = RemoteChannel(() -> Channel{Bool}(1), minimum(keys(SPs.owners)))   # on a worker, see the top of this file
    put!(token, true)
    failure = Ref{Any}(nothing)     # the first error and its backtrace
    pool_lock = ReentrantLock()
    pids = Int[]
    try
        t_start = @elapsed begin
            append!(pids, addprocs(length(queues)))
            load_model_code!(pids; files = files)
            snapshot = snapshot_pool(cut_pool, MP)
            @sync for (m, pid) in enumerate(pids)
                @async remotecall_wait(start_parallel_master!, pid, m, ForwardingLogger("M$m"), inputs, master_process_settings,
                                       shared_subproblems(SPs, SubproblemTurn(token)), snapshot, make_context, context_args)
            end
        end
        @info("$(length(pids)) masters started in $(round(t_start; digits = 1)) s (processes $(join(pids, ", ")))")

        incoming = [CutPacket[] for _ in pids]      # other masters' cuts waiting for each master's next job
        @sync for (m, pid) in enumerate(pids)
            @async try
                while (i = next_job!(queues, m)) !== nothing
                    packets, incoming[m] = incoming[m], CutPacket[]
                    packet, bound = remotecall_fetch(run_parallel_job!, pid, run_job, jobs[i], packets)
                    lock(pool_lock) do
                        trim_cuts!(MP, cut_pool)
                        absorb_cuts!(cut_pool, MP, packet)
                        on_finished(i)
                    end
                    shared = select_cuts(packet, Set(bound))
                    foreach(other -> push!(incoming[other], shared), setdiff(eachindex(pids), m))
                end
            catch e
                # Stop the others too: no new jobs, and no waiting for a turn that may never come. Their
                # own errors are a consequence of that, so only the first one is reported.
                failure[] === nothing && (failure[] = (e, catch_backtrace()))
                foreach(empty!, queues)
                close(token)
            end
        end
        if failure[] !== nothing
            @error("A parallel master failed; the others were stopped", exception = failure[])
            throw(failure[][1])
        end
    finally
        isempty(pids) || rmprocs(pids)
    end
    return nothing
end
