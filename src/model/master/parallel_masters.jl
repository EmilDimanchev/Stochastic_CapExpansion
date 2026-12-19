export run_jobs_on_masters!, start_masters, stop_masters!, with_masters, update_masters!, share_pool!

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
  start_masters            main     start the processes; on each, start_parallel_master!
  start_parallel_master!   master   build the master problem, its cut pool and the caller's context
  run_jobs_on_masters!     main     hand out one batch of jobs, collect their cuts (repeatable, e.g. once per guided MGA round)
  run_parallel_job!        master   take in the others' cuts, run one job, return its new cuts
  update_masters!          main     change every master's context (e.g. add the MGA budget once the anchors are known)
  share_pool!              main     send each master the main pool's cuts it doesn't have
  stop_masters!            main     stop the processes
A master keeps its master problem, pool and context from one batch to the next, and cuts another master
found late in a batch reach it at its first job of the next.

Communication. A round goes straight between a master and the workers, one call and one reply per worker;
the main process isn't involved. Only the turn itself is a RemoteChannel, holding a single flag, and it lives
on a subproblem worker: on the main process it would wait whenever that one is writing the Summary or
taking in cuts. Sending results through a RemoteChannel would move each one twice (to the process that
owns the channel, then to the master). tests/parallel_communication_benchmark.jl measures all of this.

The master processes exist only from start_masters to stop_masters!; in between, workers() includes
them, so code that hands work to workers() must not run then (coverage takes the subproblem workers by pid).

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

# The master processes, as the main process keeps them from start_masters to stop_masters!. Several
# batches of jobs (run_jobs_on_masters!) can run on them in turn, e.g. guided MGA's rounds; each master
# keeps its master problem, cut pool and context in between.
mutable struct MasterSet
    pids::Vector{Int}
    token::RemoteChannel{Channel{Bool}}
    incoming::Vector{Vector{CutPacket}}     # other masters' cuts waiting for each master's next job, kept between batches
    known::Vector{Set{String}}              # cuts each master has or will get with its next job (share_pool!)
    failed::Bool                            # a job failed and the turn was closed: no more batches
end

# The next job for master m: the first in its own queue, else the last in the longest one, else nothing
function next_job!(queues::Vector{Vector{Int}}, m::Int)
    isempty(queues[m]) || return popfirst!(queues[m])
    longest = argmax(length.(queues))
    return isempty(queues[longest]) ? nothing : pop!(queues[longest])
end

_check_queues(queues, n_jobs) = sort(reduce(vcat, queues; init = Int[])) == 1:n_jobs ||
    error("run_jobs_on_masters!: the queues must hold every job exactly once.")

"""
    start_masters(n, cut_pool, MP, SPs, inputs, settings; make_context, context_args, files)

Starts `n` master processes that share the subproblem workers holding SPs, each from a copy of
`cut_pool` (the main process's pool on `MP`). Run jobs on them with run_jobs_on_masters!, as many
batches as needed, and stop them with stop_masters! (or use with_masters).

- `make_context(MP, cut_pool, SPs, inputs, settings, context_args...)`: called once on each master process,
  on its own MP, pool and (shared) SPs.
- `files`: absolute paths to include on the master processes, for functions that aren't in src/.

Each master solves with "Threads per MGA master" threads.
"""
function start_masters(n::Int, cut_pool::CutPool, MP::Model, SPs::SubproblemSet, inputs::Dict, settings::Dict;
        make_context, context_args::Tuple = (), files::Vector{String} = String[])
    on_workers(SPs) || error("\"MGA masters\" > 1 needs the subproblems on workers: turn \"Parallel flag\" on and use more than one scenario.")
    threads = master_settings(settings)["Threads per MGA master"]
    master_process_settings = merge_settings_profile(settings, Dict(MASTER_SETTINGS => Dict("Threads" => threads)))
    token = RemoteChannel(() -> Channel{Bool}(1), minimum(keys(SPs.owners)))   # on a worker, see the top of this file
    put!(token, true)
    masters = MasterSet(Int[], token, [CutPacket[] for _ in 1:n], [Set{String}() for _ in 1:n], false)
    try
        t_start = @elapsed begin
            append!(masters.pids, addprocs(n))
            load_model_code!(masters.pids; files = files)
            snapshot = snapshot_pool(cut_pool, MP)
            foreach(known -> union!(known, snapshot.cuts.names), masters.known)
            @sync for (m, pid) in enumerate(masters.pids)
                @async remotecall_wait(start_parallel_master!, pid, m, ForwardingLogger("M$m"), inputs, master_process_settings,
                                       shared_subproblems(SPs, SubproblemTurn(token)), snapshot, make_context, context_args)
            end
        end
        @info("$n masters started in $(round(t_start; digits = 1)) s (processes $(join(masters.pids, ", ")))")
    catch
        stop_masters!(masters)
        rethrow()
    end
    return masters
end

# Ends the master processes, and with them their master problems and pools. Safe to call twice.
function stop_masters!(masters::MasterSet)
    isempty(masters.pids) && return nothing
    rmprocs(masters.pids)
    log_detail("Stopped masters (processes $(join(masters.pids, ", ")))")
    empty!(masters.pids)
    foreach(empty!, masters.incoming)
    foreach(empty!, masters.known)
    return nothing
end

# f(context, args...) on every master, on what its make_context returned: for what is known only after
# the masters started (the MGA budget, once the anchors are solved)
function update_masters!(f, masters::MasterSet, args...)
    @sync for pid in masters.pids
        @async remotecall_wait(_update_master!, pid, f, args)
    end
    return nothing
end
_update_master!(f, args) = (f(PARALLEL_MASTER[].context, args...); nothing)

# Gives every master the cuts of `cut_pool` (the main process's pool on MP) it doesn't have, at the start
# of its next job. Between jobs a master gets only the cuts that bound for another master; this brings it
# the rest, as a fresh start from the main pool would (e.g. between the anchors and the MGA directions,
# whose objectives differ most). The stamps keep their order on the main pool's clock (absorb_cuts!).
function share_pool!(masters::MasterSet, cut_pool::CutPool, MP::Model)
    names = pool_cut_names(cut_pool)
    for m in eachindex(masters.pids)
        lacking = filter(!in(masters.known[m]), names)
        isempty(lacking) && continue
        packet = pack_cuts(cut_pool, MP, lacking)
        wanted = Set(lacking)
        push!(masters.incoming[m], CutPacket(packet.slopes, packet.alpha_of, packet.alpha_coeff, packet.b, packet.names, packet.stats,
                                             filter(b -> b[1] in wanted, packet.bound), packet.clock_start, packet.clock_end))
        union!(masters.known[m], lacking)
        log_detail("Master $m gets $(length(lacking)) cuts of the main pool at its next job")
    end
    return nothing
end

# f(masters) on masters from start_masters (same arguments), stopped afterwards whatever happens
function with_masters(f, n::Int, cut_pool::CutPool, MP::Model, SPs::SubproblemSet, inputs::Dict, settings::Dict; kwargs...)
    masters = start_masters(n, cut_pool, MP, SPs, inputs, settings; kwargs...)
    try
        return f(masters)
    finally
        stop_masters!(masters)
    end
end

"""
    run_jobs_on_masters!(run_job, jobs, queues, masters, cut_pool, MP; on_finished)

Runs every job in `jobs` on the running `masters` (start_masters) and adds the cuts they find to
`cut_pool`, the main process's pool on `MP`. Returns once every job is done; the masters keep running.

- `queues`: one list of positions in `jobs` per master. A master whose own list is done takes jobs from the
  end of the longest one left.
- `run_job(context, job...)`: runs a job (a Tuple) on a master process, solving on the context's MP, pool
  and SPs. Its return value is dropped, so it has to send its results where they belong.
- `on_finished(position)`: called on the main process after each job, once its cuts are in `cut_pool`.

`run_job` has to be a named function the master processes have too (from src/ or start_masters' `files`).
If a job throws or a process dies, no new jobs are handed out, the other masters stop at their next
subproblem round, and the error is thrown here; the masters can't run another batch after that.
"""
function run_jobs_on_masters!(run_job, jobs::AbstractVector{<:Tuple}, queues::Vector{Vector{Int}}, masters::MasterSet, cut_pool::CutPool, MP::Model;
        on_finished = _ -> nothing)
    masters.failed && error("run_jobs_on_masters!: a job on these masters failed earlier; start new ones.")
    isempty(masters.pids) && error("run_jobs_on_masters!: these masters were stopped.")
    length(queues) == length(masters.pids) || error("run_jobs_on_masters!: $(length(queues)) queues for $(length(masters.pids)) masters.")
    _check_queues(queues, length(jobs))
    queues = deepcopy(queues)
    pids, incoming = masters.pids, masters.incoming
    failure = Ref{Any}(nothing)     # the first error and its backtrace
    pool_lock = ReentrantLock()
    @sync for (m, pid) in enumerate(pids)
        @async try
            while (i = next_job!(queues, m)) !== nothing
                packets, incoming[m] = incoming[m], CutPacket[]
                packet, bound = remotecall_fetch(run_parallel_job!, pid, run_job, jobs[i], packets)
                union!(masters.known[m], packet.names)
                lock(pool_lock) do
                    trim_cuts!(MP, cut_pool)
                    absorb_cuts!(cut_pool, MP, packet)
                    on_finished(i)
                end
                shared = select_cuts(packet, Set(bound))
                for other in setdiff(eachindex(pids), m)
                    push!(incoming[other], shared)
                    union!(masters.known[other], shared.names)
                end
            end
        catch e
            # Stop the others too: no new jobs, and no waiting for a turn that may never come. Their
            # own errors are a consequence of that, so only the first one is reported.
            failure[] === nothing && (failure[] = (e, catch_backtrace()))
            masters.failed = true
            foreach(empty!, queues)
            close(masters.token)
        end
    end
    if failure[] !== nothing
        @error("A parallel master failed; the others were stopped", exception = failure[])
        throw(failure[][1])
    end
    return nothing
end

"""
    run_jobs_on_masters!(run_job, jobs, queues, cut_pool, MP, SPs, inputs, settings; make_context, context_args, files, on_finished)

One batch on length(queues) masters started for it and stopped afterwards: start_masters, then the
method above.
"""
function run_jobs_on_masters!(run_job, jobs::AbstractVector{<:Tuple}, queues::Vector{Vector{Int}}, cut_pool::CutPool, MP::Model, SPs::SubproblemSet,
        inputs::Dict, settings::Dict; make_context, context_args::Tuple = (), files::Vector{String} = String[], on_finished = _ -> nothing)
    _check_queues(queues, length(jobs))
    with_masters(length(queues), cut_pool, MP, SPs, inputs, settings; make_context = make_context, context_args = context_args, files = files) do masters
        run_jobs_on_masters!(run_job, jobs, queues, masters, cut_pool, MP; on_finished = on_finished)
    end
end
