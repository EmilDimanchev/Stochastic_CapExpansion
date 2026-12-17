using Distributed, Printf

#==========================================================================================

Memory checkpoints for long cluster runs

log_memory_status(label) writes one line that starts with "MEM|" and then flushes stdout and
stderr. When Julia's output goes to a file (as under Slurm) both streams are block-buffered, so
without the flush the last part of the log is lost when the job is killed for running out of
memory, which is exactly the part that says where it was.

The line holds:
  - main process: current resident memory (RSS), its peak so far, and the Julia GC heap still in use (live)
  - workers: total and largest private RSS and live heap, with the pid of the largest, and the largest
    peak RSS so far (a stage's peak only shows up here, since the checkpoints run between stages).
    Private RSS leaves out shared pages: a worker's RSS also counts its mapping of GridFill's shared
    cut bank, which made the worker total ~1,100 GB while the job held ~700 GB. Main's RSS (which
    holds the shared segment once) plus the workers' private RSS roughly adds up to the job's memory.
  - the job's memory use and limit, from its cgroup (job_memory; under Slurm this is what the OOM
    killer compares), or, where there is no cgroup limit (laptop), free memory on the machine
  - main process GC time: cumulative, and its share of the wall time since the previous checkpoint

RSS is read from /proc/self/statm (Linux): resident pages, and resident minus shared pages for the
private figure. Elsewhere (macOS) both fall back to Sys.maxrss(), the peak rather than the current
value, and the line says "peak".

Worker figures need one remote call per worker, so only call this between stages, when the
workers are idle: a worker in the middle of a long solve answers only when it's done.

==========================================================================================#

const MEMORY_LOG_LAST = Ref((wall_ns = UInt64(0), gc_ns = 0))

# (rss bytes, private rss bytes, rss_is_peak, peak rss, GC live bytes) of the calling process
function process_memory()
    rss, peak = Sys.maxrss(), true
    private = rss
    try
        fields = split(read("/proc/self/statm", String))
        page = ccall(:getpagesize, Cint, ())
        rss = parse(Int, fields[2]) * page
        private = rss - parse(Int, fields[3]) * page    # field 3: resident shared pages (files, shared memory)
        peak = false
    catch
    end
    return (rss = Int(rss), private = Int(private), rss_is_peak = peak, peak_rss = Int(Sys.maxrss()), live = Int(Base.gc_live_bytes()))
end

gigabytes(bytes::Real) = bytes / 1024^3

# (current, limit, path) in bytes for the cgroup that limits this process's memory, or nothing
# when there is none (macOS, no limit set). Slurm puts the job in a cgroup whose limit is what the
# OOM killer enforces; Sys.free_memory() is the whole node and says nothing about it. The limit
# can sit on any ancestor of the process's own cgroup (Slurm sets it on the job, the process is in
# a step/task below it), so this walks up and takes the ancestor with the smallest limit, and that
# ancestor's usage. Reads cgroup v2 (RHEL 9, Della); falls back to the v1 memory controller.
function job_memory(; cgroup_root::AbstractString = "/sys/fs/cgroup", self_cgroup::AbstractString = "/proc/self/cgroup")
    try
        return _job_memory(cgroup_root, self_cgroup)
    catch
        return nothing    # a checkpoint must never fail the run
    end
end

# job_memory without its error guard, for tests with a fake cgroup tree
function _job_memory(cgroup_root, self_cgroup)
    isfile(self_cgroup) || return nothing
    lines = readlines(self_cgroup)
    v2 = findfirst(l -> startswith(l, "0::"), lines)
    v1 = findfirst(l -> occursin(r"^\d+:([^:]*,)?memory(,[^:]*)?:", l), lines)
    if v2 !== nothing && isfile(joinpath(cgroup_root, "cgroup.controllers"))
        base, rel = cgroup_root, split(lines[v2], ':'; limit = 3)[3]
        cur_file, max_file = "memory.current", "memory.max"
    elseif v1 !== nothing
        base, rel = joinpath(cgroup_root, "memory"), split(lines[v1], ':'; limit = 3)[3]
        cur_file, max_file = "memory.usage_in_bytes", "memory.limit_in_bytes"
    else
        return nothing
    end
    best = nothing
    dir = rstrip(joinpath(base, lstrip(rel, '/')), '/')
    while true
        lim = tryparse(Int, strip(something(tryread_string(joinpath(dir, max_file)), "")))   # "max" (v2 unlimited) -> nothing
        cur = tryparse(Int, strip(something(tryread_string(joinpath(dir, cur_file)), "")))
        if lim !== nothing && cur !== nothing && lim < 2^60 && (best === nothing || lim < best.limit)   # v1 "unlimited" is ~2^63
            best = (current = cur, limit = lim, path = dir)
        end
        (dir == rstrip(base, '/') || length(dir) <= length(base)) && break
        dir = dirname(dir)
    end
    return best
end

# A file's contents, or nothing if it doesn't exist
tryread_string(path) = isfile(path) ? read(path, String) : nothing

# Memory of every worker, gathered in parallel. Empty when there are no workers.
function worker_memory()
    pids = nprocs() > 1 ? workers() : Int[]
    mems = Vector{Any}(undef, length(pids))
    @sync for (i, pid) in enumerate(pids)
        @async mems[i] = remotecall_fetch(process_memory, pid)
    end
    return pids, mems
end

# Prints one MEM| line: main's RSS and live heap, the workers' private RSS and live heap (totals and
# maxima; left out when include_workers is false), the job's cgroup usage and limit (the node's free
# memory where there is no cgroup), and main's GC time, with its share of the time since the previous
# MEM| line. Flushes stdout and stderr, so the line survives an OOM kill. Returns the figures.
function log_memory_status(label::AbstractString; include_workers::Bool = true)
    main = process_memory()
    pids, mems = include_workers ? worker_memory() : (Int[], Any[])

    now_ns, gc_ns = time_ns(), Base.gc_num().total_time
    prev = MEMORY_LOG_LAST[]
    gc_share = prev.wall_ns == 0 ? NaN : (gc_ns - prev.gc_ns) / max(now_ns - prev.wall_ns, 1)
    since_s = prev.wall_ns == 0 ? NaN : (now_ns - prev.wall_ns) / 1e9
    MEMORY_LOG_LAST[] = (wall_ns = now_ns, gc_ns = gc_ns)

    peak_tag(m) = m.rss_is_peak ? " peak" : ""
    main_rss = main.rss_is_peak ? @sprintf("rss peak %.2f GB", gigabytes(main.rss)) :
                                  @sprintf("rss %.2f GB (peak %.2f GB)", gigabytes(main.rss), gigabytes(main.peak_rss))
    parts = [@sprintf("MEM|%s|main %s, live %.2f GB", label, main_rss, gigabytes(main.live))]
    w_rss_total = w_rss_max = w_live_total = w_live_max = 0
    w_rss_pid = 0
    if !isempty(mems)
        rss = [m.private for m in mems]
        live = [m.live for m in mems]
        w_rss_total, w_live_total = sum(rss), sum(live)
        i = argmax(rss)
        w_rss_max, w_rss_pid, w_live_max = rss[i], pids[i], maximum(live)
        w_peak_max = maximum(m.peak_rss for m in mems)
        push!(parts, @sprintf("%d workers: private rss%s total %.2f GB, max %.2f GB (pid %d), largest peak so far %.2f GB; live total %.2f GB, max %.2f GB",
                              length(pids), peak_tag(mems[i]), gigabytes(w_rss_total), gigabytes(w_rss_max), w_rss_pid,
                              gigabytes(w_peak_max), gigabytes(w_live_total), gigabytes(w_live_max)))
    end
    job = job_memory()
    push!(parts, job === nothing ? @sprintf("free %.1f GB", gigabytes(Sys.free_memory())) :
                                   @sprintf("job %.1f of %.1f GB", gigabytes(job.current), gigabytes(job.limit)))
    push!(parts, isnan(gc_share) ? @sprintf("main GC %.1f s total", gc_ns / 1e9) :
                                   @sprintf("main GC %.1f s total, %.0f%% of the last %.0f s", gc_ns / 1e9, 100 * gc_share, since_s))
    @info(join(parts, "|"))
    flush(stdout); flush(stderr)
    # worker_rss_*: private RSS (see the header)
    return (main = main, workers = mems, pids = pids, job = job, worker_rss_total = w_rss_total, worker_rss_max = w_rss_max,
            worker_rss_max_pid = w_rss_pid, worker_live_total = w_live_total, worker_live_max = w_live_max, gc_share = gc_share)
end

# Logs a solve output's size in memory (laptop log style only)
function log_result_memory!(label::String, output::Dict)
    size_mb = round(Base.summarysize(output) / 1024^2; digits = 2)
    log_detail("Approx memory for $(label): $(size_mb) MiB")
end

# Drops a Benders output's subproblem results and per-iteration payloads, once everything that needs
# them has been written
function release_heavy_payload!(output::Dict)
    for key in ("SPs", "SPs_eval", "All MP outputs per iteration", "All SP outputs per iteration")
        delete!(output, key)
    end
    GC.gc(false)
    return nothing
end
