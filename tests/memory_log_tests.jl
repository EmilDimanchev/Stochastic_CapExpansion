using Test
using Distributed

"""
Unit tests for log_memory_status (src/results/Memory_log.jl).

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  test_memory_log_units()
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Memory log" begin
    @testset "Main process only" begin
        r = log_memory_status("unit test, main only"; include_workers = false)
        @test r.main.rss > 0 && r.main.peak_rss > 0 && r.main.live > 0
        @test isempty(r.workers) && r.worker_rss_total == 0
        r2 = log_memory_status("unit test, second call"; include_workers = false)
        @test 0 <= r2.gc_share <= 1           # share of wall time since the first call
    end

    @testset "With workers" begin
        added = nworkers() < 2 || workers() == [myid()] ? addprocs(2) : Int[]
        try
            configure_parallel_workers!(Dict{String,Any}("Parallel flag" => true, "Workers" => nworkers()))
            @test all(remotecall_fetch(() -> LinearAlgebra.BLAS.get_num_threads(), pid) == 1 for pid in workers())
            r = log_memory_status("unit test, with workers")
            @test length(r.workers) == nworkers() == length(r.pids)
            @test all(m.rss > 0 && m.live > 0 && 0 < m.private <= m.rss for m in r.workers)
            @test r.worker_rss_total == sum(m.private for m in r.workers)     # the line reports private RSS
            @test release_freed_memory!() >= 0                                 # every process collects (and trims on Linux)
            @test r.worker_rss_total >= r.worker_rss_max > 0
            @test r.worker_rss_max_pid in workers()
        finally
            isempty(added) || rmprocs(added)
        end
    end

    @testset "Allocation-gated forced GC" begin
        added = nworkers() < 2 || workers() == [myid()] ? addprocs(2) : Int[]
        try
            configure_parallel_workers!(Dict{String,Any}("Parallel flag" => true, "Workers" => nworkers()))
            @test gc_all_processes!(Dict{String,Any}()) == nprocs()                                   # unset: always
            @test gc_all_processes!(Dict{String,Any}("Worker GC threshold MB" => nothing)) == nprocs()
            gated = Dict{String,Any}("Worker GC threshold MB" => 64)
            gc_all_processes!(Dict{String,Any}())                                                     # reset the counters
            @test gc_all_processes!(gated) == 0                                                       # nothing allocated since
            junk = [zeros(10^6) for _ in 1:10]                                                        # 80 MB on the main process
            junk = nothing
            @test gc_all_processes!(gated) == 1                                                       # only main collects
            remotecall_wait(() -> (global _gc_test_junk = [zeros(10^6) for _ in 1:10]; _gc_test_junk = nothing; nothing), workers()[1])
            @test gc_all_processes!(gated) == 1                                                       # only that worker
            @test gc_all_processes!(gated) == 0
        finally
            isempty(added) || rmprocs(added)
        end
    end

    @testset "Job memory from a fake cgroup tree" begin
        root = mktempdir()
        # cgroup v2, Slurm-like: the limit is on the job, the process sits in a task below it
        job = joinpath(root, "system.slice", "slurmstepd.scope", "job_1")
        task = joinpath(job, "step_batch", "user", "task_0")
        mkpath(task)
        write(joinpath(root, "cgroup.controllers"), "cpu memory\n")
        write(joinpath(job, "memory.max"), "737726054400\n"); write(joinpath(job, "memory.current"), "438086664192\n")
        write(joinpath(task, "memory.max"), "max\n");         write(joinpath(task, "memory.current"), "400000000000\n")
        self = joinpath(root, "self_cgroup"); write(self, "0::/system.slice/slurmstepd.scope/job_1/step_batch/user/task_0\n")
        m = job_memory(; cgroup_root = root, self_cgroup = self)
        @test m.limit == 737726054400 && m.current == 438086664192 && m.path == job
        # A tighter limit lower down wins
        write(joinpath(task, "memory.max"), "500000000000\n")
        @test job_memory(; cgroup_root = root, self_cgroup = self).limit == 500000000000
        # No limit anywhere, or no cgroup file: nothing
        write(joinpath(task, "memory.max"), "max\n"); write(joinpath(job, "memory.max"), "max\n")
        @test job_memory(; cgroup_root = root, self_cgroup = self) === nothing
        @test job_memory(; cgroup_root = root, self_cgroup = joinpath(root, "missing")) === nothing

        # cgroup v1 memory controller
        root1 = mktempdir()
        j1 = joinpath(root1, "memory", "slurm", "uid_1", "job_2"); mkpath(joinpath(j1, "step_batch"))
        write(joinpath(j1, "memory.limit_in_bytes"), "1073741824\n"); write(joinpath(j1, "memory.usage_in_bytes"), "536870912\n")
        write(joinpath(j1, "step_batch", "memory.limit_in_bytes"), "9223372036854771712\n"); write(joinpath(j1, "step_batch", "memory.usage_in_bytes"), "1\n")
        self1 = joinpath(root1, "self_cgroup"); write(self1, "5:cpuset:/slurm\n4:memory:/slurm/uid_1/job_2/step_batch\n")
        m1 = job_memory(; cgroup_root = root1, self_cgroup = self1)
        @test m1.limit == 1073741824 && m1.current == 536870912
    end

    @testset "Line format" begin
        buf = IOBuffer()
        Base.CoreLogging.with_logger(Base.CoreLogging.SimpleLogger(buf)) do
            log_memory_status("format check"; include_workers = false)
        end
        line = String(take!(buf))
        @test occursin("MEM|format check|main rss", line) && occursin("live", line)
        @test (occursin("|free ", line) || occursin("|job ", line)) && occursin("main GC", line)
    end
end
