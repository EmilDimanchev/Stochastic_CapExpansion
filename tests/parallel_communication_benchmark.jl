using Distributed, Printf, Statistics, Random

"""
What parallel masters spend on sending data between processes, with made-up data of the real sizes and no
solves: the main process, `n_workers` subproblem workers and one master. Defaults are the 16-zone Della case
(1,500 subproblems, 373 capacities); there, use the job's number of workers. What cuts cost within one
process is in tests/cut_bookkeeping_benchmark.jl.

  turn              take and give back the workers' turn (SubproblemTurn)
  round, direct     one round as run_subproblems_batch does it: the master calls each worker once
  round, channel    the same results sent one by one through a RemoteChannel on the main process
  cuts, pack / send / take in   copy cuts to another process's pool, per 1,000 (a master's starting pool, or
                    a job's new cuts)

Usage: include("experiments/MGA_Tests.jl"); include("tests/parallel_communication_benchmark.jl")
       parallel_communication_benchmark()
"""
function parallel_communication_benchmark(; n_workers::Int = 5, n_subproblems::Int = 1500, n_capacities::Int = 373, n_packet::Int = 5000, rounds::Int = 20)
    added = addprocs(n_workers + 1)
    try
        load_model_code!(added; files = [abspath(@__FILE__)])
        pids, master = added[1:n_workers], added[end]
        per_worker = n_subproblems ÷ n_workers
        foreach(pid -> remotecall_wait(_bench_set_results!, pid, per_worker, n_capacities), pids)
        token = RemoteChannel(() -> Channel{Bool}(1), pids[1]); put!(token, true)
        channel = RemoteChannel(() -> Channel{Any}(n_subproblems), 1)
        run(f, n) = 1000 * remotecall_fetch(f, master, token, pids, channel, per_worker, n_capacities, n)
        foreach(f -> run(f, 2), (_bench_turn, _bench_direct, _bench_channel))     # once for compilation
        @printf("turn                 %8.2f ms\n", run(_bench_turn, rounds))
        @printf("round, direct        %8.2f ms  (%.1f MB from %d workers)\n", run(_bench_direct, rounds), n_subproblems*n_capacities*8/1e6, n_workers)
        @printf("round, channel       %8.2f ms  (%d results through the main process)\n", run(_bench_channel, rounds), n_subproblems)
        packet = _bench_packet(n_packet, n_capacities, n_subproblems)
        t = minimum(@elapsed(remotecall_wait(_bench_keep!, master, packet)) for _ in 1:4)
        @printf("cuts, send           %8.2f ms per 1,000 (%.1f MB)\n", 1000t/(n_packet/1000), Base.summarysize(packet)/1e6/(n_packet/1000))
        settings = load_settings(joinpath("inputs", "Inputs_2z_7tech"))
        MP = Model()
        @variable(MP, x[1:n_capacities]); @variable(MP, x_line[1:0]); @variable(MP, alpha[1:n_subproblems])
        pack_time, take_in_time = 0.0, 0.0
        for _ in 1:2    # the first time includes compilation
            pool = CutPool(settings)
            take_in_time = @elapsed absorb_cuts!(pool, MP, packet)
            pack_time = @elapsed pack_cuts(pool, MP, packet.names)
        end
        @printf("cuts, take in        %8.2f ms per 1,000\n", 1000take_in_time/(n_packet/1000))
        @printf("cuts, pack           %8.2f ms per 1,000\n", 1000pack_time/(n_packet/1000))
    finally
        rmprocs(added)
    end
end

# What a worker returns for one subproblem in a Benders iteration (write_subproblem_results, minimal payload)
_bench_result(d) = Dict{String,Any}("coeff" => 1, "SP objective" => 1e9*rand(), "capacity dual" => -1e4 .* rand(d), "line dual" => Float64[])
_bench_packet(n, d, n_sub) = CutPacket(rand(n*d), rand(1:n_sub, n), ones(n), rand(n), ["optimality_cut_bench_$(i)_[1,1,1,1]" for i in 1:n],
                                                        fill((1, 1), n), Tuple{String,Int}[], 0, 1)

const _BENCH_STORE = Ref{Any}(nothing)
_bench_keep!(packet) = (_BENCH_STORE[] = packet; nothing)
_bench_set_results!(n, d) = (_BENCH_STORE[] = [_bench_result(d) for _ in 1:n]; nothing)
_bench_results(x) = _BENCH_STORE[]
_bench_put!(channel) = foreach(r -> put!(channel, r), _BENCH_STORE[])

# Each returns the median seconds of one exchange, measured on the master process
_bench_turn(token, pids, channel, n, d, rounds) = median(@elapsed((take!(token); put!(token, true))) for _ in 1:10rounds)
function _bench_direct(token, pids, channel, n, d, rounds)
    x = rand(d)
    return median(@elapsed(@sync(for pid in pids
        @async remotecall_fetch(_bench_results, pid, x)
    end)) for _ in 1:rounds)
end
function _bench_channel(token, pids, channel, n, d, rounds)
    return median(@elapsed(begin
        foreach(pid -> remote_do(_bench_put!, pid, channel), pids)
        for _ in 1:n*length(pids)
            take!(channel)
        end
    end) for _ in 1:rounds)
end
