using Printf, Statistics, Random

"""
What a Benders iteration spends on moving cuts around, with made-up cuts of the real size and no subproblem
solves. Defaults are the 16-zone Della case (1,500 subproblems, 373 capacities). The master only holds
cuts and isn't solved, so the solver's own time to take in or delete rows isn't included.

  unpack    a round's subproblem results to the arrays the cuts are built from
  create    one round's cuts as rows of the master (add_optimality_cuts!)
  archive   move cuts from the master to the pool's archive (_archive!)
  restore   and back (_restore!)
  scan      check every archived cut for violation; separate! does this several times an iteration

Usage: include("experiments/MGA_Tests.jl"); include("tests/cut_bookkeeping_benchmark.jl")
       cut_bookkeeping_benchmark()
"""
function cut_bookkeeping_benchmark(; scenarios::NTuple{3,Int} = (5, 5, 5), n_blocks::Int = 12, n_capacities::Int = 373, n_archive::Int = 50_000, repeats::Int = 5)
    settings = load_settings(joinpath("inputs", "Inputs_2z_7tech"))
    n_subproblems = prod(scenarios)*n_blocks
    MP = Model()
    @variable(MP, x[1:n_capacities]); @variable(MP, x_line[1:0]); @variable(MP, alpha[1:scenarios[1], 1:scenarios[2], 1:scenarios[3], 1:n_blocks])
    pool = CutPool(settings)
    show(label, seconds, note = "") = @printf("%-20s %8.2f ms  %s\n", label, 1000*seconds, note)
    typical(f) = (f(); median(@elapsed(f()) for _ in 1:repeats))

    results = [_bench_result(n_capacities) for s in 1:scenarios[1], f in 1:scenarios[2], k in 1:scenarios[3], b in 1:n_blocks]
    unpack() = block_cut_terms(merge_block_results(results))
    show("unpack", typical(unpack), "a round's results")
    t, x̂, iteration = unpack(), rand(n_capacities), Ref(0)
    create() = add_cuts!(pool, add_optimality_cuts!(MP, t.objective, t.capacity_dual, t.line_dual, x̂, Float64[], t.coeff, nothing, settings, iteration[] += 1, "bench"))
    show("create", typical(create), "$n_subproblems cuts")
    batches = [collect(keys(pool.live))[i*n_subproblems+1:(i+1)*n_subproblems] for i in 0:repeats]
    times = [@elapsed(_archive!(pool, MP, batch)) for batch in batches]
    show("archive", median(times[2:end]), "$n_subproblems cuts")
    while length(pool.names) < n_archive            # fill the archive for the scan
        create()
        _archive!(pool, MP, collect(keys(pool.live)))
    end
    times = [@elapsed(_restore!(pool, MP, [pool.colof[n] for n in batch])) for batch in batches]
    show("restore", median(times[2:end]), "$n_subproblems cuts")
    X, estimates = rand(n_capacities), rand(n_subproblems)
    show("scan", typical(() -> archive_violations(pool, X, estimates)), "$(length(pool.names)) archived cuts, $(LinearAlgebra.BLAS.get_num_threads()) BLAS thread(s)")
    return nothing
end

# What a worker returns for one subproblem in a Benders iteration (write_subproblem_results, minimal payload)
_bench_result(d) = Dict{String,Any}("coeff" => 1, "SP objective" => 1e9*rand(), "capacity dual" => -1e4 .* rand(d), "line dual" => Float64[])
