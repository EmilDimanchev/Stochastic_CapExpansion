using Test

"""
Tests that a run starts no more workers than its Slurm job has cores (target_workers, src/model/benders/worker_setup.jl).
Workers: 64 in settings_della.yaml used to put two workers on each core of the 32-core blend evaluations.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/worker_count_tests.jl")
"""

isdefined(Main, :target_workers) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

@testset "Workers are capped at the job's cores" begin
    slurm(cores) = Dict("SLURM_CPUS_PER_TASK" => string(cores))
    @test target_workers(Dict("Workers" => 64), slurm(32)) == 32          # blend evaluations: 32 cores
    @test target_workers(Dict("Workers" => 64), slurm(64)) == 64          # GridFill: 64 cores, unchanged
    @test target_workers(Dict("Workers" => 8), slurm(32)) == 8            # fewer workers than cores, unchanged
    @test target_workers(Dict("Workers" => 64), Dict{String,String}()) == 64   # not in a Slurm job: the setting
    @test target_workers(Dict{String,Any}(), slurm(32)) == 31             # no setting: one core left for main
    @test target_workers(Dict{String,Any}(), Dict{String,String}()) == max(Sys.CPU_THREADS - 1, 1)
    @test allocated_cores(Dict("SLURM_CPUS_PER_TASK" => "")) === nothing
    @test allocated_cores(Dict("SLURM_CPUS_PER_TASK" => "abc")) === nothing
    # The Della profile of both cases, as the blend evaluations run it
    for case in ("Inputs_2z_7tech", "Inputs_16z_GenX")
        settings = load_settings(joinpath(@__DIR__, "..", "inputs", case); profile = "della")
        @test target_workers(settings, slurm(32)) == min(settings["Workers"], 32)
    end
end
