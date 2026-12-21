using Test
using CSV, DataFrames, LinearAlgebra, Random, Statistics

"""
Tests of the direction spaces of the coverage measure (src/model/master/direction_space.jl): the
clustering of zones into regions, the technology-family groups, and directions drawn over them.
No solves; seconds.

Usage:
  julia --project=. tests/direction_space_tests.jl
or, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/direction_space_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))

# Symmetric link matrix from (zone, zone, strength) triples
function ds_links(Z, lines)
    links = zeros(Z, Z)
    for (a, b, s) in lines
        links[a, b] += s
        links[b, a] += s
    end
    return links
end

# The network part of `inputs` for a case folder, from its Network.csv
function ds_network(folder)
    lines = CSV.read(joinpath(@__DIR__, "..", "inputs", folder, "Network.csv"), DataFrame)
    zones = filter(n -> occursin(r"^z\d+$", n), names(lines))
    return Dict{String,Any}("Line capacities" => lines.Existing_capacity, "Max expansion" => lines.Max_expansion, "Zone map" => lines[:, zones])
end

# Best modularity over every partition of the zones into connected regions, by enumeration
function ds_best_modularity(links)
    best = -Inf
    function extend(region, z)
        if z > size(links, 1)
            all(r -> is_connected(links, findall(==(r), region)), unique(region)) && (best = max(best, modularity(links, region)))
            return
        end
        for r in 1:(maximum(region[1:z-1]; init = 0) + 1)
            region[z] = r
            extend(region, z + 1)
        end
    end
    extend(zeros(Int, size(links, 1)), 1)
    return best
end

@testset "Direction spaces" begin
    @testset "Regions: strongly tied zones go together" begin
        # Two triangles joined by one weak line
        links = ds_links(6, [(1, 2, 10.0), (2, 3, 10.0), (1, 3, 10.0), (4, 5, 10.0), (5, 6, 10.0), (4, 6, 10.0), (3, 4, 1.0)])
        @test network_regions(links) == [1, 1, 1, 2, 2, 2]
        @test network_regions(links; regions = 1) == ones(Int, 6)
        @test network_regions(links; regions = 6) == 1:6
        @test_throws ErrorException network_regions(links; regions = 7)
        # One line between two zones: nothing to separate. No lines: every zone alone
        @test network_regions(ds_links(2, [(1, 2, 5.0)])) == [1, 1]
        @test network_regions(zeros(3, 3)) == [1, 2, 3]
        @test_throws ErrorException network_regions(zeros(3, 3); regions = 1)
    end

    @testset "Regions are connected and near the best partition" begin
        rng = Xoshiro(1)
        shortfall = Float64[]
        for _ in 1:20
            lines = vcat([(z, rand(rng, 1:z-1), rand(rng)) for z in 2:8], [(a, b, rand(rng)) for a in 1:8 for b in a+1:8 if rand(rng) < 0.15])
            links = ds_links(8, lines)
            region = network_regions(links)
            @test all(r -> is_connected(links, findall(==(r), region)), unique(region))
            push!(shortfall, ds_best_modularity(links) - modularity(links, region))
        end
        @test all(shortfall .>= -1e-12)
        @test maximum(shortfall) < 0.05
    end

    @testset "The 16-zone network splits into 4 regions" begin
        links = zone_links(ds_network("Inputs_16z_GenX"))
        region = network_regions(links)
        # The best of 300 random restarts in a separate search (Dec 21, 2026), also the best normalized cut into 4
        @test [findall(==(r), region) for r in 1:maximum(region)] == [[1, 6, 14, 16], [2, 7, 8], [3, 5, 9, 11, 15], [4, 10, 12, 13]]
        across = sum(links[a, b] for a in 1:16, b in 1:16 if region[a] != region[b]) / sum(links)
        @test across < 0.2
    end

    # 3 zones in a row, z1-z2 strong, z2-z3 weak. Resources per zone: two solar tiers, offshore, gas CCS,
    # and hydro that can't change. The line z1-z2 can be expanded, z2-z3 can't.
    techs = ["Solar T1", "Solar T2", "Offshore fixed", "Gas CCS new", "Hydro"]
    resources = ["$t-z$z" for t in techs for z in 1:3]
    n = length(resources)
    inputs = Dict{String,Any}("Resources" => resources, "Number of lines" => 2, "Number of zones" => 3,
        "Resource zone map" => Float64[parse(Int, last(r)) == z for r in resources, z in 1:3], "Zone map" => [1 -1 0; 0 1 -1],
        "Capacity lower bounds" => [startswith(r, "Hydro") ? 5.0 : 0.0 for r in resources],
        "Capacity upper bounds" => [startswith(r, "Hydro") ? 5.0 : 100.0 for r in resources],
        "Line capacities" => [10.0, 1.0], "Max expansion" => [10.0, 0.0])

    @testset "Groups: families by region, only capacities that can change" begin
        g = region_family_groups(inputs, [1, 1, 2])
        @test Set(g.names) == Set(["solar R1", "solar R2", "offshore R1", "offshore R2", "ccs R1", "ccs R2", "line R1"])
        members(name) = findall(!=(0), g.A[:, findfirst(==(name), g.names)])
        @test resources[members("solar R1")] == ["Solar T1-z1", "Solar T1-z2", "Solar T2-z1", "Solar T2-z2"]
        @test members("line R1") == [n + 1]
        @test all(sum(g.A; dims = 2) .== [variable_capacities(inputs)[r] ? 1 : 0 for r in 1:n+2])
        @test direction_family("Gas CC new") == direction_family("Gas ST existing") == "gas"
        @test direction_family("Wind T1") == "wind"
        @test direction_family("Geothermal") == "geothermal"
        between = region_family_groups(merge(inputs, Dict("Max expansion" => [10.0, 5.0])), [1, 1, 2])
        @test "line R1-R2" in between.names
    end

    @testset "Grouped directions weigh totals; unspread groups get a scale" begin
        X = zeros(n + 2, 3)
        X[1, :] = [0, 40, 10]                 # solar R1 spreads 40 MW, offshore R1 10 MW, the line 6 MW; the rest nothing
        X[7, :] = [0, 0, 10]
        X[n + 1, :] = [6, 0, 0]
        cfg = Dict{String,Any}("Direction space" => "region-family", "Regions" => 2)
        space = direction_space(inputs, cfg, X)
        σ = Dict(zip(space.names, space.σ))
        @test σ["solar R1"] == 40 && σ["offshore R1"] == 10 && σ["line R1"] == 6
        @test σ["ccs R1"] == σ["solar R2"] == 25     # the median of the resource groups' spreads, not the line's
        D = random_directions(space, 5, Xoshiro(1))
        @test size(D) == (n + 2, 5)
        for A in eachcol(space.A)                  # one weight per group, none on fixed capacities
            @test all(allequal, eachcol(D[A .== 1, :]))
        end
        @test all(D[.!variable_capacities(inputs), :] .== 0)
        # In group units, the directions are unit vectors
        weights = [D[findfirst(==(1), space.A[:, g]), k] * space.σ[g] for g in eachindex(space.σ), k in 1:5]
        @test all(norm.(eachcol(weights)) .≈ 1)
        # A direction's value at a plan depends only on the group totals
        moved = copy(X[:, 2]); moved[1] -= 15; moved[5] += 15
        @test D' * moved ≈ D' * X[:, 2]
        @test_throws ErrorException direction_space(inputs, cfg, zeros(n + 2, 3))
        @test_throws ErrorException direction_space(inputs, merge(cfg, Dict("Direction space" => "zone")), X)

        # Single capacities: every one that can change has a weight, also those the anchors agree on
        single = direction_space(inputs, merge(cfg, Dict("Direction space" => "capacity")), X)
        can_change = variable_capacities(inputs)
        @test (single.σ .> 0) == can_change
        @test single.σ[1] == 40 && single.σ[7] == 10 && single.σ[n + 1] == 6      # their own spreads
        @test single.σ[2] == 25                                               # the median of the resources' spreads
        D = random_directions(single, 4, Xoshiro(2))
        @test all((D[r, :] .!= 0) == fill(can_change[r], 4) for r in axes(D, 1))
    end

    @testset "Scales: own spread, else the median of its kind up to its reach, else 0" begin
        is_line, wide = [false, false, false, false, true, true], fill(1000.0, 6)
        @test direction_scales([40.0, 0.0, 0.0, 10.0, 0.0, 6.0], [1000.0, 1000, 0, 1000, 1000, 1000], is_line) == [40, 25, 0, 10, 6, 6]
        # A spread left by the solve tolerance isn't a scale: just above 0 gives (nearly) the same as 0
        noisy = direction_scales([4000.0, 32.0, 3000.0, 2000.0, 0.0, 600.0], wide .* 1000, is_line)
        @test noisy[2] == median([4000, 32, 3000, 2000]) && noisy[[1, 3, 4]] == [4000, 3000, 2000]
        # A small fleet: its reach, not the median; its own spread when that is a fair part of its reach
        @test direction_scales([4000.0, 0.0, 30.0], [1e5, 50.0, 50.0], falses(3)) == [4000, 50, 30]
        # No line has a spread: the median over everything that has one
        @test direction_scales([40.0, 10.0, 0.0], fill(1000.0, 3), [false, false, true]) == [40, 10, 25]
        @test_throws ErrorException direction_scales([0.0, 40.0], [1.0, 0.0], [false, false])
    end

    @testset "Guided picks compare aims in group totals" begin
        # Capacities 1 and 2 form a group, 3 its own. Rows 1 and 2 reach the same totals through different members
        space = (A = [1.0 0; 1 0; 0 1], σ = [1.0, 1.0])
        report = (directions = DataFrame(Direction = 1:3, Sign = [1, 1, 1]), n_directions = 3, space = space, verified = (X = zeros(3, 1),),
                  outer_x = [5.0 0 0 0 0 0; 0 5 0 0 0 0; 0 0 5 0 0 0])
        @test guided_picks(report, 2).rows == [1, 3]
        @test guided_picks(merge(report, (space = (A = I, σ = ones(3)),)), 2).rows == [1, 2]
    end
end
