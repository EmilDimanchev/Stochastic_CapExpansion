using LinearAlgebra, Random, Statistics, DataFrames, CSV

#==========================================================================================

What the coverage directions weigh ("Coverage settings" → "Direction space")

The coverage measure (coverage.jl) and the guided MGA solves draw random directions n over the
capacities. A direction space says which quantities the random weights are drawn for:
  "capacity"        one weight per capacity (every resource in every zone, every line)
  "region-family"   one weight per group: a technology family summed over a region's zones, or the
                    lines inside a region or between a pair of regions. Every member gets its group's
                    weight, so a direction pushes the group's total MW and leaves the split inside it free.
A grouped direction is still a direction over the capacities (equal weights within a group), so the
support functions, the certified bracket and the MGA solves are the same in both spaces. What changes
is what WC describes: the regional technology mix, or every capacity separately.

Why group. WC over many dimensions stays low however many plans there are, and independent weights
on the same technology in different zones mostly cancel. Fewer, shared weights reach further.

Regions come from the network (network_regions): zones with much line capacity between them go together.

Space: a NamedTuple (kind, names, A, σ). A (d × G, or I) maps group weights to capacity weights, so
A'x is the vector of group totals; σ is each group's scale, its spread across the anchor plans.

==========================================================================================#

#---- Regions ----------------------------------------------------------------------------------

# How strongly each line ties its two zones together: its capacity with all expansion built. With losses
# in the model, weigh lines by electrical distance here (e.g. capacity divided by the line's loss factor).
line_strengths(inputs::Dict) = Float64.(inputs["Line capacities"]) .+ Float64.(inputs["Max expansion"])

# Z × Z symmetric matrix of the line strength between each pair of zones
function zone_links(inputs::Dict)
    line_map = Matrix(inputs["Zone map"])      # line × zone, 1 and −1 at the line's ends
    links = zeros(size(line_map, 2), size(line_map, 2))
    for (l, strength) in enumerate(line_strengths(inputs))
        a, b = findall(!=(0), line_map[l, :])
        links[a, b] += strength
        links[b, a] += strength
    end
    return links
end

# Modularity of a partition (region number per zone): the share of line strength inside regions, less the
# share expected if the same zones were linked at random. High when regions are tied more within than between.
function modularity(links::AbstractMatrix, region::AbstractVector{<:Integer})
    total = sum(links)
    total == 0 && return 0.0
    degree = vec(sum(links; dims = 2))
    return sum(sum(links[z, z]) / total - (sum(degree[z]) / total)^2 for z in (findall(==(r), region) for r in unique(region)))
end

# Whether the zones are joined by lines among themselves
function is_connected(links::AbstractMatrix, zones::AbstractVector{<:Integer})
    isempty(zones) && return false
    reached, frontier = Set(zones[1:1]), [zones[1]]
    while !isempty(frontier)
        z = pop!(frontier)
        for y in zones
            (y in reached || links[z, y] == 0) && continue
            push!(reached, y)
            push!(frontier, y)
        end
    end
    return length(reached) == length(zones)
end

"""
    network_regions(links; regions = nothing)

Splits the zones into regions with little line strength between them, and returns each zone's region
number (numbered by their lowest zone). `links`: zone_links. `regions`: how many, or nothing for the number with the
highest modularity.

Starts with every zone alone and merges the two linked regions that give the highest modularity, until
none are linked. At every count on the way, single zones on a border then move to a neighbouring region
while that raises modularity. Regions always stay connected by their own lines. No random numbers, so
the same network always gives the same regions.
"""
function network_regions(links::AbstractMatrix; regions::Union{Integer, Nothing} = nothing)
    Z = size(links, 1)
    region = collect(1:Z)
    best = Dict(Z => copy(region))             # number of regions => partition
    while true
        ids = unique(region)
        merges = [(a, b) for a in ids for b in ids if a < b && any(>(0), links[region .== a, region .== b])]
        isempty(merges) && break
        merged = [replace(region, b => a) for (a, b) in merges]
        region = merged[argmax([modularity(links, m) for m in merged])]
        best[length(unique(region))] = move_border_zones(links, region)
    end
    if regions === nothing
        chosen = argmax(k -> (modularity(links, best[k]), -k), sort!(collect(keys(best))))
    else
        haskey(best, regions) || error("network_regions: the network can be split into $(minimum(keys(best))) to $Z regions, not $regions (\"Regions\" in Coverage settings).")
        chosen = regions
    end
    ids = unique(best[chosen])                 # in order of each region's lowest zone
    return [findfirst(==(r), ids) for r in best[chosen]]
end

# Moves one zone at a time to a neighbouring region, the best move first, while modularity rises
function move_border_zones(links::AbstractMatrix, region::AbstractVector{<:Integer})
    region = copy(region)
    current = modularity(links, region)
    while true
        moves = Tuple{Float64, Vector{Int}}[]
        for z in eachindex(region)
            rest = [y for y in findall(==(region[z]), region) if y != z]
            is_connected(links, rest) || continue        # also keeps the number of regions
            for r in unique(region[links[z, :] .> 0])
                r == region[z] && continue
                moved = copy(region)
                moved[z] = r
                push!(moves, (modularity(links, moved), moved))
            end
        end
        isempty(moves) && return region
        value, moved = moves[argmax(first.(moves))]
        value > current + 1e-12 || return region
        region, current = moved, value
    end
end

#---- Groups -----------------------------------------------------------------------------------

# Family of a technology for the direction groups: the board's families (technology_family), except that
# offshore wind and gas with CCS stand alone, all unabated gas is one, and an unlisted technology is its own.
function direction_family(tech::AbstractString)
    t = lowercase(tech)
    occursin("offshore", t) && return "offshore"
    occursin("ccs", t) && return "ccs"
    family = technology_family(tech)
    family in ("gascc", "gasct") && return "gas"
    return family == "other" ? t : family
end

# Which capacities can change: not a resource with equal bounds, nor a line that can't be expanded
variable_capacities(inputs::Dict) = vcat(inputs["Capacity upper bounds"] .> inputs["Capacity lower bounds"], inputs["Max expansion"] .> 0)

"""
    region_family_groups(inputs, region)

The group of every capacity that can change, as (names, A): group names ("solar R1", "line R1", "line
R1-R3") and the d × G indicator of their members. `region`: each zone's region number (network_regions).
Capacities that can't change are in no group, and a group needs at least one that can.
"""
function region_family_groups(inputs::Dict, region::AbstractVector{<:Integer})
    zone_map, line_map = inputs["Resource zone map"], Matrix(inputs["Zone map"])
    tech = capacity_variable_metadata(inputs).resource
    R = length(inputs["Resources"])
    group = [r <= R ? "$(direction_family(tech[r])) R$(region[findfirst(!=(0), zone_map[r, :])])" :
             "line " * join(("R$k" for k in sort!(unique(region[findall(!=(0), line_map[r - R, :])]))), "-") for r in eachindex(tech)]
    group[.!variable_capacities(inputs)] .= ""
    names = filter(!=(""), unique(group))
    return (names = names, A = Float64[g == name for g in group, name in names])
end

#---- The space --------------------------------------------------------------------------------

# Spread of each row over the anchor plans (one per column): the scale of the directions
anchor_spread(X_anchor::AbstractMatrix) = vec(maximum(X_anchor; dims = 2) .- minimum(X_anchor; dims = 2))

# A group whose total is within this many MW in every anchor plan has no usable scale of its own
const SPREAD_ZERO_MW = 1.0

"""
    direction_space(inputs, cfg, X_anchor)

The space of `cfg` ("Coverage settings"), scaled by the anchor plans `X_anchor` (d × n).

A group that is the same in every anchor plan (often one that no anchor builds) takes the median spread
of the groups of its kind, resources or lines. Without that it would get no weight, and no guided solve
would ever try it. In the "capacity" space such capacities keep a zero weight.
"""
function direction_space(inputs::Dict, cfg::AbstractDict, X_anchor::AbstractMatrix)
    kind = cfg["Direction space"]
    kind == "capacity" && return (kind = kind, names = capacity_variable_names(inputs), A = I, σ = anchor_spread(X_anchor))
    kind == "region-family" || error("Coverage settings: unknown \"Direction space\" $(repr(kind)). Use \"region-family\" or \"capacity\".")
    names, A = region_family_groups(inputs, network_regions(zone_links(inputs); regions = cfg["Regions"]))
    σ = anchor_spread(A' * X_anchor)
    spread = σ .> SPREAD_ZERO_MW
    any(spread) || error("direction_space: no group's total differs between the anchor plans, so there is no scale to sample in.")
    is_line = startswith.(names, "line ")
    for g in findall(.!spread)
        alike = spread .& (is_line .== is_line[g])
        σ[g] = median(σ[any(alike) ? alike : spread])
    end
    return (kind = kind, names = names, A = A, σ = σ)
end

# N directions over the capacities, one per column, with weights drawn in the space (random_directions of its σ)
random_directions(space::NamedTuple, N::Integer, rng::AbstractRNG) = space.A * random_directions(space.σ, N, rng)

# The log line describing a space: its groups, and the zones of each region
function describe_space(space::NamedTuple, inputs::Dict, cfg::AbstractDict)
    space.kind == "capacity" && return "one weight per capacity ($(count(>(0), space.σ)) of $(length(space.σ)) differ between the anchors)"
    region = network_regions(zone_links(inputs); regions = cfg["Regions"])
    return "$(length(space.names)) region-family groups | " * join(("R$r: z" * join(findall(==(r), region), ",") for r in 1:maximum(region)), " | ")
end

# Summary/Coverage_groups.csv: each weighed capacity, its group and the group's spread (MW), to read which
# capacities a guided direction pushes together
function write_direction_groups(space::NamedTuple, capacity_names::AbstractVector, folder::AbstractString)
    A = Matrix(space.A * Matrix(1.0I, length(space.σ), length(space.σ)))
    rows = [(Capacity = capacity_names[r], Group = space.names[g], Spread_MW = space.σ[g]) for g in axes(A, 2) for r in axes(A, 1) if A[r, g] != 0]
    CSV.write(joinpath(folder, "Coverage_groups.csv"), DataFrame(rows))
    return nothing
end
