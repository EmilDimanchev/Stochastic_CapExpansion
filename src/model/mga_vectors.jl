# MGA search directions: the objective coefficients each MGA vector minimizes over the
# capacities (x, then x_line), see set_objective_bendersMP!(MP, "Capacity", ...).

"""
    generate_weights(iterations, num_resources, option, settings)

MGA directions: `ceil(iterations/2)` vectors v of length `num_resources`, each followed by -v,
ordered by sort_weights. `option` is "random" (v ~ 1000·N(0, 1) per entry) or "min/max" (entries
drawn from {-1000, 0, 1000}). The RNG is reseeded with settings["Seed"] when it is set, so the
directions are the same on every run.
"""
function generate_weights(iterations::Int64, num_resources::Int, option::String, settings::Dict)
    if settings["Seed"] !== nothing
        Random.seed!(settings["Seed"])
    end
    weights = Vector{Vector{Float64}}(undef, 0)
    vector = zeros(num_resources)
    for i in 1:ceil(Int, iterations/2)
        if option == "random"
            vector = randn(num_resources)*1000
        elseif option == "min/max"
            vector = rand(-1:1, num_resources)*1000
        end
        push!(weights, vector)
        push!(weights, -1*vector) 
    end

    weights = sort_weights(weights)

    return weights
end

# Orders the directions by their angle to the first one, from the first itself (0) to its
# negative (π).
function sort_weights(weights::Vector{Vector{Float64}})
    norms = [norm(weights[i]) for i in 1:length(weights)]
    dot_product = collect(dot(weights[i], weights[1]) for i in 1:length(weights))./norms
    dot_product = clamp.(dot_product, -1.0, 1.0)
    angles = [acos(dot_product[i]) for i in 1:length(weights)]
    sorted_indices = sortperm(angles)
    weights = weights[sorted_indices]

    return weights
end

"""
    direction_queues(directions, spread, n)

Splits the MGA directions into `n` queues of direction numbers, so that each parallel MGA master gets
directions that point the same way and its cuts stay useful from one to the next. Similarity is
measured after multiplying each capacity's weight by `spread`, how much that capacity differs between
the anchor plans: a large weight on a capacity that hardly moves says little about where the direction
leads. The directions are ordered by their angle to the first one (as in sort_weights) and cut into
`n` consecutive runs of nearly equal length.
"""
function direction_queues(directions::AbstractVector{<:AbstractVector}, spread::AbstractVector, n::Int)
    iszero(spread) && (spread = ones(length(spread)))
    scaled = [d .* spread for d in directions]
    cosine(d) = iszero(d) ? 0.0 : clamp(dot(d, scaled[1])/(norm(d)*norm(scaled[1])), -1.0, 1.0)
    order = sortperm(acos.(cosine.(scaled)); alg = MergeSort)
    cuts = round.(Int, range(0, length(order); length = n + 1))
    return [order[cuts[m]+1:cuts[m+1]] for m in 1:n]
end
