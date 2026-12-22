export set_capacity_parameters!, run_subproblem
using Distributed, DistributedArrays, JuMP, Gurobi

#==========

build_all_subproblems returns a SubproblemSet: one model per demand, gas and weather scenario and
per time block b (S × F × K × B). "Subproblems per scenario" in settings sets B, and each block is
an equal run of whole representative periods (B = 1 is one subproblem per scenario). No
constraint links two periods (storage wraps and the energy limit apply within each period), so
splitting a scenario into blocks is exact: its objective and duals are the sums over its blocks
(merge_block_results). Everything downstream of run_all_subproblems sees one result per
scenario, as before.

The models live in one place only: on the main process for a serial build, or only on the
workers for a parallel build (the SubproblemSet then holds just the shape and which worker has what).

A worker set can be solved from any process it's sent to, not only the main one: parallel masters
(parallel_masters.jl) each hold a copy. They share the workers by taking turns: one whole round of
subproblems (every worker, one capacity point) at a time, see SubproblemTurn.

==========#

# (s, f, k, b): demand, gas and weather scenario, then time block
const SubproblemKey = NTuple{4, Int}
# On each worker: its own subproblem models, and the inputs and settings they were built with
const WORKER_SP_CACHE = Dict{SubproblemKey, Model}()
const WORKER_DATA_CACHE = Dict{Symbol, Any}()
const WORKER_SOLVE_COUNTER = Ref(0)
# Counts parallel builds. Each one replaces every worker's models, so a SubproblemSet from an
# earlier build no longer has models behind it. Each worker keeps the id of the build it holds
# (WORKER_DATA_CACHE[:build_id]) and refuses to solve for any other.
const MASTER_BUILD_ID = Ref(0)

# The right to use the subproblem workers, shared by the processes that solve on them. `token` holds one
# item: take it before a round of subproblems, put it back after. Waiting processes get it in the
# order they asked. `waited` is this process's wait (s) before its last round.
mutable struct SubproblemTurn
    token::RemoteChannel{Channel{Bool}}
    waited::Float64
end
SubproblemTurn(token::RemoteChannel) = SubproblemTurn(token, 0.0)

# f() while holding the turn (or straight away when there's nobody to share with). If the turn's channel was
# closed, because another process using the workers failed, this throws instead of waiting forever.
function with_turn(f, turn::SubproblemTurn)
    start = time()
    take!(turn.token)
    turn.waited = time() - start
    try
        return f()
    finally
        put!(turn.token, true)
    end
end
with_turn(f, ::Nothing) = f()

# Handle to the subproblems from one build_all_subproblems call
struct SubproblemSet
    dims::NTuple{4, Int}                    # (S, F, K, B)
    models::Union{Array{Model,4}, Nothing}  # main-process models, or nothing when they live on the workers
    build_id::Int                           # MASTER_BUILD_ID of a worker build (0 for a main-process set)
    owners::Dict{Int, Vector{SubproblemKey}} # worker pid => the subproblems it holds (empty for a main-process set)
    turn::Union{SubproblemTurn, Nothing}    # taken for every round when several processes solve this set, else nothing
end

SubproblemSet(dims, models::Array{Model,4}) = SubproblemSet(dims, models, 0, Dict{Int, Vector{SubproblemKey}}(), nothing)
SubproblemSet(dims, owners::Dict, build_id::Int) = SubproblemSet(dims, nothing, build_id, owners, nothing)
# The same worker set for a process that shares the workers with others
shared_subproblems(SPs::SubproblemSet, turn::SubproblemTurn) = SubproblemSet(SPs.dims, SPs.models, SPs.build_id, SPs.owners, turn)

Base.size(SPs::SubproblemSet) = SPs.dims
Base.size(SPs::SubproblemSet, d::Integer) = SPs.dims[d]
Base.length(SPs::SubproblemSet) = prod(SPs.dims)
Base.CartesianIndices(SPs::SubproblemSet) = CartesianIndices(SPs.dims)
on_workers(SPs::SubproblemSet) = SPs.models === nothing
# Demand, gas and weather scenario counts (S, F, K), without the time blocks
scenario_dims(SPs::SubproblemSet) = SPs.dims[1:3]

# Seconds this process waited for its turn before its last round; nothing for a set it doesn't share
turn_wait(SPs::SubproblemSet) = SPs.turn === nothing ? nothing : SPs.turn.waited

# A worker set can only be solved while the workers holding it are running. Whether they still hold this
# build is checked on the workers (_check_build).
function _check_worker_set(SPs::SubproblemSet)
    gone = setdiff(keys(SPs.owners), procs())
    isempty(gone) || error("These subproblems live on distributed workers, but worker(s) $(sort!(collect(gone))) are no longer running. Call build_all_subproblems() again.")
    return nothing
end
_check_build(build_id::Int) = (current = get(WORKER_DATA_CACHE, :build_id, 0); build_id == current ||
    error("These subproblems were built on the workers (build $build_id), but a later parallel build (build $current) has replaced them. " *
          "Call build_all_subproblems() again for this set."))

# Worker memory logging, off unless "Memory debug flag" is set: one line per logged solve with the
# worker's free memory, how many models it caches and (optionally) the size of the result it returns
function _worker_memory_debug_enabled()
    settings = get(WORKER_DATA_CACHE, :settings, nothing)
    return settings isa Dict && get(settings, "Memory debug flag", false)
end

function _worker_memory_log_frequency()
    settings = get(WORKER_DATA_CACHE, :settings, nothing)
    if !(settings isa Dict)
        return 1
    end
    raw = get(settings, "Worker memory log frequency", 1)
    return max(1, Int(raw))
end

function _worker_log_memory!(label::String, scenario_key::SubproblemKey; payload_size_mb::Union{Nothing, Float64}=nothing)
    if !_worker_memory_debug_enabled()
        return nothing
    end
    free_mem_mb = round(Sys.free_memory() / 1024^2; digits = 2)
    cache_size = length(WORKER_SP_CACHE)
    if isnothing(payload_size_mb)
        @info("[worker $(myid())] $(label) scenario=$(scenario_key) cache=$(cache_size) free=$(free_mem_mb) MiB")
    else
        @info("[worker $(myid())] $(label) scenario=$(scenario_key) cache=$(cache_size) free=$(free_mem_mb) MiB payload=$(payload_size_mb) MiB")
    end
    return nothing
end

# Worker-side steps of a parallel build (build_all_subproblems): store the inputs and settings, drop
# the previous build's models, and build and cache one subproblem
function _set_worker_problem_data!(inputs, settings, build_id::Int)
    WORKER_DATA_CACHE[:inputs] = inputs
    WORKER_DATA_CACHE[:settings] = settings
    WORKER_DATA_CACHE[:build_id] = build_id
    return nothing
end

function _clear_worker_subproblem_cache!()
    empty!(WORKER_SP_CACHE)
    GC.gc(false)
    return nothing
end

function _build_and_cache_subproblem!(scenario_key::SubproblemKey)
    inputs, settings = WORKER_DATA_CACHE[:inputs], WORKER_DATA_CACHE[:settings]
    s, f, k, b = scenario_key
    SP = build_subproblem(inputs, settings, [s, f, k]; hours = subproblem_blocks(inputs, settings)[b])
    WORKER_SP_CACHE[scenario_key] = SP
    return nothing
end

# Solves one cached subproblem at the given capacities (MW) and returns its run_subproblem result
function _run_cached_subproblem!(scenario_key::SubproblemKey, capacity::Vector{Float64},
        capacity_line::Vector{Float64}, minimal_payload::Bool)
    SP = WORKER_SP_CACHE[scenario_key]
    set_subproblem_capacity!(SP, capacity, capacity_line)
    result = run_subproblem(SP, WORKER_DATA_CACHE[:inputs], WORKER_DATA_CACHE[:settings]; minimal_payload=minimal_payload)
    return result
end

# Several capacity points on this worker's own scenarios, one after the other. Each cached
# model only ever sees one point at a time and warm-starts from the previous point's basis.
# Returns results[point][key index].
function _run_cached_batch!(build_id::Int, scenario_keys::Vector{SubproblemKey}, capacities::Vector{Vector{Float64}},
        capacity_lines::Vector{Vector{Float64}}, minimal_payload::Bool)
    _check_build(build_id)
    return [[_run_cached_subproblem!(key, cap, line, minimal_payload) for key in scenario_keys] for (cap, line) in zip(capacities, capacity_lines)]
end

# Hour ranges of the time blocks each scenario is split into. "Subproblems per scenario" = N gives
# N blocks of equal numbers of whole representative periods (missing = 1, one block of every period).
# N must divide the period count, so a block never cuts through a period and blocks are equally sized.
# The split is exact only because no constraint links two representative periods. Anything that
# couples periods (storage carried between weeks, a hydro budget across the year) makes it an
# approximation, so revisit this first. Objectives and cuts match one subproblem per scenario; zonal
# cost splits and flows can differ slightly (equally cheap flows), which isn't a bug.
function subproblem_blocks(inputs, settings)
    first_hours, last_hours = inputs["Set of first periods"], inputs["Set of last periods"]
    n_periods = length(first_hours)
    valid = filter(d -> n_periods % d == 0, 1:n_periods)
    raw = get(settings, "Subproblems per scenario", 1)
    (raw isa Integer && raw in valid) || error("Subproblems per scenario is $(repr(raw)), but each scenario has $(n_periods) representative periods, " *
        "which must split evenly into whole periods per subproblem. Valid values: $(join(valid, ", ")).")
    per_block = n_periods ÷ raw
    return [first_hours[first(p)]:last_hours[last(p)] for p in Iterators.partition(1:n_periods, per_block)]
end

# Builds every subproblem (S × F × K scenarios × B time blocks) and returns their SubproblemSet. In
# parallel (with "Parallel flag" and workers running) each worker builds and keeps its share, assigned
# round-robin; otherwise, or for a single scenario, they're built on the main process.
function build_all_subproblems(inputs, settings)
    S = inputs["Number of demand scenarios"]
    F = inputs["Number of gas price scenarios"]
    K = inputs["Number of weather scenarios"]
    blocks = subproblem_blocks(inputs, settings)
    B = length(blocks)
    # A single scenario stays on the main process even when it has several blocks: a parallel build
    # clears every worker's cache, which would drop a stochastic set already living there
    # (run_base_mga builds its one-scenario set after the full one).
    if settings["Parallel flag"] && nworkers() > 0 && (S > 1 || F > 1 || K > 1)
        @info "Building $(S*F*K) scenarios × $(B) time blocks in parallel using $(nworkers()) distributed workers..."
        pids = workers()
        build_id = (MASTER_BUILD_ID[] += 1)
        @sync for pid in pids
            @async begin
                remotecall_wait(_clear_worker_subproblem_cache!, pid)
                remotecall_wait(_set_worker_problem_data!, pid, inputs, settings, build_id)
            end
        end
        # Round-robin over (scenario, block), so one scenario's blocks are spread across workers
        scenario_keys = vec([(s, f, k, b) for s in 1:S, f in 1:F, k in 1:K, b in 1:B])
        owners = Dict(pid => scenario_keys[w:length(pids):end] for (w, pid) in enumerate(pids) if w <= length(scenario_keys))
        @sync for (pid, owned) in owners
            @async for key in owned
                remotecall_wait(_build_and_cache_subproblem!, pid, key)
            end
        end
        return SubproblemSet((S, F, K, B), owners, build_id)
    else
        if settings["Parallel flag"] && nworkers() == 0
            @warn("Parallel flag is true but no distributed workers are available. Falling back to serial subproblem build.")
        elseif (S == 1 && F == 1 && K == 1)
            log_detail("One scenario selected, building its $(B) time block(s) on this process")
        end
        models = [build_subproblem(inputs, settings, [s,f,k]; hours = blocks[b]) for s in 1:S, f in 1:F, k in 1:K, b in 1:B]
        return SubproblemSet((S, F, K, B), models)
    end
end

# Gurobi attributes of every subproblem (set_gurobi_attributes! is in master_planning.jl).
# LPWarmStart isn't here: prepare_subproblem_start! sets it.
# Method -1 (automatic) with Crossover 1: a basis is always left for the next solve, and automatic
# method selection picks warm-started simplex when one exists, falling back to barrier/concurrent for
# a cold or very large LP.
# "Subproblem threads" (default 1): every worker solves its own subproblems, so one thread each keeps
# the job at one thread per allocated core. Gurobi's default (0) counts every logical core on the node,
# so each of the workers would start that many threads.
subproblem_gurobi_attributes(settings) = [
    "OutputFlag" => 0, "Crossover" => 1, "Method" => -1,
    "BarConvTol" => 1e-5, "OptimalityTol" => 1e-5, "FeasibilityTol" => 1e-5,
    "Threads" => get(settings, "Subproblem threads", 1)]

# A subproblem's limits of the form variable <= factor × capacity (generation, state of charge, charging,
# discharging and line flows), held as variable bounds rather than constraint rows: the same LP with
# far fewer rows, so a smaller basis for warm-started simplex. set_subproblem_capacity! sets the bounds, and
# capacity_duals adds their duals to those of the rows that still hold x.
const UpperBoundIndex = MOI.ConstraintIndex{MOI.VariableIndex, MOI.LessThan{Float64}}
const LowerBoundIndex = MOI.ConstraintIndex{MOI.VariableIndex, MOI.GreaterThan{Float64}}
struct CapacityBounds
    # Limit i: variables[i] <= factors[i] × the capacity of resource resources[i], and the index of that bound
    variables::Vector{VariableRef}
    factors::Vector{Float64}
    resources::Vector{Int}
    upper::Vector{UpperBoundIndex}
    # Flow i, on line lines[i]: -(existing_lines + x_line)[line] <= flows[i] / flow_factor <= (existing_lines_back + x_line)[line],
    # since a positive flow goes back into the line's +1 zone. Empty with one zone
    flows::Vector{VariableRef}
    lines::Vector{Int}
    flow_upper::Vector{UpperBoundIndex}
    flow_lower::Vector{LowerBoundIndex}
    # Flows on lines with losses have one variable per direction: 0 <= one_way[i] / flow_factor <= one_way_existing[i] + x_line[line]
    one_way::Vector{VariableRef}
    one_way_lines::Vector{Int}
    one_way_upper::Vector{UpperBoundIndex}
    one_way_existing::Vector{Float64}      # MW, in that variable's direction
    existing_lines::Vector{Float64}        # MW, from each line's +1 zone to its -1 zone
    existing_lines_back::Vector{Float64}   # MW, the other way
    flow_factor::Float64
    # Capacities the bounds are set to now (MW), so a solve only touches those that changed
    capacity::Vector{Float64}
    capacity_line::Vector{Float64}
end

# `limits` has one (variable, factor, resource) per limit; `flow` is T × L, or nothing with one zone; `reverse_flow`
# is T × the lines with losses (`lossy_lines`). Every variable must already have its bounds, at zero.
function CapacityBounds(limits::Vector, flow, reverse_flow, lossy_lines, existing_lines, existing_lines_back, flow_factor, n_resources)
    variables = VariableRef[l[1] for l in limits]
    two_way_lines = flow === nothing ? Int[] : setdiff(axes(flow, 2), lossy_lines)
    flows = flow === nothing ? VariableRef[] : vec(flow[:, two_way_lines])
    lines = flow === nothing ? Int[] : [l for l in two_way_lines for _ in axes(flow, 1)]
    one_way = isempty(lossy_lines) ? VariableRef[] : vcat(vec(flow[:, lossy_lines]), vec(reverse_flow))
    one_way_lines = isempty(lossy_lines) ? Int[] : repeat([l for l in lossy_lines for _ in axes(flow, 1)], 2)
    half = length(one_way) ÷ 2   # flow (into the +1 zone), then reverse_flow (into the -1 zone)
    one_way_existing = Float64[(i <= half ? existing_lines_back : existing_lines)[l] for (i, l) in enumerate(one_way_lines)]
    return CapacityBounds(variables, [l[2] for l in limits], [l[3] for l in limits], index.(UpperBoundRef.(variables)),
                          flows, lines, index.(UpperBoundRef.(flows)), index.(LowerBoundRef.(flows)),
                          one_way, one_way_lines, index.(UpperBoundRef.(one_way)), one_way_existing,
                          existing_lines, existing_lines_back, flow_factor, fill(NaN, n_resources), fill(NaN, length(existing_lines)))
end

# What each zone receives per MW sent over each line (line × zone): `forward` for flow into the line's +1 zone,
# `reverse` for flow into its -1 zone. The sending zone gives up 1 and the receiving zone gets 1 - loss. Without
# losses, forward is the zone map.
function line_import_factors(zone_map, losses)
    received = zone_map .* (1 .- losses)
    forward = ifelse.(zone_map .> 0, received, float.(zone_map))
    reverse = ifelse.(zone_map .< 0, .-received, .-float.(zone_map))
    return forward, reverse
end

# Net MW each zone receives over the lines, hour × zone, from a solved subproblem (scaled like the flows)
function net_line_imports(ED::Model, inputs)
    forward, reverse = line_import_factors(inputs["Zone map"], inputs["Line losses"])
    lossy_lines = findall(>(0), inputs["Line losses"])
    imports = value.(ED[:flow]) * forward
    isempty(lossy_lines) || (imports += value.(ED[:reverse_flow]) * reverse[lossy_lines, :])
    return imports
end

# The SP works on hours (a whole number of representative periods, see subproblem_blocks), indexed
# locally as 1:length(hours). Each period keeps its own storage wrap and energy limit.
function build_subproblem(inputs, settings, scenario_index::AbstractVector; hours::UnitRange{Int} = 1:inputs["Number of periods"])
    # Set Scenario index
    s = scenario_index[1]
    f = scenario_index[2]
    k = scenario_index[3]

    # Periods inside the block, as local hour indices. A block that cuts through a period would
    # break that period's storage wrap and energy limit, and the split would no longer be exact.
    all_first, all_last = inputs["Set of first periods"], inputs["Set of last periods"]
    (first(hours) in all_first && last(hours) in all_last) || error("Subproblem hours $(hours) don't start and end on representative period boundaries.")
    block_periods = findall(i -> all_first[i] >= first(hours) && all_last[i] <= last(hours), eachindex(all_first))
    offset = first(hours) - 1

    demand_scenario = inputs["Demand"][hours,:,k]
    variable_costs_scenario = inputs["Variable costs"][:,f]
    availability_scenario = inputs["Generation availability"][hours,:,k]
    period_weights_scenario = inputs["Period weights"][hours,k]
    demand_adder_scenario = inputs["Demand adders"][s,:]

     # Numerical settings
    scaling_factor_demand = settings["Scaling factor demand"]
    scaling_factor_cost = settings["Scaling factor cost"] 

    # Model
    ED = Model()
    # Name strings for every variable and constraint live on the worker's GC heap and are never read
    # (subproblem results use the registered containers, ED[:g] etc.), so they can be skipped.
    get(settings, "Subproblem names", true) || set_string_names_on_creation(ED, false)
    ED.ext[:Variable_costs_scenario] = variable_costs_scenario
    ED.ext[:Availability_scenario] = availability_scenario
    ED.ext[:Period_weights_scenario] = period_weights_scenario
    ED.ext[:Demand_adder_scenario] = demand_adder_scenario
    ED.ext[:Solve_count] = 0 # completed solves, read by prepare_subproblem_start!
    if settings["Solver"] == "HiGHS"
        set_optimizer(ED, HiGHS.Optimizer)
        set_optimizer_attribute(ED, "primal_feasibility_tolerance", 1e-3)
        set_optimizer_attribute(ED, "optimality_tolerance", 1e-3)
        # Force crossover on so a vertex/basis is always produced: x/x_line are fixed
        # variables (see below), so re-solves after set_subproblem_capacity! are pure bound
        # changes on an otherwise-static LP - a basis lets HiGHS warm-start the next
        # solve instead of re-deriving a starting point from scratch every iteration.
        set_optimizer_attribute(ED, "run_crossover", "on")
    elseif settings["Solver"] == "Gurobi"
        set_optimizer(ED, gurobi_optimizer)
        set_gurobi_attributes!(ED, subproblem_gurobi_attributes(settings))
    end
    set_silent(ED)

     # ~~~~
    # Load inputs
    # ~~~

    # Settings
    storage_flag = inputs["Storage flag"]
    crm_flag = settings["CRM flag"]

    # Parameters
    availability = availability_scenario
    co2_factors = inputs["CO2 emission intensities"]

    # Storage specific
    if storage_flag
        N = inputs["Storage power to energy ratio"]
        # Efficiency
        F_dch = inputs["Storage discharge loss"]
        F_ch = inputs["Storage charge loss"]

        first_periods = all_first[block_periods] .- offset
        last_periods = all_last[block_periods] .- offset
    end

    # Representative periods in this block
    n_periods = length(block_periods)
    t_weights = period_weights_scenario
    zone_map = inputs["Zone map"]
    res_zone_map = inputs["Resource zone map"]
    # MW in place before any expansion, from each line's +1 zone to its -1 zone and back. Expansion adds to both.
    line_capacity_existing, line_capacity_back = inputs["Line capacities"], inputs["Line capacities back"]
    forward_factors, reverse_factors = line_import_factors(zone_map, inputs["Line losses"])

    # ~~~
    # Build model
    # ~~~

    # Sets
    T = length(hours)
    G = inputs["Number of generation resources"]
    O =  inputs["Number of storage resources"]
    storage_flag = O > 0
    R = G + O
    L = inputs["Number of lines"]
    Z = inputs["Number of zones"]
    # Only each zone's own resources and lines. Summing over all of them with the maps as
    # coefficients stores a zero term per pair, which gets expensive with many zones.
    zone_generators = [findall(>(0), res_zone_map[1:G, z]) for z in 1:Z]
    zone_storage = [findall(>(0), res_zone_map[G+1:R, z]) for z in 1:Z]
    zone_lines = [findall(!=(0), zone_map[:, z]) for z in 1:Z]

    # ~~~
    # Parameters
    # ~~~
    
    # Scale parameters
    
    demand_base = demand_scenario./scaling_factor_demand
    demand_add = demand_adder_scenario./scaling_factor_demand
    cost_var = variable_costs_scenario./scaling_factor_cost
    # Demand
    @expression(ED, demand[t in 1:T, z in 1:Z], demand_base[t, z] + demand_add[z])
    max_nse = settings["Max nse"] # percentage of demand that can be curtailed in each segments
    nse_segs = length(max_nse)
    price_nse = settings["Cost of nonserved energy"]./scaling_factor_cost

    # ~~~
    # Model formulation
    # ~~~

    # Generation, storage and flows are limited by capacity through their bounds (see CapacityBounds),
    # which are zero until set_subproblem_capacity! sets them.
    # Generation
    @variable(ED, 0 <= g[r in 1:G, t in 1:T] <= 0) # MWh
    # Capacities are fixed variables, set with set_subproblem_capacity!. Not JuMP Parameters: no solver
    # here supports MOI.Parameter natively, and the bridge that stands in for it can't change a value in
    # place, so every new value made JuMP drop the solver model and copy the whole LP in again (no warm
    # start, and tens of MB of garbage per solve). A fixed variable's value is a bound the solver updates
    # in place. Its dual, dual(FixRef(x)), is the same quantity the parameter dual was.
    @variable(ED, x[r in 1:R]) # Capacity, MW
    @variable(ED, x_line[l in 1:L]) # Line capacity, MW
    fix.(x, 0.0)
    fix.(x_line, 0.0)
    # Non-servED energy
    @variable(ED, y[seg in 1:nse_segs, t in 1:T, z in 1:Z] >= 0) # $/MWh
    @expression(ED, cost_nse[t in 1:T, z in 1:Z], sum(price_nse[seg]*y[seg,t,z] for seg in 1:nse_segs))

    if storage_flag
        # One set per storage resource (rows of Resources_storage.csv)
        @variable(ED, 0 <= z_dch[o in 1:O, t in 1:T] <= 0)
        @variable(ED, 0 <= z_ch[o in 1:O, t in 1:T] <= 0)
        # State of charge
        @variable(ED, 0 <= e[o in 1:O, t in 1:T] <= 0)
        # Primal feasibility

        for o in 1:O, i in 1:n_periods
            first_t, last_t = first_periods[i], last_periods[i]
            # Wrap first and last periods - start
            @constraint(ED, e[o, first_t] == e[o, last_t] - (1/F_dch[o])*z_dch[o, first_t] + F_ch[o]*z_ch[o, first_t])
            @constraint(ED, z_dch[o, first_t] <= e[o, last_t])
            # Wrap first and last periods - end
            @constraint(ED, [t in first_t+1:last_t], e[o, t] == e[o, t-1] - (1/F_dch[o])*z_dch[o, t] + F_ch[o]*z_ch[o, t])
            @constraint(ED, [t in first_t+1:last_t], z_dch[o, t] <= e[o, t-1])
        end


        # Charging and discharging share the power capacity
        @constraint(ED, charge_discharge_balance[o in 1:O, t in 1:T], z_dch[o, t] + z_ch[o, t] <= x[G+o])
    end

    # Load shedding
    # Maximum non served energy (primal feasibility)
    @constraint(ED, max_load_shedding[seg in 1:nse_segs,t in 1:T, z in 1:Z], max_nse[seg]*demand[t,z] - y[seg,t,z] >= 0)
    @expression(ED, total_nse[t in 1:T, z in 1:Z], sum(y[seg,t,z] for seg in 1:nse_segs))
    # Consumer surplus including demand shock for reporting purposes
    @expression(ED, served_demand[seg in 1:nse_segs, t in 1:T, z in 1:Z], max_nse[seg]*demand[t,z] - y[seg,t,z])
    @expression(ED, total_benefit[t in 1:T, z in 1:Z], price_nse[1]*demand_base[t,z] + sum(price_nse[seg]*served_demand[seg,t,z] for seg in 2:nse_segs))

    # Energy-limited generators (e.g. hydro): output over each representative period can't exceed
    # the fraction of what full capacity would produce, however it's shaped within the period
    energy_fractions = inputs["Energy limit fractions"]
    period_hours = [(all_first[i] - offset):(all_last[i] - offset) for i in block_periods]
    @constraint(ED, generation_energy_limit[r in findall(<(1.0), energy_fractions), i in 1:n_periods],
        sum(g[r,t] for t in period_hours[i]) <= energy_fractions[r]*length(period_hours[i])*x[r])
    if Z > 1
        # Within the line's capacity. Either sign on a lossless line; a line with losses has flow >= 0 into its
        # +1 zone and reverse_flow >= 0 into its -1 zone, since the receiving end gets less than was sent. Using
        # both at once only wastes energy, so no binary is needed.
        lossy_lines = findall(>(0), inputs["Line losses"])
        @variable(ED, 0 <= flow[t in 1:T, l in 1:L] <= 0)
        @variable(ED, 0 <= reverse_flow[t in 1:T, i in 1:length(lossy_lines)] <= 0)
        lossy_position = Dict(l => i for (i, l) in enumerate(lossy_lines))
        function add_line_imports!(expression, t, z)
            for l in zone_lines[z]
                add_to_expression!(expression, forward_factors[l,z], flow[t,l])
                haskey(lossy_position, l) && add_to_expression!(expression, reverse_factors[l,z], reverse_flow[t,lossy_position[l]])
            end
        end
    end

    # Limits on each variable: generation by capacity × availability, storage power by capacity, state of
    # charge by capacity × duration. Hours with no availability keep their bound of zero.
    limits = [(g[r,t], Float64(availability[t,r]), r) for r in 1:G for t in 1:T if availability[t,r] != 0]
    if storage_flag
        append!(limits, [(v[o,t], factor, G+o) for o in 1:O for (v, factor) in ((e, 1/N[o]), (z_ch, 1.0), (z_dch, 1.0)) for t in 1:T])
    end
    ED.ext[:Capacity_bounds] = CapacityBounds(limits, Z > 1 ? flow : nothing, Z > 1 ? reverse_flow : nothing, Z > 1 ? lossy_lines : Int[],
                                              Vector{Float64}(line_capacity_existing), Vector{Float64}(line_capacity_back), 1/scaling_factor_demand, R)
    set_capacity_bounds!(ED, zeros(R), zeros(L))

    # Power balance constraint
    @expression(ED, supply[t in 1:T, z in 1:Z], AffExpr(0.0))
    for t in 1:T, z in 1:Z
        for r in zone_generators[z]
            add_to_expression!(supply[t,z], res_zone_map[r,z], g[r,t])
        end
        if storage_flag
            for o in zone_storage[z]
                add_to_expression!(supply[t,z], res_zone_map[G+o,z], z_dch[o,t])
                add_to_expression!(supply[t,z], -res_zone_map[G+o,z], z_ch[o,t])
            end
        end
        if Z > 1
            add_line_imports!(supply[t,z], t, z)
        end
    end
    @constraint(ED, power_balance[t in 1:T, z in 1:Z], supply[t,z] + total_nse[t,z] - demand[t,z] == 0)

    # Hourly Zonal CRM
    if crm_flag
        crm_margin = inputs["CRM Margin"]
        crm_price_cap = inputs["CRM Price Cap"]./scaling_factor_cost
        crm_derate = inputs["CRM Derating Factors"]
        gen_resource_names = inputs["Generation resources"]
        derate_gen = [crm_derate[gen_resource_names[r]] for r in 1:G]

        # Eligible capacity: derated generation availability, derated storage net discharge,
        # import/export flows net of line losses, and voluntary curtailment (segments 2+, excludes emergency shedding)
        @expression(ED, eCapResMargin[t in 1:T, z in 1:Z],
            sum(derate_gen[r]*x[r]*availability[t,r]*res_zone_map[r,z] for r in zone_generators[z]; init = AffExpr(0.0))
            + sum(y[seg,t,z] for seg in 2:nse_segs))
        for t in 1:T, z in 1:Z
            if storage_flag
                for o in zone_storage[z]
                    add_to_expression!(eCapResMargin[t,z], res_zone_map[G+o,z], z_dch[o,t])
                    add_to_expression!(eCapResMargin[t,z], -res_zone_map[G+o,z], z_ch[o,t])
                end
            end
            if Z > 1
                add_line_imports!(eCapResMargin[t,z], t, z)
            end
        end

        @variable(ED, vCRMSlack[t in 1:T, z in 1:Z] >= 0)
        @constraint(ED, cCapacityResMargin[t in 1:T, z in 1:Z],
            eCapResMargin[t,z] + vCRMSlack[t,z] >= (1 + crm_margin[z])*demand[t,z])
        @expression(ED, crm_slack_cost_by_zone[z in 1:Z], sum(t_weights[t]*crm_price_cap[z]*vCRMSlack[t,z] for t in 1:T))
    else
        @expression(ED, crm_slack_cost_by_zone[z in 1:Z], AffExpr(0.0))
    end
    @expression(ED, crm_slack_cost, sum(crm_slack_cost_by_zone[z] for z in 1:Z))


    # Weighted the same way as the objective, so the zones sum to the SP objective
    @expression(ED, cost_by_zone[z in 1:Z],
                sum(t_weights[t]*g[r,t]*res_zone_map[r,z]*cost_var[r] for r in zone_generators[z], t in 1:T; init = AffExpr(0.0))
                + sum(t_weights[t]*cost_nse[t,z] for t in 1:T) + crm_slack_cost_by_zone[z])
    @expression(ED, emissions_by_zone[z in 1:Z], sum(t_weights[t]*g[r,t]*res_zone_map[r,z]*co2_factors[r] for r in zone_generators[z], t in 1:T; init = AffExpr(0.0)))
    # ~~~
    # Objective function
    # ~~~

    @objective(ED, Min, sum(t_weights[t]*g[r,t]*cost_var[r] for r in 1:G, t in 1:T) + sum(t_weights[t]*cost_nse[t,z] for t in 1:T, z in 1:Z) + crm_slack_cost)

    return ED
end

# Sets the capacities (MW) of every subproblem in a main-process set
function set_capacity_parameters!(SPs::SubproblemSet, capacity::Vector{Float64}, capacity_line::Vector{Float64})
    on_workers(SPs) && error("set_capacity_parameters!: these subproblems live on the workers; run_all_subproblems sets their capacities there.")
    for SP in SPs.models
        set_subproblem_capacity!(SP, capacity, capacity_line)
    end
end

# Moves a subproblem's capacity bounds (CapacityBounds) to the given capacities (MW). Held at zero or
# above: the master's feasibility tolerance (1e-3) can return a slightly negative capacity, and an upper
# bound below zero would make the subproblem infeasible. Cuts stay valid, since more capacity never costs more.
set_capacity_bounds!(SP::Model, capacity, capacity_line) = set_capacity_bounds!(SP.ext[:Capacity_bounds]::CapacityBounds, capacity, capacity_line)
function set_capacity_bounds!(bounds::CapacityBounds, capacity::AbstractVector{<:Real}, capacity_line::AbstractVector{<:Real})
    changed = capacity .!= bounds.capacity
    for (v, factor, r) in zip(bounds.variables, bounds.factors, bounds.resources)
        changed[r] && set_upper_bound(v, max(0.0, factor*capacity[r]))
    end
    line_changed = capacity_line .!= bounds.capacity_line
    for (v, l) in zip(bounds.flows, bounds.lines)
        line_changed[l] || continue
        set_lower_bound(v, -max(0.0, (bounds.existing_lines[l] + capacity_line[l])*bounds.flow_factor))
        set_upper_bound(v, max(0.0, (bounds.existing_lines_back[l] + capacity_line[l])*bounds.flow_factor))
    end
    for (v, l, existing) in zip(bounds.one_way, bounds.one_way_lines, bounds.one_way_existing)
        line_changed[l] && set_upper_bound(v, max(0.0, (existing + capacity_line[l])*bounds.flow_factor))
    end
    copyto!(bounds.capacity, capacity)
    copyto!(bounds.capacity_line, capacity_line)
    return nothing
end

# Derivatives of a solved subproblem's objective with respect to each capacity and line expansion (model
# units): from the rows that hold x and x_line, plus factor × dual of every bound they set. The bound duals
# are read as one vector, since a 16-zone week has about 70,000 of them and one dual() call each took 40 ms.
function capacity_duals(SP::Model)
    bounds = SP.ext[:Capacity_bounds]::CapacityBounds
    bound_duals(indices)::Vector{Float64} = isempty(indices) ? Float64[] : MOI.get(backend(SP), MOI.ConstraintDual(), indices)
    capacity_dual, line_dual = dual.(FixRef.(SP[:x])), dual.(FixRef.(SP[:x_line]))
    for (d, factor, r) in zip(bound_duals(bounds.upper), bounds.factors, bounds.resources)
        capacity_dual[r] += factor*d
    end
    for (d_upper, d_lower, l) in zip(bound_duals(bounds.flow_upper), bound_duals(bounds.flow_lower), bounds.lines)
        line_dual[l] += bounds.flow_factor*(d_upper - d_lower)
    end
    for (d, l) in zip(bound_duals(bounds.one_way_upper), bounds.one_way_lines)
        line_dual[l] += bounds.flow_factor*d
    end
    return capacity_dual, line_dual
end

# Capacities a subproblem is solved at (MW): bound changes on the fixed x / x_line variables and on the
# variables they limit, made in place in the solver so the next solve can warm-start from the previous
# basis (prepare_subproblem_start!). Always go through this: fixing x alone leaves those limits behind.
# Slightly negative capacities count as zero in the rows that hold x too (see set_capacity_bounds!): at -0.02 MW of
# storage, charge + discharge <= x has no solution.
function set_subproblem_capacity!(SP::Model, capacity::AbstractVector{<:Real}, capacity_line::AbstractVector{<:Real})
    capacity, capacity_line = max.(capacity, 0.0), max.(capacity_line, 0.0)
    fix.(SP[:x], capacity)
    fix.(SP[:x_line], capacity_line)
    set_capacity_bounds!(SP, capacity, capacity_line)
    return SP
end

# Run right before each solve of a subproblem. Its first "Cold subproblem rounds" solves start from
# scratch, and later ones warm-start from the previous solve's basis. The master's first few capacity
# points are far apart, and simplex from a basis that no longer fits is much slower than starting
# over: on the 16-zone Della run the second round took 2,123 s, against 27 s for the first (cold) one.
# Missing or 0 means always warm-start.
function prepare_subproblem_start!(ED::Model, settings)
    solves, cold_rounds = ED.ext[:Solve_count], get(settings, "Cold subproblem rounds", 0)
    if settings["Solver"] == "Gurobi"
        # 0 ignores the previous basis; 1 is Gurobi's default. Only set when it changes.
        if solves == 0 && cold_rounds > 0
            set_optimizer_attribute(ED, "LPWarmStart", 0)
        elseif solves == cold_rounds
            set_optimizer_attribute(ED, "LPWarmStart", 1)
        end
    elseif settings["Solver"] == "HiGHS" && 0 < solves < cold_rounds
        # HiGHS has no such option, so drop its basis and solution (the model and options stay)
        HiGHS.Highs_clearSolver(unsafe_backend(ED))
    end
    ED.ext[:Solve_count] = solves + 1
    return nothing
end

# Solves one subproblem and returns write_subproblem_results' Dict plus "coeff": 1 if the solve reached
# optimality, else 0 (with a warning). The master multiplies the cut's alpha by it (add_optimality_cuts!).
function run_subproblem(ED::Model, inputs, settings; minimal_payload::Bool=false)
    output = Dict{String, Any}()

    prepare_subproblem_start!(ED, settings)
    optimize!(ED)
    _log_solver_work!("SP", ED, settings)
    if termination_status(ED) != MOI.OPTIMAL
        @warn("Subproblem did not solve to optimality. Status: $(termination_status(ED))")
        output["coeff"] = 0
    else
        output["coeff"] = 1
    end
    
    output_full = write_subproblem_results(ED,inputs, settings; minimal_payload=minimal_payload)
    output = merge(output, output_full)

    return output
end

# How each write_subproblem_results key combines across a scenario's time blocks (in block order).
# Totals add up, the solve status is the worst block's, and hourly series are stacked along time.
const BLOCK_SUM_KEYS = ("SP objective", "capacity dual", "line dual", "Cost by zone", "Emissions by zone", "Emissions", "Non-served energy",
                        "Outcomes by zone", "Annual generation", "Hours")
const BLOCK_TIME_ROW_KEYS = ("Power price", "Load shedding", "Net Flow", "CRM dual", "CRM slack")        # T × ·
const BLOCK_TIME_COLUMN_KEYS = ("Generation", "Storage charging", "Storage discharging")                # · × T

# One scenario's result from the results of its blocks. Every key needs a rule above, so a new
# subproblem output can't be silently dropped.
# Every merged result also carries its blocks' own cut terms (Block SP objective, Block capacity
# dual, Block line dual, Block coeff; one entry or column per block, B = 1 included): the master
# builds one optimality cut per block from them (add_optimality_cuts!).
function merge_block_results(outs::AbstractVector)
    block_terms = Dict{String, Any}(
        "Block SP objective" => [o["SP objective"] for o in outs],
        "Block capacity dual" => reduce(hcat, [o["capacity dual"] for o in outs]),
        "Block line dual" => reduce(hcat, [o["line dual"] for o in outs]),
        "Block coeff" => [o["coeff"] for o in outs])
    length(outs) == 1 && return merge(outs[1], block_terms)
    merged = Dict{String, Any}()
    for key in keys(outs[1])
        parts = [o[key] for o in outs]
        if key == "coeff"
            merged[key] = minimum(parts)
        elseif key in BLOCK_SUM_KEYS
            merged[key] = sum(parts)
        elseif key in BLOCK_TIME_ROW_KEYS
            merged[key] = reduce(vcat, parts)
        elseif key in BLOCK_TIME_COLUMN_KEYS
            merged[key] = reduce(hcat, parts)
        else
            error("merge_block_results: no rule for subproblem output \"$(key)\". Add it to one of the BLOCK_*_KEYS lists.")
        end
    end
    return merge!(merged, block_terms)
end

# The per-block cut terms of a run_all_subproblems result (S × F × K), as the arrays
# add_optimality_cuts! takes: objective and coeff S × F × K × B, capacity duals R × S × F × K × B,
# line duals L × S × F × K × B. All unscaled.
function block_cut_terms(outputs_sp::AbstractArray{<:AbstractDict,3})
    S, F, K = size(outputs_sp)
    B = length(outputs_sp[1]["Block SP objective"])
    R, L = size(outputs_sp[1]["Block capacity dual"], 1), size(outputs_sp[1]["Block line dual"], 1)
    objective = [outputs_sp[s,f,k]["Block SP objective"][b] for s in 1:S, f in 1:F, k in 1:K, b in 1:B]
    coeff = [outputs_sp[s,f,k]["Block coeff"][b] for s in 1:S, f in 1:F, k in 1:K, b in 1:B]
    capacity_dual = [outputs_sp[s,f,k]["Block capacity dual"][r,b] for r in 1:R, s in 1:S, f in 1:F, k in 1:K, b in 1:B]
    line_dual = [outputs_sp[s,f,k]["Block line dual"][l,b] for l in 1:L, s in 1:S, f in 1:F, k in 1:K, b in 1:B]
    return (objective = objective, capacity_dual = capacity_dual, line_dual = line_dual, coeff = coeff)
end

# Per-block results (S × F × K × B) to per-scenario results (S × F × K)
function merge_block_results(block_results::Array{<:Any,4})
    S, F, K, _ = size(block_results)
    return [merge_block_results(view(block_results, s, f, k, :)) for s in 1:S, f in 1:F, k in 1:K]
end

# Blocking garbage collection on every process (main and workers) after a round of subproblem solves.
# Like `@everywhere GC.gc()`, it returns only once every process is done, so no process starts the
# next round still holding the last round's garbage. Keep it blocking: a fire-and-forget version
# (remote_do(GC.gc, pid) per worker, Oct 2026) passed a unit test showing every process still collected,
# but real runs then ran out of memory, and it was reverted. Any GC change needs a real-run memory check.
#
# "Worker GC threshold MB" (top-level setting) gates each process's full collection on how much it has
# allocated since its previous forced collection here. Garbage can't exceed what was allocated, so a
# process that skips holds at most that much extra (worst case threshold × number of processes over the
# node). Since subproblem capacities became fixed variables, a minimal-payload round allocates almost
# nothing, and the full collection was mostly re-marking live models. null (the default) collects
# every time, which is the previous behavior.
const LAST_FORCED_GC_TOTAL_BYTES = Ref{Int64}(0)

# One process's part of gc_all_processes!: a full collection unless it has allocated less than
# `threshold_bytes` since its last one here (nothing = always collect). Returns whether it collected.
function _gc_if_allocated(threshold_bytes::Union{Nothing,Int64})
    allocated = Base.gc_total_bytes(Base.gc_num()) - LAST_FORCED_GC_TOTAL_BYTES[]
    threshold_bytes === nothing || allocated >= threshold_bytes || return false
    GC.gc()
    LAST_FORCED_GC_TOTAL_BYTES[] = Base.gc_total_bytes(Base.gc_num())
    return true
end

# Returns how many processes collected. `pids`: the processes to collect on, all of them by default.
function gc_all_processes!(settings, pids = procs())
    mb = get(settings, "Worker GC threshold MB", nothing)
    threshold = mb === nothing ? nothing : round(Int64, mb * 2^20)
    collected = Vector{Bool}(undef, length(pids))
    @sync for (i, pid) in enumerate(pids)
        @async collected[i] = remotecall_fetch(_gc_if_allocated, pid, threshold)
    end
    return count(collected)
end

# A full collection on this process, then, on Linux, malloc_trim: glibc keeps freed memory for reuse
# instead of returning it, so a process's RSS stays at its peak. In the 16-zone GridFill, main's RSS
# sat ~190 GB above its live heap (one spontaneous trim dropped it from 226 to 123 GB), and the job's
# memory is RSS, not live heap. Returns the bytes of RSS given back (0 where RSS can't be read).
function _collect_and_trim()
    before = process_memory()
    GC.gc()
    Sys.islinux() && ccall(:malloc_trim, Cint, (Csize_t,), 0)
    after = process_memory()
    return before.rss_is_peak ? 0 : before.rss - after.rss
end

# Blocking full collection and trim on every process (see _collect_and_trim), for the boundaries of
# GridFill's stages and the cut export. Blocking on purpose, like @everywhere GC.gc(): see
# gc_all_processes!. Not used per Benders iteration (gc_all_processes!), where the trim isn't needed.
# Returns the total bytes of RSS given back.
function release_freed_memory!()
    pids = procs()
    freed = zeros(Int, length(pids))
    @sync for (i, pid) in enumerate(pids)
        @async freed[i] = remotecall_fetch(_collect_and_trim, pid)
    end
    return sum(freed)
end

# Solves every subproblem at one capacity point (capacity: resources, capacity_line: lines, MW), each
# on the worker that holds it or on the main process, and returns one merged result per scenario
# (S × F × K, see merge_block_results). With minimal_payload, results hold only the objective and the
# capacity and line duals, which is all a Benders iteration needs.
function run_all_subproblems(SPs::SubproblemSet, inputs, settings, capacity::Vector{Float64},
        capacity_line::Vector{Float64};
        minimal_payload::Bool=get(settings, "Minimal worker payload flag", true))

    on_workers(SPs) && return only(run_subproblems_batch(SPs, inputs, settings, [capacity], [capacity_line]; minimal_payload = minimal_payload))
    scenario_dims(SPs) == (1, 1, 1) && log_detail("One scenario loaded, running on this process")
    set_capacity_parameters!(SPs, capacity, capacity_line)
    return merge_block_results([run_subproblem(SP, inputs, settings; minimal_payload = minimal_payload) for SP in SPs.models])
end

# run_all_subproblems for a batch of capacity points. Subproblems stay on the workers that
# own them (build_all_subproblems); each worker gets ONE call that loops over the batch for its
# own subproblems, so no two in-flight calls share a cached model and no per-point GC/dispatch.
# When other processes solve this set too (SPs.turn), the whole round, the workers' garbage collection
# included, happens in this process's turn.
# Returns one S × F × K results array per point, identical to run_all_subproblems' output.
function run_subproblems_batch(SPs::SubproblemSet, inputs, settings, capacities::Vector{Vector{Float64}},
        capacity_lines::Vector{Vector{Float64}};
        minimal_payload::Bool=get(settings, "Minimal worker payload flag", true))
    n = length(capacities)
    length(capacity_lines) == n || error("run_subproblems_batch: $(n) capacity vectors but $(length(capacity_lines)) line vectors.")
    if !on_workers(SPs)
        return [run_all_subproblems(SPs, inputs, settings, capacities[i], capacity_lines[i]; minimal_payload=minimal_payload) for i in 1:n]
    end
    _check_worker_set(SPs)
    block_results = [Array{Dict{String, Any},4}(undef, size(SPs)...) for _ in 1:n]
    with_turn(SPs.turn) do
        @sync for (pid, scenario_keys) in SPs.owners
            @async begin
                out = remotecall_fetch(_run_cached_batch!, pid, SPs.build_id, scenario_keys, capacities, capacity_lines, minimal_payload)
                for i in 1:n, (j, key) in enumerate(scenario_keys)
                    block_results[i][key...] = out[i][j]
                end
            end
        end
        SPs.turn === nothing ? gc_all_processes!(settings) : gc_all_processes!(settings, collect(keys(SPs.owners)))
    end
    SPs.turn === nothing || gc_all_processes!(settings, [myid()])   # own garbage, without holding up the workers
    return [merge_block_results(r) for r in block_results]
end

# True when the per-scenario time series (generation/price/nse.csv) get written: both flags are on,
# the same test write_results_benders applies before write_raw_scenario_results.
writes_scenario_time_series(settings) = settings["Run settings"]["Write case files"] && settings["Write all scenarios flag"]

# A solved subproblem's results: its objective ("SP objective") and the duals of its fixed capacities
# ("capacity dual", "line dual"), rescaled to $ and $/MW; without minimal_payload also costs,
# emissions and outcomes by zone, and the hourly series when writes_scenario_time_series(settings).
function write_subproblem_results(ED::Model, inputs, settings; minimal_payload::Bool=false)
    output = Dict{String, Any}()

    
    availability_scenario = ED.ext[:Availability_scenario]
    period_weights_scenario = ED.ext[:Period_weights_scenario]

    # Settings
    storage_flag = inputs["Storage flag"]
    crm_flag = settings["CRM flag"]

    # Parameters
    co2_factors = inputs["CO2 emission intensities"]
    
    # Representative periods
    t_weights = period_weights_scenario


    # Sets (T is this block's hours, see build_subproblem)
    T = length(t_weights)
    G = inputs["Number of generation resources"]
    O =  inputs["Number of storage resources"]
    storage_flag = O > 0
    L = inputs["Number of lines"]
    Z = inputs["Number of zones"]


    max_nse = settings["Max nse"] # percentage of demand that can be curtailed in each segments
    nse_segs = length(max_nse)
    
    
    capacity_dual, line_dual = capacity_duals(ED)
    output["capacity dual"] = capacity_dual.*settings["Scaling factor cost"]
    output["line dual"] = line_dual.*settings["Scaling factor cost"]

    output["SP objective"] = objective_value(ED).*(settings["Scaling factor cost"]*settings["Scaling factor demand"])
    if minimal_payload
        return output
    end
    output["Cost by zone"] = value.(ED[:cost_by_zone]).*settings["Scaling factor cost"]
    output["Emissions by zone"] = value.(ED[:emissions_by_zone])
    generation = value.(ED[:g])
    output["Emissions"] = sum(t_weights[t]*generation[r,t]*co2_factors[r] for r in 1:G, t in 1:T)
    # Annual MWh over all zones and NSE segments (voluntary curtailment included), for the Summary
    nse = value.(ED[:total_nse])
    output["Non-served energy"] = sum(t_weights[t]*nse[t,z] for t in 1:T, z in 1:Z)*settings["Scaling factor demand"]
    # Annual results by zone and by generator, for the outcome file (src/results/Write_outcomes.jl)
    output["Outcomes by zone"] = zonal_outcomes(ED, inputs, settings)
    output["Annual generation"] = vec(sum(generation .* t_weights'; dims = 2)).*settings["Scaling factor demand"]   # MWh
    output["Hours"] = sum(t_weights)
    # Hourly series are read only by write_raw_scenario_results, so they're only built when it will
    # run. At 16 zones they'd be nearly all of a full payload (the prices alone came to ~2 GB on main
    # per 64-sample GridFill batch, and the rest to ~119 GB).
    if writes_scenario_time_series(settings)
        output["Power price"] = dual.(ED[:power_balance]).*settings["Scaling factor cost"]./t_weights
        output["Load shedding"] = nse
        # As sent, forward minus reverse. With losses the receiving zone gets less (net_line_imports).
        net_flow = value.(ED[:flow])
        for (i, l) in enumerate(findall(>(0), inputs["Line losses"]))
            net_flow[:, l] .-= value.(ED[:reverse_flow][:, i])
        end
        output["Net Flow"] = net_flow
        if crm_flag
            output["CRM dual"] = dual.(ED[:cCapacityResMargin]).*settings["Scaling factor cost"]./t_weights
            output["CRM slack"] = value.(ED[:vCRMSlack])
        end
        output["Generation"] = generation
        if storage_flag
            output["Storage charging"] = value.(ED[:z_ch])
            output["Storage discharging"] = value.(ED[:z_dch])
        end
    end

    return output
end