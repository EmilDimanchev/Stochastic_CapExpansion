export CutPacket, pack_cuts, absorb_cuts!

#=====================================

Cuts as plain data, to copy them between the cut pools of different processes

Parallel masters (src/model/master/parallel_masters.jl) each have their own master problem and CutPool.
A pool refers to its master's JuMP variables, which mean nothing in another process, so cuts travel
as a CutPacket: the archive's columns, which number the capacities and cost estimates by position. Two
masters built from the same inputs and settings number them the same way. A packet is a few plain arrays,
so it's sent as whole blocks of memory.

  pack_cuts      - copies cuts (live or archived) out of a pool; the pool doesn't change
  absorb_cuts!   - adds a packet's cuts to another pool's archive, from where seed! and separate!
                   bring them into the master when they're needed

Trim stamps. trim_cuts! ranks cuts by when they last bound, on a clock that counts the pool's own
prune! calls, so two pools' stamps can't be compared. A packet covers the stretch of its pool's
clock after `clock_start`. absorb_cuts! places that stretch right after the receiving pool's current
time, as if the sender's work had been done there, and moves the clock past it.

=====================================#

struct CutPacket
    slopes::Vector{Float64}                # as in CutPool, one cut after the other
    alpha_of::Vector{Int}
    alpha_coeff::Vector{Float64}
    b::Vector{Float64}
    names::Vector{String}
    stats::Vector{Tuple{Int, Int}}         # (created, last_bound) of each cut, on the sender's clock
    bound::Vector{Tuple{String, Int}}      # every cut that bound after clock_start, in the packet or not => last_bound
    clock_start::Int
    clock_end::Int
end

n_cuts(packet::CutPacket) = length(packet.names)

# Where cut j's slopes are, with n_x entries per cut
_slope_range(n_x::Int, j::Int) = (j-1)*n_x+1:j*n_x

# The cuts `names` (those still in the pool; others are skipped) and what has bound since clock_start
function pack_cuts(pool::CutPool, MP::Model, names; clock_start::Int = 0)
    _use_master!(pool, MP)
    archived = [n for n in names if haskey(pool.colof, n)]
    live = [n for n in names if haskey(pool.live, n)]
    cols = [pool.colof[n] for n in archived]
    slopes, alpha_of, alpha_coeff, b = vec(slope_matrix(pool)[:, cols]), pool.alpha_of[cols], pool.alpha_coeff[cols], pool.b[cols]
    for n in live
        terms, rhs = cut_row(pool.live[n])
        _append_row!(slopes, alpha_of, alpha_coeff, pool, terms)
        push!(b, rhs)
    end
    packed = vcat(archived, live)
    stats = Tuple{Int, Int}[get(pool.stats, n, (pool.clock, 0)) for n in packed]
    bound = Tuple{String, Int}[(n, last_bound) for (n, (_, last_bound)) in pool.stats if last_bound > clock_start]
    return CutPacket(slopes, alpha_of, alpha_coeff, b, packed, stats, bound, clock_start, pool.clock)
end

# The packet's cuts named in `keep`, e.g. only those that bound. Stamps and clock stay as they were.
function select_cuts(packet::CutPacket, keep)
    kept, n_x = findall(in(keep), packet.names), n_cuts(packet) == 0 ? 0 : length(packet.slopes) ÷ n_cuts(packet)
    slopes = reshape(view(packet.slopes, :), n_x, n_cuts(packet))[:, kept]
    return CutPacket(vec(slopes), packet.alpha_of[kept], packet.alpha_coeff[kept], packet.b[kept], packet.names[kept], packet.stats[kept],
                     packet.bound, packet.clock_start, packet.clock_end)
end

# Adds the packet's cuts that the pool doesn't have yet to its archive, exactly as they were, and
# updates the trim stamps (see the top of this file). Returns how many cuts were added.
function absorb_cuts!(pool::CutPool, MP::Model, packet::CutPacket)
    _use_master!(pool, MP)
    shift = pool.clock - packet.clock_start
    translate(stamp) = stamp > packet.clock_start ? stamp + shift : 0
    new = [j for (j, n) in enumerate(packet.names) if !haskey(pool.live, n) && !haskey(pool.colof, n)]
    n_x = length(pool.x_vars)
    length(packet.slopes) == n_x*n_cuts(packet) || error("absorb_cuts!: the packet's cuts don't have this master's $n_x capacities.")
    sizehint!(pool.slopes, length(pool.slopes) + n_x*length(new))
    foreach(j -> append!(pool.slopes, view(packet.slopes, _slope_range(n_x, j))), new)
    append!(pool.alpha_of, packet.alpha_of[new])
    append!(pool.alpha_coeff, packet.alpha_coeff[new])
    append!(pool.b, packet.b[new])
    _register_columns!(pool, packet.names[new])
    for j in new
        pool.stats[packet.names[j]] = translate.(packet.stats[j])
    end
    for (n, last_bound) in packet.bound
        haskey(pool.stats, n) && (pool.stats[n] = (pool.stats[n][1], max(pool.stats[n][2], translate(last_bound))))
    end
    pool.clock += packet.clock_end - packet.clock_start
    return length(new)
end

# A new pool holding a copy of every cut of a pool packed with pack_cuts(pool, MP, all its names), whose
# first solve seeds from the same binding cuts `pool` would have: the start of a parallel master
struct PoolSnapshot
    cuts::CutPacket
    group::Int
    bound_cur::Vector{String}
    bound_prev::Vector{String}
    bound_last::Vector{String}
end

snapshot_pool(pool::CutPool, MP::Model) = PoolSnapshot(pack_cuts(pool, MP, pool_cut_names(pool)), pool.group,
    collect(pool.bound_cur), collect(pool.bound_prev), collect(pool.bound_last))

function pool_from_snapshot(snapshot::PoolSnapshot, MP::Model, settings::Dict)
    pool = CutPool(settings)
    absorb_cuts!(pool, MP, snapshot.cuts)
    pool.group = snapshot.group
    union!(pool.bound_cur, snapshot.bound_cur)
    union!(pool.bound_prev, snapshot.bound_prev)
    union!(pool.bound_last, snapshot.bound_last)
    return pool
end

# Names of every cut in the pool, live or archived
pool_cut_names(pool::CutPool) = vcat(collect(keys(pool.live)), collect(keys(pool.colof)))
