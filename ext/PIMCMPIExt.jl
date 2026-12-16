# MPIEx: independent replicas and coupled non-reversible parallel tempering across MPI ranks
# (docs/architecture/decisions/0094-mpi-extension.md). Loaded automatically by Julia when the
# user loads MPI. Core PIMC stays free of MPI and remains trimmable.
module PIMCMPIExt

using MPI: MPI
using PathIntegralMonteCarlo: PathIntegralMonteCarlo, BinningAccumulator, HistogramAccumulator, MPIEx, RatioAccumulator, SerialEx, Tempering, ThreadedEx, measure!, thermalise!
using Random: Xoshiro

# ---------------------------------------------------------------------------------------------
# Boundary validation and rank partitioning

function check_mpi(executor::MPIEx)
    MPI.Initialized() || throw(ArgumentError("MPI must be initialized (`MPI.Init()`) before using MPIEx"))
    executor.comm isa MPI.Comm ||
        throw(ArgumentError("MPIEx requires an MPI.Comm, got $(typeof(executor.comm))"))
    (executor.local_executor isa SerialEx || executor.local_executor isa ThreadedEx) ||
        throw(ArgumentError("MPIEx local_executor must be SerialEx() or ThreadedEx(), got $(typeof(executor.local_executor))"))
    comm = executor.comm::MPI.Comm
    return comm, MPI.Comm_size(comm), MPI.Comm_rank(comm)
end

# Contiguous partition of `1:count` across `nprocs` ranks (0-based `rank`), in strict
# ascending order so gathered buffers are already ordered `1:count`.
function rank_replicas(count::Int, nprocs::Int, rank::Int)
    base, rem = divrem(count, nprocs)
    lo = rank * base + min(rank, rem) + 1
    len = base + (rank < rem ? 1 : 0)
    return lo:(lo + len - 1)
end

function run_local_range(f::F, local_executor::PathIntegralMonteCarlo.AbstractExecutor, range::UnitRange{Int}) where {F}
    isempty(range) && return nothing
    offset = first(range) - 1
    PathIntegralMonteCarlo.foreach_replica(k -> f(offset + k), local_executor, length(range))
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Binary packing and gathering of observable accumulators

function pack_accumulators!(io::IOBuffer, acc::BinningAccumulator)
    write(io, acc.deviations, acc.squares, acc.counts, acc.pending, acc.sums)
    return nothing
end

function unpack_accumulators!(io::IOBuffer, acc::BinningAccumulator)
    read!(io, acc.deviations)
    read!(io, acc.squares)
    read!(io, acc.counts)
    read!(io, acc.pending)
    read!(io, acc.sums)
    return nothing
end

function pack_accumulators!(io::IOBuffer, acc::RatioAccumulator)
    pack_accumulators!(io, acc.numerator)
    pack_accumulators!(io, acc.denominator)
    pack_accumulators!(io, acc.sum)
    return nothing
end

function unpack_accumulators!(io::IOBuffer, acc::RatioAccumulator)
    unpack_accumulators!(io, acc.numerator)
    unpack_accumulators!(io, acc.denominator)
    unpack_accumulators!(io, acc.sum)
    return nothing
end

function pack_accumulators!(io::IOBuffer, acc::HistogramAccumulator)
    write(io, acc.numerators, acc.denominators, acc.state)
    return nothing
end

function unpack_accumulators!(io::IOBuffer, acc::HistogramAccumulator)
    read!(io, acc.numerators)
    read!(io, acc.denominators)
    read!(io, acc.state)
    return nothing
end

pack_accumulators!(::IOBuffer, ::AbstractArray) = nothing
pack_accumulators!(::IOBuffer, ::PathIntegralMonteCarlo.OpenClose) = nothing
unpack_accumulators!(::IOBuffer, ::AbstractArray) = nothing
unpack_accumulators!(::IOBuffer, ::PathIntegralMonteCarlo.OpenClose) = nothing

@generated function pack_accumulators!(io::IOBuffer, x::T) where {T}
    isbitstype(T) && return :nothing
    return quote
        $((:(pack_accumulators!(io, getfield(x, $i))) for i in 1:fieldcount(T))...)
        return nothing
    end
end

@generated function unpack_accumulators!(io::IOBuffer, x::T) where {T}
    isbitstype(T) && return :nothing
    return quote
        $((:(unpack_accumulators!(io, getfield(x, $i))) for i in 1:fieldcount(T))...)
        return nothing
    end
end

function gather_observable_parts!(parts, local_range::UnitRange{Int}, comm::MPI.Comm)
    io = IOBuffer()
    for i in local_range
        pack_accumulators!(io, parts[i])
    end
    local_bytes = take!(io)
    counts = MPI.Allgather(Cint(length(local_bytes)), comm)
    recvbuf = Vector{UInt8}(undef, sum(Int, counts))
    MPI.Allgatherv!(local_bytes, MPI.VBuffer(recvbuf, counts), comm)
    rio = IOBuffer(recvbuf)
    for i in eachindex(parts)
        unpack_accumulators!(rio, parts[i])
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Independent Replicas on MPIEx

function PathIntegralMonteCarlo.run_thermalise!(r, steps::Int, executor::MPIEx)
    _, nprocs, rank = check_mpi(executor)
    local_range = rank_replicas(length(r), nprocs, rank)
    run_local_range(i -> thermalise!(r.systems[i], r.moves[i]; steps), executor.local_executor, local_range)
    return nothing
end

function PathIntegralMonteCarlo.run_measure!(r, parts, steps::Int, every::Int, executor::MPIEx)
    comm, nprocs, rank = check_mpi(executor)
    local_range = rank_replicas(length(r), nprocs, rank)
    run_local_range(i -> measure!(r.systems[i], r.moves[i], parts[i]; steps, every), executor.local_executor, local_range)
    gather_observable_parts!(parts, local_range, comm)
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Coupled non-reversible parallel tempering (DEO) on MPIEx

# Partner replica index in `1:K` for 1-based replica `idx` on a DEO round, or `0` if unpaired.
function mpi_partner(idx::Int, K::Int, even::Bool)
    if even
        return isodd(idx) ? (idx < K ? idx + 1 : 0) : idx - 1
    else
        return iseven(idx) ? (idx < K ? idx + 1 : 0) : (idx > 1 ? idx - 1 : 0)
    end
end

function pack_config_meta!(buf::Vector{Int}, s::PathIntegralMonteCarlo.System, dir::Int8)
    cap = length(s.next)
    @inbounds for i in 1:cap # bounds: buf has length cap + 6
        buf[i] = s.next[i]
    end
    buf[cap + 1] = PathIntegralMonteCarlo.nparticles(s)
    (; head, slice, gap, limit) = PathIntegralMonteCarlo.worm_state(s)
    buf[cap + 2] = head
    buf[cap + 3] = slice
    buf[cap + 4] = gap
    buf[cap + 5] = limit
    buf[cap + 6] = Int(dir)
    return nothing
end

function unpack_config_meta!(s::PathIntegralMonteCarlo.System, buf::Vector{Int})
    cap = length(s.next)
    @inbounds for i in 1:cap # bounds: buf has length cap + 6
        s.next[i] = buf[i]
    end
    n = buf[cap + 1]
    PathIntegralMonteCarlo.set_state_count!(s.state, n)
    for p in 1:n
        s.prev[s.next[p]] = p
    end
    for p in (n + 1):cap
        s.prev[p] = p
    end
    PathIntegralMonteCarlo.set_worm!(s, buf[cap + 2], buf[cap + 3], buf[cap + 4], buf[cap + 5])
    return Int8(buf[cap + 6])
end

function mpi_swap_round!(
        t::Tempering, idx::Int, K::Int, comm::MPI.Comm,
        send_meta::Vector{Int}, recv_meta::Vector{Int},
        half_send::Vector{Float64}, half_recv::Vector{Float64},
        dir_ref::Base.RefValue{Int8}, trips_ref::Base.RefValue{Int},
        local_attempts_ref::Base.RefValue{Int}, local_accepts_ref::Base.RefValue{Int},
    )
    partner = mpi_partner(idx, K, t.even)
    round_num = t.rounds + 1
    if partner != 0
        pair_idx = min(idx, partner)
        partner_rank = partner - 1
        s_self, m_self = t.systems[idx], t.moves[idx]
        s_partner, m_partner = t.systems[partner], t.moves[partner]

        pack_config_meta!(send_meta, s_self, dir_ref[])
        MPI.Sendrecv!(s_self.r, s_partner.r, comm; dest = partner_rank, source = partner_rank, sendtag = 0, recvtag = 0)
        MPI.Sendrecv!(send_meta, recv_meta, comm; dest = partner_rank, source = partner_rank, sendtag = 1, recvtag = 1)
        partner_dir = unpack_config_meta!(s_partner, recv_meta)

        my_half = PathIntegralMonteCarlo.half_log_weight_difference(s_self, m_self, s_partner, m_partner)
        half_send[1] = my_half
        MPI.Sendrecv!(half_send, half_recv, comm; dest = partner_rank, source = partner_rank, sendtag = 2, recvtag = 2)
        Δ = idx < partner ? (my_half + half_recv[1]) : (half_recv[1] + my_half)

        pair_rng = Xoshiro(PathIntegralMonteCarlo.pair_swap_seed(t.seed, round_num, pair_idx))
        idx == pair_idx && (local_attempts_ref[] += 1)
        if PathIntegralMonteCarlo.metropolis(pair_rng, Δ)
            copyto!(s_self.r, s_partner.r)
            copyto!(s_self.next, s_partner.next)
            copyto!(s_self.prev, s_partner.prev)
            PathIntegralMonteCarlo.set_state_count!(s_self.state, PathIntegralMonteCarlo.nparticles(s_partner))
            if PathIntegralMonteCarlo.has_worm(m_self)
                mbar = PathIntegralMonteCarlo.largest_gap(PathIntegralMonteCarlo.worm_move(m_self), s_self)
                hb, sb, gb = PathIntegralMonteCarlo.worm_state(s_partner)
                if gb == 0
                    PathIntegralMonteCarlo.set_worm!(s_self, 0, 0, 0, 0)
                else
                    PathIntegralMonteCarlo.set_worm!(s_self, hb, sb, gb, mbar)
                end
            end
            PathIntegralMonteCarlo.refresh_potential!(s_self)
            PathIntegralMonteCarlo.refresh_bounds_and_cells!(s_self)
            PathIntegralMonteCarlo.refresh_pairs!(s_self)
            if PathIntegralMonteCarlo.coupled_forces(s_self)
                PathIntegralMonteCarlo.invalidate_forces!(s_self)
                fill!(s_self.force_cache.forces, 0.0)
            end
            dir_ref[] = partner_dir
            idx == pair_idx && (local_accepts_ref[] += 1)
        end
    end
    if idx == K && dir_ref[] == PathIntegralMonteCarlo.WALK_UP
        dir_ref[] = PathIntegralMonteCarlo.WALK_DOWN
    end
    if idx == 1
        if dir_ref[] == PathIntegralMonteCarlo.WALK_DOWN
            trips_ref[] += 1
            dir_ref[] = PathIntegralMonteCarlo.WALK_UP
        elseif dir_ref[] == PathIntegralMonteCarlo.WALK_NONE
            dir_ref[] = PathIntegralMonteCarlo.WALK_UP
        end
    end
    t.even = !t.even
    t.rounds = round_num
    return nothing
end

function sync_tempering_stats!(
        t::Tempering, K::Int, comm::MPI.Comm,
        dir_val::Int8, trips_val::Int, local_attempts::Int, local_accepts::Int,
    )
    all_attempts = MPI.Allgather(local_attempts, comm)
    all_accepts = MPI.Allgather(local_accepts, comm)
    for i in 1:(K - 1)
        t.swap_attempts[i] += all_attempts[i]
        t.swap_accepts[i] += all_accepts[i]
    end
    t.trips = MPI.bcast(trips_val, 0, comm)
    all_dirs = MPI.Allgather(dir_val, comm)
    copyto!(t.direction, all_dirs)
    return nothing
end

function check_mpi_tempering(t::Tempering, executor::MPIEx)
    comm, nprocs, rank = check_mpi(executor)
    K = length(t)
    nprocs == K || throw(ArgumentError("MPIEx tempering requires MPI.Comm_size(comm) == length(t), got $nprocs ranks for $K replicas"))
    return comm, K, rank + 1
end

function PathIntegralMonteCarlo.run_tempering_thermalise!(t::Tempering, steps::Int, swap_every::Int, executor::MPIEx)
    comm, K, idx = check_mpi_tempering(t, executor)
    s_self, m_self = t.systems[idx], t.moves[idx]
    cumulative = PathIntegralMonteCarlo.check_thermalise(s_self, m_self)
    PathIntegralMonteCarlo.resume_all!(m_self)

    cap = length(s_self.next)
    send_meta = Vector{Int}(undef, cap + 6)
    recv_meta = Vector{Int}(undef, cap + 6)
    half_send = Vector{Float64}(undef, 1)
    half_recv = Vector{Float64}(undef, 1)
    dir_ref = Ref(t.direction[idx])
    trips_ref = Ref(t.trips)
    local_attempts_ref = Ref(0)
    local_accepts_ref = Ref(0)

    done = 0
    while done < steps
        chunk = min(swap_every, steps - done)
        PathIntegralMonteCarlo.sweep!(s_self, m_self, cumulative, chunk, (), typemax(Int), true)
        done += chunk
        if chunk == swap_every
            mpi_swap_round!(
                t, idx, K, comm, send_meta, recv_meta, half_send, half_recv,
                dir_ref, trips_ref, local_attempts_ref, local_accepts_ref,
            )
        end
    end
    PathIntegralMonteCarlo.settle_all!(m_self)
    sync_tempering_stats!(t, K, comm, dir_ref[], trips_ref[], local_attempts_ref[], local_accepts_ref[])
    return nothing
end

function PathIntegralMonteCarlo.run_tempering_measure!(
        t::Tempering, obs::Vector{O}, steps::Int, swap_every::Int, every::Int, executor::MPIEx,
    ) where {O <: Tuple}
    comm, K, idx = check_mpi_tempering(t, executor)
    s_self, m_self, obs_self = t.systems[idx], t.moves[idx], obs[idx]
    cumulative = PathIntegralMonteCarlo.check_measure(s_self, m_self, obs_self)

    cap = length(s_self.next)
    send_meta = Vector{Int}(undef, cap + 6)
    recv_meta = Vector{Int}(undef, cap + 6)
    half_send = Vector{Float64}(undef, 1)
    half_recv = Vector{Float64}(undef, 1)
    dir_ref = Ref(t.direction[idx])
    trips_ref = Ref(t.trips)
    local_attempts_ref = Ref(0)
    local_accepts_ref = Ref(0)

    done = 0
    while done < steps
        chunk = min(swap_every, steps - done)
        PathIntegralMonteCarlo.sweep_from!(s_self, m_self, cumulative, done, chunk, obs_self, every, false)
        done += chunk
        if chunk == swap_every
            mpi_swap_round!(
                t, idx, K, comm, send_meta, recv_meta, half_send, half_recv,
                dir_ref, trips_ref, local_attempts_ref, local_accepts_ref,
            )
        end
    end
    sync_tempering_stats!(t, K, comm, dir_ref[], trips_ref[], local_attempts_ref[], local_accepts_ref[])
    gather_observable_parts!(obs, idx:idx, comm)
    return nothing
end

end
