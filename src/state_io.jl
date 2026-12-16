# Versioned binary checkpoint and state IO for System, moves and observables, plus offline
# pooling of observables from saved state files. Uses pure Base binary IO in little-endian
# byte order with zero external dependencies so it remains trim-safe under `juliac --trim=safe`.

const STATE_MAGIC = (0x50, 0x49, 0x4d, 0x43, 0x53, 0x54, 0x41, 0x54) # "PIMCSTAT"
const STATE_VERSION = UInt32(1)

const SECTION_SYSTEM = UInt32(1)
const SECTION_MOVES = UInt32(2)
const SECTION_OBSERVABLES = UInt32(4)
const SECTION_MASK = SECTION_SYSTEM | SECTION_MOVES | SECTION_OBSERVABLES

const MOVE_DISPLACE = UInt8(1)
const MOVE_RESHAPE = UInt8(2)
const MOVE_PERMUTE = UInt8(3)
const MOVE_OPENCLOSE = UInt8(4)
const MOVE_ADVANCERECEDE = UInt8(5)
const MOVE_SWAP = UInt8(6)
const MOVE_MULTITRY_DISPLACE = UInt8(7)
const MOVE_EVENT_CHAIN_DISPLACE = UInt8(8)

const ACC_BINNING = UInt8(1)
const ACC_RATIO = UInt8(2)
const ACC_HISTOGRAM = UInt8(3)

# ---------------------------------------------------------------------------------------------
# Low-level little-endian IO helpers

write_scalar(io::IO, x::Float64) = (write(io, htol(x)); nothing)
write_scalar(io::IO, x::Int64) = (write(io, htol(x)); nothing)
write_scalar(io::IO, x::Int128) = (write(io, htol(x)); nothing)
write_scalar(io::IO, x::UInt64) = (write(io, htol(x)); nothing)
write_scalar(io::IO, x::UInt32) = (write(io, htol(x)); nothing)
write_scalar(io::IO, x::UInt8) = (write(io, x); nothing)

function read_scalar(io::IO, ::Type{T}) where {T}
    try
        return ltoh(read(io, T))
    catch e
        e isa EOFError && throw(ArgumentError("unexpected end of state stream"))
        rethrow()
    end
end

function write_array(io::IO, A::AbstractArray{T}) where {T}
    if ENDIAN_BOM == 0x04030201
        write(io, A)
    else
        for x in A
            write(io, htol(x))
        end
    end
    return nothing
end

function read_array!(io::IO, A::AbstractArray{T}) where {T}
    try
        read!(io, A)
    catch e
        e isa EOFError && throw(ArgumentError("unexpected end of state stream"))
        rethrow()
    end
    if ENDIAN_BOM != 0x04030201
        for i in eachindex(A)
            A[i] = ltoh(A[i])
        end
    end
    return A
end

function skip_bytes(io::IO, nbytes::UInt64)
    remaining = nbytes
    buf = Vector{UInt8}(undef, Int(min(remaining, UInt64(4096))))
    while remaining > 0
        chunk = Int(min(remaining, UInt64(length(buf))))
        got = readbytes!(io, buf, chunk)
        got == chunk || throw(ArgumentError("unexpected end of state stream"))
        remaining -= UInt64(got)
    end
    return nothing
end

function write_header(io::IO, flags::UInt32)
    for b in STATE_MAGIC
        write_scalar(io, b)
    end
    write_scalar(io, STATE_VERSION)
    write_scalar(io, flags)
    return nothing
end

function read_header(io::IO)
    for b in STATE_MAGIC
        got = read_scalar(io, UInt8)
        got == b || throw(ArgumentError("not a PIMC state stream: invalid magic header"))
    end
    version = read_scalar(io, UInt32)
    version == STATE_VERSION || throw(ArgumentError("unsupported state format version $version (expected $STATE_VERSION)"))
    flags = read_scalar(io, UInt32)
    (flags & ~SECTION_MASK) == 0 || throw(ArgumentError("unknown section flags $flags in state header"))
    return flags
end

function write_section(io::IO, tag::UInt32, f::F) where {F}
    buf = IOBuffer()
    f(buf)
    data = take!(buf)
    write_scalar(io, tag)
    write_scalar(io, UInt64(length(data)))
    write(io, data)
    return nothing
end

function read_section_header(io::IO, expected_tag::UInt32)
    tag = read_scalar(io, UInt32)
    tag == expected_tag || throw(ArgumentError("expected state section tag $expected_tag, got $tag"))
    return read_scalar(io, UInt64)
end

function skip_section(io::IO, expected_tag::UInt32)
    nbytes = read_section_header(io, expected_tag)
    skip_bytes(io, nbytes)
    return nothing
end

# ---------------------------------------------------------------------------------------------
# System section

function write_system(io::IO, s::System)
    N = nparticles(s)
    write_scalar(io, Int64(s.dim))
    write_scalar(io, Int64(s.M))
    write_scalar(io, Int64(capacity(s)))
    write_scalar(io, fixed_particle_number(s) ? UInt8(0) : UInt8(1))
    write_scalar(io, s.β)
    write_scalar(io, s.L)
    write_scalar(io, s.λ)
    write_scalar(io, Int64(N))
    write_scalar(io, rng_seed(s))
    write_scalar(io, s.rng.s0)
    write_scalar(io, s.rng.s1)
    write_scalar(io, s.rng.s2)
    write_scalar(io, s.rng.s3)
    write_scalar(io, s.rng.s4)
    (; head, slice, gap, limit) = worm_state(s)
    write_scalar(io, Int64(head))
    write_scalar(io, Int64(slice))
    write_scalar(io, Int64(gap))
    write_scalar(io, Int64(limit))
    for p in 1:N
        write_scalar(io, Int64(s.next[p]))
    end
    write_array(io, view(s.r, :, :, 1:N))
    return nothing
end

function recompute_caches!(s::System)
    N = nparticles(s)
    cap = capacity(s)
    for p in (N + 1):cap
        s.next[p] = p
        s.prev[p] = p
        s.radius[p] = 0.0
        for j in 1:s.M
            s.pot[j, p] = 0.0
            for d in 1:s.dim
                s.r[d, j, p] = 0.0
            end
        end
    end
    if cells_active(s)
        fill!(s.cells.head, 0)
        fill!(s.cells.next, 0)
        fill!(s.cells.prev, 0)
        fill!(s.cells.cell, 0)
        s.cells.max_radius[] = 0.0
    end
    for p in 1:N
        for j in 1:s.M
            s.pot[j, p] = bead_potential(s, view(s.r, :, j, p), j)
        end
        refresh_bounds!(s, p)
    end
    if pair_cached(s)
        fill!(s.pairs, 0.0)
        for j in 1:s.M, p in 1:(N - 1), q in (p + 1):N
            if link_present(s, p, j) && link_present(s, q, j)
                u = link_action(s, p, q, j)
                s.pairs[q, p, j] = u
                s.pairs[p, q, j] = u
            end
        end
    end
    if coupled_forces(s)
        c = s.force_cache
        fill!(c.forces, 0.0)
        fill!(c.sums, 0.0)
        fill!(c.stale, true)
        fill!(c.proposal_forces, 0.0)
        fill!(c.proposal_sums, 0.0)
        fill!(c.proposed, false)
        for j in 1:s.M
            load_forces!(s, j)
        end
    end
    return nothing
end

function read_system!(io::IO, s::System)
    dim = Int(read_scalar(io, Int64))
    M = Int(read_scalar(io, Int64))
    cap = Int(read_scalar(io, Int64))
    ensemble_flag = read_scalar(io, UInt8)
    β = read_scalar(io, Float64)
    L = read_scalar(io, Float64)
    λ = read_scalar(io, Float64)

    dim == s.dim || throw(ArgumentError("state dim = $dim does not match system dim = $(s.dim)"))
    M == s.M || throw(ArgumentError("state M = $M does not match system M = $(s.M)"))
    cap == capacity(s) || throw(ArgumentError("state capacity = $cap does not match system capacity = $(capacity(s))"))
    expected_flag = fixed_particle_number(s) ? UInt8(0) : UInt8(1)
    ensemble_flag == expected_flag || throw(ArgumentError("state ensemble does not match system ensemble"))
    β === s.β || throw(ArgumentError("state β = $β does not match system β = $(s.β)"))
    L === s.L || throw(ArgumentError("state L = $L does not match system L = $(s.L)"))
    λ === s.λ || throw(ArgumentError("state λ = $λ does not match system λ = $(s.λ)"))

    N = Int(read_scalar(io, Int64))
    0 <= N <= cap || throw(ArgumentError("state particle count N = $N is outside 0:$cap"))
    fixed_particle_number(s) && N != cap &&
        throw(ArgumentError("canonical state particle count N = $N does not match system N = $cap"))

    _seed = read_scalar(io, Int128)
    s0 = read_scalar(io, UInt64)
    s1 = read_scalar(io, UInt64)
    s2 = read_scalar(io, UInt64)
    s3 = read_scalar(io, UInt64)
    s4 = read_scalar(io, UInt64)

    head = Int(read_scalar(io, Int64))
    slice = Int(read_scalar(io, Int64))
    gap = Int(read_scalar(io, Int64))
    limit = Int(read_scalar(io, Int64))
    0 <= gap <= limit < M || throw(ArgumentError("invalid worm gap $gap and limit $limit for M = $M"))
    if gap == 0
        head == 0 && slice == 0 && limit == 0 ||
            throw(ArgumentError("closed state records non-zero worm fields ($head, $slice, $limit)"))
    else
        1 <= head <= N && 1 <= slice <= M ||
            throw(ArgumentError("worm head ($head, $slice) lies outside system (N = $N, M = $M)"))
    end

    next_buf = Vector{Int}(undef, N)
    seen = fill(false, N)
    for p in 1:N
        q = Int(read_scalar(io, Int64))
        1 <= q <= N && !seen[q] || throw(ArgumentError("state permutation is not a bijection on 1:$N"))
        seen[q] = true
        next_buf[p] = q
    end

    r_buf = Array{Float64, 3}(undef, dim, M, N)
    read_array!(io, r_buf)
    for x in r_buf
        isfinite(x) && -L / 2 <= x < L / 2 ||
            throw(ArgumentError("state bead coordinate $x lies outside [-L/2, L/2)"))
    end

    # Commit validated state and recompute all derived caches.
    set_state_count!(s.state, N)
    s.rng.s0 = s0
    s.rng.s1 = s1
    s.rng.s2 = s2
    s.rng.s3 = s3
    s.rng.s4 = s4
    set_worm!(s, head, slice, gap, limit)
    for p in 1:N
        q = next_buf[p]
        s.next[p] = q
        s.prev[q] = p
    end
    copyto!(view(s.r, :, :, 1:N), r_buf)
    recompute_caches!(s)
    return s
end

# ---------------------------------------------------------------------------------------------
# Moves section

function write_stats(io::IO, c::MoveStats)
    write_scalar(io, Int64(c.counts[ATTEMPTED]))
    write_scalar(io, Int64(c.counts[ACCEPTED]))
    write_scalar(io, Int64(c.counts[WINDOW_ATTEMPTED]))
    write_scalar(io, Int64(c.counts[WINDOW_ACCEPTED]))
    return nothing
end

function read_stats!(io::IO, c::MoveStats)
    attempted = Int(read_scalar(io, Int64))
    accepted = Int(read_scalar(io, Int64))
    window_attempted = Int(read_scalar(io, Int64))
    window_accepted = Int(read_scalar(io, Int64))
    attempted >= 0 && accepted >= 0 && accepted <= attempted &&
        window_attempted >= 0 && window_accepted >= 0 && window_accepted <= window_attempted ||
        throw(ArgumentError("invalid move statistics counts"))
    c.counts[ATTEMPTED] = attempted
    c.counts[ACCEPTED] = accepted
    c.counts[WINDOW_ATTEMPTED] = window_attempted
    c.counts[WINDOW_ACCEPTED] = window_accepted
    return nothing
end

function write_move(io::IO, m::Displace)
    write_scalar(io, MOVE_DISPLACE)
    write_stats(io, m.stats)
    write_scalar(io, m.step[])
    return nothing
end

function read_move!(io::IO, m::Displace)
    tag = read_scalar(io, UInt8)
    tag == MOVE_DISPLACE || throw(ArgumentError("expected Displace move (tag $MOVE_DISPLACE), got tag $tag"))
    read_stats!(io, m.stats)
    step = read_scalar(io, Float64)
    0 < step < Inf || throw(ArgumentError("invalid Displace step $step"))
    m.step[] = step
    return nothing
end

function write_move(io::IO, m::MultiTryDisplace)
    write_scalar(io, MOVE_MULTITRY_DISPLACE)
    write_stats(io, m.stats)
    write_scalar(io, m.step[])
    write_scalar(io, Int64(m.trials))
    return nothing
end

function read_move!(io::IO, m::MultiTryDisplace)
    tag = read_scalar(io, UInt8)
    tag == MOVE_MULTITRY_DISPLACE || throw(ArgumentError("expected MultiTryDisplace move (tag $MOVE_MULTITRY_DISPLACE), got tag $tag"))
    read_stats!(io, m.stats)
    step = read_scalar(io, Float64)
    0 < step < Inf || throw(ArgumentError("invalid MultiTryDisplace step $step"))
    trials = Int(read_scalar(io, Int64))
    trials == m.trials || throw(ArgumentError("state MultiTryDisplace trials = $trials does not match move trials = $(m.trials)"))
    m.step[] = step
    return nothing
end

function write_move(io::IO, m::EventChainDisplace)
    write_scalar(io, MOVE_EVENT_CHAIN_DISPLACE)
    write_stats(io, m.stats)
    write_scalar(io, m.chain_length)
    return nothing
end

function read_move!(io::IO, m::EventChainDisplace)
    tag = read_scalar(io, UInt8)
    tag == MOVE_EVENT_CHAIN_DISPLACE || throw(ArgumentError("expected EventChainDisplace move (tag $MOVE_EVENT_CHAIN_DISPLACE), got tag $tag"))
    read_stats!(io, m.stats)
    chain_length = read_scalar(io, Float64)
    chain_length == m.chain_length || throw(ArgumentError("state EventChainDisplace chain_length = $chain_length does not match move chain_length = $(m.chain_length)"))
    return nothing
end

function write_move(io::IO, m::Reshape)
    write_scalar(io, MOVE_RESHAPE)
    write_stats(io, m.stats)
    write_scalar(io, Int64(m.slices[]))
    return nothing
end

function read_move!(io::IO, m::Reshape)
    tag = read_scalar(io, UInt8)
    tag == MOVE_RESHAPE || throw(ArgumentError("expected Reshape move (tag $MOVE_RESHAPE), got tag $tag"))
    read_stats!(io, m.stats)
    slices = Int(read_scalar(io, Int64))
    slices >= 2 || throw(ArgumentError("invalid Reshape slices $slices"))
    m.slices[] = slices
    return nothing
end

function write_move(io::IO, m::Permute)
    write_scalar(io, MOVE_PERMUTE)
    write_stats(io, m.stats)
    write_scalar(io, Int64(m.slices))
    return nothing
end

function read_move!(io::IO, m::Permute)
    tag = read_scalar(io, UInt8)
    tag == MOVE_PERMUTE || throw(ArgumentError("expected Permute move (tag $MOVE_PERMUTE), got tag $tag"))
    read_stats!(io, m.stats)
    slices = Int(read_scalar(io, Int64))
    slices == m.slices || throw(ArgumentError("state Permute slices = $slices does not match move slices = $(m.slices)"))
    return nothing
end

function write_sector_tally(io::IO, t::SectorTally)
    write_scalar(io, t.g)
    write_scalar(io, t.z)
    write_scalar(io, t.attempts)
    write_scalar(io, Int64(t.cycles))
    write_scalar(io, t.g_cycles)
    write_scalar(io, t.z_cycles)
    write_scalar(io, t.gg)
    write_scalar(io, t.gz)
    write_scalar(io, t.zz)
    return nothing
end

function read_sector_tally(io::IO)
    g = read_scalar(io, Float64)
    z = read_scalar(io, Float64)
    attempts = read_scalar(io, Float64)
    cycles = Int(read_scalar(io, Int64))
    g_cycles = read_scalar(io, Float64)
    z_cycles = read_scalar(io, Float64)
    gg = read_scalar(io, Float64)
    gz = read_scalar(io, Float64)
    zz = read_scalar(io, Float64)
    cycles >= 0 && g >= 0 && z >= 0 && attempts >= 0 || throw(ArgumentError("invalid SectorTally values"))
    return SectorTally(g, z, attempts, cycles, g_cycles, z_cycles, gg, gz, zz)
end

function write_move(io::IO, m::OpenClose)
    write_scalar(io, MOVE_OPENCLOSE)
    write_stats(io, m.stats)
    write_scalar(io, Int64(m.slices))
    write_scalar(io, m.weights[OC_WEIGHT])
    write_scalar(io, m.weights[OC_ESTIMATE])
    write_scalar(io, m.tuned[] ? UInt8(1) : UInt8(0))
    l = m.ledger
    write_sector_tally(io, l.tallies[TALLY_CURRENT])
    write_sector_tally(io, l.tallies[TALLY_PREVIOUS])
    write_scalar(io, l.cycle[CYCLE_G])
    write_scalar(io, l.cycle[CYCLE_Z])
    write_scalar(io, Int64(l.state[LEDGER_WINDOWS]))
    write_scalar(io, Int64(l.state[LEDGER_EPOCH_END]))
    write_scalar(io, l.state[LEDGER_WAS_OPEN] != 0 ? UInt8(1) : UInt8(0))
    write_scalar(io, l.state[LEDGER_BEGUN] != 0 ? UInt8(1) : UInt8(0))
    return nothing
end

function read_move!(io::IO, m::OpenClose)
    tag = read_scalar(io, UInt8)
    tag == MOVE_OPENCLOSE || throw(ArgumentError("expected OpenClose move (tag $MOVE_OPENCLOSE), got tag $tag"))
    read_stats!(io, m.stats)
    slices = Int(read_scalar(io, Int64))
    slices == m.slices || throw(ArgumentError("state OpenClose slices = $slices does not match move slices = $(m.slices)"))
    w = read_scalar(io, Float64)
    0 < w < Inf || throw(ArgumentError("invalid OpenClose sector_weight $w"))
    est = read_scalar(io, Float64)
    0 < est < Inf || throw(ArgumentError("invalid OpenClose estimate $est"))
    tuned_byte = read_scalar(io, UInt8)
    tuned_byte == UInt8(0) || tuned_byte == UInt8(1) || throw(ArgumentError("invalid OpenClose tuned flag $tuned_byte"))
    current = read_sector_tally(io)
    previous = read_sector_tally(io)
    g_now = read_scalar(io, Float64)
    z_now = read_scalar(io, Float64)
    windows = Int(read_scalar(io, Int64))
    epoch_end = Int(read_scalar(io, Int64))
    was_open_byte = read_scalar(io, UInt8)
    begun_byte = read_scalar(io, UInt8)
    windows >= 0 && epoch_end >= 0 && g_now >= 0 && z_now >= 0 || throw(ArgumentError("invalid OpenClose ledger values"))
    (was_open_byte == UInt8(0) || was_open_byte == UInt8(1)) || throw(ArgumentError("invalid OpenClose was_open flag $was_open_byte"))
    (begun_byte == UInt8(0) || begun_byte == UInt8(1)) || throw(ArgumentError("invalid OpenClose begun flag $begun_byte"))
    m.weights[OC_WEIGHT] = w
    m.weights[OC_ESTIMATE] = est
    m.tuned[] = tuned_byte == UInt8(1)
    l = m.ledger
    l.tallies[TALLY_CURRENT] = current
    l.tallies[TALLY_PREVIOUS] = previous
    l.cycle[CYCLE_G] = g_now
    l.cycle[CYCLE_Z] = z_now
    l.state[LEDGER_WINDOWS] = windows
    l.state[LEDGER_EPOCH_END] = epoch_end
    l.state[LEDGER_WAS_OPEN] = was_open_byte == UInt8(1) ? 1 : 0
    l.state[LEDGER_BEGUN] = begun_byte == UInt8(1) ? 1 : 0
    return nothing
end

function write_move(io::IO, m::AdvanceRecede)
    write_scalar(io, MOVE_ADVANCERECEDE)
    write_stats(io, m.stats)
    write_scalar(io, Int64(m.slices))
    return nothing
end

function read_move!(io::IO, m::AdvanceRecede)
    tag = read_scalar(io, UInt8)
    tag == MOVE_ADVANCERECEDE || throw(ArgumentError("expected AdvanceRecede move (tag $MOVE_ADVANCERECEDE), got tag $tag"))
    read_stats!(io, m.stats)
    slices = Int(read_scalar(io, Int64))
    slices == m.slices || throw(ArgumentError("state AdvanceRecede slices = $slices does not match move slices = $(m.slices)"))
    return nothing
end

function write_move(io::IO, m::Swap)
    write_scalar(io, MOVE_SWAP)
    write_stats(io, m.stats)
    write_scalar(io, Int64(m.slices))
    return nothing
end

function read_move!(io::IO, m::Swap)
    tag = read_scalar(io, UInt8)
    tag == MOVE_SWAP || throw(ArgumentError("expected Swap move (tag $MOVE_SWAP), got tag $tag"))
    read_stats!(io, m.stats)
    slices = Int(read_scalar(io, Int64))
    slices == m.slices || throw(ArgumentError("state Swap slices = $slices does not match move slices = $(m.slices)"))
    return nothing
end

write_moves_tuple(::IO, ::Tuple{}) = nothing
function write_moves_tuple(io::IO, moves::Tuple)
    write_move(io, first(moves))
    return write_moves_tuple(io, Base.tail(moves))
end

read_moves_tuple!(::IO, ::Tuple{}) = nothing
function read_moves_tuple!(io::IO, moves::Tuple)
    read_move!(io, first(moves))
    return read_moves_tuple!(io, Base.tail(moves))
end

function write_moves(io::IO, moves::Tuple)
    write_scalar(io, Int64(length(moves)))
    write_moves_tuple(io, moves)
    return nothing
end

function read_moves!(io::IO, moves::Tuple)
    nmoves = Int(read_scalar(io, Int64))
    nmoves == length(moves) || throw(ArgumentError("state holds $nmoves moves, expected $(length(moves))"))
    read_moves_tuple!(io, moves)
    return moves
end

# ---------------------------------------------------------------------------------------------
# Observables and accumulators section

function write_binning(io::IO, acc::BinningAccumulator)
    write_scalar(io, ACC_BINNING)
    write_scalar(io, Int64(NLEVELS))
    write_array(io, acc.deviations)
    write_array(io, acc.squares)
    for c in acc.counts
        write_scalar(io, Int64(c))
    end
    write_array(io, acc.pending)
    write_scalar(io, acc.sums[TOTAL])
    write_scalar(io, acc.sums[SHIFT])
    write_scalar(io, Int64(acc.sums[PARTS]))
    write_scalar(io, acc.sums[PART_DEVIATIONS])
    write_scalar(io, acc.sums[PART_SQUARES])
    return nothing
end

function read_binning!(io::IO, acc::BinningAccumulator)
    tag = read_scalar(io, UInt8)
    tag == ACC_BINNING || throw(ArgumentError("expected BinningAccumulator (tag $ACC_BINNING), got tag $tag"))
    nlevels = Int(read_scalar(io, Int64))
    nlevels == NLEVELS || throw(ArgumentError("state BinningAccumulator has $nlevels levels, expected $NLEVELS"))
    deviations = Vector{Float64}(undef, NLEVELS)
    squares = Vector{Float64}(undef, NLEVELS)
    counts = Vector{Int}(undef, NLEVELS)
    pending = Vector{Float64}(undef, NLEVELS)
    read_array!(io, deviations)
    read_array!(io, squares)
    for l in 1:NLEVELS
        c = Int(read_scalar(io, Int64))
        c >= 0 || throw(ArgumentError("negative block count $c in BinningAccumulator"))
        counts[l] = c
    end
    read_array!(io, pending)
    total = read_scalar(io, Float64)
    shift = read_scalar(io, Float64)
    parts = Int(read_scalar(io, Int64))
    parts >= 0 || throw(ArgumentError("negative part count $parts in BinningAccumulator"))
    part_deviations = read_scalar(io, Float64)
    part_squares = read_scalar(io, Float64)
    copyto!(acc.deviations, deviations)
    copyto!(acc.squares, squares)
    copyto!(acc.counts, counts)
    copyto!(acc.pending, pending)
    acc.sums[TOTAL] = total
    acc.sums[SHIFT] = shift
    acc.sums[PARTS] = Float64(parts)
    acc.sums[PART_DEVIATIONS] = part_deviations
    acc.sums[PART_SQUARES] = part_squares
    return acc
end

function write_ratio(io::IO, acc::RatioAccumulator)
    write_scalar(io, ACC_RATIO)
    write_binning(io, acc.numerator)
    write_binning(io, acc.denominator)
    write_binning(io, acc.sum)
    return nothing
end

function read_ratio!(io::IO, acc::RatioAccumulator)
    tag = read_scalar(io, UInt8)
    tag == ACC_RATIO || throw(ArgumentError("expected RatioAccumulator (tag $ACC_RATIO), got tag $tag"))
    read_binning!(io, acc.numerator)
    read_binning!(io, acc.denominator)
    read_binning!(io, acc.sum)
    return acc
end

function write_histogram(io::IO, acc::HistogramAccumulator)
    write_scalar(io, ACC_HISTOGRAM)
    write_scalar(io, Int64(size(acc.numerators, 1)))
    write_scalar(io, Int64(size(acc.denominators, 1)))
    write_scalar(io, Int64(size(acc.numerators, 2)))
    write_scalar(io, Int64(acc.state[HIST_BLOCK_LENGTH]))
    write_scalar(io, Int64(acc.state[HIST_COMPLETE]))
    write_scalar(io, Int64(acc.state[HIST_FILLING]))
    write_scalar(io, Int64(acc.state[HIST_SAMPLES]))
    write_array(io, acc.numerators)
    write_array(io, acc.denominators)
    return nothing
end

function read_histogram!(io::IO, acc::HistogramAccumulator)
    tag = read_scalar(io, UInt8)
    tag == ACC_HISTOGRAM || throw(ArgumentError("expected HistogramAccumulator (tag $ACC_HISTOGRAM), got tag $tag"))
    np = Int(read_scalar(io, Int64))
    nden = Int(read_scalar(io, Int64))
    nb = Int(read_scalar(io, Int64))
    np == size(acc.numerators, 1) || throw(ArgumentError("state HistogramAccumulator has $np points, expected $(size(acc.numerators, 1))"))
    nden == size(acc.denominators, 1) || throw(ArgumentError("state HistogramAccumulator has $nden denominators, expected $(size(acc.denominators, 1))"))
    nb == size(acc.numerators, 2) || throw(ArgumentError("state HistogramAccumulator has $nb blocks, expected $(size(acc.numerators, 2))"))
    block_length = Int(read_scalar(io, Int64))
    complete = Int(read_scalar(io, Int64))
    filling = Int(read_scalar(io, Int64))
    samples = Int(read_scalar(io, Int64))
    block_length >= 1 || throw(ArgumentError("invalid HistogramAccumulator block_length $block_length"))
    0 <= complete <= nb || throw(ArgumentError("invalid HistogramAccumulator complete count $complete"))
    0 <= filling < block_length || throw(ArgumentError("invalid HistogramAccumulator filling count $filling"))
    samples >= 0 || throw(ArgumentError("invalid HistogramAccumulator sample count $samples"))
    num_buf = Matrix{Float64}(undef, np, nb)
    den_buf = Matrix{Float64}(undef, nden, nb)
    read_array!(io, num_buf)
    read_array!(io, den_buf)
    copyto!(acc.numerators, num_buf)
    copyto!(acc.denominators, den_buf)
    acc.state[HIST_BLOCK_LENGTH] = block_length
    acc.state[HIST_COMPLETE] = complete
    acc.state[HIST_FILLING] = filling
    acc.state[HIST_SAMPLES] = samples
    return acc
end

# Fieldwise traversal over observables: only the three accumulator types hold sample state;
# scratch arrays, OpenClose references and immutable setup parameters are skipped.
write_obs_field(io::IO, acc::BinningAccumulator) = (write_binning(io, acc); nothing)
write_obs_field(io::IO, acc::RatioAccumulator) = (write_ratio(io, acc); nothing)
write_obs_field(io::IO, acc::HistogramAccumulator) = (write_histogram(io, acc); nothing)
write_obs_field(::IO, ::AbstractArray) = nothing
write_obs_field(::IO, ::OpenClose) = nothing
@generated function write_obs_field(io::IO, x::T) where {T}
    isbitstype(T) && return :nothing
    return quote
        $((:(write_obs_field(io, getfield(x, $i))) for i in 1:fieldcount(T))...)
        return nothing
    end
end

read_obs_field!(io::IO, acc::BinningAccumulator) = (read_binning!(io, acc); nothing)
read_obs_field!(io::IO, acc::RatioAccumulator) = (read_ratio!(io, acc); nothing)
read_obs_field!(io::IO, acc::HistogramAccumulator) = (read_histogram!(io, acc); nothing)
read_obs_field!(::IO, ::AbstractArray) = nothing
read_obs_field!(::IO, ::OpenClose) = nothing
@generated function read_obs_field!(io::IO, x::T) where {T}
    isbitstype(T) && return :nothing
    return quote
        $((:(read_obs_field!(io, getfield(x, $i))) for i in 1:fieldcount(T))...)
        return nothing
    end
end

function pool_obs_field!(io::IO, acc::BinningAccumulator)
    tmp = BinningAccumulator()
    read_binning!(io, tmp)
    pool!(acc, tmp)
    return nothing
end
function pool_obs_field!(io::IO, acc::RatioAccumulator)
    tmp = RatioAccumulator()
    read_ratio!(io, tmp)
    pool!(acc, tmp)
    return nothing
end
function pool_obs_field!(io::IO, acc::HistogramAccumulator)
    tmp = HistogramAccumulator(npoints(acc); denominators = size(acc.denominators, 1))
    read_histogram!(io, tmp)
    pool!(acc, tmp)
    return nothing
end
pool_obs_field!(::IO, ::AbstractArray) = nothing
pool_obs_field!(::IO, ::OpenClose) = nothing
@generated function pool_obs_field!(io::IO, x::T) where {T}
    isbitstype(T) && return :nothing
    return quote
        $((:(pool_obs_field!(io, getfield(x, $i))) for i in 1:fieldcount(T))...)
        return nothing
    end
end

write_obs_tuple(::IO, ::Tuple{}) = nothing
function write_obs_tuple(io::IO, obs::Tuple)
    write_obs_field(io, first(obs))
    return write_obs_tuple(io, Base.tail(obs))
end

read_obs_tuple!(::IO, ::Tuple{}) = nothing
function read_obs_tuple!(io::IO, obs::Tuple)
    read_obs_field!(io, first(obs))
    return read_obs_tuple!(io, Base.tail(obs))
end

pool_obs_tuple!(::IO, ::Tuple{}) = nothing
function pool_obs_tuple!(io::IO, obs::Tuple)
    pool_obs_field!(io, first(obs))
    return pool_obs_tuple!(io, Base.tail(obs))
end

function write_observables_payload(io::IO, obs::Tuple)
    write_scalar(io, Int64(length(obs)))
    write_obs_tuple(io, obs)
    return nothing
end

function read_observables_payload!(io::IO, obs::Tuple)
    nobs = Int(read_scalar(io, Int64))
    nobs == length(obs) || throw(ArgumentError("state holds $nobs observables, expected $(length(obs))"))
    read_obs_tuple!(io, obs)
    return obs
end

function pool_observables_payload!(io::IO, obs::Tuple)
    nobs = Int(read_scalar(io, Int64))
    nobs == length(obs) || throw(ArgumentError("state holds $nobs observables, expected $(length(obs))"))
    pool_obs_tuple!(io, obs)
    return obs
end

# ---------------------------------------------------------------------------------------------
# Public API

"""
    write_state(io::IO, s::System)
    write_state(io::IO, s::System, moves::Tuple)
    write_state(io::IO, s::System, moves::Tuple, observables)
    write_state(io::IO, observables)

Write a versioned binary checkpoint to `io` containing the configuration and RNG state of
`s`, the tuned sizes and statistics of `moves`, and/or the accumulated samples of
`observables` (a `Tuple` or `NamedTuple`). Resuming a run after [`read_state!`](@ref)
reproduces the uninterrupted chain bit for bit. Returns `nothing`.
"""
function write_state(io::IO, s::System)
    write_header(io, SECTION_SYSTEM)
    write_section(io, SECTION_SYSTEM, buf -> write_system(buf, s))
    return nothing
end

function write_state(io::IO, s::System, moves::Tuple)
    write_header(io, SECTION_SYSTEM | SECTION_MOVES)
    write_section(io, SECTION_SYSTEM, buf -> write_system(buf, s))
    write_section(io, SECTION_MOVES, buf -> write_moves(buf, moves))
    return nothing
end

function write_state(io::IO, s::System, moves::Tuple, observables::Tuple)
    write_header(io, SECTION_SYSTEM | SECTION_MOVES | SECTION_OBSERVABLES)
    write_section(io, SECTION_SYSTEM, buf -> write_system(buf, s))
    write_section(io, SECTION_MOVES, buf -> write_moves(buf, moves))
    write_section(io, SECTION_OBSERVABLES, buf -> write_observables_payload(buf, observables))
    return nothing
end

write_state(io::IO, s::System, moves::Tuple, observables::NamedTuple) =
    write_state(io, s, moves, values(observables))

function write_state(io::IO, observables::Tuple)
    write_header(io, SECTION_OBSERVABLES)
    write_section(io, SECTION_OBSERVABLES, buf -> write_observables_payload(buf, observables))
    return nothing
end

write_state(io::IO, observables::NamedTuple) = write_state(io, values(observables))

"""
    read_state!(io::IO, s::System)
    read_state!(io::IO, s::System, moves::Tuple)
    read_state!(io::IO, s::System, moves::Tuple, observables)
    read_state!(io::IO, observables)

Restore a versioned binary checkpoint from `io` into `s`, `moves` and/or `observables` (a
`Tuple` or `NamedTuple`). Validates the format header, system dimensions, ensemble,
parameters, move types and accumulator shapes, throwing an `ArgumentError` on any mismatch or
truncation, and recomputes all derived caches of `s` so [`PathIntegralMonteCarlo.check_invariants`](@ref)
passes. Returns `nothing`.
"""
function read_state!(io::IO, s::System)
    flags = read_header(io)
    (flags & SECTION_SYSTEM) != 0 || throw(ArgumentError("state stream does not contain a system section"))
    read_section_header(io, SECTION_SYSTEM)
    read_system!(io, s)
    return nothing
end

function read_state!(io::IO, s::System, moves::Tuple)
    flags = read_header(io)
    (flags & SECTION_SYSTEM) != 0 || throw(ArgumentError("state stream does not contain a system section"))
    (flags & SECTION_MOVES) != 0 || throw(ArgumentError("state stream does not contain a moves section"))
    read_section_header(io, SECTION_SYSTEM)
    read_system!(io, s)
    read_section_header(io, SECTION_MOVES)
    read_moves!(io, moves)
    return nothing
end

function read_state!(io::IO, s::System, moves::Tuple, observables::Tuple)
    flags = read_header(io)
    (flags & SECTION_SYSTEM) != 0 || throw(ArgumentError("state stream does not contain a system section"))
    (flags & SECTION_MOVES) != 0 || throw(ArgumentError("state stream does not contain a moves section"))
    (flags & SECTION_OBSERVABLES) != 0 || throw(ArgumentError("state stream does not contain an observables section"))
    read_section_header(io, SECTION_SYSTEM)
    read_system!(io, s)
    read_section_header(io, SECTION_MOVES)
    read_moves!(io, moves)
    read_section_header(io, SECTION_OBSERVABLES)
    read_observables_payload!(io, observables)
    return nothing
end

read_state!(io::IO, s::System, moves::Tuple, observables::NamedTuple) =
    read_state!(io, s, moves, values(observables))

read_state!(io::IO, observables::Tuple) = read_observables!(io, observables)
read_state!(io::IO, observables::NamedTuple) = read_observables!(io, observables)

"""
    read_observables!(io::IO, observables)

Read only the observables section from a state stream `io` into `observables` (a `Tuple` or
`NamedTuple`), skipping any system or moves sections in the stream. Throws an `ArgumentError`
if the stream is invalid, lacks an observables section, or does not match the shapes of
`observables`. Returns `nothing`.
"""
function read_observables!(io::IO, observables::Tuple)
    flags = read_header(io)
    (flags & SECTION_OBSERVABLES) != 0 || throw(ArgumentError("state stream does not contain an observables section"))
    (flags & SECTION_SYSTEM) != 0 && skip_section(io, SECTION_SYSTEM)
    (flags & SECTION_MOVES) != 0 && skip_section(io, SECTION_MOVES)
    read_section_header(io, SECTION_OBSERVABLES)
    read_observables_payload!(io, observables)
    return nothing
end

read_observables!(io::IO, observables::NamedTuple) = read_observables!(io, values(observables))

"""
    pool_state!(observables, io::IO)
    pool_state!(observables, path::AbstractString)

Read the observables section from a saved state stream or file and pool its accumulators into
`observables` (a `Tuple` or `NamedTuple`) via [`PathIntegralMonteCarlo.pool!`](@ref), preserving blocked errors
and between-replica moments for [`replica_error`](@ref). Skips any system or moves sections
in the file, so independent cluster tasks can be merged offline without constructing a
[`System`](@ref) or moves for each file. Returns `observables`.
"""
function pool_state!(observables::Tuple, io::IO)
    flags = read_header(io)
    (flags & SECTION_OBSERVABLES) != 0 || throw(ArgumentError("state stream does not contain an observables section"))
    (flags & SECTION_SYSTEM) != 0 && skip_section(io, SECTION_SYSTEM)
    (flags & SECTION_MOVES) != 0 && skip_section(io, SECTION_MOVES)
    read_section_header(io, SECTION_OBSERVABLES)
    pool_observables_payload!(io, observables)
    return observables
end

function pool_state!(observables::NamedTuple, io::IO)
    pool_state!(values(observables), io)
    return observables
end

function pool_state!(observables::Tuple, path::AbstractString)
    open(path, "r") do io
        pool_state!(observables, io)
    end
    return observables
end

function pool_state!(observables::NamedTuple, path::AbstractString)
    open(path, "r") do io
        pool_state!(values(observables), io)
    end
    return observables
end

function save_atomic(f::F, path::AbstractString) where {F}
    dir = dirname(abspath(path))
    tmp_path, io = mktemp(dir)
    try
        f(io)
        flush(io)
        close(io)
        mv(tmp_path, path; force = true)
    catch
        isopen(io) && close(io)
        rm(tmp_path; force = true)
        rethrow()
    end
    return nothing
end

"""
    save_state(path::AbstractString, s::System)
    save_state(path::AbstractString, s::System, moves::Tuple)
    save_state(path::AbstractString, s::System, moves::Tuple, observables)
    save_state(path::AbstractString, observables)

Atomically write a versioned binary checkpoint to `path` by writing to a temporary file in
the same directory and renaming it into place. See [`write_state`](@ref). Returns `nothing`.
"""
save_state(path::AbstractString, s::System) = save_atomic(io -> write_state(io, s), path)
save_state(path::AbstractString, s::System, moves::Tuple) = save_atomic(io -> write_state(io, s, moves), path)
save_state(path::AbstractString, s::System, moves::Tuple, observables::Tuple) =
    save_atomic(io -> write_state(io, s, moves, observables), path)
save_state(path::AbstractString, s::System, moves::Tuple, observables::NamedTuple) =
    save_atomic(io -> write_state(io, s, moves, observables), path)
save_state(path::AbstractString, observables::Tuple) = save_atomic(io -> write_state(io, observables), path)
save_state(path::AbstractString, observables::NamedTuple) = save_atomic(io -> write_state(io, observables), path)

"""
    load_state!(path::AbstractString, s::System)
    load_state!(path::AbstractString, s::System, moves::Tuple)
    load_state!(path::AbstractString, s::System, moves::Tuple, observables)
    load_state!(path::AbstractString, observables)

Restore a versioned binary checkpoint from `path`. See [`read_state!`](@ref). Returns
`nothing`.
"""
load_state!(path::AbstractString, s::System) = open(io -> read_state!(io, s), path, "r")
load_state!(path::AbstractString, s::System, moves::Tuple) = open(io -> read_state!(io, s, moves), path, "r")
load_state!(path::AbstractString, s::System, moves::Tuple, observables::Tuple) =
    open(io -> read_state!(io, s, moves, observables), path, "r")
load_state!(path::AbstractString, s::System, moves::Tuple, observables::NamedTuple) =
    open(io -> read_state!(io, s, moves, observables), path, "r")
load_state!(path::AbstractString, observables::Tuple) = open(io -> read_state!(io, observables), path, "r")
load_state!(path::AbstractString, observables::NamedTuple) = open(io -> read_state!(io, observables), path, "r")

"""
    run_checkpointed!(path::AbstractString, s::System, moves::Tuple, observables;
        total_steps, chunk_steps, every = 10, wall_seconds = Inf, completed_steps = 0) -> Int

Measure `s` with `moves` into `observables` (a `Tuple` or `NamedTuple`) in chunks of
`chunk_steps` steps up to `total_steps`, starting from `completed_steps`, saving an atomic
checkpoint to `path` via [`save_state`](@ref) after every chunk.

`chunk_steps` must be a multiple of `every`, so that samples stay evenly spaced across
checkpoint boundaries and a run resumed via [`load_state!`](@ref) reproduces an
uninterrupted [`measure!`](@ref) call bit for bit. After each saved checkpoint, if elapsed
wall time has reached `wall_seconds`, the loop exits cleanly and returns the total number of
completed steps (`< total_steps`); otherwise it runs to `total_steps` and returns
`total_steps`.
"""
function run_checkpointed!(
        path::AbstractString,
        s::System,
        moves::Tuple,
        observables::Tuple;
        total_steps::Integer,
        chunk_steps::Integer,
        every::Integer = 10,
        wall_seconds::Real = Inf,
        completed_steps::Integer = 0,
    )
    total_steps >= 0 || throw(ArgumentError("total_steps must be non-negative, got $total_steps"))
    completed_steps >= 0 || throw(ArgumentError("completed_steps must be non-negative, got $completed_steps"))
    chunk_steps >= 1 || throw(ArgumentError("chunk_steps must be positive, got $chunk_steps"))
    every >= 1 || throw(ArgumentError("every must be positive, got $every"))
    chunk_steps % every == 0 || throw(ArgumentError("chunk_steps must be a multiple of every, so that samples stay evenly spaced across checkpoints"))
    wall_s = Float64(wall_seconds)
    wall_s > 0.0 && !isnan(wall_s) || throw(ArgumentError("wall_seconds must be positive, got $wall_seconds"))
    check_measure(s, moves, observables)

    start_ns = time_ns()
    wall_ns = isfinite(wall_s) ? wall_s * 1.0e9 : Inf
    done = Int(completed_steps)
    target = Int(total_steps)
    chunk = Int(chunk_steps)
    stride = Int(every)

    while done < target
        n = min(chunk, target - done)
        measure!(s, moves, observables; steps = n, every = stride)
        done += n
        save_state(path, s, moves, observables)
        if done < target && Float64(time_ns() - start_ns) >= wall_ns
            break
        end
    end
    return done
end

run_checkpointed!(
    path::AbstractString,
    s::System,
    moves::Tuple,
    observables::NamedTuple;
    total_steps::Integer,
    chunk_steps::Integer,
    every::Integer = 10,
    wall_seconds::Real = Inf,
    completed_steps::Integer = 0,
) = run_checkpointed!(path, s, moves, values(observables); total_steps, chunk_steps, every, wall_seconds, completed_steps)
