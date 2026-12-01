"""
Scratch buffers owned by one [`System`](@ref); never shared between systems or tasks.
"""
struct Workspace
    bridge_a::Matrix{Float64}     # dim × M: proposed chain A (Reshape, Swap)
    bridge_b::Matrix{Float64}     # dim × M: proposed chain B (Swap)
    old_a::Matrix{Float64}        # dim × M: current chain A
    old_b::Matrix{Float64}        # dim × M: current chain B
    shift::Vector{Float64}        # dim: centre-of-mass displacement
    point::Vector{Float64}        # dim: one shifted bead
    logweights::Vector{Float64}   # N: permutation weights
    incycle::Vector{Bool}         # N: membership of the moved permutation cycle
    cycle::Vector{Int}            # N: particles of the moved cycle
    pot_a::Vector{Float64}        # M: external potential along proposed chain A
    pot_b::Vector{Float64}        # M: external potential along proposed chain B
    pot_cycle::Matrix{Float64}    # M × N: external potential of the shifted cycle
    near::Vector{Bool}            # N: particles that may interact with the moved window
end

Workspace(dim::Int, M::Int, N::Int) = Workspace(
    zeros(dim, M), zeros(dim, M), zeros(dim, M), zeros(dim, M), zeros(dim), zeros(dim),
    zeros(N), fill(false, N), zeros(Int, N), zeros(M), zeros(M), zeros(M, N), fill(true, N),
)

"""
    System(potential, interaction = NoInteraction(); N, M, β, L, dim = 2, λ = 0.5, seed,
           initial_extent = L)

`N` bosons, each a closed imaginary-time worldline of `M` beads at inverse temperature `β`
(time step τ = β/M), in the periodic box [-L, L)^dim. `λ = ħ²/2m` sets the kinetic scale.
Bead `j` of particle `p` is the column `positions(s)[:, j, p]`; bead `M` of `p` links to bead
1 of particle `next[p]`, so the permutation is stored in `next`. The initial configuration
is the identity permutation with free closed paths started at uniform random points in
[-initial_extent, initial_extent)^dim, rejecting hard-core overlaps. For a trap in a large box,
start compactly (`initial_extent` of a few trap lengths): particles placed on opposite sides of
the box are close through the periodic boundary, which a long-range pair potential can turn
into a metastable state. All random numbers come from the system's own `Xoshiro` seeded with
`seed`, any integer representable as an `Int128` (a fresh random seed by default,
returned by [`rng_seed`](@ref)), so every run can be reproduced.
"""
struct System{P <: AbstractPotential, I <: AbstractInteraction}
    dim::Int
    N::Int
    M::Int
    β::Float64
    τ::Float64
    L::Float64
    λ::Float64
    potential::P
    interaction::I
    r::Array{Float64, 3}
    pot::Matrix{Float64}      # M × N: V at every bead, kept in step with r by every move
    radius::Vector{Float64}   # N: worldline bound, see refresh_bounds!
    next::Vector{Int}
    seed::Int128
    rng::Xoshiro
    work::Workspace
end

function System(
        potential::AbstractPotential, interaction::AbstractInteraction = NoInteraction();
        N::Integer, M::Integer, β::Real, L::Real, dim::Integer = 2, λ::Real = 0.5,
        seed::Integer = rand(RandomDevice(), UInt64), initial_extent::Real = L,
    )
    N >= 1 || throw(ArgumentError("need at least one particle, got N = $N"))
    M >= 3 || throw(ArgumentError("need at least three beads per worldline, got M = $M"))
    0 < β < Inf && 0 < L < Inf && 0 < λ < Inf || throw(ArgumentError("β, L and λ must be positive and finite"))
    dim >= 1 || throw(ArgumentError("dim must be positive"))
    0 < initial_extent <= L || throw(ArgumentError("initial_extent must lie in (0, L]"))
    typemin(Int128) <= seed <= typemax(Int128) || throw(ArgumentError("seed must fit in an Int128"))
    τ = β / M
    check_dimension(potential, Int(dim))
    U = prepare_interaction(interaction, Int(dim), Float64(τ), Float64(λ))
    s = System(
        Int(dim), Int(N), Int(M), Float64(β), Float64(τ), Float64(L), Float64(λ), potential, U,
        zeros(dim, M, N), zeros(M, N), zeros(N), collect(1:N), Int128(seed), Xoshiro(Int128(seed)), Workspace(Int(dim), Int(M), Int(N)),
    )
    initialise_paths!(s, Float64(initial_extent))
    return s
end

"""Number of particles N."""
particle_count(s::System) = s.N

"""Number of beads M per worldline."""
bead_count(s::System) = s.M

"""Imaginary time step τ = β/M."""
imaginary_time_step(s::System) = s.τ

"""Seed of the random number generator of `s`; `System(...; seed = rng_seed(s))` repeats the run."""
rng_seed(s::System) = s.seed

"""
Read-only `dim × M × N` view of the bead positions of a [`System`](@ref). Writing is not
defined: the system caches the external potential and the worldline bounds of every bead,
and only its moves keep them consistent with the positions.
"""
struct Positions <: AbstractArray{Float64, 3}
    r::Array{Float64, 3}
end

Base.size(x::Positions) = size(x.r)
Base.IndexStyle(::Type{Positions}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(x::Positions, i::Int) = x.r[i]

"""
The position array itself. Writing to it bypasses the system's caches and leaves a
configuration that [`PIMC.check_invariants`](@ref) rejects; it exists for such tests. The
view does not report that it shares memory with this array, so do not write the array in a
broadcast that also reads the view.
"""
Base.parent(x::Positions) = x.r

"""
    positions(s::System) -> AbstractArray{Float64, 3}

Bead positions as a read-only `dim × M × N` array, without copying: bead `j` of particle `p`
is `positions(s)[:, j, p]`, and the array follows the system as it is updated. Copy it to keep
a snapshot.
"""
positions(s::System) = Positions(s.r)

Base.@propagate_inbounds successor(s::System, p::Int, j::Int) = j < s.M ? (p, j + 1) : (s.next[p], 1)

"""Particle and slice holding chain position `j` (which may exceed `M`) of the chain starting at particle `p`."""
Base.@propagate_inbounds chain_bead(s::System, p::Int, j::Int) = j <= s.M ? (p, j) : (s.next[p], j - s.M)

# Draws of one initial worldline before a hard-core placement is declared impossible.
const PLACEMENT_ATTEMPTS = 10_000

function initialise_paths!(s::System, extent::Float64)
    a = hardcore_radius(s.interaction)
    loop = zeros(s.dim, s.M + 1)
    for p in 1:s.N
        for attempt in 1:PLACEMENT_ATTEMPTS
            for d in 1:s.dim
                loop[d, 1] = extent * (2 * rand(s.rng) - 1)
                loop[d, s.M + 1] = loop[d, 1]
            end
            levy_bridge!(s.rng, loop, s.L, s.τ, s.λ)
            overlaps(s, loop, p, a) || break
            attempt == PLACEMENT_ATTEMPTS && throw(ArgumentError("could not place $(s.N) particles with hard-core radius $a in the box"))
        end
        s.r[:, :, p] .= @view loop[:, 1:s.M]
    end
    for p in 1:s.N
        for j in 1:s.M
            s.pot[j, p] = potential(s.potential, view(s.r, :, j, p))
        end
        refresh_bounds!(s, p)
    end
    return s
end

function overlaps(s::System, loop::Matrix{Float64}, p::Int, a::Float64)
    a > 0 || return false
    for q in 1:(p - 1), j in 1:s.M
        squared_distance(view(loop, :, j), view(s.r, :, j, q), s.L) < a^2 && return true
    end
    return false
end

# ---------------------------------------------------------------------------------------------
# Writes to the configuration. Moves change r, pot, radius and next only through these
# functions, each of which leaves the caches consistent with the positions.

"""
Whether pair pruning is active: the interaction has a finite range, so worldline bounds are
maintained and out-of-range particle pairs are skipped (see `pruning.jl`).
"""
pruned(s::System) = interacting(s.interaction) && isfinite(interaction_range(s.interaction))

"""Slice whose bead is the centre of each worldline's bound."""
centre_slice(s::System) = (s.M + 1) ÷ 2

"""Largest torus distance from a bead of worldline p to its centre bead."""
worldline_bound(s::System, p::Int) = max_distance(view(s.r, :, :, p), view(s.r, :, centre_slice(s), p), s.L)

"""Recompute radius[p] when pruning is active."""
function refresh_bounds!(s::System, p::Int)
    pruned(s) || return nothing
    s.radius[p] = worldline_bound(s, p)
    return nothing
end

# The System shape invariant, on which the @inbounds loops over a configuration rely: r is
# dim × M × N, pot is M × N, radius has N entries, next is a permutation of 1:N, and every
# Workspace array has the size its field comment states. The constructor fixes these sizes
# and nothing resizes them.

"""
Check that a window of m links from bead j0 of particle p0 can be gathered into or written
from `buffer`: p0 ∈ 1:N, j0 ∈ 1:M and 1 ≤ m < M, so chain positions j0..j0+m lie on slices of
p0 and of next[p0] (see `chain_bead`), and `buffer` holds dim × (m + 1) beads.
"""
function check_window(s::System, buffer::AbstractMatrix{Float64}, p0::Int, j0::Int, m::Int)
    checkbounds(s.r, :, j0, p0)
    1 <= m < s.M || throw(ArgumentError("a window needs 1 ≤ m < M links"))
    checkbounds(buffer, 1:s.dim, m + 1)
    return nothing
end

"""
Write the interior beads 2..m of `buffer` (and their potentials `pot`) to chain positions
j0+1 .. j0+m-1 of the chain starting at particle `p0`, following the permutation across
slice M.
"""
function write_chain!(s::System, buffer::Matrix{Float64}, pot::Vector{Float64}, p0::Int, j0::Int, m::Int)
    check_window(s, buffer, p0, j0, m)
    checkbounds(pot, m)
    @inbounds for i in 1:(m - 1) # bounds: check_window, and pot holds m entries
        p, j = chain_bead(s, p0, j0 + i)
        for d in 1:s.dim
            s.r[d, j, p] = buffer[d, i + 1]
        end
        s.pot[j, p] = pot[i + 1]
    end
    refresh_bounds!(s, p0)
    s.next[p0] == p0 || refresh_bounds!(s, s.next[p0])
    return nothing
end

"""Displace every bead of worldline p by δ (wrapped into the box), with new potentials `pot`."""
function shift_worldline!(s::System, p::Int, δ::Vector{Float64}, pot::AbstractVector{Float64})
    checkbounds(s.r, :, :, p)
    checkbounds(δ, s.dim)
    checkbounds(pot, s.M)
    @inbounds for j in 1:s.M # bounds: the three checks above and the System shape invariant
        for d in 1:s.dim
            s.r[d, j, p] = wrap(s.r[d, j, p] + δ[d], s.L)
        end
        s.pot[j, p] = pot[j]
    end
    refresh_bounds!(s, p)
    return nothing
end

"""
Exchange the worldline tails of particles n1 and n2 from slice `from` to M (none if
from > M) and their successors in the permutation.
"""
function exchange_tails!(s::System, n1::Int, n2::Int, from::Int)
    checkbounds(s.r, :, from:s.M, n1)
    checkbounds(s.r, :, from:s.M, n2)
    @inbounds for j in from:s.M # bounds: the two checks above and the System shape invariant
        for d in 1:s.dim
            s.r[d, j, n1], s.r[d, j, n2] = s.r[d, j, n2], s.r[d, j, n1]
        end
        s.pot[j, n1], s.pot[j, n2] = s.pot[j, n2], s.pot[j, n1]
    end
    s.next[n1], s.next[n2] = s.next[n2], s.next[n1]
    refresh_bounds!(s, n1)
    refresh_bounds!(s, n2)
    return nothing
end

"""
    check_invariants(s::System) -> true

Verify the internal consistency of a configuration without changing it: every coordinate
lies in the closed box [-L, L] (wrapping targets [-L, L), and rounding can land on L), the
permutation is a bijection, the cached external potential of every bead equals its
recomputed value bit for bit, and the worldline bounds used for pair pruning are exact.
Throws an `ErrorException` naming the first violation. Intended for tests and debugging.
"""
function check_invariants(s::System)
    all(x -> -s.L <= x <= s.L, s.r) || error("a bead lies outside the box [-L, L]")
    sort(s.next) == 1:s.N || error("the permutation `next` is not a bijection")
    for p in 1:s.N, j in 1:s.M
        s.pot[j, p] === potential(s.potential, view(s.r, :, j, p)) ||
            error("cached potential of bead $j of particle $p is stale")
    end
    if pruned(s)
        for p in 1:s.N
            s.radius[p] === worldline_bound(s, p) || error("worldline bound of particle $p is stale")
        end
    end
    return true
end
