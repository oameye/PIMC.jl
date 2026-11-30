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
`seed` (a fresh random seed by default), so a seeded run is reproducible.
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
    radius::Vector{Float64}   # N: worldline bound, see update_bounds!
    next::Vector{Int}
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
    β > 0 && L > 0 && λ > 0 || throw(ArgumentError("β, L and λ must be positive"))
    dim >= 1 || throw(ArgumentError("dim must be positive"))
    0 < initial_extent <= L || throw(ArgumentError("initial_extent must lie in (0, L]"))
    τ = β / M
    check_dimension(potential, Int(dim))
    check_interaction(interaction, Int(dim), Float64(τ), Float64(λ))
    s = System(
        Int(dim), Int(N), Int(M), Float64(β), Float64(τ), Float64(L), Float64(λ), potential, interaction,
        zeros(dim, M, N), zeros(M, N), zeros(N), collect(1:N), Xoshiro(seed), Workspace(Int(dim), Int(M), Int(N)),
    )
    initialise_paths!(s, Float64(initial_extent))
    return s
end

particle_count(s::System) = s.N
bead_count(s::System) = s.M
imaginary_time_step(s::System) = s.τ

"""Bead positions as a `dim × M × N` array. Read-only by convention."""
positions(s::System) = s.r

@inline successor(s::System, p::Int, j::Int) = j < s.M ? (p, j + 1) : (@inbounds(s.next[p]), 1)

"""Particle and slice holding chain position `j` (which may exceed `M`) of the chain starting at particle `p`."""
@inline chain_bead(s::System, p::Int, j::Int) = j <= s.M ? (p, j) : (@inbounds(s.next[p]), j - s.M)

function initialise_paths!(s::System, extent::Float64)
    a = hardcore_radius(s.interaction)
    loop = zeros(s.dim, s.M + 1)
    for p in 1:s.N
        for attempt in 1:10_000
            for d in 1:s.dim
                loop[d, 1] = extent * (2 * rand(s.rng) - 1)
                loop[d, s.M + 1] = loop[d, 1]
            end
            levy_bridge!(s.rng, loop, s.L, s.λ, s.τ)
            overlaps(s, loop, p, a) || break
            attempt == 10_000 && throw(ArgumentError("could not place $(s.N) particles with hard-core radius $a in the box"))
        end
        s.r[:, :, p] .= @view loop[:, 1:s.M]
    end
    for p in 1:s.N
        for j in 1:s.M
            s.pot[j, p] = potential(s.potential, view(s.r, :, j, p))
        end
        update_bounds!(s, p)
    end
    return s
end

# Pair pruning. Every bead of worldline p lies within torus distance radius[p] of its centre
# bead (slice `centre_slice`). By the triangle inequality on the torus, two bead sets whose
# centres are farther apart than the sum of their radii plus the interaction range have no
# pair within range, so every pair action between them is exactly zero.

centre_slice(s::System) = (s.M + 1) ÷ 2

@inline function torus_distance(s::System, x::AbstractVector{Float64}, y::AbstractVector{Float64})
    rr = 0.0
    @inbounds for d in 1:s.dim
        rr += min_image(x[d] - y[d], s.L)^2
    end
    return sqrt(rr)
end

pruned(s::System) = interacting(s.interaction) && isfinite(interaction_range(s.interaction))

function update_bounds!(s::System, p::Int)
    pruned(s) || return nothing
    c = view(s.r, :, centre_slice(s), p)
    R = 0.0
    @inbounds for j in 1:s.M
        R = max(R, torus_distance(s, view(s.r, :, j, p), c))
    end
    s.radius[p] = R
    return nothing
end

# The relative margin covers rounding in the bound; skipped terms must be exact zeros.
@inline beyond_range(s::System, gap::Float64) = gap > interaction_range(s.interaction) * (1 + 1.0e-9)

"""Whether worldlines p and q, with p displaced by at most `δ`, cannot interact."""
@inline function apart(s::System, p::Int, q::Int, δ::Float64)
    jc = centre_slice(s)
    gap = torus_distance(s, view(s.r, :, jc, p), view(s.r, :, jc, q)) - s.radius[p] - s.radius[q] - δ
    return beyond_range(s, gap)
end

function overlaps(s::System, loop::Matrix{Float64}, p::Int, a::Float64)
    a > 0 || return false
    for q in 1:(p - 1), j in 1:s.M
        rr = 0.0
        for d in 1:s.dim
            rr += min_image(loop[d, j] - s.r[d, j, q], s.L)^2
        end
        rr < a^2 && return true
    end
    return false
end
