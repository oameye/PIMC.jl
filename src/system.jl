"""The concrete type of `Ref(0)`, a mutable cell of one `Int`."""
const IntRef = typeof(Ref(0))

"""The concrete type of `Ref(0.0)`, a mutable cell of one `Float64`."""
const FloatRef = typeof(Ref(0.0))
# Default memory budget (bytes) for the dense N x N x M pair-action cache `System.pairs`.
# Above this threshold `System` defaults to `cache_pairs = false` so memory stays O(N M).
const PAIR_CACHE_MAX_BYTES = 2_097_152

# Upper bound on the number of cells in `CellList.head` (512 KiB of Ints).
const MAX_CELLS = 65_536

"""
Periodic linked cell list over worldline centre beads for short-range interactions
(`pruned(s)` in 1 to 3 dimensions), owned by one [`System`](@ref). Empty (`ncells == 0`)
when pruning is inactive, `dim > 3`, or fewer than four cells fit per axis.
The array types are parameters so that a chain of a batch holds views into the batch's storage
and a batch holds batched device or host arrays.
"""
struct CellList{Z <: AbstractArray{Int}, R}
    ncells::Int            # cells per axis (0 when inactive)
    inv_cell::Float64      # ncells / L (0.0 when inactive)
    head::Z                # ncells^dim: first particle in each cell, 0 if empty
    prev::Z                # capacity: previous particle in its cell's list, 0 if head
    next::Z                # capacity: next particle in its cell's list, 0 if tail
    cell::Z                # capacity: 1-based linear cell index of particle p, 0 if absent
    max_radius::R          # 0-d cell (Ref(0.0) or view): exact maximum of s.radius[1:N]
end

function CellList(dim::Int, L::Float64, n::Int, is_pruned::Bool, rcut::Float64, λ::Float64, β::Float64)
    if !is_pruned || !(1 <= dim <= 3) || n < 1
        return CellList(0, 0.0, Int[], Int[], Int[], Int[], Ref(0.0))
    end
    cell_width = max(rcut, sqrt(2 * λ * β))
    max_by_count = floor(Int, min(MAX_CELLS, 4 * n)^(1 / dim))
    ncells = min(floor(Int, L / cell_width), max_by_count)
    if ncells < 4
        return CellList(0, 0.0, Int[], Int[], Int[], Int[], Ref(0.0))
    end
    return CellList(ncells, ncells / L, zeros(Int, ncells^dim), zeros(Int, n), zeros(Int, n), zeros(Int, n), Ref(0.0))
end
"""
Scratch buffers owned by one [`System`](@ref); never shared between systems or tasks. N in
the sizes below is the number of stored worldlines, the capacity of a grand-canonical system.
The array types are parameters so that a chain of a batch of chains holds views into the
batch's storage.
"""
struct Workspace{
        F1 <: AbstractVector{Float64}, F2 <: AbstractMatrix{Float64}, F3 <: AbstractArray{Float64, 3},
        B <: AbstractVector{Bool}, Z <: AbstractVector{Int}, Z2 <: AbstractMatrix{Int}, C,
    }
    bridge_a::F2      # dim × (M + 1): proposed chain A (Reshape, Permute, a whole worldline of AdvanceRecede)
    bridge_b::F2      # dim × M: proposed chain B (Permute)
    old_a::F2         # dim × (M + 1): current chain A, or a walk before it is put in chain order
    old_b::F2         # dim × M: current chain B
    shift::F1         # dim: centre-of-mass displacement
    point::F1         # dim: one shifted bead
    logweights::F1    # N: permutation weights
    incycle::B        # N: membership of the moved permutation cycle
    cycle::Z          # N: particles of the moved cycle
    pot_a::F1         # M + 1: external potential along proposed chain A
    pot_b::F1         # M: external potential along proposed chain B
    moved_cycle::F3   # dim × M × N: beads of the shifted cycle, wrapped into the box
    pot_cycle::F2     # M × N: external potential of the shifted cycle
    near::Z           # N: particles that may interact with the moved window, ascending, see mark_near!
    nnear::C          # a cell holding the number of them, the first nnear entries of near
    partners::Z2      # N × N: column c lists the partners of cycle member c that Displace evaluated
    npartners::Z      # N: the length of each column of partners
    pair_trial::F3    # N × M × N: pair action of proposed links (see commit_pairs!)
    pair_mutual::F1   # M: pair action between two proposed windows
    pair_rr::F1       # max(N, M): squared separations across partners or slices
    pair_rr_next::F1  # N: squared separations on the next slice in pair_sum_trial!
    pair_sep::NTuple{3, F1} # three max(N, M) vectors: minimum-image components for dim ≤ 3
    bead_terms::F3    # N × (M + 1) × 2, or empty: bead term of each window bead against the beads of its slice (see bead_terms!)
    gradient::F1      # dim: ∇V at one bead
    slice::F2         # dim × N: the beads of one slice as an observable reads them
    hessian::F2       # dim × dim: Hessian of V at one bead
    trial::F2         # dim × N, or empty without coupled forces: the beads of one slice as a proposal leaves them (see load_slice!)
    present::B        # N, or empty: which beads of that slice are present
    forces::F2        # dim × N, or empty: the total force on each of them
end

"""
The total force of every present bead of every slice and its sum of squares, for the
Takahashi-Imada action with a pair potential (docs/derivations.md §17), owned by one
[`System`](@ref), with array types as parameters like [`Workspace`](@ref). Empty without coupled forces. A stale slice is recomputed from its positions
by `load_forces!` before use. A proposal keeps candidate forces separately and copies them
here only after acceptance, so rejection leaves the cache unchanged. Incremental updates
accumulate rounding error, which `check_invariants` allows for when comparing a committed
slice with a recomputation.
"""
struct ForceCache{F1 <: AbstractVector{Float64}, F3 <: AbstractArray{Float64, 3}, B <: AbstractVector{Bool}}
    forces::F3          # dim × M × capacity, or empty: force on each bead, zero if absent
    sums::F1            # M, or empty: Σ_p |F_p|² of the slice
    stale::B            # M, or empty
    proposal_forces::F3 # dim × M × capacity, or empty: candidate forces
    proposal_sums::F1   # M, or empty: candidate force sums
    proposed::B         # M, or empty: slices with a candidate
end

# Rounding allowed in a committed force, relative to the largest sum of the magnitudes of the
# terms that make up one bead's force on its slice (`force_term_scale`).
const FORCE_CACHE_RTOL = 1.0e-12

ForceCache(dim::Int, M::Int, N::Int, coupled::Bool) =
    coupled ?
    ForceCache(zeros(dim, M, N), zeros(M), fill(true, M), zeros(dim, M, N), zeros(M), fill(false, M)) :
    ForceCache(zeros(0, 0, 0), zeros(0), fill(true, 0), zeros(0, 0, 0), zeros(0), fill(false, 0))

# The near list starts as the identity: a system that does not prune keeps it, and only the
# count changes (see mark_near!).
Workspace(dim::Int, M::Int, N::Int, cached::Bool, beaded::Bool, coupled::Bool) = Workspace(
    zeros(dim, M + 1), zeros(dim, M), zeros(dim, M + 1), zeros(dim, M), zeros(dim), zeros(dim),
    zeros(N), fill(false, N), zeros(Int, N), zeros(M + 1), zeros(M), zeros(dim, M, N), zeros(M, N), collect(1:N), Ref(N),
    cached ? zeros(Int, N, N) : zeros(Int, 0, 0), zeros(Int, N),
    cached ? zeros(N, M, N) : zeros(0, 0, 0), zeros(M),
    zeros(max(N, M)), zeros(N), (zeros(max(N, M)), zeros(max(N, M)), zeros(max(N, M))),
    beaded ? zeros(N, M + 1, 2) : zeros(0, 0, 0),
    zeros(dim), zeros(dim, N), zeros(dim, dim),
    zeros(dim, coupled ? N : 0), fill(true, coupled ? N : 0), zeros(dim, coupled ? N : 0),
)

"""
    Sector

Sector of the extended configuration space of the worm algorithm: `Sector.Z` holds the
closed configurations of the partition function, `Sector.G` those with one open worldline
(a worm). See [`sector`](@ref) and [`OpenClose`](@ref).
"""
@enumx Sector Z G

"""
    AbstractEnsemble

The statistical ensemble of a [`System`](@ref): [`Canonical`](@ref) or
[`GrandCanonical`](@ref). The set is closed; [`OpenClose`](@ref) samples each.
`AbstractEnsemble` is public so that a user can name it in a signature, not as an extension
point.
"""
abstract type AbstractEnsemble end

"""
    Canonical()

The canonical ensemble: the particle number N of the [`System`](@ref) is fixed. The default.
"""
struct Canonical <: AbstractEnsemble end

"""
    GrandCanonical(μ; capacity)

The grand-canonical ensemble at chemical potential `μ` (an energy, in the units of the
potential): the particle number N of the [`System`](@ref) varies, and a configuration of N
particles carries the weight e^{βμN} on top of that of the canonical ensemble. A
[`System`](@ref) takes its own copy of `μ`, which only [`tune_chemical_potential!`](@ref)
changes and [`chemical_potential`](@ref) reads; [`measure!`](@ref) never changes it.
[`OpenClose`](@ref) samples it by inserting and removing whole worldlines beside opening and
closing them, so a grand-canonical system is thermalised with it ([`thermalise!`](@ref)
throws otherwise), and [`AdvanceRecede`](@ref) also grows or shrinks the open worldline by a
whole worldline inside its exchange cycle. N stays in 0..`capacity`, the number of worldlines the system stores:
the sampled ensemble is the grand-canonical one restricted to N ≤ capacity, exact for that
restriction, and a capacity well above the largest N the run visits makes the restriction
immaterial ([`ParticleNumber`](@ref) shows how far the run reached). The estimators per
particle or per pair ([`PairDistance`](@ref), [`PermutationCycles`](@ref),
[`WindingSuperfluidFraction`](@ref)) take here the ratio of the ensemble averages of their
numerator and of their N-dependent denominator, rather than the mean of the per-sample
ratios; one built for this ensemble fits only a grand-canonical system, and [`measure!`](@ref)
throws an `ArgumentError` for one built for the canonical ensemble.
"""
struct GrandCanonical{V <: AbstractVector{Float64}} <: AbstractEnsemble
    μ::V # 1-element vector owned by one System, written by `tune_chemical_potential!` only
    capacity::Int
    GrandCanonical(μ::V, capacity::Int) where {V <: AbstractVector{Float64}} = new{V}(μ, capacity)
    function GrandCanonical(μ::Real; capacity::Integer)
        isfinite(μ) || throw(ArgumentError("μ must be finite, got $μ"))
        capacity >= 1 || throw(ArgumentError("capacity must be at least one particle, got $capacity"))
        return new{Vector{Float64}}(Float64[Float64(μ)], Int(capacity))
    end
end

own(e::Canonical) = e
own(e::GrandCanonical) = GrandCanonical(chemical_potential(e); capacity = e.capacity)

"""Number of worldlines the system stores: N itself in the canonical ensemble."""
stored_particles(::Canonical, N::Int) = N
stored_particles(e::GrandCanonical, N::Int) = e.capacity

function check_particle_number(::Canonical, N::Integer)
    N >= 1 || throw(ArgumentError("need at least one particle, got N = $N"))
    return nothing
end
function check_particle_number(e::GrandCanonical, N::Integer)
    0 <= N <= e.capacity || throw(ArgumentError("the initial N = $N must lie in 0..capacity = $(e.capacity)"))
    return nothing
end

# The integer state of a configuration, held in one array (`System.state`) so that a chain
# of a batch holds it as a view: the number of particles present and the open worldline of
# the worm algorithm. In the G sector (gap > 0) the head is bead `slice` of particle `head`;
# the `gap` links that follow it along the chain, and the `gap - 1` beads between them, are
# absent, so the tail is the bead `gap` links after the head. Their storage keeps stale
# positions and potentials. `gap == 0` is the Z sector. The G sector holds the worms with
# `gap ≤ limit`, the largest gap of the move that opened the worm, and `limit < M`, so the
# absent links lie on distinct slices.
const COUNT, HEAD, SLICE, GAP, LIMIT, INTERVAL = 1, 2, 3, 4, 5, 6
const STATE_ENTRIES = 6

# The integer state of a `System` of its own: a mutable struct so its fields have their own
# alias class and stay in registers across stores to the system's arrays. A chain of a batch
# holds the same entries as a view into an integer array.
mutable struct IntegerState
    count::Int
    head::Int
    slice::Int
    gap::Int
    limit::Int
    interval::Int
end
IntegerState(N::Int, interval::Int = 1) = IntegerState(N, 0, 0, 0, 0, interval)

@inline state_count(w::IntegerState) = w.count
@inline state_head(w::IntegerState) = w.head
@inline state_slice(w::IntegerState) = w.slice
@inline state_gap(w::IntegerState) = w.gap
@inline state_limit(w::IntegerState) = w.limit
@inline state_interval(w::IntegerState) = w.interval
@inline set_state_count!(w::IntegerState, n::Int) = (w.count = n)
@inline set_state_head!(w::IntegerState, h::Int) = (w.head = h)
@inline function set_state_worm!(w::IntegerState, head::Int, slice::Int, gap::Int, limit::Int)
    w.head, w.slice, w.gap, w.limit = head, slice, gap, limit
    return nothing
end
@inline set_state_interval!(w::IntegerState, k::Int) = (w.interval = k)
check_state(::IntegerState) = nothing

# bounds: a state vector has STATE_ENTRIES entries (enforced by check_state and Chains)
@inline state_count(w::AbstractVector{Int}) = @inbounds w[COUNT]
@inline state_head(w::AbstractVector{Int}) = @inbounds w[HEAD]
@inline state_slice(w::AbstractVector{Int}) = @inbounds w[SLICE]
@inline state_gap(w::AbstractVector{Int}) = @inbounds w[GAP]
@inline state_limit(w::AbstractVector{Int}) = @inbounds w[LIMIT]
@inline state_interval(w::AbstractVector{Int}) = @inbounds w[INTERVAL]
@inline set_state_count!(w::AbstractVector{Int}, n::Int) = (@inbounds w[COUNT] = n)
@inline set_state_head!(w::AbstractVector{Int}, h::Int) = (@inbounds w[HEAD] = h)
@inline function set_state_worm!(w::AbstractVector{Int}, head::Int, slice::Int, gap::Int, limit::Int)
    @inbounds w[HEAD], w[SLICE], w[GAP], w[LIMIT] = head, slice, gap, limit
    return nothing
end
@inline set_state_interval!(w::AbstractVector{Int}, k::Int) = (@inbounds w[INTERVAL] = k)
function check_state(w::AbstractVector{Int})
    length(w) == STATE_ENTRIES || error("the state vector does not hold $STATE_ENTRIES entries")
    return nothing
end

function copy_state!(dst, src)
    set_state_count!(dst, state_count(src))
    set_state_worm!(dst, state_head(src), state_slice(src), state_gap(src), state_limit(src))
    set_state_interval!(dst, state_interval(src))
    return dst
end

# Sentinel for batched device `System` views that do not own a host thermalisation probe.
struct NoProbe end

"""
    System(potential, interaction = NoInteraction(); N, β, M or τ, L, dim = 2, λ = 0.5,
           action = Primitive(), ensemble = Canonical(), seed, initial_extent, cache_pairs)

`N` bosons, each a closed imaginary-time worldline of `M` beads at inverse temperature `β`,
in the periodic box [-L/2, L/2)^dim of side `L`. `λ = ħ²/2m` sets the kinetic scale, and
`action` the factorisation of one time step: [`Primitive`](@ref), with an error of order τ²,
[`TakahashiImada`](@ref) or [`Chin`](@ref), of order τ⁴. `ensemble` is [`Canonical`](@ref), with N fixed, or
[`GrandCanonical`](@ref), where N is the initial particle number, 0 allowed, and varies up to
the capacity. `L` must be at least √(160λβ)/64, about an eighteenth of the thermal wavelength
√(4πλβ), so that the periodic images of a free path over β are summed completely, and for an
exact propagator ([`is_exact_propagator`](@ref PathIntegralMonteCarlo.is_exact_propagator)) at least 8√(2λτ), so
that the images its pair links leave out weigh below e⁻⁸ per link. In one dimension, for a
core of radius a ([`HardRodInteraction`](@ref)`(a)`, or [`PairPotentialInteraction`](@ref)
with a [`HardCorePotential`](@ref)`(a)` or another core), the same bound holds for L - 2a,
the free length of a pair beside its core, where the image of the far face weighs below
e⁻¹⁶ per link. `L` must be a
whole multiple of the
[`periods`](@ref PathIntegralMonteCarlo.periods) of the potential. Give exactly one of the
bead count `M` and the time step `τ`: they are tied by τ = β/M, and `τ` must divide `β`.
Bead `j` of particle `p` is the column `positions(s)[:, j, p]`; bead `M` of `p` links to bead
1 of particle `permutation(s)[p]` (see [`permutation`](@ref)). The initial configuration
is the identity permutation with free closed paths started at uniform random points in
[-initial_extent, initial_extent)^dim. An interaction with a core (a pair link of zero
weight, such as a bead inside a hard sphere) instead starts every worldline straight, at one
uniform random point, and redraws a worldline that has a pair link of zero weight. In one
dimension, when the interaction forbids crossing ([`HardRodInteraction`](@ref)), the straight
worldlines start in order at spacing 2 initial_extent/N. A start that keeps a
pair link of zero weight, such as ordered worldlines closer than a finite core, throws an
`ArgumentError`. By
default `initial_extent` is three thermal cloud sizes of the potential
([`cloud_size`](@ref PathIntegralMonteCarlo.cloud_size)) and the whole box for a potential that does not
confine. A compact start matters for a trap in a large
box: particles placed on opposite sides are close through the periodic boundary, and a pair
potential that grows with distance can hold them there. For two particles in
`HarmonicTrap(k)` with `HarmonicInteraction(κ)` this is a local minimum of the potential energy
when κ > k/2, κkL²/(2(k + 2κ)) above the minimum at the centre for every box axis the pair
spans through the boundary. Started from `initial_extent = L/2` (two bosons, k = 1, κ = 2,
λ = 1/2, β = 1, M = 12, [`canonical_moves`](@ref)), 13 of 48 chains at L = 200 and 10 at
L = 50 were still in such a state after 250 000 steps, one at L = 32 spent part of its run
in it, and none at L = 16 did; at κ = k/2 and L = 200 none did. All random numbers come from the system's own `Xoshiro` seeded with
`seed`, any integer representable as an `Int128` (a fresh random seed by default,
returned by [`rng_seed`](@ref)), so every run can be reproduced. `cache_pairs` controls whether
the dense N x N x M pair-action table is allocated (by default `true` for interacting systems
whose table fits within 2 MiB, and `false` otherwise, evaluating pair links on the fly in
O(N M) memory). A new system is in
[`Sector.Z`](@ref Sector); the worm moves ([`OpenClose`](@ref)) take it into the G sector.
"""
struct System{
        P <: AbstractPotential, I <: AbstractInteraction, A <: AbstractAction, E <: AbstractEnsemble,
        F1 <: AbstractVector{Float64}, F2 <: AbstractMatrix{Float64}, F3 <: AbstractArray{Float64, 3},
        Z <: AbstractVector{Int}, S, G <: AbstractRNG, H <: AbstractRNG, PR, W <: Workspace, K <: ForceCache,
        CL <: CellList,
    }
    dim::Int
    M::Int
    β::Float64
    τ::Float64
    L::Float64
    λ::Float64
    potential::P
    interaction::I
    action::A
    ensemble::E
    # The arrays below are sized for the stored particles (`stored_particles`), N in the
    # canonical ensemble and the capacity in the grand-canonical one; particles 1..N are present.
    # Their types are parameters: a `System` of its own holds arrays, a chain of a batch
    # holds views into the batch's storage.
    r::F3            # dim × M × capacity
    pot::F2          # M × capacity: bead_potential at every bead, kept in step with r by every move
    radius::F1       # capacity: worldline bound, see refresh_bounds!
    pairs::F3        # capacity × capacity × M: pair action of link j of p against link j of q, see commit_pairs!
    next::Z          # capacity: the permutation on 1..N
    prev::Z          # capacity: inverse permutation on 1..N (prev[next[p]] == p)
    # STATE_ENTRIES: the particle count, written by insert_worldline! and remove_worldline!
    # only, the worm, written by set_worm! only, and the sampling interval (see COUNT)
    state::S
    seed::NTuple{2, UInt64}
    rng::G
    # The generator of the state-independent choices of the moves: which move, which window,
    # which particle of a fixed N. A system of its own draws them from `rng` itself; the chains
    # of a batch share one stream of them, so that they take the same branches side by side.
    choices::H
    probe::PR        # the energy thermalise! samples to set the interval, emptied on every call
    work::W
    force_cache::K
    cells::CL
end

# The bead count from exactly one of M and τ; 0 stands for "not given". The inputs are any
# Real, so the return type is declared: the array shapes below depend on it.
function bead_count(β::Real, M::Integer, τ::Real)::Int
    (M == 0) != (τ == 0) || throw(ArgumentError("give exactly one of the bead count M and the time step τ"))
    M == 0 || return Int(M)
    0 < τ < Inf || throw(ArgumentError("τ must be positive and finite, got $τ"))
    beads = round(Int, Float64(β) / Float64(τ))
    isapprox(beads * τ, β; rtol = 1.0e-8) || throw(ArgumentError("τ = $τ does not divide β = $β into whole time steps"))
    return beads
end

# The box is periodic, so a potential that repeats along the axes must repeat across it: L a
# whole multiple of each of its periods to a relative 10⁻⁸, or the boundary is a seam in V.
function check_box(V::AbstractPotential, L::Float64, dim::Int)
    p = periods(V)
    isempty(p) || length(p) == dim || throw(ArgumentError("periods(V) must have one entry per axis or none, got $(length(p)) for dim = $dim"))
    for d in eachindex(p)
        p[d] == 0 && continue
        isfinite(p[d]) || throw(ArgumentError("the potential has no period along axis $d, so every periodic box cuts it with a seam"))
        k = round(L / p[d])
        k >= 1 && abs(L - k * p[d]) <= 1.0e-8 * L && continue
        throw(ArgumentError("the box side L = $L is not a whole multiple of the period $(p[d]) of the potential along axis $d, so the periodic box cuts it with a seam; $(max(k, 1) * p[d]) fits"))
    end
    return nothing
end

# Smallest box side, in units of √σ with σ = 2λτ, for a pair propagator: the images its
# reading of a link leaves out (`link_geometry`) weigh below exp(-L²/(8σ)) = e⁻⁸ per link
# there. The energy of two hard-core bosons on a ring is 1.4·10⁻⁴ low at 8√σ, 0.019 at 6√σ
# and 0.49 at 4√σ. That of two contact bosons in two dimensions is 6 to 20 times closer
# from 6√σ on, which would lower their bound by about √σ only, so one bound serves every
# dimension; with a core of any size in two and three dimensions the bias at 8√σ is at most
# 2·10⁻⁵ of the energy (docs/derivations.md §18, §20).
const PAIR_PROPAGATOR_BOX = 8

# An exact propagator needs a box of side at least PAIR_PROPAGATOR_BOX √σ. On the line a core
# of radius a takes 2a from the ring on which the relative coordinate of a pair moves, and the
# image of the far face of the core is one the reading of a pair link leaves out, so the free
# length L - 2a needs the same bound. In two and three dimensions the measured bias at L = 8√σ
# does not grow with the core, so the bound on L alone holds there (docs/derivations.md §20).
function check_pair_box(U::AbstractInteraction, dim::Int, L::Float64, τ::Float64, λ::Float64)
    interacting(U) && is_exact_propagator(U) || return nothing
    Lmin = PAIR_PROPAGATOR_BOX * sqrt(2λ * τ)
    L >= Lmin || throw(ArgumentError("the box side L = $L is too small for a pair propagator at τ = $τ: L must be at least $(PAIR_PROPAGATOR_BOX)√(2λτ) = $Lmin, where the images its pair links leave out weigh below e⁻⁸ per link"))
    Lfree = dim == 1 ? L - 2core_radius(U) : L
    Lfree >= Lmin || throw(ArgumentError("the free length $Lfree that the box leaves a pair beside its core is too small at τ = $τ: it must be at least $(PAIR_PROPAGATOR_BOX)√(2λτ) = $Lmin, where the image of the far face of the core weighs below e⁻¹⁶ per link"))
    return nothing
end

# The bead terms of a window are tabulated against every particle, so an interaction that
# declares them is a primitive pair potential of infinite range (see `has_bead_terms`).
function check_bead_terms(U::AbstractInteraction, dim::Int)
    if is_anisotropic(U)
        has_bead_terms(U) || throw(ArgumentError("an anisotropic interaction must declare has_bead_terms(U) = true"))
        dim == 3 || throw(ArgumentError("an anisotropic interaction needs dim = 3, got $dim"))
    end
    has_bead_terms(U) || return nothing
    is_exact_propagator(U) && throw(ArgumentError("an exact pair propagator has no bead terms: its link action does not separate"))
    isfinite(interaction_range(U)) && throw(ArgumentError("an interaction with bead terms must have an infinite interaction_range"))
    return nothing
end
function default_cache_pairs(interaction::AbstractInteraction, ensemble::AbstractEnsemble, N::Integer, β::Real, M::Integer, τ::Real)
    interacting(interaction) || return false
    n = stored_particles(ensemble, Int(N))
    beads = M != 0 ? Int(M) : (0 < τ < Inf && 0 < β < Inf ? round(Int, Float64(β) / Float64(τ)) : 0)
    n > 0 && beads > 0 || return false
    return Int64(n) * Int64(n) <= PAIR_CACHE_MAX_BYTES ÷ (8 * Int64(beads))
end

function System(
        potential::AbstractPotential, interaction::AbstractInteraction = NoInteraction();
        N::Integer, β::Real, L::Real, M::Integer = 0, τ::Real = 0.0, dim::Integer = 2, λ::Real = 0.5,
        action::AbstractAction = Primitive(), ensemble::AbstractEnsemble = Canonical(),
        seed::Integer = rand(RandomDevice(), UInt64),
        initial_extent::Real = min(L / 2, 3 * cloud_size(potential, Float64(λ), Float64(β))),
        cache_pairs::Bool = default_cache_pairs(interaction, ensemble, N, β, M, τ),
    )
    check_particle_number(ensemble, N)
    0 < β < Inf && 0 < L < Inf && 0 < λ < Inf || throw(ArgumentError("β, L and λ must be positive and finite"))
    beads = bead_count(β, M, τ)
    beads >= 3 || throw(ArgumentError("need at least three beads per worldline, got M = $beads"))
    dim >= 1 || throw(ArgumentError("dim must be positive"))
    0 < initial_extent <= L / 2 || throw(ArgumentError("initial_extent must lie in (0, L/2]"))
    typemin(Int128) <= seed <= typemax(Int128) || throw(ArgumentError("seed must fit in an Int128"))
    step = convert(Float64, β) / beads
    # The image sums stop at MAX_IMAGES box lengths, where the Gaussian exp(-x²/4λt) of a
    # segment must have vanished: its relative weight there is exp(-IMAGES_VANISH) at the
    # bound. The longest segment any image sum spans is the closed loop of M links, t = β,
    # that starts every worldline; the windows and gaps of the moves span at most M - 1.
    (MAX_IMAGES * L)^2 >= 4 * IMAGES_VANISH * λ * β ||
        throw(ArgumentError("the box side L = $L is too small for β = $β: L must be at least $(sqrt(4 * IMAGES_VANISH * λ * β) / MAX_IMAGES), so that a free path over β reaches no further than $MAX_IMAGES box lengths"))
    check_dimension(potential, Int(dim))
    check_box(potential, Float64(L), Int(dim))
    U = prepare_interaction(interaction, Int(dim), step, Float64(λ), Float64(L))
    check_pair_box(U, Int(dim), Float64(L), step, Float64(λ))
    # A finite range describes a pair through its minimum image, which is unique only below L/2.
    reach = potential_range(U)
    isfinite(reach) && 2reach >= L &&
        throw(ArgumentError("the interaction range $reach must be below half the box side, L/2 = $(L / 2)"))
    check_action(action, potential, U, beads, ensemble)
    check_bead_terms(U, Int(dim))
    n = stored_particles(ensemble, Int(N))
    cached = interacting(U) && cache_pairs
    is_pruned = interacting(U) && isfinite(interaction_range(U))
    rng = Xoshiro(Int128(seed))
    s = System(
        Int(dim), beads, Float64(β), step, Float64(L), Float64(λ), potential, U, action, own(ensemble),
        zeros(dim, beads, n), zeros(beads, n), zeros(n), cached ? zeros(n, n, beads) : zeros(0, 0, 0), collect(1:n), collect(1:n),
        IntegerState(Int(N), sweep_steps(Int(N), beads)), seed_words(Int128(seed)), rng, rng, BinningAccumulator(), Workspace(Int(dim), beads, n, cached, has_bead_terms(U), coupled_forces(action, U)),
        ForceCache(Int(dim), beads, n, coupled_forces(action, U)),
        CellList(Int(dim), Float64(L), n, is_pruned, interaction_range(U), Float64(λ), Float64(β)),
    )
    initialise_paths!(s, Float64(initial_extent))
    return s
end

default_window(M::Int) = clamp(M ÷ 4, 2, M - 1)

# Steps in which the default window moves propose every bead of N worldlines of M beads once
# on average: the cost of one sample of an observable that reads the whole configuration,
# which evaluates every bead's terms once as a sweep does.
sweep_steps(N::Int, M::Int) = max(1, N * M ÷ default_window(M))

"""
ln of the free propagator over several links, ρ₀(x, y; t) on the torus up to normalisation
(see `torus_log_propagator`): the weight of all the paths a bridge from x to y can take.
"""
@inline free_log_propagator(s::System, x::AbstractVector{Float64}, y::AbstractVector{Float64}, t::Float64) =
    torus_log_propagator(x, y, s.L, s.λ, t)

# Deep copy of immutable-setup / mutable-buffer structures for independent replicas.
duplicate(x::AbstractPotential) = x
duplicate(x::AbstractInteraction) = x
duplicate(x::AbstractAction) = x
duplicate(x::AbstractEnsemble) = own(x)
duplicate(x::Xoshiro) = copy(x)
duplicate(x::AbstractArray) = isbitstype(eltype(x)) ? copy(x) : map(duplicate, x)
duplicate(x::Tuple) = map(duplicate, x)
@generated function duplicate(x::T) where {T}
    isbitstype(T) && return :x
    return :($T($((:(duplicate(getfield(x, $i))) for i in 1:fieldcount(T))...)))
end

# The system `s` with the generator of `seed`, sharing nothing mutable with it.
function reseeded(s::System, seed::Int128)
    rng = Xoshiro(seed)
    return System(
        s.dim, s.M, s.β, s.τ, s.L, s.λ, s.potential, s.interaction, s.action, own(s.ensemble),
        duplicate(s.r), duplicate(s.pot), duplicate(s.radius), duplicate(s.pairs), duplicate(s.next), duplicate(s.prev), duplicate(s.state),
        seed_words(seed), rng, rng, BinningAccumulator(), duplicate(s.work), duplicate(s.force_cache), duplicate(s.cells),
    )
end

# The system `s` copied at inverse temperature `β` with a fresh `Xoshiro(seed)` and rebuilt caches.
function reseeded(s::System, β::Float64, seed::Int128)
    τ = β / s.M
    rng = Xoshiro(seed)
    copy_s = System(
        s.dim, s.M, β, τ, s.L, s.λ, s.potential, s.interaction, s.action, own(s.ensemble),
        duplicate(s.r), zero(s.pot), duplicate(s.radius), zero(s.pairs), duplicate(s.next), duplicate(s.prev), duplicate(s.state),
        seed_words(seed), rng, rng, BinningAccumulator(), duplicate(s.work), ForceCache(s.dim, s.M, capacity(s), coupled_forces(s)),
        CellList(s.dim, s.L, capacity(s), pruned(s), interaction_range(s.interaction), s.λ, β),
    )
    refresh_caches!(copy_s)
    return copy_s
end

# A `System` view sharing the mutable arrays and RNG of `s` at inverse temperature `β` and time step `τ`.
function with_temperature(s::System, β::Float64, τ::Float64)
    return System(
        s.dim, s.M, β, τ, s.L, s.λ, s.potential, s.interaction, s.action, s.ensemble,
        s.r, s.pot, s.radius, s.pairs, s.next, s.prev, s.state, s.seed, s.rng, s.choices, s.probe, s.work, s.force_cache, s.cells,
    )
end

# bounds: `state` has STATE_ENTRIES entries (shape invariant below), and COUNT and GAP lie in
# 1:STATE_ENTRIES
"""
    nparticles(s::System) -> Int

Number of particles N in the current configuration: fixed in the [`Canonical`](@ref)
ensemble, and in 0..capacity in the [`GrandCanonical`](@ref) one, where it changes as
[`OpenClose`](@ref) inserts and removes worldlines and [`AdvanceRecede`](@ref) advances and
recedes the worm by whole worldlines.
"""
nparticles(s::System) = state_count(s.state)

"""Number of worldlines `s` stores, the largest particle number it can hold."""
capacity(s::System) = size(s.r, 3)

"""
    chemical_potential(s)

The chemical potential μ of a [`GrandCanonical`](@ref) system `s`, the value its moves use
now. It changes only in [`tune_chemical_potential!`](@ref). Throws an `ArgumentError` for a
[`Canonical`](@ref) system, which has none.
"""
chemical_potential(s::System) = chemical_potential(s.ensemble)
# bounds: GrandCanonical stores μ in a 1-element vector fixed by its constructor
@inline chemical_potential(e::GrandCanonical) = @inbounds e.μ[1]
chemical_potential(::Canonical) = throw(ArgumentError("a canonical system has no chemical potential"))

# bounds: GrandCanonical stores μ in a 1-element vector fixed by its constructor
@inline set_chemical_potential!(s::System, μ::Float64) = (@inbounds s.ensemble.μ[1] = μ; nothing)

"""Whether the particle number of `s` is fixed: the canonical ensemble."""
fixed_particle_number(s::System) = s.ensemble isa Canonical

"""Number of beads M per worldline."""
nslices(s::System) = s.M

"""Imaginary time step τ = β/M."""
timestep(s::System) = s.τ

seed_words(seed::Int128) = (reinterpret(UInt128, seed) % UInt64, (reinterpret(UInt128, seed) >> 64) % UInt64)
seed_value(words::NTuple{2, UInt64}) = reinterpret(Int128, UInt128(words[1]) | (UInt128(words[2]) << 64))

"""Seed of the random number generator of `s`; `System(...; seed = rng_seed(s))` repeats the run."""
rng_seed(s::System) = seed_value(s.seed)

"""
    sector(s::System) -> Sector.T

`Sector.Z` when every worldline is closed, `Sector.G` while a worm is open. Observables of
closed configurations are measured in the Z sector only, the G-sector estimators in both (see
[`measure!`](@ref)); in the G sector the beads of the worm's gap hold stale positions.
"""
sector(s::System) = state_gap(s.state) == 0 ? Sector.Z : Sector.G

worm_open(s::System) = state_gap(s.state) > 0

"""The open worldline of `s` as `(; head, slice, gap, limit)`, all zero in the Z sector (see `COUNT`)."""
worm_state(s::System) = (head = state_head(s.state), slice = state_slice(s.state), gap = state_gap(s.state), limit = state_limit(s.state))

"""
    worm_gap(s::System) -> Int

Number of links missing from the open worldline: the head is `worm_gap(s)` links before the
tail along the chain, and the `worm_gap(s) - 1` beads between them are absent. It lies in
1..m̄ in [`Sector.G`](@ref Sector), with m̄ the largest gap of the [`OpenClose`](@ref) that
opened the worm, and is 0 in `Sector.Z`.
"""
worm_gap(s::System) = state_gap(s.state)

"""
    worm_head(s::System) -> @NamedTuple{particle::Int, slice::Int}

The head of the open worldline in [`Sector.G`](@ref Sector): its position is
`positions(s)[:, slice, particle]`, and its outgoing link is the first absent one. Throws an
`ArgumentError` in `Sector.Z`, where every worldline is closed.
"""
function worm_head(s::System)
    worm_open(s) || throw(ArgumentError("the worm head is defined in Sector.G only"))
    return (particle = state_head(s.state), slice = state_slice(s.state))
end

"""
    worm_tail(s::System) -> @NamedTuple{particle::Int, slice::Int}

The tail of the open worldline in [`Sector.G`](@ref Sector), the bead [`worm_gap`](@ref)
links after the head along the chain: its position is `positions(s)[:, slice, particle]`, and
its incoming link is the last absent one. It lies on the head's particle or, past slice M, on
the particle that follows it in the permutation. Throws an `ArgumentError` in `Sector.Z`.
"""
function worm_tail(s::System)
    worm_open(s) || throw(ArgumentError("the worm tail is defined in Sector.G only"))
    head, slice, gap = worm_state(s)
    j = slice + gap
    return j <= s.M ? (particle = head, slice = j) : (particle = s.next[head], slice = j - s.M)
end

"""
The potential term of the action at one bead, which enters the weight as exp(-τ·): V(x) for
[`Primitive`](@ref), W(x) = V(x) + (τ²λ/12)|∇V(x)|² for [`TakahashiImada`](@ref) and
c V + d τ²λ|∇V|² for [`Chin`](@ref), whose weights depend on the parity of the slice `j` of the
bead. Every move evaluates the potential through this function, and the cache `pot` holds its
values.
Where the forces are coupled (`coupled_forces`) the squared gradient is not a term per bead:
this is V(x), and the slices carry the rest (`force_sum`).
"""
Base.@propagate_inbounds bead_potential(s::System, x::AbstractVector{Float64}, j::Int) = bead_potential(s.action, s, x, j)
Base.@propagate_inbounds bead_potential(::Primitive, s::System, x::AbstractVector{Float64}, ::Int) =
    potential(s.potential, x) + interaction_self_energy(s.interaction)
function bead_potential(::TakahashiImada, s::System, x::AbstractVector{Float64}, ::Int)
    v_self = interaction_self_energy(s.interaction)
    coupled_forces(s) && return potential(s.potential, x) + v_self
    v = potential_and_gradient!(s.work.gradient, s.potential, x)
    return v + v_self + s.τ^2 * s.λ / 12 * sum_abs2(s.work.gradient)
end
function bead_potential(a::Chin, s::System, x::AbstractVector{Float64}, j::Int)
    c, d = slice_weights(a, j)
    v_self = interaction_self_energy(s.interaction)
    coupled_forces(s) && return c * (potential(s.potential, x) + v_self)
    v = potential_and_gradient!(s.work.gradient, s.potential, x)
    return c * (v + v_self) + d * s.τ^2 * s.λ * sum_abs2(s.work.gradient)
end

function bead_potential_at(::TakahashiImada, s::System, x::AbstractVector{Float64}, ::Int, τ::Float64)
    v = potential_and_gradient!(s.work.gradient, s.potential, x)
    return v + interaction_self_energy(s.interaction) + τ^2 * s.λ / 12 * sum_abs2(s.work.gradient)
end
function bead_potential_at(a::Chin, s::System, x::AbstractVector{Float64}, j::Int, τ::Float64)
    c, d = slice_weights(a, j)
    v = potential_and_gradient!(s.work.gradient, s.potential, x)
    return c * (v + interaction_self_energy(s.interaction)) + d * τ^2 * s.λ * sum_abs2(s.work.gradient)
end

"""
Whether the link from bead `j` of particle `q` to its successor is present. In the G sector
the links at chain positions slice .. slice + gap - 1 from the head are absent; as gap < M
they lie on the head's particle and, past slice M, on its successor.
"""
function link_present(s::System, q::Int, j::Int)
    gap = state_gap(s.state)
    gap == 0 && return true
    head, slice = state_head(s.state), state_slice(s.state)
    last = slice + gap - 1
    q == head && slice <= j <= last && return false
    return !(last > s.M && q == s.next[head] && j <= last - s.M)
end

"""
Whether bead `j` of particle `q` is present: in the G sector the g - 1 beads between the head
and the tail are absent, which are the beads whose outgoing link is absent, except the head.
"""
bead_present(s::System, q::Int, j::Int) = link_present(s, q, j) || (q == state_head(s.state) && j == state_slice(s.state))

# ---------------------------------------------------------------------------------------------
# The force term of the Takahashi-Imada action with a pair potential (docs/derivations.md
# §17): slice j carries exp(-τ (τ²λ/12) Σ_p |F_p|²) over its present beads, with the total
# force F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q) from the present beads q of the same slice. It
# is a function of the whole slice. The system caches the forces and their sum per slice
# (`ForceCache`); a move loads a slice with `load_forces!`, edits its beads with `move_bead!`,
# and saves the candidate force state for an acceptance-time commit, all in O(N) pair gradients.

coupled_forces(s::System) = coupled_forces(s.action, s.interaction)

"""The factor of the force sum on slice `j` in the action: ln π holds -Σ_j `force_weight(s, j)` Σ_p |F_p|²."""
force_weight_at(::TakahashiImada, τ::Float64, λ::Float64, ::Int) = τ^3 * λ / 12
force_weight_at(a::Chin, τ::Float64, λ::Float64, j::Int) = last(slice_weights(a, j)) * τ^3 * λ
force_weight(s::System, j::Int) = force_weight_at(s.action, s.τ, s.λ, j)
force_weight(s::System) = s.τ^3 * s.λ / 12

"""
Pair action of a link leaving slice `j` with squared separations `rr`, `rr′` and squared
relative displacement `dd`: for [`Chin`](@ref) with a primitive pair potential the ends carry
the slice weights c_j and c_{j+1}, -τ/2 (c_j U(r) + c_{j+1} U(r′)); every other combination
calls [`pair_action`](@ref PathIntegralMonteCarlo.pair_action) directly.
"""
@inline function slice_pair_action_at(s::System, rr::Float64, rr′::Float64, dd::Float64, τ::Float64, j::Int)
    if s.action isa Chin && coupled_forces(s)
        c1, _ = slice_weights(s.action, j)
        c2, _ = slice_weights(s.action, j + 1)
        u1 = pair_action(s.interaction, rr, rr, 0.0, τ, s.λ)
        u2 = pair_action(s.interaction, rr′, rr′, 0.0, τ, s.λ)
        return 0.5 * (c1 * u1 + c2 * u2)
    end
    return pair_action(s.interaction, rr, rr′, dd, τ, s.λ)
end
@inline slice_pair_action(s::System, rr::Float64, rr′::Float64, dd::Float64, j::Int) =
    slice_pair_action_at(s, rr, rr′, dd, s.τ, j)

"""∂/∂τ of [`slice_pair_action`](@ref) for [`ThermodynamicEnergy`](@ref)."""
@inline function slice_pair_action_derivative(s::System, rr::Float64, rr′::Float64, dd::Float64, j::Int)
    if s.action isa Chin && coupled_forces(s)
        c1, _ = slice_weights(s.action, j)
        c2, _ = slice_weights(s.action, j + 1)
        du1 = pair_action_derivative(s.interaction, rr, rr, 0.0, s.τ, s.λ)
        du2 = pair_action_derivative(s.interaction, rr′, rr′, 0.0, s.τ, s.λ)
        return 0.5 * (c1 * du1 + c2 * du2)
    end
    return pair_action_derivative(s.interaction, rr, rr′, dd, s.τ, s.λ)
end

@inline function slice_bead_pair_action_at(s::System, g::Float64, g′::Float64, τ::Float64, j::Int)
    if s.action isa Chin && coupled_forces(s)
        c1, _ = slice_weights(s.action, j)
        c2, _ = slice_weights(s.action, j + 1)
        return 0.5 * (
            c1 * bead_pair_action(s.interaction, g, g, τ) +
                c2 * bead_pair_action(s.interaction, g′, g′, τ)
        )
    end
    return bead_pair_action(s.interaction, g, g′, τ)
end
@inline slice_bead_pair_action(s::System, g::Float64, g′::Float64, j::Int) =
    slice_bead_pair_action_at(s, g, g′, s.τ, j)

@inline function slice_bead_pair_action_derivative(s::System, g::Float64, g′::Float64, j::Int)
    if s.action isa Chin && coupled_forces(s)
        c1, _ = slice_weights(s.action, j)
        c2, _ = slice_weights(s.action, j + 1)
        return 0.5 * (
            c1 * bead_pair_action_derivative(s.interaction, g, g, s.τ) +
                c2 * bead_pair_action_derivative(s.interaction, g′, g′, s.τ)
        )
    end
    return bead_pair_action_derivative(s.interaction, g, g′, s.τ)
end

"""
Number of particles a trial slice can hold: those present and the one a worldline insertion
adds, which takes the label N + 1.
"""
trial_particles(s::System) = min(nparticles(s) + 1, capacity(s))

"""
Copy the beads of slice `j` and which of them are present into the trial slice
(`work.trial`, `work.present`). An absent bead keeps its stale position there and exerts no
force; so does the label N + 1, which no particle holds yet.
"""
function load_slice!(s::System, j::Int)
    checkbounds(s.r, :, j, :)
    x, present = s.work.trial, s.work.present
    n = nparticles(s)
    @inbounds for p in 1:n # bounds: the check above and the System shape invariant
        present[p] = bead_present(s, p, j)
        for d in 1:s.dim
            x[d, p] = s.r[d, j, p]
        end
    end
    n < capacity(s) && (present[n + 1] = false)
    return nothing
end

"""
Write the total force on every present bead of the trial slice to `work.forces` and return
that array: column p holds ∇V(x_p) + Σ_q ∇U(x_p - x_q) over the present q ≠ p, the
separation taken at its minimum image. Columns of absent beads are not written.
"""
function slice_forces!(s::System)
    x, present, F, g = s.work.trial, s.work.present, s.work.forces, s.work.gradient
    n = trial_particles(s)
    # bounds: here and below p, q ∈ 1:n ⊆ 1:capacity, d ∈ 1:dim, and the three buffers are
    # dim × capacity, capacity and dim × capacity by the System shape invariant
    @inbounds for p in 1:n
        present[p] || continue
        potential_and_gradient!(g, s.potential, view(x, :, p))
        for d in 1:s.dim
            F[d, p] = g[d]
        end
    end
    # bounds: p, q ∈ 1:n ≤ capacity, d ∈ 1:s.dim on x, present, F, g by the System shape invariant
    @inbounds for p in 1:(n - 1)
        present[p] || continue
        for q in (p + 1):n
            present[q] || continue
            rr = 0.0
            for d in 1:s.dim
                Δ = min_image(x[d, p] - x[d, q], s.L)
                g[d] = Δ
                rr += Δ^2
            end
            u = pair_gradient(s.interaction, rr)
            for d in 1:s.dim
                F[d, p] += u * g[d]
                F[d, q] -= u * g[d]
            end
        end
    end
    return F
end

"""Σ_p |F_p|² over the present beads of the trial slice."""
function trial_force_sum(s::System)
    F, present = slice_forces!(s), s.work.present
    total = 0.0
    @inbounds for p in 1:trial_particles(s) # bounds: see slice_forces!
        present[p] || continue
        for d in 1:s.dim
            total += F[d, p]^2
        end
    end
    return total
end

"""
Mark slice `j`, or every slice, of the force cache as stale while its configuration changes.
An accepted proposal clears the marks for the slices whose candidate forces it commits.
"""
function invalidate_forces!(s::System, j::Int)
    coupled_forces(s) || return nothing
    s.force_cache.stale[j] = true
    return nothing
end
function invalidate_forces!(s::System)
    coupled_forces(s) || return nothing
    fill!(s.force_cache.stale, true)
    return nothing
end

"""
Load slice `j` into the trial slice (`load_slice!`) together with the total force on each of
its beads, `work.forces`, from the cache (recomputed first if the slice is stale), and return
Σ_p |F_p|² over its present beads.
"""
function load_forces!(s::System, j::Int)
    c = s.force_cache
    load_slice!(s, j)
    n = trial_particles(s)
    if c.stale[j]
        total = trial_force_sum(s)
        F, present = s.work.forces, s.work.present
        # bounds: j ∈ 1:M is checked by load_slice!, p ∈ 1:n ⊆ 1:capacity, d ∈ 1:dim, and
        # c.forces is dim × M × capacity by the constructor; work.forces and work.present are
        # dim × capacity and capacity
        @inbounds for p in 1:n, d in 1:s.dim
            present[p] || (F[d, p] = 0.0)
            c.forces[d, j, p] = F[d, p]
        end
        c.sums[j] = total
        c.stale[j] = false
    else
        F = s.work.forces
        @inbounds for p in 1:n, d in 1:s.dim # bounds: as above, and work.forces is dim × capacity
            F[d, p] = c.forces[d, j, p]
        end
    end
    return c.sums[j]
end

"""
Save the current trial force slice as a proposal candidate. Its sum is recomputed from the
updated force vectors in the same order as `trial_force_sum`.
"""
function propose_forces!(s::System, j::Int)
    c, F, present = s.force_cache, s.work.forces, s.work.present
    n = trial_particles(s)
    total = 0.0
    checkbounds(c.proposal_forces, :, j, :)
    # bounds: j by the check above; p ∈ 1:capacity, d ∈ 1:dim, and work.forces and
    # work.present are dim × capacity and capacity by the System shape invariant
    @inbounds for p in 1:capacity(s), d in 1:s.dim
        is_present = p <= n && present[p]
        f = is_present ? F[d, p] : 0.0
        c.proposal_forces[d, j, p] = f
        is_present && (total += f^2)
    end
    c.proposal_sums[j] = total
    c.proposed[j] = true
    return nothing
end

"""
Commit or discard every candidate force slice. This is called after all accepted position,
permutation and worm updates, so the committed columns correspond to the stored configuration.
"""
function finish_force_proposal!(s::System, accepted::Bool)
    coupled_forces(s) || return nothing
    c = s.force_cache
    for j in eachindex(c.proposed)
        c.proposed[j] || continue
        if accepted
            # bounds: proposed slices have candidates in every force-cache column
            @inbounds for p in 1:capacity(s), d in 1:s.dim
                c.forces[d, j, p] = c.proposal_forces[d, j, p]
            end
            c.sums[j] = c.proposal_sums[j]
            c.stale[j] = false
        end
        c.proposed[j] = false
    end
    return nothing
end

"""
Exchange the force-cache columns of particles `p` and `q` on slice `j`, including staged
proposal forces when the proposal has changed that slice. The force sum and stale state are
unchanged by relabelling.
"""
function exchange_force_columns!(s::System, j::Int, p::Int, q::Int)
    coupled_forces(s) || return nothing
    c = s.force_cache
    checkbounds(c.forces, :, j, p)
    checkbounds(c.forces, :, j, q)
    # bounds: the checks above, and proposal_forces has the shape of forces by the constructor
    @inbounds for d in 1:s.dim
        c.forces[d, j, p], c.forces[d, j, q] = c.forces[d, j, q], c.forces[d, j, p]
        if c.proposed[j]
            c.proposal_forces[d, j, p], c.proposal_forces[d, j, q] =
                c.proposal_forces[d, j, q], c.proposal_forces[d, j, p]
        end
    end
    return nothing
end

function exchange_proposal_force_columns!(s::System, j::Int, p::Int, q::Int)
    coupled_forces(s) || return nothing
    c = s.force_cache
    c.proposed[j] || return nothing
    checkbounds(c.proposal_forces, :, j, p)
    checkbounds(c.proposal_forces, :, j, q)
    # bounds: the checks above
    @inbounds for d in 1:s.dim
        c.proposal_forces[d, j, p], c.proposal_forces[d, j, q] =
            c.proposal_forces[d, j, q], c.proposal_forces[d, j, p]
    end
    return nothing
end

"""Σ_p |F_p|² over the present beads of slice `j`, from the cache."""
function force_sum(s::System, j::Int)
    checkbounds(s.force_cache.stale, j)
    s.force_cache.stale[j] && return load_forces!(s, j)
    return s.force_cache.sums[j]
end

"""
Put particle `p` of the loaded slice (`load_forces!`) at `x`, present if `now`, and update
`work.forces` to the forces of the new slice in O(N) pair gradients: the force on every other
present bead changes by the pair gradient of the bead at its old position, taken away, and at
its new one, added, and the force on `p` is computed afresh. Returns the change of
Σ_q |F_q|² over the present beads. Calls follow each other for several beads of one slice.
"""
function move_bead!(s::System, p::Int, x::AbstractVector{Float64}, now::Bool)
    checkbounds(s.work.trial, 1:s.dim, p)
    checkbounds(x, 1:s.dim)
    xs, present, F, g = s.work.trial, s.work.present, s.work.forces, s.work.gradient
    n, L, U, dim = trial_particles(s), s.L, s.interaction, s.dim
    was = present[p]
    Δ = 0.0
    # bounds: p, q ∈ 1:n ⊆ 1:capacity, d ∈ 1:dim, and work.trial, work.present, work.forces and
    # work.gradient are dim × capacity, capacity, dim × capacity and dim by the System shape
    # invariant; x has dim entries by the check above
    if was
        @inbounds for d in 1:dim
            Δ -= F[d, p]^2
        end
    end
    now && potential_and_gradient!(g, s.potential, x)
    @inbounds for q in 1:n
        (q == p || !present[q]) && continue
        ro, rn = 0.0, 0.0
        for d in 1:dim
            ro += min_image(xs[d, q] - xs[d, p], L)^2
            rn += min_image(xs[d, q] - x[d], L)^2
        end
        uo = was ? pair_gradient(U, ro) : 0.0
        un = now ? pair_gradient(U, rn) : 0.0
        for d in 1:dim
            # the force on q from p is u (x_q - x_p), the separation at its minimum image
            Δq = min_image(xs[d, q] - x[d], L)
            Fold = F[d, q]
            Fnew = Fold - uo * min_image(xs[d, q] - xs[d, p], L) + un * Δq
            F[d, q] = Fnew
            Δ += Fnew^2 - Fold^2
            g[d] -= un * Δq
        end
    end
    @inbounds for d in 1:dim
        xs[d, p] = x[d]
        F[d, p] = now ? g[d] : 0.0
        now && (Δ += g[d]^2)
    end
    present[p] = now
    return Δ
end

"""
Read-only `dim × M × N` view of the bead positions of a [`System`](@ref), over the N
particles present. Writing is not defined: the system caches the external potential and the
worldline bounds of every bead, and only its moves keep them consistent with the positions.
"""
struct Positions{S <: System} <: AbstractArray{Float64, 3}
    s::S
end

Base.size(x::Positions) = (x.s.dim, x.s.M, nparticles(x.s))
Base.IndexStyle(::Type{<:Positions}) = IndexLinear()
# particles 1..N are the first dim·M·N entries of the column-major storage; the storage
# beyond them belongs to absent particles, so the index is checked against the view
Base.@propagate_inbounds function Base.getindex(x::Positions, i::Int)
    @boundscheck checkbounds(x, i)
    return @inbounds x.s.r[i]
end

"""
The position array itself. Writing to it bypasses the system's caches and leaves a
configuration that [`PathIntegralMonteCarlo.check_invariants`](@ref) rejects; it exists for such tests. The
view does not report that it shares memory with this array, so do not write the array in a
broadcast that also reads the view. In the [`GrandCanonical`](@ref) ensemble it holds the
storage of every worldline up to the capacity, of which the first N are present.
"""
Base.parent(x::Positions) = x.s.r

"""
    positions(s::System) -> AbstractArray{Float64, 3}

Bead positions as a read-only `dim × M × N` array, without copying: bead `j` of particle `p`
is `positions(s)[:, j, p]`, and the array follows the system as it is updated, its size too
when N changes in the [`GrandCanonical`](@ref) ensemble. Copy it to keep a snapshot.
"""
positions(s::System) = Positions(s)

"""
Read-only view of the permutation of a [`System`](@ref), the counterpart of
[`positions`](@ref) for the links that close the worldlines. Writing is not defined: the
system caches the pair action of every link, and only its moves keep it consistent with the
permutation.
"""
struct Permutation{S <: System} <: AbstractVector{Int}
    s::S
end

Base.size(P::Permutation) = (nparticles(P.s),)
Base.IndexStyle(::Type{<:Permutation}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(P::Permutation, i::Int)
    @boundscheck checkbounds(P, i)   # entries beyond N belong to absent particles
    return @inbounds P.s.next[i]
end

"""
    permutation(s::System) -> AbstractVector{Int}

The permutation that closes the worldlines, as a read-only vector of length N without
copying: bead M of particle `p` links to bead 1 of particle `permutation(s)[p]`, so the
cycles of the permutation are the exchange cycles of the configuration. It is a bijection of
1:N at all times and follows the system as it is updated; copy it to keep a snapshot.

In [`Sector.G`](@ref Sector) it keeps the order of the beads along the open worldline: the
worm's absent links are counted along it, and the link from bead M of `p` is absent when it
lies in the worm's gap. The gap is shorter than M, so that link can only be the one of the
particle that holds the worm's head. Observables of closed configurations are measured in
`Sector.Z`, where every link is present.
"""
permutation(s::System) = Permutation(s)

Base.@propagate_inbounds successor(s::System, p::Int, j::Int) = j < s.M ? (p, j + 1) : (s.next[p], 1)

"""The particle whose bead M links to bead 1 of particle `p`."""
function predecessor(s::System, p::Int)
    1 <= p <= nparticles(s) || throw(ArgumentError("particle has no predecessor"))
    return @inbounds s.prev[p] # bounds: checked above, 1:N ⊆ 1:capacity
end

"""Particle and slice holding chain position `j` (which may exceed `M`) of the chain starting at particle `p`."""
Base.@propagate_inbounds chain_bead(s::System, p::Int, j::Int) = j <= s.M ? (p, j) : (s.next[p], j - s.M)

# Draws of one initial worldline before a placement is declared impossible.
const PLACEMENT_ATTEMPTS = 10_000

function initialise_paths!(s::System, extent::Float64)
    place_paths!(s, extent)
    for p in 1:nparticles(s)
        for j in 1:s.M
            s.pot[j, p] = bead_potential(s, view(s.r, :, j, p), j)
        end
        refresh_bounds!(s, p)
    end
    if pair_cached(s)
        for j in 1:s.M, p in 1:nparticles(s), q in 1:nparticles(s)
            p == q || (s.pairs[q, p, j] = link_action(s, p, q, j))
        end
    end
    return s
end

# Places the worldlines one at a time, each checked against those placed before it, and
# throws if one has a pair link of zero weight. In one dimension, when the pair action gives
# a link through contact zero weight, every worldline is straight at one point, in order
# along the line, which no link of another crosses at any density, where free paths of a
# degenerate gas cross with certainty; a finite core can still make it fail. Otherwise, with
# a core, every worldline is straight at a uniform random point in the extent, redrawn until
# it fits: free paths of a degenerate gas are wider than the spacing and overlap a core of
# comparable size with certainty, straight ones only where their points do (docs/derivations.md
# §20). Without a core every worldline is a free closed path from a uniform random point.
function place_paths!(s::System, extent::Float64)
    ordered = forbids_crossing(s)
    core = has_core(s)
    soft = has_soft_core(s)
    straight = core || soft
    loop = zeros(s.dim, s.M + 1)
    for p in 1:nparticles(s)
        for attempt in 1:PLACEMENT_ATTEMPTS
            if ordered
                fill!(loop, -extent + (p - 0.5) * 2extent / nparticles(s))
            else
                for d in 1:s.dim
                    loop[d, 1] = extent * (2 * uniform(s.rng) - 1)
                    loop[d, s.M + 1] = loop[d, 1]
                end
                straight ? (loop .= view(loop, :, 1)) : levy_bridge!(s.rng, loop, s.L, s.τ, s.λ)
            end
            if core
                has_forbidden_link(s, loop, p) || break
                if ordered
                    # neighbours at the spacing of the ordered start touch a core: the length of a
                    # rod, 0 for points
                    a = core_radius(s.interaction)
                    rods = a > 0 ? "; rods of length $a fit only at a larger spacing, N a < 2 initial_extent" : ""
                    throw(ArgumentError("could not place $(nparticles(s)) worldlines in order at spacing 2 initial_extent/N, initial_extent = $extent, without a pair link of zero weight$rods"))
                end
                attempt == PLACEMENT_ATTEMPTS && throw(ArgumentError("could not place $(nparticles(s)) worldlines in the box without a pair link of zero weight"))
            elseif soft
                has_soft_overlap(s, loop, p) || break
            else
                break
            end
        end
        s.r[:, :, p] .= @view loop[:, 1:s.M]
    end
    return nothing
end

function contact_pair_action(s::System)
    U = s.interaction
    if is_anisotropic(U)
        g = bead_term_vec(U, 0.0, 0.0, 0.0)
        return bead_pair_action(U, g, g, s.τ)
    end
    return pair_action(U, 0.0, 0.0, 0.0, s.τ, s.λ)
end

# Whether some pair link has zero weight: a pair action that vanishes anywhere vanishes on the
# link resting at contact (`AbstractInteraction`), so without a core no link is checked.
has_core(s::System) = interacting(s.interaction) && contact_pair_action(s) == -Inf

# Whether the contact pair link underflows Float64 to zero weight without being a hard core
# (for instance a primitive Aziz potential, where V(0) = 5.9e6 K gives u(0) ~ -6e4). Placing
# free paths at random piles overlapping beads into the steep repulsive wall and traps worm
# closing for tens of thousands of steps. Straight worldlines drawn outside the wall
# (M * u >= SOFT_CORE_ACTION, i.e. exp(-β V) >= e^-25) start in the physical region; unlike a
# hard core, exhausting PLACEMENT_ATTEMPTS accepts the last draw because a finite potential
# always has positive weight.
const SOFT_CORE_ACTION = -25.0
has_soft_core(s::System) = interacting(s.interaction) && !has_core(s) && exp(contact_pair_action(s)) == 0.0

function has_soft_overlap(s::System, loop::Matrix{Float64}, p::Int)
    threshold = SOFT_CORE_ACTION / s.M
    R = pair_cutoff(s.interaction)
    R2 = isfinite(R) ? R * R : Inf
    a = view(loop, :, 1)
    for q in 1:(p - 1)
        b = view(s.r, :, 1, q)
        rr = squared_distance(a, b, s.L)
        rr > R2 && continue
        pair_link(s, a, a, b, b, 1) < threshold && return true
    end
    return false
end

# Whether the interaction gives a link through contact zero weight in one dimension, a hard
# core of points or rods: the link from x = √σ to -√σ has pair action -Inf.
function forbids_crossing(s::System)
    s.dim == 1 && interacting(s.interaction) || return false
    σ = 2s.λ * s.τ
    return pair_action(s.interaction, σ, σ, 4σ, s.τ, s.λ) == -Inf
end

# Whether a link of the closed straight worldline `loop` has zero weight against a straight
# worldline placed before it, such as a bead inside a hard core. Because every placed worldline
# is straight when `has_core(s)` holds, all M links of a pair are identical (rr′ = rr, dd = 0).
function has_forbidden_link(s::System, loop::Matrix{Float64}, p::Int)
    R = interaction_range(s.interaction)
    R2 = isfinite(R) ? R * R : Inf
    a = view(loop, :, 1)
    for q in 1:(p - 1)
        b = view(s.r, :, 1, q)
        rr = squared_distance(a, b, s.L)
        rr > R2 && continue
        pair_link(s, a, a, b, b, 1) == -Inf && return true
    end
    return false
end

# ---------------------------------------------------------------------------------------------
# Writes to the configuration. Moves change r, pot, radius and next only through these
# functions, each of which leaves the caches consistent with the positions.

"""Whether the dense N x N x M pair-action cache is allocated."""
pair_cached(s::System) = !isempty(s.pairs)

"""Whether the linked cell list over worldline centre beads is active."""
cells_active(s::System) = s.cells.ncells > 0

"""
Whether pair pruning is active: the interaction has a finite range, so worldline bounds are
maintained and out-of-range particle pairs are skipped (see `pruning.jl`).
"""
pruned(s::System) = interacting(s.interaction) && isfinite(interaction_range(s.interaction))

"""Slice whose bead is the centre of each worldline's bound."""
centre_slice(s::System) = (s.M + 1) ÷ 2

"""Largest torus distance from a bead of worldline p to its centre bead."""
worldline_bound(s::System, p::Int) = max_distance(view(s.r, :, :, p), view(s.r, :, centre_slice(s), p), s.L)

"""Recompute radius[p] and update the cell list when pruning is active."""
function refresh_bounds!(s::System, p::Int)
    pruned(s) || return nothing
    old_r = s.radius[p]
    r = worldline_bound(s, p)
    s.radius[p] = r
    if cells_active(s)
        if r > s.cells.max_radius[]
            s.cells.max_radius[] = r
        elseif old_r == s.cells.max_radius[] && r < old_r
            recompute_max_radius!(s)
        end
        cell_update!(s, p)
    end
    return nothing
end

# The System shape invariant, on which the @inbounds loops over a configuration rely. With
# n = capacity(s), the number of stored worldlines (N itself in the canonical ensemble): r is
# dim × M × n, pot is M × n, radius and next have n entries, and every Workspace array has the
# size its field comment states with N read as n, partners among them n × n. For an
# interacting system pairs is n × n × M and pair_trial n × M × n; otherwise both are empty
# and every use sits behind `interacting`; bead_terms is n × (M + 1) × 2 when the interaction
# has bead terms and empty otherwise. state has STATE_ENTRIES entries. The constructors (`System` and the
# chain of a batch) fix these sizes and nothing resizes them. The particle
# count satisfies 0 ≤ N ≤ n, and next restricted to 1:N is a permutation of 1:N, so a loop
# over p, q ∈ 1:N, or over next[p] for such p, stays inside every array.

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
Write columns `cols` of `buffer` (and their potentials `pot`), by default the interior beads
2..m of a window of m links, to chain positions j0 + i - 1, i ∈ `cols`, of the chain starting
at particle `p0`, following the permutation across slice M.
"""
function write_chain!(
        s::System, buffer::AbstractMatrix{Float64}, pot::AbstractVector{Float64}, p0::Int, j0::Int, m::Int,
        cols::UnitRange{Int} = 2:m,
    )
    check_window(s, buffer, p0, j0, m)
    checkbounds(pot, m)
    isempty(cols) || 1 <= first(cols) <= last(cols) <= m || throw(ArgumentError("the columns lie outside the window"))
    @inbounds for i in cols # bounds: check_window, cols ⊆ 1:m, and pot holds m entries
        p, j = chain_bead(s, p0, j0 + i - 1)
        for d in 1:s.dim
            s.r[d, j, p] = buffer[d, i]
        end
        s.pot[j, p] = pot[i]
        invalidate_forces!(s, j)
    end
    refresh_bounds!(s, p0)
    s.next[p0] == p0 || refresh_bounds!(s, s.next[p0])
    return nothing
end

"""
Set the worm: head at bead `slice` of particle `head` with `gap` absent links out of at most
`limit`, or the Z sector for `gap = 0`. A move of an open worm keeps its limit. Moves write
bead positions before or after through `write_chain!` and `exchange_tails!`; this only
changes which links are present. The force proposal stages the resulting presence changes.
A move that makes links absent clears their pair actions with `clear_links!`.
"""
function set_worm!(s::System, head::Int, slice::Int, gap::Int, limit::Int = state_limit(s.state))
    0 <= gap <= limit < s.M || throw(ArgumentError("a worm gap needs 0 ≤ gap ≤ limit < M"))
    gap == 0 || checkbounds(s.r, :, slice, head)
    if gap == 0
        set_state_worm!(s.state, 0, 0, 0, 0)
    else
        set_state_worm!(s.state, head, slice, gap, limit)
    end
    return nothing
end

"""
Set the cached pair action of the `k` links of the chain from particle `p0`, slice `j0`,
which the move has just made absent, to zero against every particle. A pair with an absent
link holds zero, the value a link that becomes present again keeps against the particles
its move does not list as near (see `commit_pairs!`). An entry that holds zero already, out
of range or absent, is not written again; the cache is symmetric, so reading the contiguous
one of its two entries decides for both.
"""
function clear_links!(s::System, p0::Int, j0::Int, k::Int)
    pair_cached(s) || return nothing
    checkbounds(s.pairs, :, p0, j0)
    1 <= k < s.M || throw(ArgumentError("a cleared window needs 1 ≤ k < M links"))
    # bounds: the checks above; chain_bead stays in 1:N × 1:M and q ∈ 1:N
    @inbounds for i in 1:k
        p, j = chain_bead(s, p0, j0 + i - 1)
        for q in 1:nparticles(s)
            s.pairs[q, p, j] === 0.0 && continue
            s.pairs[q, p, j] = 0.0
            s.pairs[p, q, j] = 0.0
        end
    end
    return nothing
end

"""Replace the beads of worldline p by `beads` (dim × M, inside the box) and their potentials by `pot`."""
function move_worldline!(s::System, p::Int, beads::AbstractMatrix{Float64}, pot::AbstractVector{Float64})
    # copied by linear index, the order of both column-major blocks; copyto! of the views
    # would allocate when it cannot rule out aliasing
    r, V = view(s.r, :, :, p), view(s.pot, :, p)
    axes(beads) == axes(r) && axes(pot) == axes(V) || throw(DimensionMismatch("beads must be dim × M and pot of length M"))
    @inbounds for k in eachindex(r, beads) # bounds: eachindex checks that r and beads share their indices
        r[k] = beads[k]
    end
    @inbounds for j in eachindex(V, pot) # bounds: as above
        V[j] = pot[j]
    end
    refresh_bounds!(s, p)
    invalidate_forces!(s)
    return nothing
end

@inline function bead_term_at(U::AbstractInteraction, a::AbstractVector{Float64}, b::AbstractVector{Float64}, L::Float64)
    if is_anisotropic(U)
        # bounds: anisotropic interactions require dim == 3 (checked by check_bead_terms)
        @inbounds return bead_term_vec(U, min_image(a[1] - b[1], L), min_image(a[2] - b[2], L), min_image(a[3] - b[3], L))
    end
    return bead_term(U, squared_distance(a, b, L))
end

"""
Pair action of the link leaving bead j of particle p against the link leaving bead j of
particle q, from the stored positions: the value the pair cache holds for two present links.
"""
function link_action(s::System, p::Int, q::Int, j::Int)
    p′, j′ = successor(s, p, j)
    q′, _ = successor(s, q, j)
    if is_anisotropic(s.interaction)
        g = bead_term_at(s.interaction, view(s.r, :, j, p), view(s.r, :, j, q), s.L)
        g′ = bead_term_at(s.interaction, view(s.r, :, j′, p′), view(s.r, :, j′, q′), s.L)
        return bead_pair_action(s.interaction, g, g′, s.τ)
    end
    rr, rr′, dd = link_geometry(
        s.interaction,
        view(s.r, :, j, p), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), NoShift(), s.L,
    )
    return slice_pair_action(s, rr, rr′, dd, j)
end

@inline function link_action_derivative(s::System, p::Int, q::Int, j::Int)
    p′, j′ = successor(s, p, j)
    q′, _ = successor(s, q, j)
    if is_anisotropic(s.interaction)
        g = bead_term_at(s.interaction, view(s.r, :, j, p), view(s.r, :, j, q), s.L)
        g′ = bead_term_at(s.interaction, view(s.r, :, j′, p′), view(s.r, :, j′, q′), s.L)
        return bead_pair_action_derivative(s.interaction, g, g′, s.τ)
    end
    rr, rr′, dd = link_geometry(
        s.interaction,
        view(s.r, :, j, p), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), NoShift(), s.L,
    )
    return pair_action_derivative(s.interaction, rr, rr′, dd, s.τ, s.λ)
end

"""
Store the pair action of the `m` links of the chain starting at particle `p0`, slice `j0`,
1 ≤ m ≤ M, so that they lie on distinct slices, from layer `slot` of the trial buffer, where
the move that proposed them left the action of window link i against the link of particle q on the same slice at `pair_trial[q, i, slot]`
(zero for a link it skipped) for every particle q of the near list (`mark_near!`). Only those
entries are written: the pair action against a particle off the list is an exact zero before
and after the move, out of range or with an absent link, and the cache holds that zero
already. Called after the beads are written, so the chain is followed through the new
permutation. `a` and `b` name two particles whose tails from slice `from` were exchanged after
the proposal was evaluated: on those rows their roles as partner q are swapped. Pass
`a = b = 0` when no tails were exchanged.
"""
function commit_pairs!(s::System, p0::Int, j0::Int, m::Int, slot::Int, a::Int, b::Int, from::Int)
    pair_cached(s) || return nothing
    checkbounds(s.pairs, :, p0, j0)
    1 <= m <= s.M || throw(ArgumentError("a chain of new links needs 1 ≤ m ≤ M of them"))
    checkbounds(s.work.pair_trial, :, m, slot)
    a == b == 0 || checkbounds(s.work.pair_trial, a, m, slot)
    a == b == 0 || checkbounds(s.work.pair_trial, b, m, slot)
    near = s.work.near
    checkbounds(near, 1:s.work.nnear[])
    # bounds: the checks above cover p0, j0, m, slot, the labels a and b and the near list,
    # which holds particles of 1:N; chain_bead stays in 1:N × 1:M, and q, source ∈ 1:N
    @inbounds for i in 1:m
        p, j = chain_bead(s, p0, j0 + i - 1)
        # past slice M the chain is on j = j0 + i - 1 - M < j0, below any `from` a move passes
        exchanged = j >= from && j0 + i - 1 <= s.M
        for k in 1:s.work.nnear[]
            source = near[k]
            q = exchanged ? (source == a ? b : (source == b ? a : source)) : source
            q == p && continue
            u = s.work.pair_trial[source, i, slot]
            s.pairs[q, p, j] = u
            s.pairs[p, q, j] = u
        end
    end
    return nothing
end

"""Store the pair action `pair_mutual[i]` between two windows written from the same slice."""
function commit_mutual_pairs!(s::System, n1::Int, n2::Int, j0::Int, m::Int)
    pair_cached(s) || return nothing
    checkbounds(s.pairs, n2, n1, j0)
    1 <= m < s.M || throw(ArgumentError("a window needs 1 ≤ m < M links"))
    @inbounds for i in 1:m # bounds: see commit_pairs!
        p, j = chain_bead(s, n1, j0 + i - 1)
        q, _ = chain_bead(s, n2, j0 + i - 1)
        s.pairs[q, p, j] = s.work.pair_mutual[i]
        s.pairs[p, q, j] = s.work.pair_mutual[i]
    end
    return nothing
end

"""
Store the pair action of every link of worldline p, cycle member `slot` of a `Displace`,
against the partners the move evaluated (column `slot` of `partners`: the other members of
its cycle and the particles near it) from layer `slot`. Every other particle is out of range
before and after the move, and the cache holds its exact zero already.
"""
function commit_worldline_pairs!(s::System, p::Int, slot::Int)
    pair_cached(s) || return nothing
    checkbounds(s.pairs, :, p, :)
    checkbounds(s.work.pair_trial, :, :, slot)
    checkbounds(s.work.partners, 1:s.work.npartners[slot], slot)
    # bounds: the checks above, and the partners are particles of 1:N
    @inbounds for k in 1:s.work.npartners[slot]
        q = s.work.partners[k, slot]
        for j in 1:s.M
            u = s.work.pair_trial[q, j, slot]
            s.pairs[q, p, j] = u
            s.pairs[p, q, j] = u
        end
    end
    return nothing
end

"""
Exchange the worldline tails of particles n1 and n2 from slice `from` to M (none if
from > M) and their successors in the permutation. The force-cache columns follow the
relabelled beads.
"""
function exchange_tails!(s::System, n1::Int, n2::Int, from::Int)
    checkbounds(s.r, :, from:s.M, n1)
    checkbounds(s.r, :, from:s.M, n2)
    if pair_cached(s) && from <= s.M
        # The links from slice `from` on change their particle label with their beads. A
        # particle apart from both worldlines holds an exact zero against each, so the swap
        # leaves it as it is. The test reads the bounds of the beads before the exchange.
        @inbounds for q in 1:nparticles(s) # bounds: pairs is capacity × capacity × M and q ∈ 1:N, and the two checks above
            (q == n1 || q == n2) && continue
            apart(s, n1, q, 0.0) && apart(s, n2, q, 0.0) && continue
            for j in from:s.M
                s.pairs[q, n1, j], s.pairs[q, n2, j] = s.pairs[q, n2, j], s.pairs[q, n1, j]
                s.pairs[n1, q, j], s.pairs[n2, q, j] = s.pairs[n2, q, j], s.pairs[n1, q, j]
            end
        end
    end
    @inbounds for j in from:s.M # bounds: the two checks above and the System shape invariant
        for d in 1:s.dim
            s.r[d, j, n1], s.r[d, j, n2] = s.r[d, j, n2], s.r[d, j, n1]
        end
        s.pot[j, n1], s.pot[j, n2] = s.pot[j, n2], s.pot[j, n1]
    end
    s1, s2 = s.next[n1], s.next[n2]
    s.next[n1], s.next[n2] = s2, s1
    s.prev[s2], s.prev[s1] = n1, n2
    # The cache follows the beads as their labels change. The caller commits force candidates
    # for any positions changed by the proposal.
    for j in from:s.M
        exchange_force_columns!(s, j, n1, n2)
    end
    refresh_bounds!(s, n1)
    refresh_bounds!(s, n2)
    return nothing
end

"""
Add particle N + 1 as an open worldline of its own (`next[N + 1] = N + 1`) whose `links + 1`
present beads, tail to head, are the columns of `walk` with potentials `pot`, the tail on
slice `jt`. The M - links - 1 absent beads after the head take the tail's position and
potential, stale but consistent. Its cached pair actions start at zero; the caller sets the
worm and commits the pair action of the new links against the particles it listed near them.
"""
function insert_worldline!(s::System, walk::AbstractMatrix{Float64}, pot::AbstractVector{Float64}, jt::Int, links::Int)
    p = nparticles(s) + 1
    p <= capacity(s) || throw(ArgumentError("the system is full: N is at its capacity"))
    1 <= links < s.M || throw(ArgumentError("an inserted worldline needs 1 ≤ links < M"))
    checkbounds(walk, 1:s.dim, links + 1)
    checkbounds(pot, links + 1)
    checkbounds(s.pot, jt, p)
    @inbounds for k in 1:s.M # bounds: the checks above, mod1 stays in 1:M, and column i ≤ links + 1
        i = k <= links + 1 ? k : 1
        j = mod1(jt + k - 1, s.M)
        for d in 1:s.dim
            s.r[d, j, p] = walk[d, i]
        end
        s.pot[j, p] = (k <= links + 1 || !(s.action isa Chin)) ? pot[i] : bead_potential(s, view(walk, :, 1), j)
    end
    if pair_cached(s)
        @inbounds for j in 1:s.M, q in 1:p # bounds: p ∈ 1:capacity (checked above), q ≤ p, j ∈ 1:M
            s.pairs[q, p, j] = 0.0
            s.pairs[p, q, j] = 0.0
        end
    end
    s.next[p] = p
    s.prev[p] = p
    set_state_count!(s.state, p)
    s.radius[p] = 0.0
    refresh_bounds!(s, p)
    return nothing
end

"""
Remove particle `p`, an open worldline of its own (`next[p] == p`), after the worm on it has
been closed with `set_worm!`. The last particle N takes its label (`relabel_last!`), so the
present particles stay 1..N - 1. Particle labels carry no weight (docs/derivations.md §12.8).
"""
function remove_worldline!(s::System, p::Int)
    1 <= p <= nparticles(s) || throw(ArgumentError("particle is not present"))
    s.next[p] == p || throw(ArgumentError("particle is not a worldline of its own"))
    worm_open(s) && throw(ArgumentError("the worm must be closed before its worldline is removed"))
    relabel_last!(s, p)
    return nothing
end

"""
Free the slot of particle `p`, which no particle links to any more, by moving the last
particle N into it: its beads, potentials, bound, pair actions, place in the permutation and
the worm head, if it is on N, take the label `p`, and N falls by one. The force-cache columns
follow the beads and the freed column is zeroed. Labels carry no weight (docs/derivations.md
§12.8), so the configuration is the same up to its labelling.
"""
function relabel_last!(s::System, p::Int)
    last = nparticles(s)
    1 <= p <= last || throw(ArgumentError("particle is not present"))
    s.next[p] = p   # unlinked: no particle points to p, and p must not be found as a predecessor
    s.prev[p] = p
    if p != last
        # bounds: p, last ∈ 1:N ⊆ 1:capacity, q ∈ 1:N and j ∈ 1:M under the System shape invariant
        @inbounds for j in 1:s.M
            for d in 1:s.dim
                s.r[d, j, p] = s.r[d, j, last]
            end
            s.pot[j, p] = s.pot[j, last]
        end
        if pair_cached(s)
            @inbounds for j in 1:s.M, q in 1:(last - 1) # bounds: see above
                q == p && continue
                s.pairs[q, p, j] = s.pairs[q, last, j]
                s.pairs[p, q, j] = s.pairs[last, q, j]
            end
        end
        if s.next[last] != last
            pr = s.prev[last]
            nx = s.next[last]
            s.next[pr] = p
            s.prev[p] = pr
            s.next[p] = nx
            s.prev[nx] = p
        end
        state_head(s.state) == last && set_state_head!(s.state, p)
    end
    s.next[last] = last
    s.prev[last] = last
    set_state_count!(s.state, last - 1)
    if pruned(s)
        old_p = s.radius[p]
        p != last && (s.radius[p] = s.radius[last])
        s.radius[last] = 0.0
        if cells_active(s)
            cell_relabel_last!(s, p, last)
            old_p == s.cells.max_radius[] && recompute_max_radius!(s)
        end
    end
    c = s.force_cache
    if coupled_forces(s)
        for j in 1:s.M
            p != last && exchange_force_columns!(s, j, p, last)
            # bounds: j ∈ 1:M, d ∈ 1:dim, and both force arrays are dim × M × capacity
            @inbounds for d in 1:s.dim
                c.forces[d, j, last] = 0.0
                c.proposal_forces[d, j, last] = 0.0
            end
        end
    end
    return nothing
end

"""
Insert a new particle q = N + 1 into the chain at chain position `σ` of particle `a`, with
2 ≤ σ ≤ M + 1: the `M` columns of `beads` (dim × M, inside the box) and their potentials `pot`
become the beads at chain positions σ..σ + M - 1, one per slice. Particle `a` keeps its beads
before slice σ and takes the first M - σ + 1 new ones; q takes the remaining σ - 1 new ones
and, from slice σ on, the beads, links, pair actions and successor that `a` had there, and `a`
links to q. The force-cache columns follow the beads from slice σ on. A worm head among the
beads that move to q moves with them; slice and gap stay.
Every other pair action of q starts at zero, as for an inserted worldline, and so do those of
the new links of `a`: the caller commits the pairs it evaluated for the M new links
(`commit_pairs!`), and every pair it did not list is an exact zero.
"""
function splice_worldline!(s::System, a::Int, σ::Int, beads::AbstractMatrix{Float64}, pot::AbstractVector{Float64})
    q = nparticles(s) + 1
    q <= capacity(s) || throw(ArgumentError("the system is full: N is at its capacity"))
    1 <= a < q || throw(ArgumentError("particle is not present"))
    2 <= σ <= s.M + 1 || throw(ArgumentError("a splice starts at a chain position in 2..M + 1"))
    axes(beads) == (1:s.dim, 1:s.M) && axes(pot) == (1:s.M,) || throw(DimensionMismatch("beads must be dim × M and pot of length M"))
    # bounds: a, q ∈ 1:capacity, j ∈ 1:M, columns i ∈ 1:M by the checks above and the System
    # shape invariant
    @inbounds for j in 1:s.M
        if j >= σ
            i = j - σ + 1
            for d in 1:s.dim
                s.r[d, j, q] = s.r[d, j, a]
                s.r[d, j, a] = beads[d, i]
            end
            s.pot[j, q] = s.pot[j, a]
            s.pot[j, a] = pot[i]
        else
            i = s.M - σ + 1 + j
            for d in 1:s.dim
                s.r[d, j, q] = beads[d, i]
            end
            s.pot[j, q] = pot[i]
        end
    end
    if pair_cached(s)
        # the links of `a` from slice σ on change their label to q with their beads, and the new
        # links of `a` there start at zero; every other link of q is new and starts at zero
        @inbounds for j in 1:s.M, x in 1:(q - 1) # bounds: see above
            moved = j >= σ && x != a
            s.pairs[x, q, j] = moved ? s.pairs[x, a, j] : 0.0
            s.pairs[q, x, j] = moved ? s.pairs[a, x, j] : 0.0
            if moved
                s.pairs[x, a, j] = 0.0
                s.pairs[a, x, j] = 0.0
            end
        end
    end
    nx = s.next[a]
    s.next[q] = nx
    s.prev[nx] = q
    s.next[a] = q
    s.prev[q] = a
    set_state_count!(s.state, q)
    s.radius[q] = 0.0
    for j in σ:s.M
        exchange_force_columns!(s, j, a, q)
    end
    state_gap(s.state) > 0 && state_head(s.state) == a && state_slice(s.state) >= σ && set_state_head!(s.state, q)
    refresh_bounds!(s, a)
    refresh_bounds!(s, q)
    return q
end

"""
Delete the M beads at chain positions `σ`..σ + M - 1 of particle `a`, with 2 ≤ σ ≤ M + 1,
the inverse of `splice_worldline!`. They span `a` from slice σ and b = next[a] ≠ a before it:
`a` takes the beads, links, pair actions and successor of b from slice σ on, a worm head on b
moves to `a` at the same slice, and b leaves (`relabel_last!`). The force-cache columns follow
the beads from slice σ on. Every deleted link must be present; the worm keeps its slice and
gap.
"""
function excise_worldline!(s::System, a::Int, σ::Int)
    1 <= a <= nparticles(s) || throw(ArgumentError("particle is not present"))
    2 <= σ <= s.M + 1 || throw(ArgumentError("an excision starts at a chain position in 2..M + 1"))
    b = s.next[a]
    b == a && throw(ArgumentError("particle is a worldline of its own, which leaves through remove_worldline!"))
    # bounds: a, b ∈ 1:N, j ∈ σ:M ⊆ 1:M and x ∈ 1:N under the System shape invariant
    @inbounds for j in σ:s.M
        for d in 1:s.dim
            s.r[d, j, a] = s.r[d, j, b]
        end
        s.pot[j, a] = s.pot[j, b]
    end
    if pair_cached(s)
        @inbounds for j in σ:s.M, x in 1:nparticles(s) # bounds: see above
            (x == a || x == b) && continue
            s.pairs[x, a, j] = s.pairs[x, b, j]
            s.pairs[a, x, j] = s.pairs[b, x, j]
        end
    end
    nx = s.next[b]
    s.next[a] = nx
    s.prev[nx] = a
    for j in σ:s.M
        exchange_force_columns!(s, j, a, b)
    end
    invalidate_forces!(s)
    state_gap(s.state) > 0 && state_head(s.state) == b && set_state_head!(s.state, a)
    refresh_bounds!(s, a)
    relabel_last!(s, b)
    return nothing
end

"""
Largest sum, over the present beads of the trial slice, of the magnitudes of the terms of one
bead's total force: the trap gradient and each pair gradient times its separation. The rounding
of a force updated term by term is a multiple of the machine epsilon of this scale, whatever the
size of the total.
"""
function force_term_scale(s::System)
    x, present, g = s.work.trial, s.work.present, s.work.gradient
    n = trial_particles(s)
    scale = 0.0
    for p in 1:n
        present[p] || continue
        potential_and_gradient!(g, s.potential, view(x, :, p))
        magnitude = sqrt(sum(abs2, g))
        for q in 1:n
            (q == p || !present[q]) && continue
            rr = sum(d -> min_image(x[d, p] - x[d, q], s.L)^2, 1:s.dim)
            magnitude += abs(pair_gradient(s.interaction, rr)) * sqrt(rr)
        end
        scale = max(scale, magnitude)
    end
    return scale
end

# Rounding allowed in a cached bead potential, relative to the largest one of the configuration.
const POTENTIAL_CACHE_RTOL = 1.0e-12

# Cached scalar entries may originate on a device backend (OpenCL/CUDA/ROCm) whose libm
# transcendental functions differ by a few ULPs from host libm. An entry that is a small remainder
# of larger terms, such as a lattice potential near a node, carries the rounding of those terms,
# which `atol` allows for. Non-finite entries, and zero without `atol`, must match bit-for-bit.
@inline function cache_matches(cached::Float64, expected::Float64, atol::Float64 = 0.0)
    cached === expected && return true
    (isfinite(cached) && isfinite(expected)) || return false
    return abs(cached - expected) <= max(16 * eps(max(abs(cached), abs(expected))), atol)
end

# ---------------------------------------------------------------------------------------------
# Worldline bounds and linked cell-list ownership (mutations & invariants).

# The relative margin covers rounding in the bound; skipped terms must be exact zeros.
@inline beyond_range(s::System, gap::Float64) = gap > interaction_range(s.interaction) * (1 + 1.0e-9)

@inline torus_distance(s::System, x::AbstractVector{Float64}, y::AbstractVector{Float64}) =
    sqrt(squared_distance(x, y, s.L))

"""Whether worldlines p and q, with p displaced by at most `δ`, cannot interact."""
@inline function apart(s::System, p::Int, q::Int, δ::Float64)
    pruned(s) || return false   # an infinite range never prunes; skip the distance
    jc = centre_slice(s)
    gap = torus_distance(s, view(s.r, :, jc, p), view(s.r, :, jc, q)) - s.radius[p] - s.radius[q] - δ
    return beyond_range(s, gap)
end

@inline function cell_coord(x::Float64, halfL::Float64, inv_cell::Float64, ncells::Int)
    c = floor(Int, (x + halfL) * inv_cell)
    return clamp(c, 0, ncells - 1)
end

@inline function wrap_cell(c::Int, ncells::Int)
    c < 0 && return c + ncells
    c >= ncells && return c - ncells
    return c
end

@inline function cell_index(s::System, x::AbstractVector{Float64})
    cl = s.cells
    nc, inv_c, halfL = cl.ncells, cl.inv_cell, s.L / 2
    checkbounds(x, 1:s.dim)
    # bounds: x has s.dim entries by the check above, and s.dim ∈ 1:3 whenever cells_active(s)
    @inbounds begin
        cx = cell_coord(x[1], halfL, inv_c, nc)
        s.dim == 1 && return cx + 1
        cy = cell_coord(x[2], halfL, inv_c, nc)
        s.dim == 2 && return cx + nc * cy + 1
        cz = cell_coord(x[3], halfL, inv_c, nc)
        return cx + nc * (cy + nc * cz) + 1
    end
end

@inline function cell_insert!(cl::CellList, p::Int, idx::Int)
    # bounds: idx ∈ 1:ncells^dim and p ∈ 1:capacity
    @inbounds begin
        h = cl.head[idx]
        cl.prev[p] = 0
        cl.next[p] = h
        h != 0 && (cl.prev[h] = p)
        cl.head[idx] = p
        cl.cell[p] = idx
    end
    return nothing
end

@inline function cell_remove!(cl::CellList, p::Int)
    # bounds: p ∈ 1:capacity and cl.cell[p] ∈ 0:ncells^dim
    @inbounds begin
        idx = cl.cell[p]
        idx == 0 && return nothing
        pr = cl.prev[p]
        nx = cl.next[p]
        if pr != 0
            cl.next[pr] = nx
        else
            cl.head[idx] = nx
        end
        nx != 0 && (cl.prev[nx] = pr)
        cl.prev[p] = 0
        cl.next[p] = 0
        cl.cell[p] = 0
    end
    return nothing
end

function cell_update!(s::System, p::Int)
    cl = s.cells
    new_idx = cell_index(s, view(s.r, :, centre_slice(s), p))
    @inbounds cl.cell[p] == new_idx && return nothing # bounds: p ∈ 1:capacity
    cell_remove!(cl, p)
    cell_insert!(cl, p, new_idx)
    return nothing
end

function cell_relabel_last!(s::System, p::Int, last::Int)
    cl = s.cells
    cell_remove!(cl, p)
    if p != last
        @inbounds idx = cl.cell[last] # bounds: last ∈ 1:capacity
        cell_remove!(cl, last)
        idx != 0 && cell_insert!(cl, p, idx)
    end
    return nothing
end

function recompute_max_radius!(s::System)
    m = 0.0
    # bounds: 1:nparticles(s) ⊆ 1:capacity(s)
    @inbounds for q in 1:nparticles(s)
        m = max(m, s.radius[q])
    end
    s.cells.max_radius[] = m
    return nothing
end

function check_cells_invariants(s::System)
    cl = s.cells
    N = nparticles(s)
    jc = centre_slice(s)
    expected_max = N == 0 ? 0.0 : maximum(view(s.radius, 1:N))
    cl.max_radius[] === expected_max || error("cell list max_radius $(cl.max_radius[]) does not match maximum worldline bound $expected_max")
    for p in 1:N
        expected_cell = cell_index(s, view(s.r, :, jc, p))
        cl.cell[p] == expected_cell || error("particle $p is in cell $(cl.cell[p]), expected $expected_cell")
    end
    for p in (N + 1):capacity(s)
        (cl.cell[p] == 0 && cl.prev[p] == 0 && cl.next[p] == 0) ||
            error("unused particle slot $p has stale cell-list links")
    end
    seen = 0
    for idx in eachindex(cl.head)
        prev_p = 0
        p = cl.head[idx]
        while p != 0
            seen += 1
            seen <= N || error("cell list contains more than N = $N entries (cycle or duplicate)")
            1 <= p <= N || error("cell $idx references absent particle $p")
            cl.cell[p] == idx || error("particle $p in cell $idx records cell $(cl.cell[p])")
            cl.prev[p] == prev_p || error("particle $p in cell $idx has prev $(cl.prev[p]), expected $prev_p")
            prev_p = p
            p = cl.next[p]
        end
    end
    seen == N || error("cell list contains $seen particles, expected N = $N")
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Whole-configuration writers and canonical cache rebuilders (ADR 0005 single owner).

function swap_arrays!(a::AbstractArray{T}, b::AbstractArray{T}) where {T}
    @inbounds for i in eachindex(a, b) # bounds: eachindex checks matching axes
        a[i], b[i] = b[i], a[i]
    end
    return nothing
end

function refresh_potential!(s::System)
    n = nparticles(s)
    @inbounds for p in 1:n, j in 1:s.M # bounds: n <= capacity(s), pot is M × capacity(s)
        s.pot[j, p] = bead_potential(s, view(s.r, :, j, p), j)
    end
    return nothing
end

function rebuild_cell_links!(s::System)
    cl = s.cells
    fill!(cl.head, 0)
    fill!(cl.next, 0)
    fill!(cl.prev, 0)
    fill!(cl.cell, 0)
    jc = centre_slice(s)
    max_r = 0.0
    @inbounds for p in 1:nparticles(s) # bounds: 1:N ⊆ 1:capacity
        r = s.radius[p]
        r > max_r && (max_r = r)
        cell_insert!(cl, p, cell_index(s, view(s.r, :, jc, p)))
    end
    cl.max_radius[] = max_r
    return nothing
end

function refresh_bounds_and_cells!(s::System)
    pruned(s) || return nothing
    n = nparticles(s)
    if cells_active(s)
        cl = s.cells
        fill!(cl.head, 0)
        fill!(cl.next, 0)
        fill!(cl.prev, 0)
        fill!(cl.cell, 0)
        jc = centre_slice(s)
        max_r = 0.0
        @inbounds for p in 1:n # bounds: 1:n ⊆ 1:capacity
            r = worldline_bound(s, p)
            s.radius[p] = r
            r > max_r && (max_r = r)
            cell_insert!(cl, p, cell_index(s, view(s.r, :, jc, p)))
        end
        cl.max_radius[] = max_r
    else
        @inbounds for p in 1:n # bounds: 1:n ⊆ 1:capacity
            s.radius[p] = worldline_bound(s, p)
        end
    end
    return nothing
end

function refresh_pairs!(s::System)
    pair_cached(s) || return nothing
    if s.interaction isa ScaledInteraction && s.interaction.scale == 0.0
        fill!(s.pairs, 0.0)
        return nothing
    end
    n = nparticles(s)
    cap = capacity(s)
    n < cap && fill!(s.pairs, 0.0)
    @inbounds for j in 1:s.M, p in 1:n # bounds: n <= capacity(s), pairs is capacity × capacity × M
        s.pairs[p, p, j] = 0.0
        lp = link_present(s, p, j)
        for q in (p + 1):n
            u = lp && link_present(s, q, j) ? link_action(s, p, q, j) : 0.0
            s.pairs[q, p, j] = u
            s.pairs[p, q, j] = u
        end
    end
    return nothing
end

# Single canonical cache rebuilder (GPU-safe positional form). Rebuilds `prev` from `next`,
# refreshes `pot`, `radius`/`cells`, and `pairs`, and invalidates `force_cache` (zeroing
# unused force columns and clearing `proposed`).
function refresh_caches!(s::System)
    n = nparticles(s)
    cap = capacity(s)
    @inbounds for p in 1:n # bounds: next[1:n] is a bijection on 1:n ≤ cap
        s.prev[s.next[p]] = p
    end
    @inbounds for p in (n + 1):cap # bounds: (n+1):cap ⊆ 1:cap
        s.prev[p] = p
    end
    refresh_potential!(s)
    refresh_bounds_and_cells!(s)
    refresh_pairs!(s)
    if coupled_forces(s)
        c = s.force_cache
        invalidate_forces!(s)
        fill!(c.forces, 0.0)
        fill!(c.proposed, false)
    end
    return s
end

function set_rng_state!(s::System, s0::UInt64, s1::UInt64, s2::UInt64, s3::UInt64, s4::UInt64)
    s.rng.s0 = s0
    s.rng.s1 = s1
    s.rng.s2 = s2
    s.rng.s3 = s3
    s.rng.s4 = s4
    return nothing
end

# Write validated particle count, permutation (`next`/`prev`), and worm metadata without
# touching positions or caches (used by MPI receive buffers and `load_configuration!`).
function set_topology!(
        s::System, next_src::AbstractVector{Int}, N::Int,
        head::Int, slice::Int, gap::Int, limit::Int,
    )
    cap = capacity(s)
    set_state_count!(s.state, N)
    set_worm!(s, head, slice, gap, limit)
    @inbounds for p in 1:N # bounds: N ≤ cap, next_src has at least N entries
        q = next_src[p]
        s.next[p] = q
        s.prev[q] = p
    end
    @inbounds for p in (N + 1):cap # bounds: (N+1):cap ⊆ 1:cap
        s.next[p] = p
        s.prev[p] = p
    end
    return s
end

# Host bulk loader for validated state-file configurations: installs topology and positions,
# zeroes unused slots `(N+1):capacity`, rebuilds all caches, and populates force slices.
function load_configuration!(
        s::System, r_src::AbstractArray{Float64, 3}, next_src::AbstractVector{Int},
        N::Int, head::Int, slice::Int, gap::Int, limit::Int,
    )
    set_topology!(s, next_src, N, head, slice, gap, limit)
    copyto!(view(s.r, :, :, 1:N), r_src)
    cap = capacity(s)
    @inbounds for p in (N + 1):cap # bounds: (N+1):cap ⊆ 1:cap
        s.radius[p] = 0.0
        for j in 1:s.M
            s.pot[j, p] = 0.0
            for d in 1:s.dim
                s.r[d, j, p] = 0.0
            end
        end
    end
    refresh_caches!(s)
    if coupled_forces(s)
        c = s.force_cache
        fill!(c.proposal_forces, 0.0)
        fill!(c.proposal_sums, 0.0)
        for j in 1:s.M
            load_forces!(s, j)
        end
    end
    return s
end

# Copy `src`'s configuration and derived caches into `dst` (matching Hamiltonians).
function copy_system!(dst::System, src::System)
    copyto!(dst.r, src.r)
    copyto!(dst.pot, src.pot)
    copyto!(dst.radius, src.radius)
    copyto!(dst.pairs, src.pairs)
    copyto!(dst.next, src.next)
    copyto!(dst.prev, src.prev)
    copy_state!(dst.state, src.state)
    if cells_active(dst)
        if cells_active(src) && dst.cells.ncells == src.cells.ncells
            copyto!(dst.cells.head, src.cells.head)
            copyto!(dst.cells.next, src.cells.next)
            copyto!(dst.cells.prev, src.cells.prev)
            copyto!(dst.cells.cell, src.cells.cell)
            dst.cells.max_radius[] = src.cells.max_radius[]
        else
            rebuild_cell_links!(dst)
        end
    end
    df, sf = dst.force_cache, src.force_cache
    copyto!(df.forces, sf.forces)
    copyto!(df.sums, sf.sums)
    copyto!(df.stale, sf.stale)
    copyto!(df.proposal_forces, sf.proposal_forces)
    copyto!(df.proposal_sums, sf.proposal_sums)
    copyto!(df.proposed, sf.proposed)
    return dst
end

# Copy the physical configuration (`r`, `next`, particle count and worm) into `dst` and refresh all
# caches. The sampling interval is tuned per system and stays with `dst`.
function copy_configuration!(dst::System, src::System)
    copyto!(dst.r, src.r)
    copyto!(dst.next, src.next)
    set_state_count!(dst.state, state_count(src.state))
    set_state_worm!(dst.state, state_head(src.state), state_slice(src.state), state_gap(src.state), state_limit(src.state))
    return refresh_caches!(dst)
end

function copy_configuration!(dst::System, r_src::AbstractArray{Float64, 3}, next_src::AbstractVector{Int})
    copyto!(dst.r, r_src)
    copyto!(dst.next, next_src)
    return refresh_caches!(dst)
end

# Canonical configuration exchange between `s_a` and `s_b` (GPU-safe positional form).
# Exchanges positions, permutations, particle counts, and worm state (applying `limit_a` /
# `limit_b` when positive), then swaps matching caches or refreshes them.
function swap_configurations!(
        s_a::System, s_b::System,
        limit_a::Int = 0, limit_b::Int = 0, same_pot::Bool = false, same_int::Bool = false,
    )
    swap_arrays!(s_a.r, s_b.r)
    swap_arrays!(s_a.next, s_b.next)
    swap_arrays!(s_a.prev, s_b.prev)
    ca, cb = state_count(s_a.state), state_count(s_b.state)
    ha, sa, ga, la = state_head(s_a.state), state_slice(s_a.state), state_gap(s_a.state), state_limit(s_a.state)
    hb, sb, gb, lb = state_head(s_b.state), state_slice(s_b.state), state_gap(s_b.state), state_limit(s_b.state)
    set_state_count!(s_a.state, cb)
    set_state_count!(s_b.state, ca)
    set_state_worm!(s_a.state, gb == 0 ? 0 : hb, gb == 0 ? 0 : sb, gb, gb == 0 ? 0 : (limit_a > 0 ? limit_a : lb))
    set_state_worm!(s_b.state, ga == 0 ? 0 : ha, ga == 0 ? 0 : sa, ga, ga == 0 ? 0 : (limit_b > 0 ? limit_b : la))

    if same_pot
        swap_arrays!(s_a.pot, s_b.pot)
    else
        refresh_potential!(s_a)
        refresh_potential!(s_b)
    end

    if pruned(s_a) && pruned(s_b)
        swap_arrays!(s_a.radius, s_b.radius)
        if cells_active(s_a) && cells_active(s_b) && s_a.cells.ncells == s_b.cells.ncells
            swap_arrays!(s_a.cells.head, s_b.cells.head)
            swap_arrays!(s_a.cells.next, s_b.cells.next)
            swap_arrays!(s_a.cells.prev, s_b.cells.prev)
            swap_arrays!(s_a.cells.cell, s_b.cells.cell)
            s_a.cells.max_radius[], s_b.cells.max_radius[] = s_b.cells.max_radius[], s_a.cells.max_radius[]
        else
            cells_active(s_a) && rebuild_cell_links!(s_a)
            cells_active(s_b) && rebuild_cell_links!(s_b)
        end
    else
        refresh_bounds_and_cells!(s_a)
        refresh_bounds_and_cells!(s_b)
    end

    if pair_cached(s_a) && pair_cached(s_b) && same_int
        swap_arrays!(s_a.pairs, s_b.pairs)
    else
        refresh_pairs!(s_a)
        refresh_pairs!(s_b)
    end

    if coupled_forces(s_a)
        if same_pot && same_int
            swap_arrays!(s_a.force_cache.forces, s_b.force_cache.forces)
            swap_arrays!(s_a.force_cache.sums, s_b.force_cache.sums)
            swap_arrays!(s_a.force_cache.stale, s_b.force_cache.stale)
        else
            invalidate_forces!(s_a)
            fill!(s_a.force_cache.forces, 0.0)
            fill!(s_a.force_cache.proposed, false)
            invalidate_forces!(s_b)
            fill!(s_b.force_cache.forces, 0.0)
            fill!(s_b.force_cache.proposed, false)
        end
    end
    return nothing
end

# Pair-cache helpers and axis-aligned rigid cycle shift for `EventChainDisplace`.
function clear_particle_pairs!(s::System, p::Int, partners)
    @inbounds for q in partners # bounds: partners ⊆ 1:N, p ∈ 1:N, j ∈ 1:M
        q == p && continue
        for j in 1:s.M
            s.pairs[q, p, j] = 0.0
            s.pairs[p, q, j] = 0.0
        end
    end
    return nothing
end

function refresh_particle_pairs!(s::System, p::Int, partners)
    @inbounds for q in partners # bounds: partners ⊆ 1:N, p ∈ 1:N, j ∈ 1:M
        q == p && continue
        for j in 1:s.M
            u = link_action(s, p, q, j)
            s.pairs[q, p, j] = u
            s.pairs[p, q, j] = u
        end
    end
    return nothing
end

function shift_cycle_positions!(s::System, ncycle::Int, α::Int, delta::Float64)
    w = s.work
    L = s.L
    @inbounds for c in 1:ncycle # bounds: w.cycle[1:ncycle] ⊆ 1:N, j ∈ 1:M, α ∈ 1:dim
        p = w.cycle[c]
        for j in 1:s.M
            s.r[α, j, p] = wrap(s.r[α, j, p] + delta, L)
        end
    end
    @inbounds for c in 1:ncycle # bounds: w.cycle[1:ncycle] ⊆ 1:N
        refresh_bounds!(s, w.cycle[c])
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Exact finite-M configuration log-weight evaluation (shared by tempering, annealing, and GPU).

present_links(s::System) = nparticles(s) * s.M - worm_gap(s)

same_potential(s_a::System, s_b::System) =
    s_a.τ == s_b.τ && s_a.potential == s_b.potential && s_a.action == s_b.action &&
    interaction_self_energy(s_a.interaction) == interaction_self_energy(s_b.interaction)
same_interaction(s_a::System, s_b::System) = s_a.τ == s_b.τ && s_a.interaction == s_b.interaction
same_hamiltonian(s_a::System, s_b::System) = same_potential(s_a, s_b) && same_interaction(s_a, s_b)

function kinetic_log_weight(s_cfg::System, τ::Float64)
    total = 0.0
    n = nparticles(s_cfg)
    for p in 1:n, j in 1:s_cfg.M
        link_present(s_cfg, p, j) || continue
        p′, j′ = successor(s_cfg, p, j)
        total += torus_log_propagator(
            view(s_cfg.r, :, j, p), view(s_cfg.r, :, j′, p′), s_cfg.L, s_cfg.λ, τ,
        )
    end
    return total
end

function cached_potential_sum(s::System)
    total = 0.0
    n = nparticles(s)
    @inbounds for p in 1:n, j in 1:s.M # bounds: n <= capacity(s), pot is M × capacity(s)
        bead_present(s, p, j) || continue
        total += s.pot[j, p]
    end
    return total
end

function cross_potential_sum(s_eval::System, s_cfg::System)
    total = 0.0
    n = nparticles(s_cfg)
    for p in 1:n, j in 1:s_cfg.M
        bead_present(s_cfg, p, j) || continue
        total += bead_potential(s_eval, view(s_cfg.r, :, j, p), j)
    end
    return total
end

function cached_pair_action_sum(s::System)
    pair_cached(s) || return cross_pair_action_sum(s, s)
    total = 0.0
    n = nparticles(s)
    @inbounds for j in 1:s.M, p in 1:(n - 1), q in (p + 1):n # bounds: pairs is capacity × capacity × M
        total += s.pairs[q, p, j]
    end
    return total
end

function cross_pair_action_sum(s_eval::System, s_cfg::System)
    total = 0.0
    n = nparticles(s_cfg)
    for j in 1:s_cfg.M, p in 1:(n - 1)
        link_present(s_cfg, p, j) || continue
        p′, j′ = successor(s_cfg, p, j)
        for q in (p + 1):n
            link_present(s_cfg, q, j) || continue
            q′, _ = successor(s_cfg, q, j)
            u = if is_anisotropic(s_eval.interaction)
                g = bead_term_at(s_eval.interaction, view(s_cfg.r, :, j, p), view(s_cfg.r, :, j, q), s_eval.L)
                g′ = bead_term_at(s_eval.interaction, view(s_cfg.r, :, j′, p′), view(s_cfg.r, :, j′, q′), s_eval.L)
                slice_bead_pair_action(s_eval, g, g′, j)
            else
                rr, rr′, dd = link_geometry(
                    s_eval.interaction,
                    view(s_cfg.r, :, j, p), view(s_cfg.r, :, j′, p′),
                    view(s_cfg.r, :, j, q), view(s_cfg.r, :, j′, q′),
                    NoShift(), s_eval.L,
                )
                slice_pair_action(s_eval, rr, rr′, dd, j)
            end
            u == -Inf && return -Inf
            total += u
        end
    end
    return total
end

function cached_weighted_force_sum(s::System)
    total = 0.0
    for j in 1:s.M
        w = force_weight(s, j)
        w == 0.0 && continue
        total += w * force_sum(s, j)
    end
    return total
end

# Σ_p |F_p|² on slice `j` of `s_cfg` evaluated under the Hamiltonian of `s_eval`, using
# `s_eval.work` as scratch space. Handles any particle count n <= capacity(s_eval).
function cross_slice_force_sum(s_eval::System, s_cfg::System, j::Int)
    x, present, F, g = s_eval.work.trial, s_eval.work.present, s_eval.work.forces, s_eval.work.gradient
    n = nparticles(s_cfg)
    dim = s_eval.dim
    L = s_eval.L
    @inbounds for p in 1:n # bounds: n <= capacity(s_cfg) == capacity(s_eval), j in 1:M, d in 1:dim
        present[p] = bead_present(s_cfg, p, j)
        for d in 1:dim
            x[d, p] = s_cfg.r[d, j, p]
        end
    end
    @inbounds for p in 1:n # bounds: n <= capacity(s_eval), g has length dim, F is dim × capacity(s_eval)
        present[p] || continue
        potential_and_gradient!(g, s_eval.potential, view(x, :, p))
        for d in 1:dim
            F[d, p] = g[d]
        end
    end
    @inbounds for p in 1:(n - 1) # bounds: p < q <= n <= capacity(s_eval), x and F are dim × capacity(s_eval)
        present[p] || continue
        for q in (p + 1):n
            present[q] || continue
            rr = 0.0
            for d in 1:dim
                Δ = min_image(x[d, p] - x[d, q], L)
                g[d] = Δ
                rr += Δ^2
            end
            u = pair_gradient(s_eval.interaction, rr)
            for d in 1:dim
                F[d, p] += u * g[d]
                F[d, q] -= u * g[d]
            end
        end
    end
    total = 0.0
    @inbounds for p in 1:n # bounds: n <= capacity(s_eval), F is dim × capacity(s_eval)
        present[p] || continue
        for d in 1:dim
            total += F[d, p]^2
        end
    end
    return total
end

function cross_weighted_force_sum(s_eval::System, s_cfg::System)
    total = 0.0
    if s_eval.potential == s_cfg.potential && s_eval.interaction == s_cfg.interaction
        for j in 1:s_cfg.M
            w = force_weight(s_eval, j)
            w == 0.0 && continue
            total += w * force_sum(s_cfg, j)
        end
        return total
    end
    for j in 1:s_cfg.M
        w = force_weight(s_eval, j)
        w == 0.0 && continue
        total += w * cross_slice_force_sum(s_eval, s_cfg, j)
    end
    return total
end

# Pair-action contribution u_a(X_b) + u_b(X_a) - u_a(X_a) - u_b(X_b) to the swap log ratio.
# When both replicas wrap the same base interaction in `ScaledInteraction` at the same τ,
# positive scales read the ratio directly from the cached pair sums without re-evaluating
# `pair_action`, while a zero-scale ideal-gas rung skips its own zero cross sum and still
# checks the interacting rung for hard-core overlaps.
function pair_action_swap_delta(s_a::System, s_b::System)
    u_a, u_b = s_a.interaction, s_b.interaction
    if u_a isa ScaledInteraction && u_b isa ScaledInteraction &&
            s_a.τ == s_b.τ && u_a.interaction == u_b.interaction
        α_a, α_b = u_a.scale, u_b.scale
        if α_a == 0.0 && α_b == 0.0
            return 0.0
        elseif α_a > 0.0 && α_b > 0.0
            return (α_a / α_b - 1.0) * cached_pair_action_sum(s_b) +
                (α_b / α_a - 1.0) * cached_pair_action_sum(s_a)
        elseif α_a == 0.0
            u_b_on_a = cross_pair_action_sum(s_b, s_a)
            u_b_on_a == -Inf && return -Inf
            return u_b_on_a - cached_pair_action_sum(s_b)
        else
            u_ab = cross_pair_action_sum(s_a, s_b)
            u_ab == -Inf && return -Inf
            return u_ab - cached_pair_action_sum(s_a)
        end
    end
    u_ab = cross_pair_action_sum(s_a, s_b)
    u_ab == -Inf && return -Inf
    u_b_on_a = cross_pair_action_sum(s_b, s_a)
    u_b_on_a == -Inf && return -Inf
    return u_ab + u_b_on_a - cached_pair_action_sum(s_a) - cached_pair_action_sum(s_b)
end

# Exact finite-M importance log-weight ratio ln[W_M(X; τ_new) / W_M(X; s.τ)] at fixed
# configuration for Primitive, TakahashiImada, and Chin actions. GPU-safe positional form;
# avoids constructing a temporary `System`, fuses kinetic and uncached pair-action loops to
# one geometry pass per pair, and reuses `s`'s cached potentials, pairs, and force sums.
function log_weight_ratio(s::System, τ_new::Float64, include_norm::Bool = true)
    τ_old = s.τ
    τ_new == τ_old && return 0.0
    n = nparticles(s)
    M = s.M
    logw = include_norm ? 0.5 * s.dim * present_links(s) * log(τ_old / τ_new) : 0.0
    for p in 1:n, j in 1:M
        link_present(s, p, j) || continue
        p′, j′ = successor(s, p, j)
        x = view(s.r, :, j, p)
        y = view(s.r, :, j′, p′)
        logw += torus_log_propagator(x, y, s.L, s.λ, τ_new) - torus_log_propagator(x, y, s.L, s.λ, τ_old)
    end
    if s.action isa Primitive || coupled_forces(s)
        logw -= (τ_new - τ_old) * cached_potential_sum(s)
    else
        for p in 1:n, j in 1:M
            bead_present(s, p, j) || continue
            logw += τ_old * s.pot[j, p] - τ_new * bead_potential_at(s.action, s, view(s.r, :, j, p), j, τ_new)
        end
    end
    if interacting(s.interaction)
        cached = pair_cached(s)
        U = s.interaction
        for j in 1:M, p in 1:(n - 1)
            link_present(s, p, j) || continue
            p′, j′ = successor(s, p, j)
            for q in (p + 1):n
                link_present(s, q, j) || continue
                q′, _ = successor(s, q, j)
                u_new, u_old = if is_anisotropic(U)
                    g = bead_term_at(U, view(s.r, :, j, p), view(s.r, :, j, q), s.L)
                    g′ = bead_term_at(U, view(s.r, :, j′, p′), view(s.r, :, j′, q′), s.L)
                    (
                        slice_bead_pair_action_at(s, g, g′, τ_new, j),
                        cached ? s.pairs[q, p, j] : slice_bead_pair_action_at(s, g, g′, τ_old, j),
                    )
                else
                    rr, rr′, dd = link_geometry(
                        U,
                        view(s.r, :, j, p), view(s.r, :, j′, p′),
                        view(s.r, :, j, q), view(s.r, :, j′, q′),
                        NoShift(), s.L,
                    )
                    (
                        slice_pair_action_at(s, rr, rr′, dd, τ_new, j),
                        cached ? s.pairs[q, p, j] : slice_pair_action_at(s, rr, rr′, dd, τ_old, j),
                    )
                end
                u_new == -Inf && return -Inf
                logw += u_new - u_old
            end
        end
    end
    if coupled_forces(s)
        for j in 1:M
            dw = force_weight_at(s.action, τ_new, s.λ, j) - force_weight(s, j)
            dw == 0.0 && continue
            logw -= dw * force_sum(s, j)
        end
    end
    return logw
end

"""
    check_invariants(s::System) -> true

Verify the internal consistency of a configuration without changing it: every coordinate
lies in the box [-L/2, L/2), the
permutation is a bijection, the cached external potential of every bead agrees with its
recomputed value within device-libm rounding (16 ULPs, or 10⁻¹² of the largest finite cached
potential of the configuration; exact for non-finite values),
the cached forces of every slice not marked stale agree with
a recomputation within the rounding of their terms, no force proposal is left staged, the force columns
of unused particle slots are zero, the cached pair action of every pair of present links is
symmetric bit for bit and agrees with its recomputed value within 16 ULPs,
a pair with an absent link holds zero,
the worldline bounds used for pair pruning agree within 16 ULPs, and a
worm, if open, has a head inside the system and a gap of at most its limit, which is below M. Positions and potentials are
checked in the worm's gap too, where they are stale but consistent. Throws an `ErrorException` naming the first violation. Intended for tests and debugging.
"""
function check_invariants(s::System)
    all(x -> -s.L / 2 <= x < s.L / 2, s.r) || error("a bead lies outside the box [-L/2, L/2)")
    check_state(s.state)
    0 <= nparticles(s) <= capacity(s) || error("the particle number $(nparticles(s)) is not in 0:capacity")
    fixed_particle_number(s) && nparticles(s) != capacity(s) && error("a canonical system has lost or gained a particle")
    sort(view(s.next, 1:nparticles(s))) == 1:nparticles(s) || error("the permutation `next` is not a bijection")
    for p in 1:nparticles(s)
        s.prev[s.next[p]] == p || error("inverse permutation `prev` is inconsistent at particle $p")
    end
    (; head, slice, gap, limit) = worm_state(s)
    0 <= gap <= limit < s.M || error("the worm gap $gap is not in 0:limit with limit $limit below M")
    if gap == 0
        head == slice == limit == 0 || error("a closed configuration records a worm head")
    else
        1 <= head <= nparticles(s) && 1 <= slice <= s.M || error("the worm head lies outside the system")
    end
    largest = maximum(v -> isfinite(v) ? abs(v) : 0.0, view(s.pot, :, 1:nparticles(s)); init = 0.0)
    for p in 1:nparticles(s), j in 1:s.M
        cache_matches(s.pot[j, p], bead_potential(s, view(s.r, :, j, p), j), POTENTIAL_CACHE_RTOL * largest) ||
            error("cached potential of bead $j of particle $p is stale")
    end
    if coupled_forces(s)
        c = s.force_cache
        any(c.proposed) && error("a force proposal was left staged")
        for j in 1:s.M
            for p in (nparticles(s) + 1):capacity(s), d in 1:s.dim
                c.forces[d, j, p] === 0.0 || error("cached force of the unused particle slot $p on slice $j is not zero")
            end
            c.stale[j] && continue
            load_slice!(s, j)
            total = trial_force_sum(s)
            tolerance = FORCE_CACHE_RTOL * force_term_scale(s)
            abs(c.sums[j] - total) <= 2 * sqrt(nparticles(s) * max(total, c.sums[j])) * tolerance ||
                error("cached force sum of slice $j is stale")
            for p in 1:nparticles(s), d in 1:s.dim
                abs(c.forces[d, j, p] - (s.work.present[p] ? s.work.forces[d, p] : 0.0)) <= tolerance ||
                    error("cached force on bead $j of particle $p is stale")
            end
        end
    end
    if pair_cached(s)
        for j in 1:s.M, p in 1:(nparticles(s) - 1), q in (p + 1):nparticles(s)
            expected = link_present(s, p, j) && link_present(s, q, j) ? link_action(s, p, q, j) : 0.0
            (s.pairs[q, p, j] === s.pairs[p, q, j] && cache_matches(s.pairs[q, p, j], expected)) ||
                error("cached pair action of particles $p and $q on slice $j is stale")
        end
    end
    if pruned(s)
        for p in 1:nparticles(s)
            cache_matches(s.radius[p], worldline_bound(s, p)) || error("worldline bound of particle $p is stale")
        end
        if cells_active(s)
            check_cells_invariants(s)
        end
    end
    return true
end
