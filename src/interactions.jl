"""
    AbstractInteraction

Pair interaction entering the pair-product action. A subtype is one of two kinds.

A specification holds the physical parameters of an interaction independently of the time
step and implements only [`prepare_interaction`](@ref PathIntegralMonteCarlo.prepare_interaction), which
returns the prepared interaction for a system's dimension, τ and λ (such as
[`ContactInteraction`](@ref), [`InverseSquareInteraction`](@ref) and
[`PairPotentialInteraction`](@ref)). Every other method below is read on the prepared value
only, so a specification takes their defaults.

A prepared interaction is the one a [`System`](@ref) stores and evaluates; an interaction
that needs no preparation is its own prepared form. For two particles whose relative link
goes from `r` on slice j to `r′` on slice j+1 ([`link_geometry`](@ref PathIntegralMonteCarlo.link_geometry)),
it implements

- `pair_action(U, rr, rr′, dd, τ, λ) -> Float64`: ln[ρ(r, r′; τ)/ρ₀(r, r′; τ)], the logarithm
  of the relative pair propagator over its free counterpart, with `rr = |r|²`, `rr′ = |r′|²`
  and `dd = |r - r′|²`; `-Inf` where the propagator vanishes, which it does somewhere only
  if it vanishes on the link that rests at contact, `rr = rr′ = dd = 0` (a hard core
  contains contact);
- `pair_action_derivative(U, rr, rr′, dd, τ, λ) -> Float64`: its derivative with respect to τ,
  used by the thermodynamic [`ThermodynamicEnergy`](@ref) estimator;
- optionally `interaction_range(U) -> Float64`: a separation R such that the pair action and
  its derivative are exactly zero whenever |r| > R or |r′| > R, unless the action is `-Inf`
  at the other end (default `Inf`). A finite range lets the
  moves skip particle pairs whose worldlines are provably farther apart;
- optionally `has_bead_terms(U) = true` together with `bead_term(U, rr)`,
  `bead_pair_action(U, g, g′, τ)` and `bead_pair_action_derivative(U, g, g′, τ)` when the link
  action separates into one term per bead, as the primitive approximation does: the moves then
  evaluate the term of each bead pair once for the two links that share it;
- optionally `pair_virial(U, rr)` for a primitive pair potential, or `pair_action_virial(U,
  rr, rr′, dd, τ, λ)` together with `has_pair_action_virial(U) = true` for an exact pair
  propagator. Either enables [`VirialEnergy`](@ref) when `has_virial(U) = true`;
- optionally `is_exact_propagator(U) = true` when `pair_action` is that of the exact
  two-body propagator over one time step, which [`link_geometry`](@ref PathIntegralMonteCarlo.link_geometry)
  reads as one path of the relative coordinate, or `pair_gradient(U, rr)` together with
  `has_gradient(U) = true` for a pair potential in the primitive approximation; either
  enables the [`TakahashiImada`](@ref) action;
- optionally `pair_hessian(U, rr)` together with `has_hessian(U) = true`, for a pair potential
  with `pair_gradient`, which enables [`VirialEnergy`](@ref) under the
  [`TakahashiImada`](@ref) action;
- optionally `prepare_interaction(U, dim, τ, λ)`, which validates `U` for a system and
  returns `U` itself (the default); a prepared interaction tied to one time step (such as a
  tabulated propagator) throws here when the system's τ or λ differ from its own.

The interface takes squared lengths, so isotropic interactions are dimension-generic and
evaluation never allocates.
"""
abstract type AbstractInteraction end

"""
    pair_action(U::AbstractInteraction, rr, rr′, dd, τ, λ) -> Float64

ln[ρ(r, r′; τ)/ρ₀(r, r′; τ)] for one pair link with |r|² = `rr`, |r′|² = `rr′` and
|r - r′|² = `dd`. Required for every prepared [`AbstractInteraction`](@ref), the value
[`prepare_interaction`](@ref PathIntegralMonteCarlo.prepare_interaction) returns.
"""
function pair_action end

"""
    pair_action_derivative(U::AbstractInteraction, rr, rr′, dd, τ, λ) -> Float64

∂τ of [`pair_action`](@ref), used by the thermodynamic [`ThermodynamicEnergy`](@ref) estimator.
Required for every prepared [`AbstractInteraction`](@ref), the value
[`prepare_interaction`](@ref PathIntegralMonteCarlo.prepare_interaction) returns.
"""
function pair_action_derivative end

"""
    has_bead_terms(U::AbstractInteraction) -> Bool

Whether the link action of `U` separates into one term per bead, so that the moves evaluate
the term of a bead pair once for the two links of the pair that share it. Declare it for a
primitive pair potential, whose link action -τ/2 (V(r) + V(r′)) is a function of the terms
V(r) and V(r′) of the two ends, as [`PrimitivePairInteraction`](@ref) does. The contract for `has_bead_terms(U) = true`:

- [`bead_term`](@ref PathIntegralMonteCarlo.bead_term)`(U, rr)` is the term of one bead pair at squared
  separation `rr`, and
  [`bead_pair_action`](@ref PathIntegralMonteCarlo.bead_pair_action)`(U, g, g′, τ)` and
  [`bead_pair_action_derivative`](@ref PathIntegralMonteCarlo.bead_pair_action_derivative)`(U, g, g′, τ)`
  combine the terms of the two ends into [`pair_action`](@ref PathIntegralMonteCarlo.pair_action) and its
  derivative: `pair_action(U, rr, rr′, dd, τ, λ)` equals `bead_pair_action(U, bead_term(U,
  rr), bead_term(U, rr′), τ)` for every argument, bit for bit if the chain is to stay
  reproducible, and likewise the derivative. Define `pair_action` through them to keep one
  definition;
- the interaction is not an exact propagator ([`is_exact_propagator`](@ref
  PathIntegralMonteCarlo.is_exact_propagator)) and has the default infinite
  [`interaction_range`](@ref PathIntegralMonteCarlo.interaction_range), so that the pair separation is the
  minimum image of the two beads and no particle is pruned; [`System`](@ref) throws an
  `ArgumentError` otherwise.
"""
has_bead_terms(::AbstractInteraction) = false

"""
    is_anisotropic(U::AbstractInteraction) -> Bool

Whether `U` depends on the 3D minimum-image displacement vector `(dx, dy, dz)` rather than
the squared distance `rr` alone (such as periodic Ewald interactions [`EwaldCoulomb`](@ref
PathIntegralMonteCarlo.EwaldCoulomb) and [`EwaldDipolar`](@ref PathIntegralMonteCarlo.EwaldDipolar)). An interaction declaring
`is_anisotropic(U) = true` also declares `has_bead_terms(U) = true` and implements
[`bead_term_vec`](@ref PathIntegralMonteCarlo.bead_term_vec)`(U, dx, dy, dz)`. Default `false`.
"""
is_anisotropic(::AbstractInteraction) = false

"""
    bead_term_vec(U::AbstractInteraction, dx::Float64, dy::Float64, dz::Float64) -> Float64

The bead-pair potential at 3D minimum-image separation `(dx, dy, dz)` for an anisotropic
interaction (`is_anisotropic(U) = true`).
"""
function bead_term_vec end

"""
    has_vector_gradient(U::AbstractInteraction) -> Bool

Whether an anisotropic interaction implements
[`pair_value_and_gradient_vec`](@ref PathIntegralMonteCarlo.pair_value_and_gradient_vec)`(U, dx, dy, dz)`,
enabling [`CentroidVirialEnergy`](@ref). Default `false`.
"""
has_vector_gradient(::AbstractInteraction) = false

"""
    pair_value_and_gradient_vec(U::AbstractInteraction, dx::Float64, dy::Float64, dz::Float64) -> NTuple{4, Float64}

Fused pair potential and 3D spatial gradient `(V, ∂V/∂x, ∂V/∂y, ∂V/∂z)` at minimum-image
separation `(dx, dy, dz)` for an anisotropic interaction with `has_vector_gradient(U) = true`.
"""
function pair_value_and_gradient end

function pair_value_and_gradient_vec end

"""
    interaction_self_energy(U::AbstractInteraction) -> Float64

Constant per-particle self-energy of `U` (such as the periodic-image Madelung self-energy
`(g/2) ξ_SC / L` of [`EwaldCoulomb`](@ref PathIntegralMonteCarlo.EwaldCoulomb)). Enters every bead potential so
that total energy and grand-canonical insertion/removal weights include `N * interaction_self_energy(U)`.
Default `0.0`.
"""
interaction_self_energy(::AbstractInteraction) = 0.0

has_parameter_derivative(::AbstractInteraction) = false

"""
    pair_action_parameter_derivative(U::AbstractInteraction, rr, rr′, dd, τ, λ) -> Float64

Derivative ∂_θ ln[ρ(r, r′; τ)/ρ₀(r, r′; τ)] of [`pair_action`](@ref PathIntegralMonteCarlo.pair_action) with
respect to the primary coupling parameter θ of `U` (e.g. `κ` for [`HarmonicInteraction`](@ref),
`g` for [`LiebLinigerInteraction`](@ref), `ln a = -2π/g0` for [`ContactPropagator`](@ref
PathIntegralMonteCarlo.ContactPropagator), `scale` for [`ScaledInteraction`](@ref)). Implemented together with
`has_parameter_derivative(U) = true`.
"""
pair_action_parameter_derivative(::AbstractInteraction, rr, rr′, dd, τ, λ) = 0.0

"""
    has_pair_action_mixed_derivative(U::AbstractInteraction) -> Bool

Whether `U` implements [`pair_action_mixed_derivative`](@ref PathIntegralMonteCarlo.pair_action_mixed_derivative),
enabling [`ParameterDerivative`](@ref) of [`ThermodynamicEnergy`](@ref). Default `false`.
"""
has_pair_action_mixed_derivative(::AbstractInteraction) = false

"""
    pair_action_mixed_derivative(U::AbstractInteraction, rr, rr′, dd, τ, λ) -> Float64

Mixed derivative ∂_τ ∂_θ [`pair_action`](@ref PathIntegralMonteCarlo.pair_action) of the pair action with
respect to time step τ and coupling parameter θ, used by [`ParameterDerivative`](@ref) of
[`ThermodynamicEnergy`](@ref). Implemented together with
`has_pair_action_mixed_derivative(U) = true`.
"""
pair_action_mixed_derivative(::AbstractInteraction, rr, rr′, dd, τ, λ) = 0.0

"""
    pair_gradient_parameter_derivative(U::AbstractInteraction, rr) -> Float64

Derivative ∂_θ of [`pair_gradient`](@ref PathIntegralMonteCarlo.pair_gradient)`(U, rr)` for a primitive pair
potential under [`TakahashiImada`](@ref) or [`Chin`](@ref). Default `0.0`.
"""
pair_gradient_parameter_derivative(::AbstractInteraction, rr) = 0.0

"""
    interaction_self_energy_parameter_derivative(U::AbstractInteraction) -> Float64

Derivative ∂_θ of [`interaction_self_energy`](@ref PathIntegralMonteCarlo.interaction_self_energy)`(U)`.
Default `0.0`.
"""
interaction_self_energy_parameter_derivative(::AbstractInteraction) = 0.0

pair_hessian_parameter_derivative(::AbstractInteraction, rr) = 0.0
has_pair_virial_parameter_derivative(::AbstractInteraction) = false
pair_virial_parameter_derivative(::AbstractInteraction, rr) = 0.0
pair_action_virial_parameter_derivative(::AbstractInteraction, rr, rr′, dd, τ, λ) = 0.0
has_centroid_virial_parameter_derivative(::AbstractInteraction) = false
pair_value_and_gradient_parameter_derivative(::AbstractInteraction, rr, τ, λ) = (0.0, 0.0)
pair_value_and_gradient_vec_parameter_derivative(::AbstractInteraction, dx::Float64, dy::Float64, dz::Float64) = (0.0, 0.0, 0.0, 0.0)
pair_action_derivative_and_gradients_parameter_derivative(::AbstractInteraction, rr, rr′, dd, τ, λ) = (0.0, 0.0, 0.0, 0.0)

"""
    bead_term(U::AbstractInteraction, rr) -> Float64

The term of one bead pair at squared minimum-image separation `rr`, for an interaction with
`has_bead_terms(U) = true`, such as V(r) of a primitive pair potential. See
[`has_bead_terms`](@ref PathIntegralMonteCarlo.has_bead_terms).
"""
function bead_term end

"""
    bead_pair_action(U::AbstractInteraction, g, g′, τ) -> Float64

[`pair_action`](@ref PathIntegralMonteCarlo.pair_action) of a link from the [`bead_term`](@ref PathIntegralMonteCarlo.bead_term)s
`g` and `g′` of its two ends, for an interaction with `has_bead_terms(U) = true`.
"""
function bead_pair_action end

"""
    bead_pair_action_derivative(U::AbstractInteraction, g, g′, τ) -> Float64

[`pair_action_derivative`](@ref PathIntegralMonteCarlo.pair_action_derivative) of a link from the
[`bead_term`](@ref PathIntegralMonteCarlo.bead_term)s `g` and `g′` of its two ends, for an interaction with
`has_bead_terms(U) = true`.
"""
function bead_pair_action_derivative end

"""
    pair_virial(U::AbstractInteraction, rr) -> Float64

U(r) + r·∇U(r)/2 at |r|² = `rr` for a pair potential U. Implemented together with
`has_virial(U) = true`.
"""
function pair_virial end

"""
    pair_action_virial(U::AbstractInteraction, rr, rr′, dd, τ, λ) -> Float64

The pair-link contribution to [`VirialEnergy`](@ref), for a link of the relative coordinate
with squared lengths `rr`, `rr′` and `dd`. Implement this for an exact pair propagator when
its virial contribution depends on the whole link rather than a single-slice pair separation.
Declare `has_pair_action_virial(U) = true` and `has_virial(U) = true`.
"""
function pair_action_virial end

"""
    pair_action_gradients(U::AbstractInteraction, rr, rr′, dd, τ, λ) -> NTuple{3, Float64}

Spatial gradient coefficients `(A, B, C)` of `u = pair_action(U, rr, rr′, dd, τ, λ)` for a
rotation-invariant exact pair propagator on a relative link from `r` to `r′` with
`|r|² = rr`, `|r′|² = rr′` and `|r - r′|² = dd`, such that

    ∇ᵣ u = A r + C r′,    ∇ᵣ′ u = B r′ + C r.

Used by [`CentroidVirialEnergy`](@ref) (and [`VirialEnergy`](@ref) via
`r·∇ᵣ u + r′·∇ᵣ′ u = A rr + B rr′ + C (rr + rr′ - dd)`). Implement together with
`has_pair_action_gradients(U) = true`.
"""
function pair_action_gradients end

"""
    pair_gradient(U::AbstractInteraction, rr) -> Float64

U′(r)/r at |r|² = `rr` for a pair potential U, so that its gradient is
∇U(r) = `pair_gradient(U, rr)`·r. The [`TakahashiImada`](@ref) action builds the total
force on every particle from it. Implemented together with `has_gradient(U) = true` by an
interaction whose `pair_action` is the primitive approximation -τ/2 (U(r) + U(r′)).
"""
function pair_gradient end

"""
    pair_hessian(U::AbstractInteraction, rr) -> Float64

U″(r) at |r|² = `rr` for a pair potential U: the Hessian of U(r) acts on the separation as
∇∇U(r)·r = `pair_hessian(U, rr)`·r, so that r·∇∇U(r)·w = `pair_hessian(U, rr)` (r·w) for any
vector w. [`VirialEnergy`](@ref) under the [`TakahashiImada`](@ref) action with a pair
potential builds from it the derivative of the squared total force along the scaling of the
coordinates. Implemented together with `has_hessian(U) = true` by an interaction that
implements [`pair_gradient`](@ref PathIntegralMonteCarlo.pair_gradient).
"""
function pair_hessian end

"""Whether particles interact at all; only [`NoInteraction`](@ref) returns `false`."""
interacting(::AbstractInteraction) = true

"""
    interaction_range(U::AbstractInteraction) -> Float64

A separation R such that the pair action and its derivative are exactly zero for a link
with |r| > R or |r′| > R, so the moves may skip particle pairs whose worldlines are farther
apart. Either end suffices because the bounds cover the beads of a worldline but not the bead
its last link reaches on the next particle of the permutation. The one exception is a link
whose other end lies at a separation s ≤ R at which every link starting there has action
`-Inf` (a hard core): such a link may stay `-Inf`. A move must see every such overlap, and
the link that starts at the overlapping pair of beads is within range, so pruning does not
skip it.
A primitive pair potential of finite range does not satisfy the contract (its link action
is nonzero while one end is in range) and keeps the default `Inf`, which disables pruning.
A finite range must lie below L/2, so that the minimum image of a pair inside the range is
unique; [`System`](@ref) throws an `ArgumentError` otherwise.
"""
interaction_range(::AbstractInteraction) = Inf

# The separation beyond which the pair potential vanishes, which `System` requires below L/2
# so that the minimum image of a pair inside it is unique. It is the interaction range,
# unless that range is infinite only because a one-dimensional core forbids crossing at any
# separation.
potential_range(U::AbstractInteraction) = interaction_range(U)

# Finite interaction cutoff on a single time slice: exact zero beyond this distance. Differs
# from `interaction_range` for finite-range primitive pair potentials (`U.rmax`), whose link
# action stays nonzero when only one end is within `rmax`.
pair_cutoff(U::AbstractInteraction) = interaction_range(U)

"""
    has_pair_action_virial(U::AbstractInteraction) -> Bool

Whether `U` implements [`pair_action_virial`](@ref), the link contribution used by
[`VirialEnergy`](@ref) for an exact pair propagator. Default `false`.
"""
has_pair_action_virial(::AbstractInteraction) = false

"""
    has_pair_action_gradients(U::AbstractInteraction) -> Bool

Whether `U` implements [`pair_action_gradients`](@ref PathIntegralMonteCarlo.pair_action_gradients), the
spatial gradient coefficients of the link action used by [`CentroidVirialEnergy`](@ref) for
an exact pair propagator. Default `false`.
"""
has_pair_action_gradients(::AbstractInteraction) = false

@inline function pair_action_derivative_and_gradients(U::AbstractInteraction, rr, rr′, dd, τ, λ)
    du = pair_action_derivative(U, rr, rr′, dd, τ, λ)
    A, B, C = pair_action_gradients(U, rr, rr′, dd, τ, λ)
    return du, A, B, C
end

# Maximum allowed weighted discontinuity of a tabulated pair action at its outer cutoff rmax
# for virial estimators (which integrate by parts and would otherwise omit a boundary delta).
const VIRIAL_BOUNDARY_TOL = 1.0e-3

# API-boundary check called by VirialEnergy and CentroidVirialEnergy to ensure a tabulated
# pair propagator vanishes continuously at its outer cutoff rmax.
check_virial_boundary(::AbstractInteraction) = nothing

"""
    has_virial(U::AbstractInteraction) -> Bool

Whether `U` implements either [`pair_virial`](@ref) for a primitive pair potential or
[`pair_action_virial`](@ref) for an exact pair propagator, as required by
[`VirialEnergy`](@ref).
Default `false`.
"""
has_virial(::AbstractInteraction) = false

"""
    is_exact_propagator(U::AbstractInteraction) -> Bool

Whether [`pair_action`](@ref PathIntegralMonteCarlo.pair_action) of `U` is the logarithm of the exact relative
propagator of two particles over one time step, so that the pair-product weight is exact for
the kinetic and the pair term of two particles. Such a pair action is a function of one path
of the relative coordinate from r on slice j to r′ on slice j+1, which
[`link_geometry`](@ref PathIntegralMonteCarlo.link_geometry) then reads from the links of the two particles,
and it is symmetric under exchanging `rr` and `rr′` (a propagator is symmetric under
reversing its path). A [`System`](@ref) with an exact propagator needs a box of side
L ≥ 8√σ, σ = 2λτ, where the images that reading leaves out weigh below e⁻⁸ per link, and the
pair term needs no correction under the [`TakahashiImada`](@ref) action. A pair potential in
the primitive approximation, with the link action -τ/2 (U(r) + U(r′)), is not one: it is a
function of the separations on each slice, and its correction is the squared total force on
every particle, which the action forms from [`pair_gradient`](@ref PathIntegralMonteCarlo.pair_gradient). Read on the
prepared interaction ([`prepare_interaction`](@ref PathIntegralMonteCarlo.prepare_interaction)) only, so a
specification that prepares into an exact propagator does not declare it. Default `false`.
"""
is_exact_propagator(::AbstractInteraction) = false

"""
    has_gradient(U::AbstractInteraction) -> Bool

Whether `U` is a pair potential that implements [`pair_gradient`](@ref PathIntegralMonteCarlo.pair_gradient),
as the [`TakahashiImada`](@ref) action requires of an interaction that is not an
[`is_exact_propagator`](@ref PathIntegralMonteCarlo.is_exact_propagator). Default `false`.
"""
has_gradient(::AbstractInteraction) = false

"""
    has_hessian(U::AbstractInteraction) -> Bool

Whether `U` is a pair potential that implements [`pair_hessian`](@ref PathIntegralMonteCarlo.pair_hessian), as
[`VirialEnergy`](@ref) requires of an interaction that is not an
[`is_exact_propagator`](@ref PathIntegralMonteCarlo.is_exact_propagator) under the [`TakahashiImada`](@ref)
action. Default `false`.
"""
has_hessian(::AbstractInteraction) = false

"""
    prepare_interaction(U::AbstractInteraction, dim, τ, λ) -> AbstractInteraction
    prepare_interaction(U::AbstractInteraction, dim, τ, λ, L) -> AbstractInteraction

The prepared interaction a [`System`](@ref) of dimension `dim`, time step `τ`, kinetic scale
`λ` and box side `L` evaluates for `U`, or an `ArgumentError` if `U` cannot describe that
system. Called once by the `System` constructor, which stores the result and reads every
other method of the interaction interface on it. The default returns `U`, and the five-argument
form falls back to the four-argument one for box-independent interactions. A specification
returns a value of another type, which implements the interface; a prepared value returns
itself for the system it was prepared for, so preparing is idempotent. Preparing once and
passing the result to several systems shares one immutable setup product between chains.
"""
prepare_interaction(U::AbstractInteraction, ::Int, ::Float64, ::Float64) = U
prepare_interaction(U::AbstractInteraction, dim::Int, τ::Float64, λ::Float64, ::Float64) =
    prepare_interaction(U, dim, τ, λ)

# The closest approach of the relative coordinate of a pair, inside which every link has zero
# weight: the radius of a hard core, as for a pair potential (`core_radius`), and 0 for point
# particles.
core_radius(::AbstractInteraction) = 0.0

"""
    link_geometry(U::AbstractInteraction, a, a′, b, b′, δ, L) -> (rr, rr′, dd)

The arguments of [`pair_action`](@ref PathIntegralMonteCarlo.pair_action) for one pair link in the periodic box
of side `L`: particle A goes a → a′ and particle B goes b → b′ over one time step, with A
displaced by `δ` (a vector, or zeros). Let r and r′ be the minimum images of a + δ - b and
a′ + δ - b′.

For an exact propagator ([`is_exact_propagator`](@ref PathIntegralMonteCarlo.is_exact_propagator)) the three numbers
describe one relative link, the dominant term of the two-particle weight: its displacement
is D = Δa - Δb, with Δa and Δb the minimum-image links of the two particles, which the free
weights of the links select. The end nearer to contact keeps its minimum image and the other
end is reached from it by D, so the link is read against the contact image nearest to it.
It returns those squared ends and dd = |D|². Where D equals r′ - r, the common case, these
are |r|², |r′|² and |r′ - r|² with no rounding beyond the minimum images; for a propagator of
finite range they are also returned for a link with an end beyond the range, whose action is
zero (or `-Inf` from a core at the other end) in either reading. Where they differ by
a box length the relative coordinate passes the antipode in a way the per-slice images do
not show: two particles that move apart past the antipode are read on one side of contact,
not through it. The reading is unchanged by exchanging the particles and, for a pair action
symmetric in `rr` and `rr′`, by reversing the link. In one dimension it is continuous; in
d ≥ 2 it jumps where |r| = |r′| and D differs from r′ - r, by at most the weight of the
contact image left out, and not at all for a propagator of range below L/2.

The terms the reading leaves out, the other images of the two links and of contact, carry a
weight below exp(-L²/(8σ)) per link, with σ = 2λτ, relative to the free weight of a link of
zero length (`docs/derivations.md` §1): below e⁻⁸ = 3.4·10⁻⁴ for L ≥ 8√σ, which
[`System`](@ref) requires of an exact propagator, and below 2·10⁻⁸ for L ≥ 12√σ.

For a primitive pair potential r and r′ are the minimum images, the separations at which the
periodic potential is evaluated, and dd = |Δ|² with Δ the minimum image of r′ - r.
"""
@inline function link_geometry(
        U::AbstractInteraction, a::AbstractVector{Float64}, a′::AbstractVector{Float64},
        b::AbstractVector{Float64}, b′::AbstractVector{Float64}, δ, L::Float64,
    )
    path = is_exact_propagator(U)
    rr, rr′, dd = 0.0, 0.0, 0.0
    δ isa NoShift || checkbounds(δ, eachindex(a))
    # bounds: eachindex checks that the four points share their axes, and δ covers them
    @inbounds for d in eachindex(a, a′, b, b′)
        r = min_image(a[d] + δ[d] - b[d], L)
        r′ = min_image(a′[d] + δ[d] - b′[d], L)
        Δ = r′ - r
        # |r|, |r′| ≤ L/2, so |Δ| ≤ L and one box length brings it back within L/2
        !path && abs(Δ) > L / 2 && (Δ -= copysign(L, Δ))
        rr += r^2
        rr′ += r′^2
        dd += Δ^2
    end
    path || return rr, rr′, dd
    # With an end beyond a finite range R the action is zero, or -Inf from a core at the other
    # end, in this reading and in the joint one alike: the joint reading keeps the nearer end
    # and moves the other only farther.
    R = interaction_range(U)
    (rr > R^2 || rr′ > R^2) && return rr, rr′, dd
    return joint_link(a, a′, b, b′, δ, L, R, rr, rr′, dd)
end

# Link geometry for link j (1 ≤ j < M) of two worldlines whose per-slice minimum-image
# separations `(sx, sy, sz)` and squared norms `rr_buf` were computed by
# `worldline_separations!`. Matches `link_geometry` bit for bit.
Base.@propagate_inbounds @inline function worldline_link_geometry(
        U::AbstractInteraction, sx::AbstractVector{Float64}, sy::AbstractVector{Float64}, sz::AbstractVector{Float64},
        rr_buf::AbstractVector{Float64}, a::AbstractArray{Float64, 3}, ca::Int, b::AbstractArray{Float64, 3}, cb::Int,
        j::Int, L::Float64, ::Val{D},
    ) where {D}
    path = is_exact_propagator(U)
    j′ = j + 1
    rr = rr_buf[j]
    rr′ = rr_buf[j′]
    if path
        R = interaction_range(U)
        # Beyond a finite range, pair_action and pair_action_derivative depend only on rr and rr′
        # (core check + beyond_table -> 0.0), so dd is unused and joint_link is skipped.
        (rr > R^2 || rr′ > R^2) && return rr, rr′, 0.0
    end
    if D == 3
        Δx = sx[j′] - sx[j]
        Δy = sy[j′] - sy[j]
        Δz = sz[j′] - sz[j]
        if !path
            halfL = L / 2
            abs(Δx) > halfL && (Δx -= copysign(L, Δx))
            abs(Δy) > halfL && (Δy -= copysign(L, Δy))
            abs(Δz) > halfL && (Δz -= copysign(L, Δz))
        end
        dd = (Δx * Δx + Δy * Δy) + Δz * Δz
    elseif D == 2
        Δx = sx[j′] - sx[j]
        Δy = sy[j′] - sy[j]
        if !path
            halfL = L / 2
            abs(Δx) > halfL && (Δx -= copysign(L, Δx))
            abs(Δy) > halfL && (Δy -= copysign(L, Δy))
        end
        dd = Δx * Δx + Δy * Δy
    else
        Δx = sx[j′] - sx[j]
        if !path
            halfL = L / 2
            abs(Δx) > halfL && (Δx -= copysign(L, Δx))
        end
        dd = Δx * Δx
    end
    path || return rr, rr′, dd
    return joint_link(
        view(a, :, j, ca), view(a, :, j′, ca),
        view(b, :, j, cb), view(b, :, j′, cb),
        NoShift(), L, interaction_range(U), rr, rr′, dd,
    )
end

# The relative link of displacement D = Δa - Δb, from the end nearer to contact at its
# minimum image, given the reading (rr, rr′, dd) from the minimum images r, r′ of the
# separation on the two slices, which it is wherever D = r′ - r. Inlined, so that the views
# of the caller are not passed through a call.
@inline function joint_link(a, a′, b, b′, δ, L::Float64, R::Float64, rr::Float64, rr′::Float64, dd::Float64)
    δ isa NoShift || checkbounds(δ, eachindex(a))
    # D differs from r′ - r by L, so |D| ≥ L - |r′ - r| ≥ L - 2R along that axis within the
    # range, and |D| is at most the sum of the two displacements: below, D = r′ - r.
    if isfinite(R)
        possible = false
        # bounds: eachindex checks that the four points share their axes
        @inbounds for d in eachindex(a, a′, b, b′)
            possible |= abs(a′[d] - a[d]) + abs(b′[d] - b[d]) >= L - 2R
        end
        possible || return rr, rr′, dd
    end
    # |r|² + |r + D|², |r′ - D|² + |r′|² and |D|²: the joint reading from either end
    far′, far, DD = 0.0, 0.0, 0.0
    joint = false
    # bounds: eachindex checks that the four points share their axes, and δ covers them
    @inbounds for d in eachindex(a, a′, b, b′)
        r = min_image(a[d] + δ[d] - b[d], L)
        r′ = min_image(a′[d] + δ[d] - b′[d], L)
        D = relative_displacement(a′[d] - a[d], b′[d] - b[d], L)
        # D ≡ r′ - r modulo L, so they are equal or a box length apart
        joint |= abs(D - (r′ - r)) > L / 2
        far′ += (r + D)^2
        far += (r′ - D)^2
        DD += D^2
    end
    joint || return rr, rr′, dd
    return rr <= rr′ ? (rr, far′, DD) : (far, rr′, DD)
end

# D = Δa - Δb along one axis for the displacements Δa and Δb of the two particles, taken at
# their minimum images. A displacement beyond L/2 is rare, so only it is rounded.
@inline function relative_displacement(Δa::Float64, Δb::Float64, L::Float64)
    abs(Δa) > L / 2 && (Δa = min_image(Δa, L))
    abs(Δb) > L / 2 && (Δb = min_image(Δb, L))
    return Δa - Δb
end

"""Non-interacting particles."""
struct NoInteraction <: AbstractInteraction end

interacting(::NoInteraction) = false
pair_cutoff(::NoInteraction) = 0.0
pair_action(::NoInteraction, rr, rr′, dd, τ, λ) = 0.0
pair_action_derivative(::NoInteraction, rr, rr′, dd, τ, λ) = 0.0
has_virial(::NoInteraction) = true
is_exact_propagator(::NoInteraction) = true
pair_virial(::NoInteraction, rr) = 0.0

"""
    HarmonicInteraction(κ)

Pair potential U(r) = κ r²/2 in the primitive approximation, -τ/2 (U(r) + U(r′)) per link.
The action is Gaussian, so the trapped two-body problem has exact finite-M results.
"""
struct HarmonicInteraction <: AbstractInteraction
    κ::Float64
    HarmonicInteraction(κ::Real) = isfinite(κ) ? new(Float64(κ)) : throw(ArgumentError("κ must be finite"))
end

pair_action(U::HarmonicInteraction, rr, rr′, dd, τ, λ) = -τ / 2 * (U.κ / 2) * (rr + rr′)
pair_action_derivative(U::HarmonicInteraction, rr, rr′, dd, τ, λ) = -(U.κ / 2) * (rr + rr′) / 2
has_virial(::HarmonicInteraction) = true
has_gradient(::HarmonicInteraction) = true
pair_gradient(U::HarmonicInteraction, rr) = U.κ
has_hessian(::HarmonicInteraction) = true
pair_hessian(U::HarmonicInteraction, rr) = U.κ
pair_virial(U::HarmonicInteraction, rr) = U.κ * rr   # κr²/2 + r·(κr)/2
has_parameter_derivative(::HarmonicInteraction) = true
has_pair_action_mixed_derivative(::HarmonicInteraction) = true
has_pair_virial_parameter_derivative(::HarmonicInteraction) = true
has_centroid_virial_parameter_derivative(::HarmonicInteraction) = true
pair_action_parameter_derivative(::HarmonicInteraction, rr, rr′, dd, τ, λ) = -τ / 4 * (rr + rr′)
pair_action_mixed_derivative(::HarmonicInteraction, rr, rr′, dd, τ, λ) = -(rr + rr′) / 4
pair_gradient_parameter_derivative(::HarmonicInteraction, rr) = 1.0
pair_hessian_parameter_derivative(::HarmonicInteraction, rr) = 1.0
pair_virial_parameter_derivative(::HarmonicInteraction, rr) = rr
pair_value_and_gradient_parameter_derivative(::HarmonicInteraction, rr, τ, λ) = (0.5 * rr, 1.0)

"""
    ContactInteraction(g0; rmax, ngrid = 200, rtol = 1e-8)

Two-dimensional s-wave contact interaction with dimensionless coupling `g0` and scattering
length a = exp(-2π/g0), in the pair-product approximation (arXiv:2406.03959, Sec. 5.1.2,
after Gautier et al.). A [`System`](@ref) tabulates its pair propagator for its own time step
and kinetic scale ([`ContactPropagator`](@ref PathIntegralMonteCarlo.ContactPropagator)). With σ = 2λτ and
the scattering correction T(r, r′; σ), the table holds R = T/ρ₀ at the longest relative link
the two radii allow, |r - r′| = r + r′, and ∂R/∂σ, on an `ngrid × ngrid` grid over
[a, rmax], interpolated bilinearly. A link of any length then has
T/ρ₀ = R exp(-((r + r′)² - |r - r′|²)/(4σ)), never larger in magnitude than R, so a stretched
link does not amplify the error of the table. Beyond `rmax` the pair propagator is taken to be
free, and below `a` it vanishes (hard core); `rtol` is the relative tolerance of the
quadrature. Grid pairs with (r + r′)² > 2σ ln(10⁴/rtol), where the quadrature cannot resolve
T against ρ₀, are taken to be free. The error this and the quadrature introduce in the pair
propagator is of order √(10⁻⁴ rtol) times the peak 1/(4πσ) of the free one, for a link of any
length (`docs/derivations.md`, §10).

The correction integrates over scattering states only, so the deep two-body bound state is
excluded (the upper branch). Its validity range, measured against the exact trapped pair at
σ = 0.05 with ℓ = √2 the relative oscillator length:

- a/ℓ ≤ 0.03 (g0 ≤ 2): the exact two-body energy and exchange are reproduced;
- a/ℓ = 0.15 (g0 = 4): exchange is overestimated;
- a/ℓ = 0.32 (g0 = 8): the exact Tr(P e^{-βH}) of the upper branch is negative, so no
  path-integral weight can represent it;
- the thesis runs at g0 = 20 (a ≈ 0.73) lie outside zero-range validity.

The upper-branch propagator ρ₀ + T is negative for links that pass close to the hard core,
and the sampler gives those links zero weight. That leaves a bias: the sampled distribution
is not the upper-branch one, only close to it. `prepare_interaction` throws an
`ArgumentError` when the dropped weight κ exceeds 5 % of the scattering correction. κ is
computed on a radial grid of its own in units of √σ, so it depends on a/√σ alone, not on
`rmax` or `ngrid`, and it grows as τ shrinks: 0.003 at a/√σ = 0.19 (g0 = 2, σ = 0.05), 0.05
at a/√σ = 0.37, 0.30 at a/√σ = 0.93 (g0 = 4, σ = 0.05). κ is a heuristic, not a bound on
the bias. Against the exact trapped pair at σ = 0.05 the two lowest s-wave levels are off by
+0.05 % at g0 = 2 and by -0.2 % at a/√σ = 0.36 (κ = 0.047), but at that limit the pair
propagator near contact is off by a factor of order one: observables of the pair at
separations below √σ are not reliable near the limit.

The table interpolates bilinearly, and its first cell, from a to a + Δr, holds the
logarithmic variation of T near the core. With one radius in that cell the propagator is off
by up to 0.07 of the free peak at `ngrid = 200` and 0.2 at `ngrid = 32` (g0 = 1, σ = 0.1,
rmax = 3); with both outside it, by up to 0.004 and 0.011, and by less than 10⁻⁴ once both
radii exceed √σ/2.

It prepares into an exact propagator ([`is_exact_propagator`](@ref PathIntegralMonteCarlo.is_exact_propagator)),
so a [`System`](@ref) requires a box of side L ≥ 8√σ. The images of the two particles' links
that the reading of a pair link leaves out ([`link_geometry`](@ref PathIntegralMonteCarlo.link_geometry))
put the energy of two bosons at g0 = 3, a/√σ = 0.25 and four beads above its value with
every image by 4·10⁻⁶ of itself at L = 8√σ, 1.7·10⁻³ at 6√σ and 2.5 % at 5√σ (rmax = 1.9√σ;
1.2·10⁻⁵ at 8√σ with a range up to the antipode, `docs/derivations.md` §18).
"""
struct ContactInteraction <: AbstractInteraction
    g0::Float64
    rmax::Float64
    ngrid::Int
    rtol::Float64
end

function ContactInteraction(g0::Real; rmax::Real, ngrid::Integer = 200, rtol::Real = 1.0e-8)
    0 < g0 < Inf || throw(ArgumentError("g0 must be positive and finite"))
    rtol > 0 || throw(ArgumentError("rtol must be positive"))
    rmax < Inf || throw(ArgumentError("rmax must be finite"))
    ngrid >= 2 || throw(ArgumentError("ngrid must be at least 2"))
    a = exp(-2π / g0)
    rmax > a || throw(ArgumentError("rmax must exceed the scattering length $a"))
    return ContactInteraction(Float64(g0), Float64(rmax), Int(ngrid), Float64(rtol))
end

# The grid shared by the tabulated pair propagators: the time step τ and kinetic scale λ the
# table was built for, σ = 2λτ, and the radial grid from the core radius a in steps Δr up to
# the last radius rlast. A link with an end inside the core has zero weight, and one with an
# end beyond rlast is free; both tests run on squared distances. The pair actions read the
# table at its own σ, which `prepare_interaction` checks against that of the system.
struct PairTableGrid
    τ::Float64
    λ::Float64
    σ::Float64
    a::Float64       # core radius; the radial grid starts here
    Δr::Float64      # radial step
    a2::Float64      # a²
    rmax2::Float64   # rlast²
    function PairTableGrid(τ::Float64, λ::Float64, a::Float64, Δr::Float64, rlast::Float64)
        return new(τ, λ, 2λ * τ, a, Δr, a^2, rlast^2)
    end
end

# A table serves the τ and λ it was built for alone, so preparing it again checks them.
function check_table_step(name::String, g::PairTableGrid, τ::Float64, λ::Float64)
    isapprox(τ, g.τ; rtol = 1.0e-12) && isapprox(λ, g.λ; rtol = 1.0e-12) || throw(
        ArgumentError("$name was tabulated for τ = $(g.τ), λ = $(g.λ); the system has τ = $τ, λ = $λ"),
    )
    return nothing
end

# The hard core comes first in every pair action of a table: a bead inside the core of
# another makes every link it ends or starts impossible, whatever the other end.
@inline inside_core(g::PairTableGrid, rr, rr′) = rr < g.a2 || rr′ < g.a2
@inline beyond_table(g::PairTableGrid, rr, rr′) = rr > g.rmax2 || rr′ > g.rmax2

"""
    ContactPropagator

The pair propagator of a [`ContactInteraction`](@ref) tabulated for one time step τ and
kinetic scale λ, built by [`prepare_interaction`](@ref PathIntegralMonteCarlo.prepare_interaction). Prepare it
once to share the table between systems with the same τ and λ; preparing it again checks
that they match.
"""
struct ContactPropagator{M <: AbstractMatrix{Float64}} <: AbstractInteraction
    grid::PairTableGrid
    R::M         # T/ρ₀ at |r - r′| = r + r′
    dRdσ::M      # ∂R/∂σ at fixed r, r′
    dRdlna::M    # ∂R/∂(ln a) at fixed r, r′, σ (2D Tan contact)
    d2Rdσdlna::M # ∂²R/(∂σ ∂(ln a)) at fixed r, r′
    function ContactPropagator(grid::PairTableGrid, R::M, dRdσ::M, dRdlna::M, d2Rdσdlna::M) where {M <: AbstractMatrix{Float64}}
        return new{M}(grid, R, dRdσ, dRdlna, d2Rdσdlna)
    end
    function ContactPropagator(
            τ::Float64, λ::Float64, a::Float64, Δr::Float64, rlast::Float64,
            R::Matrix{Float64}, dRdσ::Matrix{Float64},
            dRdlna::Matrix{Float64} = zeros(size(R)), d2Rdσdlna::Matrix{Float64} = zeros(size(R)),
        )
        n = size(R, 1)
        n >= 2 && size(R) == (n, n) && size(dRdσ) == (n, n) && size(dRdlna) == (n, n) && size(d2Rdσdlna) == (n, n) ||
            throw(ArgumentError("the tables must be square, equal in size and at least 2 × 2"))
        return new{Matrix{Float64}}(PairTableGrid(τ, λ, a, Δr, rlast), R, dRdσ, dRdlna, d2Rdσdlna)
    end
end

# Largest fraction of the scattering correction the sampler may drop where ρ₀ + T < 0.
const NEGATIVE_WEIGHT_LIMIT = 0.05

function prepare_interaction(U::ContactInteraction, dim::Int, τ::Float64, λ::Float64)
    dim == 2 || throw(ArgumentError("ContactInteraction needs dim = 2, got $dim"))
    0 < τ < Inf && 0 < λ < Inf || throw(ArgumentError("τ and λ must be positive and finite"))
    a = exp(-2π / U.g0)
    σ = 2λ * τ
    dropped = negative_weight_fraction(U.g0, σ, U.rtol)
    dropped <= NEGATIVE_WEIGHT_LIMIT || throw(
        ArgumentError(
            "ContactInteraction(g0 = $(U.g0)) at σ = 2λτ = $σ: the pair propagator is negative " *
                "for a fraction $dropped of its scattering correction (limit $NEGATIVE_WEIGHT_LIMIT); " *
                "a/√σ = $(a / sqrt(σ)) lies outside the zero-range validity range"
        ),
    )
    rs = range(a, U.rmax; length = U.ngrid)
    R = zeros(U.ngrid, U.ngrid)
    dRdσ = zeros(U.ngrid, U.ngrid)
    dRdlna = zeros(U.ngrid, U.ngrid)
    d2Rdσdlna = zeros(U.ngrid, U.ngrid)
    for i in 1:U.ngrid, j in i:U.ngrid
        R[i, j], dRdσ[i, j], dRdlna[i, j], d2Rdσdlna[i, j] = through_origin_ratios(U.g0, σ, rs[i], rs[j], U.rtol)
        R[j, i], dRdσ[j, i], dRdlna[j, i], d2Rdσdlna[j, i] = R[i, j], dRdσ[i, j], dRdlna[i, j], d2Rdσdlna[i, j]
    end
    return ContactPropagator(τ, λ, a, step(rs), a + (U.ngrid - 1) * step(rs), R, dRdσ, dRdlna, d2Rdσdlna)
end

# Four-component integrand for `quadgk` sharing Bessel evaluations across T, σ ∂T/∂σ,
# ∂T/∂(ln a), and σ ∂²T/(∂σ ∂(ln a)). Its norm is hypot(T, σdT), identical to abs(ComplexF64),
# so `quadgk` takes the exact same adaptive subdivisions and leaves R and dRdσ bit-identical.
struct ContactQuad
    T::Float64
    σdT::Float64
    dTlna::Float64
    σd2T::Float64
end

Base.:+(a::ContactQuad, b::ContactQuad) = ContactQuad(a.T + b.T, a.σdT + b.σdT, a.dTlna + b.dTlna, a.σd2T + b.σd2T)
Base.:-(a::ContactQuad, b::ContactQuad) = ContactQuad(a.T - b.T, a.σdT - b.σdT, a.dTlna - b.dTlna, a.σd2T - b.σd2T)
Base.:*(c::Real, a::ContactQuad) = ContactQuad(c * a.T, c * a.σdT, c * a.dTlna, c * a.σd2T)
Base.:*(a::ContactQuad, c::Real) = ContactQuad(a.T * c, a.σdT * c, a.dTlna * c, a.σd2T * c)
Base.:/(a::ContactQuad, c::Real) = ContactQuad(a.T / c, a.σdT / c, a.dTlna / c, a.σd2T / c)
Base.zero(::Type{ContactQuad}) = ContactQuad(0.0, 0.0, 0.0, 0.0)
Base.zero(::ContactQuad) = ContactQuad(0.0, 0.0, 0.0, 0.0)
contact_quad_norm(a::ContactQuad) = hypot(a.T, a.σdT)

# R = T/ρ₀ at |r - r′| = r + r′ and its σ, ln(a), and mixed derivatives at fixed radii.
function through_origin_ratios(g0::Float64, σ::Float64, r1::Float64, r2::Float64, rtol::Float64)
    s = (r1 + r2)^2
    s <= 2σ * log(1.0e4 / rtol) || return 0.0, 0.0, 0.0, 0.0
    T, dT, dTlna, d2T = scattering_correction_full(g0, σ, r1, r2, rtol)
    q = 4π * σ * exp(s / (4σ))   # 1/ρ₀ at |r - r′| = r + r′
    cσ = 1 / σ - s / (4σ^2)
    return T * q, dT * q + T * q * cσ, dTlna * q, d2T * q + dTlna * q * cσ
end

# R = T/ρ₀ at |r - r′| = r + r′ and ∂R/∂σ at fixed radii (used by `negative_weight_fraction`).
function through_origin_ratio(g0::Float64, σ::Float64, r1::Float64, r2::Float64, rtol::Float64)
    s = (r1 + r2)^2
    s <= 2σ * log(1.0e4 / rtol) || return 0.0, 0.0
    T, dT = scattering_correction(g0, σ, r1, r2, rtol)
    q = 4π * σ * exp(s / (4σ))   # 1/ρ₀ at |r - r′| = r + r′
    return T * q, dT * q + T * q * (1 / σ - s / (4σ^2))
end

# Radial grid of the negative-weight fraction, in units of √σ: KAPPA_POINTS midpoints in
# u ∈ (0, 1) at r = a + KAPPA_EXTENT √σ u², dense near the hard core where the negative
# weight lies. At extent 7 the weight exp(-(r + r′)²/(4σ)) of the omitted radii is below
# 10⁻⁵ for r ≈ a; the fraction changes by less than 10⁻³ of itself from n = 48 to 96.
const KAPPA_EXTENT = 7.0
const KAPPA_POINTS = 48

# κ, the fraction of the scattering correction that lies where the propagator ρ₀ + T is
# negative and the sampler gives zero weight:
# κ = ∫∫ r dr r′ dr′ ∫dθ (ρ₀ + T)₋ / ∫∫ r dr r′ dr′ 2π |T| over a ≤ r, r′ ≤ a + 7√σ.
# With φ the angle between r and -r′ and c = r r′/(2σ),
# 4πσ (ρ₀ + T) = exp(-(r + r′)²/(4σ)) (exp(c (1 - cos φ)) + R), negative for
# c (1 - cos φ) < ln(-R) when R < -1. In units of √σ the integrand depends on a/√σ alone,
# and so does κ (derivations §10). The grid is its own, not the table's, so the guard does
# not depend on `rmax` or `ngrid`.
function negative_weight_fraction(g0::Float64, σ::Float64, rtol::Float64)
    a = exp(-2π / g0)
    n, X = KAPPA_POINTS, KAPPA_EXTENT * sqrt(σ)
    dropped, total = 0.0, 0.0
    for i in 1:n, j in i:n
        ui, uj = (i - 0.5) / n, (j - 0.5) / n
        r, r′ = a + X * ui^2, a + X * uj^2
        R, _ = through_origin_ratio(g0, σ, r, r′, rtol)
        # radial measure r dr r′ dr′ with dr = 2X u/n, both orders of an off-diagonal pair
        w = (i == j ? 1 : 2) * r * r′ * (2X * ui / n) * (2X * uj / n) * exp(-(r + r′)^2 / (4σ))
        total += w * 2π * abs(R)
        R < -1 || continue
        c = r * r′ / (2σ)
        φmax = acos(max(-1.0, 1 - log(-R) / c))
        dropped += w * 2 * quadgk(φ -> -R - exp(c * (1 - cos(φ))), 0.0, φmax)[1]
    end
    return total > 0 ? dropped / total : 0.0
end

# t(k) of the 2D T-matrix, 1/((2/π)(γ + ln(k a/2))), written with ln a = -2π/g0.
contact_t(k, g0) = 1 / ((2 / π) * (Base.MathConstants.eulergamma + log(k / 2)) - 4 / g0)

# T(r1, r2; σ) and ∂T/∂σ by one quadrature. With ∂σ e^{-σk²} = -k² e^{-σk²}, the integrand
# of σ ∂T/∂σ is -σk² times that of T, so the two are the real and imaginary parts of one
# complex integral and share the Bessel functions of every node. The tolerance bounds the
# modulus of the error, so T is resolved to atol and ∂T/∂σ to atol/σ.
function scattering_correction(g0, σ, r1, r2, rtol)
    function integrand(k)
        t = contact_t(k, g0)
        j1, j2 = besselj0(k * r1), besselj0(k * r2)
        y1, y2 = bessely0(k * r1), bessely0(k * r2)
        w = t^2 / (1 + t^2)
        f = k * exp(-σ * k^2) * (-w * j1 * j2 - t / (1 + t^2) * (j1 * y2 + j2 * y1) + w * y1 * y2) / (2π)
        return complex(f, -σ * k^2 * f)
    end
    # The T-matrix changes fastest around its pole k* = 2 exp(2π/g0 - γ); split there.
    kstar = 2 * exp(2π / g0 - Base.MathConstants.eulergamma)
    split = isfinite(kstar) && kstar < 1.0e6
    # T is compared with ρ₀ ~ 1/(4πσ); an absolute tolerance on that scale keeps the
    # far-separated entries, where T is ~1e-17, from exhausting the evaluation budget.
    atol = rtol * 1.0e-4 / (4π * σ)
    I = integrate(integrand, split, kstar, rtol, atol)
    return real(I), imag(I) / σ
end

function integrate(f, split::Bool, kstar::Float64, rtol, atol)
    split && return quadgk(f, 0.0, kstar, Inf; rtol, atol)[1]
    return quadgk(f, 0.0, Inf; rtol, atol)[1]
end

# T, ∂T/∂σ, ∂T/∂(ln a), and ∂²T/(∂σ ∂(ln a)) from one quadrature pass sharing Bessel calls.
function scattering_correction_full(g0, σ, r1, r2, rtol)
    function integrand(k)
        t = contact_t(k, g0)
        j1, j2 = besselj0(k * r1), besselj0(k * r2)
        y1, y2 = bessely0(k * r1), bessely0(k * r2)
        w = t^2 / (1 + t^2)
        f = k * exp(-σ * k^2) * (-w * j1 * j2 - t / (1 + t^2) * (j1 * y2 + j2 * y1) + w * y1 * y2) / (2π)
        # ∂t/∂(ln a) = -(2/π) t² since 1/t = (2/π)(γ + ln(k/2) + ln a)
        inv1t2 = 1 / (1 + t^2)
        dt = -(2 / π) * t^2
        dw = 2t * inv1t2^2 * dt
        dsc = (1 - t^2) * inv1t2^2 * dt
        df = k * exp(-σ * k^2) * (-dw * j1 * j2 - dsc * (j1 * y2 + j2 * y1) + dw * y1 * y2) / (2π)
        return ContactQuad(f, -σ * k^2 * f, df, -σ * k^2 * df)
    end
    kstar = 2 * exp(2π / g0 - Base.MathConstants.eulergamma)
    split = isfinite(kstar) && kstar < 1.0e6
    atol = rtol * 1.0e-4 / (4π * σ)
    I = split ? quadgk(integrand, 0.0, kstar, Inf; rtol, atol, norm = contact_quad_norm)[1] :
        quadgk(integrand, 0.0, Inf; rtol, atol, norm = contact_quad_norm)[1]
    return I.T, I.σdT / σ, I.dTlna, I.σd2T / σ
end

function prepare_interaction(U::ContactPropagator, dim::Int, τ::Float64, λ::Float64)
    dim == 2 || throw(ArgumentError("ContactPropagator needs dim = 2, got $dim"))
    check_table_step("ContactPropagator", U.grid, τ, λ)
    return U
end

is_exact_propagator(::ContactPropagator) = true
has_virial(::ContactPropagator) = true
has_pair_action_virial(::ContactPropagator) = true
has_pair_action_gradients(::ContactPropagator) = true
has_parameter_derivative(::ContactPropagator) = true
has_pair_action_mixed_derivative(::ContactPropagator) = true
interaction_range(U::ContactPropagator) = sqrt(U.grid.rmax2)
core_radius(U::ContactPropagator) = U.grid.a

function check_virial_boundary(U::ContactPropagator)
    g = U.grid
    n = size(U.R, 1)
    rmax = sqrt(g.rmax2)
    max_jump = 0.0
    for j in 1:n
        rj = g.a + (j - 1) * g.Δr
        # |T/ρ₀| at the collinear peak times the free-link weight exp(-(rmax - rj)²/(4σ))
        # equals |R[n, j]| * exp(-(rmax + rj)²/(4σ)).
        jump = abs(U.R[n, j]) * exp(-(rmax + rj)^2 / (4 * g.σ))
        jump > max_jump && (max_jump = jump)
    end
    max_jump <= VIRIAL_BOUNDARY_TOL || throw(
        ArgumentError(
            "ContactPropagator has a discontinuity of $max_jump at rmax = $rmax " *
                "(limit $VIRIAL_BOUNDARY_TOL), which would bias virial estimators; increase rmax so the pair action vanishes at the table boundary",
        ),
    )
    return nothing
end

# The cell (i, j) of the uniform grid shared by both tables that holds (r1, r2), and the
# position (fx, fy) in it; callers guarantee a ≤ r1, r2 ≤ rmax. The energy estimator reads
# both tables at one point, so the cell is located once.
@inline function table_cell(U::ContactPropagator, r1::Float64, r2::Float64)
    ngrid = size(U.R, 1)
    x = (r1 - U.grid.a) / U.grid.Δr + 1
    y = (r2 - U.grid.a) / U.grid.Δr + 1
    i = clamp(floor(Int, x), 1, ngrid - 1)
    j = clamp(floor(Int, y), 1, ngrid - 1)
    return i, j, x - i, y - j
end

# Bilinear interpolation of `table` in a cell from `table_cell`.
@inline function interpolate_table(table::AbstractMatrix{Float64}, (i, j, fx, fy)::Tuple{Int, Int, Float64, Float64})
    checkbounds(table, i, j)
    checkbounds(table, i + 1, j + 1)
    # bounds: the two corners checked above span the cell
    @inbounds return (1 - fx) * (1 - fy) * table[i, j] + fx * (1 - fy) * table[i + 1, j] +
        (1 - fx) * fy * table[i, j + 1] + fx * fy * table[i + 1, j + 1]
end

function pair_action(U::ContactPropagator, rr, rr′, dd, τ, λ)
    inside_core(U.grid, rr, rr′) && return -Inf
    beyond_table(U.grid, rr, rr′) && return 0.0
    r, r′ = sqrt(rr), sqrt(rr′)
    σ = U.grid.σ
    # T/ρ₀ = R exp(-((r + r′)² - dd)/(4σ)); the exponent is ≤ 0 because dd ≤ (r + r′)²
    ratio = interpolate_table(U.R, table_cell(U, r, r′)) * exp(-((r + r′)^2 - dd) / (4σ))
    return ratio > -1 ? log1p(ratio) : -Inf
end

function pair_action_derivative(U::ContactPropagator, rr, rr′, dd, τ, λ)
    inside_core(U.grid, rr, rr′) && return 0.0
    beyond_table(U.grid, rr, rr′) && return 0.0
    r, r′ = sqrt(rr), sqrt(rr′)
    σ = U.grid.σ
    gap = (r + r′)^2 - dd
    E = exp(-gap / (4σ))
    cell = table_cell(U, r, r′)
    R = interpolate_table(U.R, cell)
    dR = interpolate_table(U.dRdσ, cell)
    dratio = (dR + R * gap / (4σ^2)) * E    # ∂(T/ρ₀)/∂σ
    return 2U.grid.λ * dratio / (1 + R * E)   # ∂σ/∂τ = 2λ
end

@inline function pair_action_derivative_and_gradients(U::ContactPropagator, rr, rr′, dd, τ, λ)
    g = U.grid
    inside_core(g, rr, rr′) && return 0.0, 0.0, 0.0, 0.0
    beyond_table(g, rr, rr′) && return 0.0, 0.0, 0.0, 0.0
    r, r′ = sqrt(rr), sqrt(rr′)
    σ = g.σ
    i, j, fx, fy = table_cell(U, r, r′)
    checkbounds(U.R, i, j)
    checkbounds(U.R, i + 1, j + 1)
    checkbounds(U.dRdσ, i, j)
    checkbounds(U.dRdσ, i + 1, j + 1)
    # bounds: the two corners checked above span the cell on both U.R and U.dRdσ
    @inbounds begin
        R00, R10, R01, R11 = U.R[i, j], U.R[i + 1, j], U.R[i, j + 1], U.R[i + 1, j + 1]
        dR = (1 - fx) * (1 - fy) * U.dRdσ[i, j] + fx * (1 - fy) * U.dRdσ[i + 1, j] +
            (1 - fx) * fy * U.dRdσ[i, j + 1] + fx * fy * U.dRdσ[i + 1, j + 1]
    end
    R = (1 - fx) * (1 - fy) * R00 + fx * (1 - fy) * R10 + (1 - fx) * fy * R01 + fx * fy * R11
    gap = (r + r′)^2 - dd
    E = exp(-gap / (4σ))
    F = 1 + R * E
    F > 0.0 || return 0.0, 0.0, 0.0, 0.0
    invF = inv(F)
    du_dτ = 2 * g.λ * (dR + R * gap / (4σ^2)) * E * invF
    invΔr = inv(g.Δr)
    dRdr = ((1 - fy) * (R10 - R00) + fy * (R11 - R01)) * invΔr
    dRdr′ = ((1 - fx) * (R01 - R00) + fx * (R11 - R10)) * invΔr
    c = (r + r′) / (2σ)
    # u = ln(1 + R E): ∇_r u = (g_r + g_d) r - g_d r′, ∇_{r′} u = (g_{r′} + g_d) r′ - g_d r
    g_r = (dRdr - c * R) * E * invF / r
    g_r′ = (dRdr′ - c * R) * E * invF / r′
    g_d = R * E * invF / (2σ)
    return du_dτ, g_r + g_d, g_r′ + g_d, -g_d
end

function pair_action_gradients(U::ContactPropagator, rr, rr′, dd, τ, λ)
    _, A, B, C = pair_action_derivative_and_gradients(U, rr, rr′, dd, τ, λ)
    return A, B, C
end

function pair_action_virial(U::ContactPropagator, rr, rr′, dd, τ, λ)
    du, A, B, C = pair_action_derivative_and_gradients(U, rr, rr′, dd, τ, λ)
    return -du - (A * rr + B * rr′ + C * (rr + rr′ - dd)) / (2 * τ)
end

function pair_action_parameter_derivative(U::ContactPropagator, rr, rr′, dd, τ, λ)
    inside_core(U.grid, rr, rr′) && return 0.0
    beyond_table(U.grid, rr, rr′) && return 0.0
    r, r′ = sqrt(rr), sqrt(rr′)
    σ = U.grid.σ
    E = exp(-((r + r′)^2 - dd) / (4σ))
    cell = table_cell(U, r, r′)
    R = interpolate_table(U.R, cell)
    F = 1 + R * E
    F > 0.0 || return 0.0
    dR = interpolate_table(U.dRdlna, cell)
    return dR * E / F
end

function pair_action_mixed_derivative(U::ContactPropagator, rr, rr′, dd, τ, λ)
    inside_core(U.grid, rr, rr′) && return 0.0
    beyond_table(U.grid, rr, rr′) && return 0.0
    r, r′ = sqrt(rr), sqrt(rr′)
    σ = U.grid.σ
    gap = (r + r′)^2 - dd
    E = exp(-gap / (4σ))
    cell = table_cell(U, r, r′)
    R = interpolate_table(U.R, cell)
    F = 1 + R * E
    F > 0.0 || return 0.0
    dRσ = interpolate_table(U.dRdσ, cell)
    dRa = interpolate_table(U.dRdlna, cell)
    d2R = interpolate_table(U.d2Rdσdlna, cell)
    Fσ = (dRσ + R * gap / (4σ^2)) * E
    Fa = dRa * E
    Faσ = (d2R + dRa * gap / (4σ^2)) * E
    return 2U.grid.λ * (Faσ * F - Fa * Fσ) / F^2
end

"""
    LiebLinigerInteraction(g)

One-dimensional contact interaction g δ(x₁ - x₂), the Lieb-Liniger gas, with the exact
two-body propagator as pair action (`docs/derivations.md`, §18). `g` is an energy times a
length, in the units of the kinetic term λ ∂²; the Lieb-Liniger coupling of
H = -Σ∂² + 2c Σδ is c = g/(2λ). `g` must be positive and finite. Its limit g → ∞, the
hard-core (Tonks-Girardeau) gas, is [`HardRodInteraction`](@ref)`(0)`. A [`System`](@ref)
with this interaction needs `dim = 1`.

With σ = 2λτ, κ = g/(4λ) and a link of the relative coordinate from x to x′, the pair
action is ln(1 - Q E): the factor E = exp(-(|x||x′| + x x′)/(2σ)) is the probability that the
free relative link touches contact (1 when it crosses), and Q = √π κ√σ erfcx(κ√σ + (|x| + |x′|)/(2√σ))
is the fraction of those paths that the δ reflects. The action is never positive and finite
for every link.

In a periodic box the relative link is the difference of the two particles' own links, read
against the image of contact nearest to it ([`link_geometry`](@ref PathIntegralMonteCarlo.link_geometry)), so
one end may lie beyond L/2. The other images of the two links and of contact are left out,
terms of weight below exp(-L²/(8σ)) per link relative to a link of zero length
(`docs/derivations.md` §1, §18). [`System`](@ref) requires L ≥ 8√σ, where these are
below e⁻⁸ = 3.4·10⁻⁴, and throws an `ArgumentError` in a smaller box, where the error grows
fast: the energy of two hard-core bosons on a ring at four beads is low by 1.1·10⁻⁴ of
itself at L = 8√σ and by 20 % at L = 4√σ. At L ≥ 12√σ the terms are below 2·10⁻⁸.

The interaction has no finite range (a crossing link carries a correction at any length),
so pairs are not pruned. Both [`ThermodynamicEnergy`](@ref) and [`VirialEnergy`](@ref) are
supported (via [`pair_action_virial`](@ref PathIntegralMonteCarlo.pair_action_virial)).
"""
struct LiebLinigerInteraction <: AbstractInteraction
    g::Float64
    function LiebLinigerInteraction(g::Real)
        0 < g < Inf || throw(ArgumentError("g must be positive and finite, got $g; the hard core g = Inf is HardRodInteraction(0)"))
        return new(Float64(g))
    end
end

has_virial(::LiebLinigerInteraction) = true
has_pair_action_virial(::LiebLinigerInteraction) = true
has_parameter_derivative(::LiebLinigerInteraction) = true
has_pair_action_mixed_derivative(::LiebLinigerInteraction) = true
has_pair_virial_parameter_derivative(::LiebLinigerInteraction) = true

function prepare_interaction(U::LiebLinigerInteraction, dim::Int, ::Float64, ::Float64)
    dim == 1 || throw(ArgumentError("LiebLinigerInteraction needs dim = 1, got $dim"))
    return U
end

is_exact_propagator(::LiebLinigerInteraction) = true

# Chebyshev coefficients of √π erfcx(z) on [0, 8] in t = (z - 4)/4, the first one halved,
# computed in 256-bit arithmetic from SpecialFunctions; truncated where the remaining terms
# are below 10⁻¹⁷ of the smallest value, √π erfcx(8) = 0.070. The evaluation is accurate to
# 1.1·10⁻¹⁵ relative on [0, 8] (derivations §18), and keeps the hot path on Base alone.
const ERFCX_CHEBYSHEV = (
    0.4999189734800696, -0.5898341056185011, 0.33008147515702235, -0.176591898809955,
    0.09083316455379119, -0.0451155223583057, 0.021712139976828186, -0.010152648182087934,
    0.0046233112187345, -0.0020542976827913934, 0.0008921277595006031, -0.00037919637047982303,
    0.00015794889473560563, -6.454494385164168e-5, 2.5901564140831954e-5, -1.0216175531357907e-5,
    3.963620848582176e-6, -1.51372814584605e-6, 5.69427672643888e-7, -2.1111686955847444e-7,
    7.718603255827748e-8, -2.7842300473452022e-8, 9.913453078149438e-9, -3.485671855406799e-9,
    1.2107793572760753e-9, -4.156464474107522e-10, 1.410641903291186e-10, -4.734637335428472e-11,
    1.5720590593504994e-11, -5.165237868813996e-12, 1.6798522809096698e-12, -5.409094546433426e-13,
    1.724877117524252e-13, -5.448459375655401e-14, 1.7051712126391867e-14, -5.288506145490675e-15,
    1.6257599931330956e-15, -4.954751035147616e-16, 1.497300733411108e-16, -4.487395215093264e-17,
    1.3339842035161424e-17, -3.9341241670662625e-18, 1.1512071975709041e-18,
)

# The Chebyshev series Σₖ cₖ Tₖ(t), the first coefficient halved, by Clenshaw's recurrence.
function clenshaw(coefficients::NTuple{N, Float64}, t::Float64) where {N}
    b1, b2 = 0.0, 0.0
    for k in N:-1:2
        b1, b2 = muladd(2t, b1, -b2) + coefficients[k], b1
    end
    return muladd(t, b1, -b2) + coefficients[1]
end

"""√π erfcx(z) = √π exp(z²) erfc(z) for 0 ≤ z ≤ 8."""
scaled_erfcx(z::Float64) = clenshaw(ERFCX_CHEBYSHEV, (z - 4) / 4)

# Above this argument `reflection_terms` sums the asymptotic series; below, the closed form
# loses up to 1.5·10⁻¹³ of h and 10⁻¹¹ of h′ to cancellation (9.6·10⁻¹² at z = 7.97), and
# 20 terms of the series are exact to rounding from here on (derivations §18).
const SERIES_ONSET = 8.0
const SERIES_TERMS = 20

# q = √π erfcx(z), h = 1 - z q and h′ = dh/dz = 2z h - q for z ≥ 0. For large z, h ≈ 1/(2z²)
# and h′ ≈ -1/z³ are differences of nearly equal terms, so they come from the asymptotic
# series h = Σₙ (-1)ⁿ⁺¹ (2n - 1)!!/(2z²)ⁿ there, and q = (1 - h)/z; below, from the
# Chebyshev series of q.
function reflection_terms(z::Float64)
    if z < SERIES_ONSET
        q = scaled_erfcx(z)
        h = 1 - z * q
        return q, h, 2z * h - q
    end
    t = 1 / (2z^2)
    h, h′, c = 0.0, 0.0, 1.0
    for n in 1:SERIES_TERMS
        c *= (2n - 1) * t   # (2n - 1)!! tⁿ
        sign = isodd(n) ? 1.0 : -1.0
        h += sign * c
        h′ -= sign * 2n * c / z
    end
    return (1 - h) / z, h, h′
end

function pair_action(U::LiebLinigerInteraction, rr, rr′, dd, τ, λ)
    σ = 2λ * τ
    a = rod_exponent(0.0, rr, rr′, dd, σ)
    w = U.g / (4λ) * sqrt(σ)
    u = (sqrt(rr) + sqrt(rr′)) / (2 * sqrt(σ))
    q, h, _ = reflection_terms(w + u)
    E = exp(-a)
    EQ = E * w * q
    # 1 - EQ = (1 - E) + E P with P = 1 - Q = h + u q, both terms ≥ 0, when EQ is close to 1
    return EQ < 0.5 ? log1p(-EQ) : log(-expm1(-a) + E * (h + u * q))
end

function pair_action_derivative(U::LiebLinigerInteraction, rr, rr′, dd, τ, λ)
    σ = 2λ * τ
    a = rod_exponent(0.0, rr, rr′, dd, σ)
    w = U.g / (4λ) * sqrt(σ)
    u = (sqrt(rr) + sqrt(rr′)) / (2 * sqrt(σ))
    q, h, h′ = reflection_terms(w + u)
    E = exp(-a)
    Q, P = w * q, h + u * q
    F = -expm1(-a) + E * P               # ρ/ρ₀ = 1 - E Q
    dP = w / (2σ) * (h′ - 4u * h)        # ∂P/∂σ
    dF = E * (dP - a / σ * Q)            # ∂F/∂σ, with ∂E/∂σ = E a/σ
    return 2λ * dF / F                   # ∂σ/∂τ = 2λ
end

# Under a uniform scale of the endpoints, the exact propagator's dimensionless variables
# transform as τ → τ/a² and g → ag. The τ derivative cancels the kinetic virial, leaving the
# pair-link term -g/(2τ) ∂g ln(ρ/ρ₀). With q = √π erfcx(w + u), q′ = -2h, and
# F = ρ/ρ₀ = -expm1(-a) + E(h + u q), this derivative is evaluated without differencing.
function pair_action_virial(U::LiebLinigerInteraction, rr, rr′, dd, τ, λ)
    σ = 2λ * τ
    a = rod_exponent(0.0, rr, rr′, dd, σ)
    w = U.g / (4λ) * sqrt(σ)
    u = (sqrt(rr) + sqrt(rr′)) / (2 * sqrt(σ))
    q, h, _ = reflection_terms(w + u)
    E = exp(-a)
    F = -expm1(-a) + E * (h + u * q)
    return E * w * (q - 2w * h) / (2τ * F)
end

# ∂_g ln(ρ/ρ₀) = -(√σ/(4λ)) E (q - 2w h) / F (docs/derivations.md §33).
function pair_action_parameter_derivative(U::LiebLinigerInteraction, rr, rr′, dd, τ, λ)
    σ = 2λ * τ
    s = sqrt(σ)
    a = rod_exponent(0.0, rr, rr′, dd, σ)
    w = U.g / (4λ) * s
    u = (sqrt(rr) + sqrt(rr′)) / (2s)
    q, h, _ = reflection_terms(w + u)
    E = exp(-a)
    F = -expm1(-a) + E * (h + u * q)
    return -E * s * (q - 2w * h) / (4λ * F)
end

# ∂_τ ∂_g ln(ρ/ρ₀) from F_κ, F_σ and F_{κσ} using only (q, h, h′) (docs/derivations.md §33).
function pair_action_mixed_derivative(U::LiebLinigerInteraction, rr, rr′, dd, τ, λ)
    σ = 2λ * τ
    s = sqrt(σ)
    a = rod_exponent(0.0, rr, rr′, dd, σ)
    w = U.g / (4λ) * s
    u = (sqrt(rr) + sqrt(rr′)) / (2s)
    q, h, h′ = reflection_terms(w + u)
    E = exp(-a)
    Q, P = w * q, h + u * q
    F = -expm1(-a) + E * P
    dP = w / (2σ) * (h′ - 4u * h)
    Fσ = E * (dP - a / σ * Q)
    A = q - 2w * h
    Fκ = -E * s * A
    dA_dσ = ((u - 2w) * h - w * (w - u) * h′) / σ
    Fκσ = -E * s * ((a + 0.5) / σ * A + dA_dσ)
    return 0.5 * (Fκσ * F - Fκ * Fσ) / F^2
end

# ∂_g pair_action_virial = (√σ / (8λτ)) [E (q - 6w h - 2w² h′) / F + w (E A / F)²]
# with A = q - 2w h and ∂_w F = -E A (docs/derivations.md §33).
function pair_action_virial_parameter_derivative(U::LiebLinigerInteraction, rr, rr′, dd, τ, λ)
    σ = 2λ * τ
    s = sqrt(σ)
    a = rod_exponent(0.0, rr, rr′, dd, σ)
    w = U.g / (4λ) * s
    u = (sqrt(rr) + sqrt(rr′)) / (2s)
    q, h, h′ = reflection_terms(w + u)
    E = exp(-a)
    F = -expm1(-a) + E * (h + u * q)
    A = q - 2w * h
    EA_F = E * A / F
    return s / (8λ * τ) * (E * (q - 6w * h - 2w * w * h′) / F + w * EA_F * EA_F)
end

"""
    HardRodInteraction(a)

One-dimensional hard rods of length `a ≥ 0`: two particles cannot come closer than `a`, and
`a = 0` is the hard-core point gas, the g → ∞ limit of [`LiebLinigerInteraction`](@ref)
(Tonks-Girardeau). The pair action is that of the exact two-body propagator
(`docs/derivations.md` §18). Outside the core the relative coordinate is free, and the wall
at |x| = a is a node: by the method of images about the wall, for a link from x to x′ on one
side of contact,

    ρ(x, x′) = ρ₀(x - x′) - ρ₀(|x| + |x′| - 2a),   ln(ρ/ρ₀) = ln(1 - exp(-(|x| - a)(|x′| - a)/σ)),

with σ = 2λτ, and ρ = 0 for a link with an end inside the core, |x| ≤ a, or one that crosses
contact. The moves accept a proposal with the pair weights Π (ρ/ρ₀) of its links, so a
proposal that puts a bead inside a core or lets two rods pass is rejected. A
[`System`](@ref) with this interaction needs `dim = 1`.

The rods map onto hard points in the reduced length L - N a, the gaps between neighbours
(Tonks): on a ring the spectrum is that of N free fermions on a ring of length L - N a
whose momenta are twisted by the total momentum K, kⱼ (L - N a) = 2π Iⱼ - K a (Iⱼ integer
for odd N, half-integer for even N), so for a > 0 the energy differs from that of hard
points on L - N a. For two rods the pair-product weight is the exact propagator; for
N > 2 it carries the error of the hard-core pair product when three rods meet within √σ
(`docs/derivations.md` §18).

In a periodic box the relative link is read as for every pair propagator
([`link_geometry`](@ref PathIntegralMonteCarlo.link_geometry)). The relative coordinate of a pair moves on a
ring of length L - 2a between the two faces of the core, and the image of the far face,
left out, weighs exp(-(L - 2a)²/(4σ)) per link at the antipode, so [`System`](@ref) requires
L - 2a ≥ 8√σ, the bound of every pair propagator on the free length. The rods must fit:
the worldlines start straight and ordered at spacing 2 `initial_extent`/N, and N a at least
the box side (or that spacing at most `a`) throws an `ArgumentError`. The interaction has no finite range, so pairs are not pruned. Both
[`ThermodynamicEnergy`](@ref) and [`VirialEnergy`](@ref) are supported (via
[`pair_action_virial`](@ref PathIntegralMonteCarlo.pair_action_virial)).
"""
struct HardRodInteraction <: AbstractInteraction
    a::Float64
    function HardRodInteraction(a::Real)
        0 <= a < Inf || throw(ArgumentError("the rod length a must be non-negative and finite, got $a"))
        return new(Float64(a))
    end
end

has_virial(::HardRodInteraction) = true
has_pair_action_virial(::HardRodInteraction) = true

function prepare_interaction(U::HardRodInteraction, dim::Int, ::Float64, ::Float64)
    dim == 1 || throw(ArgumentError("HardRodInteraction needs dim = 1, got $dim"))
    return U
end

is_exact_propagator(::HardRodInteraction) = true
core_radius(U::HardRodInteraction) = U.a

# b = (|x| - a)(|x′| - a)/σ for a link on one side of contact with both ends outside the
# core, and 0 otherwise: ρ/ρ₀ = 1 - e⁻ᵇ. At a = 0 it is |x||x′|/σ when the link stays on one
# side and 0 when it crosses, (|x||x′| + x x′)/(2σ), the exponent of the probability e⁻ᵇ that
# the free link touches contact (`LiebLinigerInteraction`). 2x x′ = |x|² + |x′|² - |x - x′|²,
# so the side is read from the squared lengths exactly, without the rounding of
# (|x| + |x′|)² - dd.
@inline function rod_exponent(a::Float64, rr, rr′, dd, σ)
    rr + rr′ > dd || return 0.0
    gap, gap′ = sqrt(rr) - a, sqrt(rr′) - a
    gap > 0 && gap′ > 0 || return 0.0
    return a == 0 ? sqrt(rr * rr′) / σ : gap * gap′ / σ
end

# The image factor W = 1 - e⁻ᵇ of a flat hard wall, for a link whose ends lie at distances
# d and d′ from it, b = d d′/σ (`rod_exponent`, and the hard core of a
# `PairPotentialPropagator`): ln W, -Inf for a link of zero weight (b = 0).
@inline wall_log_weight(b::Float64) = log(-expm1(-b))

# σ ∂ ln W/∂σ = -b/(eᵇ - 1), since b ∝ 1/σ; -1 in the limit b → 0 at the wall.
@inline wall_log_derivative(b::Float64) = b > 0 ? -b / expm1(b) : -1.0

# ln(1 - e⁻ᵇ). Enters the acceptance of every move through the change of the summed pair
# action, exp(ΔS_pair).
pair_action(U::HardRodInteraction, rr, rr′, dd, τ, λ) = wall_log_weight(rod_exponent(U.a, rr, rr′, dd, 2λ * τ))

# ∂τ ln(1 - e⁻ᵇ) = (2λ/σ) σ ∂σ ln(1 - e⁻ᵇ), with ∂σ/∂τ = 2λ. A link of zero weight is never
# sampled; its derivative is returned as 0.
function pair_action_derivative(U::HardRodInteraction, rr, rr′, dd, τ, λ)
    σ = 2λ * τ
    b = rod_exponent(U.a, rr, rr′, dd, σ)
    b > 0 || return 0.0
    return 2λ / σ * wall_log_derivative(b)
end

# A dilation of endpoints at fixed rod length is equivalent to τ → τ/a² and a → a/a. The
# τ derivative cancels the kinetic virial, leaving a/(2τ) ∂a ln(ρ/ρ₀). A point hard core has
# no length scale and contributes zero.
function pair_action_virial(U::HardRodInteraction, rr, rr′, dd, τ, λ)
    U.a == 0 && return 0.0
    rr + rr′ > dd || return 0.0
    gap, gap′ = sqrt(rr) - U.a, sqrt(rr′) - U.a
    gap > 0 && gap′ > 0 || return 0.0
    σ = 2λ * τ
    b = gap * gap′ / σ
    return -U.a * (gap + gap′) / (2τ * σ * expm1(b))
end

"""
    ScaledInteraction(interaction, scale)

Pair interaction whose pair action (along with its τ-derivative, gradient, Hessian and
virial) is multiplied by a non-negative finite `scale`, bridging the non-interacting ideal
Bose gas (`scale = 0`) to the full `interaction` (`scale = 1`) within one concrete
[`System`](@ref) type for interaction-strength replica exchange ([`Tempering`](@ref); Zhao &
Todo, Phys. Rev. E 113, 065304 (2026), arXiv:2602.05500).

Preparing `ScaledInteraction(U, scale)` prepares `U`; passing an already-prepared interaction
(such as a [`ContactPropagator`](@ref PathIntegralMonteCarlo.ContactPropagator) or
[`PairPotentialPropagator`](@ref PathIntegralMonteCarlo.PairPotentialPropagator)) shares its immutable table
across every rung of the ladder without rebuilding it. At `scale = 0` every pair link has
zero action (including inside any hard core of `U`), so that rung samples the exact ideal
Bose gas. For primitive pair potentials such as [`HarmonicInteraction`](@ref), every
`scale >= 0` is exact under both [`Primitive`](@ref) and [`TakahashiImada`](@ref); for exact
pair propagators, intermediate rungs `0 < scale < 1` sample the power-tempered pair weight
ρ₀ (ρ/ρ₀)^scale while `scale = 1` reproduces `U` exactly.
"""
struct ScaledInteraction{U <: AbstractInteraction} <: AbstractInteraction
    interaction::U
    scale::Float64
    function ScaledInteraction(interaction::U, scale::Real) where {U <: AbstractInteraction}
        0 <= scale < Inf || throw(ArgumentError("scale must be non-negative and finite, got $scale"))
        return new{U}(interaction, Float64(scale))
    end
end

Base.:(==)(a::ScaledInteraction, b::ScaledInteraction) = a.scale == b.scale && a.interaction == b.interaction
interacting(S::ScaledInteraction) = interacting(S.interaction)
has_bead_terms(S::ScaledInteraction) = has_bead_terms(S.interaction)
is_anisotropic(S::ScaledInteraction) = is_anisotropic(S.interaction)
has_vector_gradient(S::ScaledInteraction) = has_vector_gradient(S.interaction)
interaction_self_energy(S::ScaledInteraction) = S.scale == 0.0 ? 0.0 : S.scale * interaction_self_energy(S.interaction)
is_exact_propagator(S::ScaledInteraction) = is_exact_propagator(S.interaction)
has_virial(S::ScaledInteraction) = has_virial(S.interaction)
has_pair_action_virial(S::ScaledInteraction) = has_pair_action_virial(S.interaction)
has_pair_action_gradients(S::ScaledInteraction) = has_pair_action_gradients(S.interaction)
check_virial_boundary(S::ScaledInteraction) = S.scale == 0.0 ? nothing : check_virial_boundary(S.interaction)
has_gradient(S::ScaledInteraction) = has_gradient(S.interaction)
has_hessian(S::ScaledInteraction) = has_hessian(S.interaction)
has_parameter_derivative(S::ScaledInteraction) = interacting(S.interaction)
has_pair_action_mixed_derivative(S::ScaledInteraction) = interacting(S.interaction)
has_pair_virial_parameter_derivative(S::ScaledInteraction) = has_virial(S.interaction)
has_centroid_virial_parameter_derivative(S::ScaledInteraction) =
    has_gradient(S.interaction) || has_vector_gradient(S.interaction) || has_pair_action_gradients(S.interaction)
interaction_self_energy_parameter_derivative(S::ScaledInteraction) = interaction_self_energy(S.interaction)
interaction_range(S::ScaledInteraction) = interaction_range(S.interaction)
potential_range(S::ScaledInteraction) = potential_range(S.interaction)
pair_cutoff(S::ScaledInteraction) = S.scale == 0.0 ? 0.0 : pair_cutoff(S.interaction)
core_radius(S::ScaledInteraction) = S.scale == 0.0 ? 0.0 : core_radius(S.interaction)

function prepare_interaction(S::ScaledInteraction, dim::Int, τ::Float64, λ::Float64)
    Up = prepare_interaction(S.interaction, dim, τ, λ)
    return Up === S.interaction ? S : ScaledInteraction(Up, S.scale)
end

function prepare_interaction(S::ScaledInteraction, dim::Int, τ::Float64, λ::Float64, L::Float64)
    Up = prepare_interaction(S.interaction, dim, τ, λ, L)
    return Up === S.interaction ? S : ScaledInteraction(Up, S.scale)
end

@inline function bead_term(S::ScaledInteraction, rr)
    S.scale == 0.0 && return 0.0
    return S.scale * bead_term(S.interaction, rr)
end

@inline function bead_term_vec(S::ScaledInteraction, dx::Float64, dy::Float64, dz::Float64)
    S.scale == 0.0 && return 0.0
    return S.scale * bead_term_vec(S.interaction, dx, dy, dz)
end

@inline bead_pair_action(S::ScaledInteraction, g, g′, τ) = bead_pair_action(S.interaction, g, g′, τ)
@inline bead_pair_action_derivative(S::ScaledInteraction, g, g′, τ) = bead_pair_action_derivative(S.interaction, g, g′, τ)

@inline function pair_value_and_gradient_vec(S::ScaledInteraction, dx::Float64, dy::Float64, dz::Float64)
    S.scale == 0.0 && return (0.0, 0.0, 0.0, 0.0)
    v, gx, gy, gz = pair_value_and_gradient_vec(S.interaction, dx, dy, dz)
    return (S.scale * v, S.scale * gx, S.scale * gy, S.scale * gz)
end

@inline function pair_action(S::ScaledInteraction, rr, rr′, dd, τ, λ)
    S.scale == 0.0 && return 0.0
    return S.scale * pair_action(S.interaction, rr, rr′, dd, τ, λ)
end

@inline function pair_action_derivative(S::ScaledInteraction, rr, rr′, dd, τ, λ)
    S.scale == 0.0 && return 0.0
    return S.scale * pair_action_derivative(S.interaction, rr, rr′, dd, τ, λ)
end

@inline function pair_virial(S::ScaledInteraction, rr)
    S.scale == 0.0 && return 0.0
    return S.scale * pair_virial(S.interaction, rr)
end

@inline function pair_action_virial(S::ScaledInteraction, rr, rr′, dd, τ, λ)
    S.scale == 0.0 && return 0.0
    return S.scale * pair_action_virial(S.interaction, rr, rr′, dd, τ, λ)
end

@inline function pair_action_gradients(S::ScaledInteraction, rr, rr′, dd, τ, λ)
    S.scale == 0.0 && return 0.0, 0.0, 0.0
    A, B, C = pair_action_gradients(S.interaction, rr, rr′, dd, τ, λ)
    return S.scale * A, S.scale * B, S.scale * C
end

@inline function pair_action_derivative_and_gradients(S::ScaledInteraction, rr, rr′, dd, τ, λ)
    S.scale == 0.0 && return 0.0, 0.0, 0.0, 0.0
    du, A, B, C = pair_action_derivative_and_gradients(S.interaction, rr, rr′, dd, τ, λ)
    return S.scale * du, S.scale * A, S.scale * B, S.scale * C
end

@inline function pair_gradient(S::ScaledInteraction, rr)
    S.scale == 0.0 && return 0.0
    return S.scale * pair_gradient(S.interaction, rr)
end

@inline function pair_hessian(S::ScaledInteraction, rr)
    S.scale == 0.0 && return 0.0
    return S.scale * pair_hessian(S.interaction, rr)
end

@inline pair_action_parameter_derivative(S::ScaledInteraction, rr, rr′, dd, τ, λ) =
    pair_action(S.interaction, rr, rr′, dd, τ, λ)

@inline pair_action_mixed_derivative(S::ScaledInteraction, rr, rr′, dd, τ, λ) =
    pair_action_derivative(S.interaction, rr, rr′, dd, τ, λ)

@inline pair_gradient_parameter_derivative(S::ScaledInteraction, rr) =
    pair_gradient(S.interaction, rr)

@inline pair_hessian_parameter_derivative(S::ScaledInteraction, rr) =
    pair_hessian(S.interaction, rr)

@inline pair_virial_parameter_derivative(S::ScaledInteraction, rr) =
    pair_virial(S.interaction, rr)

@inline pair_action_virial_parameter_derivative(S::ScaledInteraction, rr, rr′, dd, τ, λ) =
    pair_action_virial(S.interaction, rr, rr′, dd, τ, λ)

@inline pair_value_and_gradient_parameter_derivative(S::ScaledInteraction, rr, τ, λ) =
    pair_value_and_gradient(S.interaction, rr, τ, λ)

@inline pair_value_and_gradient_vec_parameter_derivative(S::ScaledInteraction, dx::Float64, dy::Float64, dz::Float64) =
    pair_value_and_gradient_vec(S.interaction, dx, dy, dz)

@inline pair_action_derivative_and_gradients_parameter_derivative(S::ScaledInteraction, rr, rr′, dd, τ, λ) =
    pair_action_derivative_and_gradients(S.interaction, rr, rr′, dd, τ, λ)
