"""
    AbstractAction

Factorisation of exp(-τH) into the kinetic links and the potential term of one time step.
A [`System`](@ref) is parameterised on its action, so the potential term is statically
dispatched. The set is closed: the actions are [`Primitive`](@ref) and
[`TakahashiImada`](@ref), and `AbstractAction` is public so that a user can name it in a
signature, not as an extension point.
"""
abstract type AbstractAction end

"""
    Primitive()

The primitive action: every bead carries the weight exp(-τV(x)). Energies and all other
observables have an error of order τ². The default of a [`System`](@ref).
"""
struct Primitive <: AbstractAction end

"""
    TakahashiImada()

The Takahashi-Imada action: every bead carries exp(-τW(x)) with the effective potential
W = V + (τ²λ/12)|∇V|², which makes the partition function correct to order τ⁴. The
potential implements [`potential_and_gradient!`](@ref PIMC.potential_and_gradient!) and
declares [`has_gradient`](@ref PIMC.has_gradient).

Fourth order holds for estimators derived from the partition function:
[`ThermodynamicEnergy`](@ref), [`PermutationCycles`](@ref), and [`Density`](@ref) and
[`PairDistance`](@ref), which read every bead at x + (τ²λ/6)∇V(x), and
[`VirialEnergy`](@ref), which needs [`hessian!`](@ref PIMC.hessian!) and
[`has_hessian`](@ref PIMC.has_hessian).

With an interaction given as a pair propagator ([`ContactInteraction`](@ref), declared by
[`is_exact_propagator`](@ref PIMC.is_exact_propagator)) only the external potential is
corrected, and that is the whole correction: the pair term commutes with V, so the
commutator behind W involves the kinetic term alone, and for two particles the result is
fourth order. For three or more particles the pair-product approximation keeps an error of
its own, which does not depend on the action.

With a pair potential in the primitive approximation ([`HarmonicInteraction`](@ref)) the
gradient is that of the total potential energy: every time slice carries
exp(-τ (τ²λ/12) Σ_p |F_p|²) with the total force F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q), the
energy estimator takes (τ²λ/4) Σ_p |F_p|², and the position observables read the beads at
x_p + (τ²λ/6) F_p. The interaction implements [`pair_gradient`](@ref PIMC.pair_gradient)
and declares [`has_gradient`](@ref PIMC.has_gradient). The force on one particle depends on
every other particle of its slice, so a move evaluates the term for each slice it changes at
a cost of N² pair gradients, against N pair actions for a link. [`VirialEnergy`](@ref) is
not defined for this combination.
"""
struct TakahashiImada <: AbstractAction end

"""
Throw an `ArgumentError` when `action` is not defined for the potential `V` and the
interaction `U`. Called by the [`System`](@ref) constructor.
"""
check_action(::Primitive, ::AbstractPotential, ::AbstractInteraction) = nothing
function check_action(::TakahashiImada, V::AbstractPotential, U::AbstractInteraction)
    has_gradient(V) || throw(ArgumentError("TakahashiImada needs the gradient of the potential: implement PIMC.potential_and_gradient! and declare PIMC.has_gradient(V) = true"))
    is_exact_propagator(U) || has_gradient(U) || throw(ArgumentError("TakahashiImada needs an interaction whose pair action is the exact two-body propagator (PIMC.is_exact_propagator) or a pair potential with its gradient (PIMC.pair_gradient and PIMC.has_gradient(U) = true)"))
    return nothing
end

"""
Whether the action couples the particles of one time slice through the total force: the
[`TakahashiImada`](@ref) action with a pair potential. The potential term is then V at every
bead plus (τ²λ/12) Σ_p |F_p|² at every slice (`force_sum`), in place of a term per bead.
Resolved from the types, so that every other combination compiles to the code it had
without the force term.
"""
coupled_forces(::Primitive, ::AbstractInteraction) = false
coupled_forces(::TakahashiImada, U::AbstractInteraction) = !is_exact_propagator(U)

"""
Throw an `ArgumentError` when the virial estimator of `action` cannot be evaluated for the
potential `V` and the interaction `U`. Called by the [`VirialEnergy`](@ref) constructor.
"""
check_virial(::Primitive, ::AbstractPotential, ::AbstractInteraction) = nothing
function check_virial(action::TakahashiImada, V::AbstractPotential, U::AbstractInteraction)
    has_hessian(V) || throw(ArgumentError("the virial estimator under TakahashiImada needs the Hessian of the potential: implement PIMC.hessian! and declare PIMC.has_hessian(V) = true"))
    coupled_forces(action, U) && !has_hessian(U) && throw(ArgumentError("the virial estimator under TakahashiImada with a pair potential needs its Hessian: implement PIMC.pair_hessian and declare PIMC.has_hessian(U) = true"))
    return nothing
end
