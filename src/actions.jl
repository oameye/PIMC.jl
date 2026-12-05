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

Only the external potential is corrected. Without an interaction that is the whole
correction. With an interaction given as a pair propagator
([`ContactInteraction`](@ref)) it is the whole correction as well: the pair term commutes
with V, so the commutator behind W involves the kinetic term alone, and for two particles
the result is fourth order. For three or more particles the pair-product approximation
keeps an error of its own, which does not depend on the action. An interaction is accepted
only when it declares [`is_exact_propagator`](@ref PIMC.is_exact_propagator); a pair
potential in the primitive approximation ([`HarmonicInteraction`](@ref)) is rejected, because its
correction is the squared total force on each particle.
"""
struct TakahashiImada <: AbstractAction end

"""
Throw an `ArgumentError` when `action` is not defined for the potential `V` and the
interaction `U`. Called by the [`System`](@ref) constructor.
"""
check_action(::Primitive, ::AbstractPotential, ::AbstractInteraction) = nothing
function check_action(::TakahashiImada, V::AbstractPotential, U::AbstractInteraction)
    has_gradient(V) || throw(ArgumentError("TakahashiImada needs the gradient of the potential: implement PIMC.potential_and_gradient! and declare PIMC.has_gradient(V) = true"))
    is_exact_propagator(U) || throw(ArgumentError("TakahashiImada corrects the external potential only, so it needs an interaction whose pair action is the exact two-body propagator (is_exact_propagator is false)"))
    return nothing
end

"""
Throw an `ArgumentError` when the virial estimator of `action` cannot be evaluated for the
potential `V`. Called by the [`VirialEnergy`](@ref) constructor.
"""
check_virial(::Primitive, ::AbstractPotential) = nothing
function check_virial(::TakahashiImada, V::AbstractPotential)
    has_hessian(V) || throw(ArgumentError("the virial estimator under TakahashiImada needs the Hessian of the potential: implement PIMC.hessian! and declare PIMC.has_hessian(V) = true"))
    return nothing
end
