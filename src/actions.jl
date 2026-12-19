"""
    AbstractAction

Factorisation of exp(-τH) into the kinetic links and the potential term of one time step.
A [`System`](@ref) is parameterised on its action, so the potential term is statically
dispatched. The set is closed: the actions are [`Primitive`](@ref),
[`TakahashiImada`](@ref) and [`Chin`](@ref), and `AbstractAction` is public so that a user can name it in a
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
potential implements [`potential_and_gradient!`](@ref PathIntegralMonteCarlo.potential_and_gradient!) and
declares [`has_gradient`](@ref PathIntegralMonteCarlo.has_gradient).

Fourth order holds for estimators derived from the partition function:
[`ThermodynamicEnergy`](@ref), [`PermutationCycles`](@ref), and [`Density`](@ref) and
[`PairDistance`](@ref), which read every bead at x + (τ²λ/6)∇V(x), and
[`VirialEnergy`](@ref), which needs [`hessian!`](@ref PathIntegralMonteCarlo.hessian!) and
[`has_hessian`](@ref PathIntegralMonteCarlo.has_hessian).

With an interaction given as a pair propagator ([`ContactInteraction`](@ref), declared by
[`is_exact_propagator`](@ref PathIntegralMonteCarlo.is_exact_propagator)) only the external potential is
corrected, and that is the whole correction: the pair term commutes with V, so the
commutator behind W involves the kinetic term alone, and for two particles the result is
fourth order. For three or more particles the pair-product approximation keeps an error of
its own, which does not depend on the action.

With a pair potential in the primitive approximation ([`HarmonicInteraction`](@ref)) the
gradient is that of the total potential energy: every time slice carries
exp(-τ (τ²λ/12) Σ_p |F_p|²) with the total force F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q), the
energy estimator takes (τ²λ/4) Σ_p |F_p|², and the position observables read the beads at
x_p + (τ²λ/6) F_p. The interaction implements [`pair_gradient`](@ref PathIntegralMonteCarlo.pair_gradient)
and declares [`has_gradient`](@ref PathIntegralMonteCarlo.has_gradient). The force on one particle depends on
every other particle of its slice, so a move evaluates the term for each slice it changes at
a cost of N² pair gradients, against N pair actions for a link. [`VirialEnergy`](@ref) is
not defined for this combination.
"""
struct TakahashiImada <: AbstractAction end

"""
    Chin(; α = 0.0)

The fourth-order action of Chin (the GSF action of Sakkos, Casulleras and Boronat): the
potential term alternates between the slices of odd and even bead index, so that the bead
count M must be even. Bead j carries exp(-τ U_j) with

    U_j = (2/3) V + (2α/9) τ²λ|∇V|²    (j odd),
    U_j = (4/3) V + (2(1 - α)/9) τ²λ|∇V|²    (j even),

and the parameter α in [0, 1] distributes one fixed gradient correction between the two
kinds of slice; every α is fourth order. Unlike [`TakahashiImada`](@ref), the factorisation
equals exp(-2τH) per pair of slices to order τ⁵ as an operator, so it is fourth order for the
density matrix and not for the trace alone (docs/derivations.md §23).

The potential implements [`potential_and_gradient!`](@ref PathIntegralMonteCarlo.potential_and_gradient!) and
declares [`has_gradient`](@ref PathIntegralMonteCarlo.has_gradient). With an exact pair propagator
([`is_exact_propagator`](@ref PathIntegralMonteCarlo.is_exact_propagator)), only the external potential is
corrected, as for [`TakahashiImada`](@ref). With a pair potential in the primitive
approximation ([`HarmonicInteraction`](@ref)), slice `j` carries
c_j (Σ_p V(x_p) + Σ_{p<q} U(x_p - x_q)) + d_j τ²λ Σ_p |F_p|² with the total force
F_p = ∇V(x_p) + Σ_{q≠p} ∇U(x_p - x_q); the interaction implements
[`pair_gradient`](@ref PathIntegralMonteCarlo.pair_gradient) and declares [`has_gradient`](@ref PathIntegralMonteCarlo.has_gradient).

All moves (canonical, worm and grand-canonical) and all observables are defined under `Chin`.
[`VirialEnergy`](@ref) needs [`hessian!`](@ref PathIntegralMonteCarlo.hessian!) (and
[`pair_hessian`](@ref PathIntegralMonteCarlo.pair_hessian) for a primitive pair potential). Position
observables ([`Density`](@ref), [`PairDistance`](@ref), [`RotationalSuperfluidFraction`](@ref),
[`StructureFactor`](@ref) and the local profile of [`WindingSuperfluidFraction`](@ref)) weight
slice `j` by c_j and read every bead at x_p + (2 d_j / c_j) τ²λ F_p.
"""
struct Chin <: AbstractAction
    α::Float64
    function Chin(; α::Real = 0.0)
        0 <= α <= 1 || throw(ArgumentError("α must lie in [0, 1], so that both slice weights are non-negative, got $α"))
        return new(Float64(α))
    end
end

"""
The potential term of bead `j` of the [`Chin`](@ref) action, U_j = c V + d τ²λ|∇V|², as the
pair (c, d). The slices alternate with the parity of the bead index, which is the parity of
the chain position as M is even.
"""
slice_weights(a::Chin, j::Int) = isodd(j) ? (2 / 3, 2a.α / 9) : (4 / 3, 2 * (1 - a.α) / 9)

"""
Throw an `ArgumentError` when `action` is not defined for the potential `V`, the
interaction `U`, the bead count `M` and the ensemble. Called by the [`System`](@ref) constructor.
"""
check_action(::Primitive, ::AbstractPotential, ::AbstractInteraction, ::Int, _) = nothing
function check_action(::Chin, V::AbstractPotential, U::AbstractInteraction, M::Int, _)
    iseven(M) || throw(ArgumentError("Chin alternates its slices and needs an even bead count M, got $M"))
    has_gradient(V) || throw(ArgumentError("Chin needs the gradient of the potential: implement PathIntegralMonteCarlo.potential_and_gradient! and declare PathIntegralMonteCarlo.has_gradient(V) = true"))
    is_anisotropic(U) && throw(ArgumentError("Chin takes the pair forces from PathIntegralMonteCarlo.pair_gradient(U, rr), which an anisotropic interaction does not define"))
    is_exact_propagator(U) || has_gradient(U) || throw(ArgumentError("Chin needs an interaction whose pair action is the exact two-body propagator (PathIntegralMonteCarlo.is_exact_propagator) or a pair potential with its gradient (PathIntegralMonteCarlo.pair_gradient and PathIntegralMonteCarlo.has_gradient(U) = true)"))
    return nothing
end
function check_action(::TakahashiImada, V::AbstractPotential, U::AbstractInteraction, ::Int, _)
    has_gradient(V) || throw(ArgumentError("TakahashiImada needs the gradient of the potential: implement PathIntegralMonteCarlo.potential_and_gradient! and declare PathIntegralMonteCarlo.has_gradient(V) = true"))
    is_anisotropic(U) && throw(ArgumentError("TakahashiImada takes the pair forces from PathIntegralMonteCarlo.pair_gradient(U, rr), which an anisotropic interaction does not define"))
    is_exact_propagator(U) || has_gradient(U) || throw(ArgumentError("TakahashiImada needs an interaction whose pair action is the exact two-body propagator (PathIntegralMonteCarlo.is_exact_propagator) or a pair potential with its gradient (PathIntegralMonteCarlo.pair_gradient and PathIntegralMonteCarlo.has_gradient(U) = true)"))
    return nothing
end

"""
Whether the action couples the particles of one time slice through the total force: the
[`TakahashiImada`](@ref) or [`Chin`](@ref) action with a pair potential. The potential term is
then c_j V at every bead plus d_j τ²λ Σ_p |F_p|² at every slice (`force_sum`), in place of a
term per bead. Resolved from the types, so that every other combination compiles to the code it
had without the force term.
"""
coupled_forces(::Primitive, ::AbstractInteraction) = false
coupled_forces(::Chin, U::AbstractInteraction) = !is_exact_propagator(U)
coupled_forces(::TakahashiImada, U::AbstractInteraction) = !is_exact_propagator(U)

"""
Throw an `ArgumentError` when the virial estimator of `action` cannot be evaluated for the
potential `V` and the interaction `U`. Called by the [`VirialEnergy`](@ref) constructor.
"""
check_virial(::Primitive, ::AbstractPotential, ::AbstractInteraction) = nothing
function check_virial(action::Chin, V::AbstractPotential, U::AbstractInteraction)
    has_hessian(V) || throw(ArgumentError("the virial estimator under Chin needs the Hessian of the potential: implement PathIntegralMonteCarlo.hessian! and declare PathIntegralMonteCarlo.has_hessian(V) = true"))
    coupled_forces(action, U) && !has_hessian(U) && throw(ArgumentError("the virial estimator under Chin with a pair potential needs its Hessian: implement PathIntegralMonteCarlo.pair_hessian and declare PathIntegralMonteCarlo.has_hessian(U) = true"))
    return nothing
end
function check_virial(action::TakahashiImada, V::AbstractPotential, U::AbstractInteraction)
    has_hessian(V) || throw(ArgumentError("the virial estimator under TakahashiImada needs the Hessian of the potential: implement PathIntegralMonteCarlo.hessian! and declare PathIntegralMonteCarlo.has_hessian(V) = true"))
    coupled_forces(action, U) && !has_hessian(U) && throw(ArgumentError("the virial estimator under TakahashiImada with a pair potential needs its Hessian: implement PathIntegralMonteCarlo.pair_hessian and declare PathIntegralMonteCarlo.has_hessian(U) = true"))
    return nothing
end
