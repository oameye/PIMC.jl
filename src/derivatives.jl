# Exact finite-M parameter derivatives of free energy and observables
# (docs/architecture/decisions/0118-parameter-derivatives.md, docs/derivations.md §33).

"""
    Parameter

Model parameter with respect to which [`FreeEnergyDerivative`](@ref),
[`ParameterDerivative`](@ref) and [`action_parameter_derivative`](@ref
PIMC.action_parameter_derivative) differentiate at fixed bead count `M`:

- `Parameter.Interaction`: the primary coupling parameter of the system's pair interaction
  (`κ` for [`HarmonicInteraction`](@ref), `g` for [`LiebLinigerInteraction`](@ref),
  `ln a = -2π/g0` for [`ContactInteraction`](@ref) giving the 2D Tan contact, and `scale`
  for [`ScaledInteraction`](@ref));
- `Parameter.Potential`: the primary amplitude parameter of the external potential
  (`k` for [`HarmonicTrap`](@ref), `depth` for [`OpticalLattice`](@ref), and overall
  amplitude scale `α` at `α = 1` for [`StandingWaves`](@ref));
- `Parameter.ChemicalPotential`: the chemical potential `μ` in the [`GrandCanonical`](@ref)
  ensemble.
"""
@enumx Parameter Interaction Potential ChemicalPotential

# ---------------------------------------------------------------------------------------------
# Action and thermodynamic-energy parameter derivatives (exact at finite M)

# Pair-link ∂_θ u with Chin slice weights c_j, c_{j+1} when coupled forces apply.
@inline function slice_pair_action_parameter_derivative(s::System, rr::Float64, rr′, dd::Float64, j::Int)
    if s.action isa Chin && coupled_forces(s)
        c1, _ = slice_weights(s.action, j)
        c2, _ = slice_weights(s.action, j + 1)
        u1 = pair_action_parameter_derivative(s.interaction, rr, rr, 0.0, s.τ, s.λ)
        u2 = pair_action_parameter_derivative(s.interaction, rr′, rr′, 0.0, s.τ, s.λ)
        return 0.5 * (c1 * u1 + c2 * u2)
    end
    return pair_action_parameter_derivative(s.interaction, rr, rr′, dd, s.τ, s.λ)
end

# Pair-link ∂_τ ∂_θ u with Chin slice weights c_j, c_{j+1} when coupled forces apply.
@inline function slice_pair_action_mixed_derivative(s::System, rr::Float64, rr′, dd::Float64, j::Int)
    if s.action isa Chin && coupled_forces(s)
        c1, _ = slice_weights(s.action, j)
        c2, _ = slice_weights(s.action, j + 1)
        u1 = pair_action_mixed_derivative(s.interaction, rr, rr, 0.0, s.τ, s.λ)
        u2 = pair_action_mixed_derivative(s.interaction, rr′, rr′, 0.0, s.τ, s.λ)
        return 0.5 * (c1 * u1 + c2 * u2)
    end
    return pair_action_mixed_derivative(s.interaction, rr, rr′, dd, s.τ, s.λ)
end

# Sum `f(s, rr, rr′, dd, j)` over all links of pair (p, q), or use the unwrapped bead terms
# when `s.interaction` is a `ScaledInteraction` wrapping a beaded/anisotropic interaction.
function add_pair_link_derivative(s::System, p::Int, q::Int, total::Float64, mixed::Bool)
    U, M, dim = s.interaction, s.M, s.dim
    rr_buf = s.work.pair_rr
    if U isa ScaledInteraction && has_bead_terms(U.interaction)
        U0 = U.interaction
        if is_anisotropic(U0)
            g = @inbounds bead_term_at(U0, view(s.r, :, 1, p), view(s.r, :, 1, q), s.L)
            @inbounds for j in 1:(M - 1) # bounds: p, q ∈ 1:N and j, j+1 ∈ 1:M under the System shape invariant
                g′ = bead_term_at(U0, view(s.r, :, j + 1, p), view(s.r, :, j + 1, q), s.L)
                total += scaled_bead_link_term(s, U0, g, g′, j, mixed)
                g = g′
            end
            p′, q′ = @inbounds s.next[p], s.next[q]
            g′ = @inbounds bead_term_at(U0, view(s.r, :, 1, p′), view(s.r, :, 1, q′), s.L)
            return total + scaled_bead_link_term(s, U0, g, g′, M, mixed)
        end
        worldline_squared_distances!(rr_buf, s.r, p, s.r, q, s.L, M, dim)
        g = @inbounds bead_term(U0, rr_buf[1])
        @inbounds for j in 1:(M - 1) # bounds: p, q ∈ 1:N and j, j+1 ∈ 1:M under the System shape invariant
            g′ = bead_term(U0, rr_buf[j + 1])
            total += scaled_bead_link_term(s, U0, g, g′, j, mixed)
            g = g′
        end
        p′, q′ = @inbounds s.next[p], s.next[q]
        g′ = @inbounds bead_term(U0, squared_distance(view(s.r, :, 1, p′), view(s.r, :, 1, q′), s.L))
        return total + scaled_bead_link_term(s, U0, g, g′, M, mixed)
    end
    @inbounds for j in 1:M # bounds: p, q ∈ 1:N and j ∈ 1:M under the System shape invariant
        p′, j′ = successor(s, p, j)
        q′, _ = successor(s, q, j)
        rr, rr′, dd = link_geometry(
            U, view(s.r, :, j, p), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), NoShift(), s.L,
        )
        total += mixed ? slice_pair_action_mixed_derivative(s, rr, rr′, dd, j) :
            slice_pair_action_parameter_derivative(s, rr, rr′, dd, j)
    end
    return total
end

@inline function scaled_bead_link_term(s::System, U0::AbstractInteraction, g::Float64, g′::Float64, j::Int, mixed::Bool)
    if s.action isa Chin && coupled_forces(s)
        c1, _ = slice_weights(s.action, j)
        c2, _ = slice_weights(s.action, j + 1)
        return mixed ?
            0.5 * (c1 * bead_pair_action_derivative(U0, g, g, s.τ) + c2 * bead_pair_action_derivative(U0, g′, g′, s.τ)) :
            0.5 * (c1 * bead_pair_action(U0, g, g, s.τ) + c2 * bead_pair_action(U0, g′, g′, s.τ))
    end
    return mixed ? bead_pair_action_derivative(U0, g, g′, s.τ) : bead_pair_action(U0, g, g′, s.τ)
end

function sum_pair_link_derivatives(s::System, mixed::Bool)
    interacting(s.interaction) || return 0.0
    total = 0.0
    n = nparticles(s)
    if cells_active(s)
        jc = centre_slice(s)
        near = s.work.near
        @inbounds for p in 1:(n - 1) # bounds: p ∈ 1:n ≤ capacity; near[1:nnear[]] ⊆ 1:n
            mark_within!(s, view(s.r, :, jc, p), s.radius[p])
            for k in 1:s.work.nnear[]
                q = near[k]
                q > p || continue
                total = add_pair_link_derivative(s, p, q, total, mixed)
            end
        end
    else
        @inbounds for p in 1:(n - 1), q in (p + 1):n # bounds: p, q ∈ 1:n ≤ capacity
            apart(s, p, q, 0.0) && continue
            total = add_pair_link_derivative(s, p, q, total, mixed)
        end
    end
    return total
end

# Weight (c_j, d_j) of slice j for the potential and force terms of any action.
@inline action_slice_weights(::Primitive, ::Int) = (1.0, 0.0)
@inline action_slice_weights(::TakahashiImada, ::Int) = (1.0, 1 / 12)
@inline action_slice_weights(a::Chin, j::Int) = slice_weights(a, j)

# Coupled-force term Σ_j d_j (2 Σ_p F_{p,j} ⋅ ∂_θ F_{p,j}) on slice j for Parameter.Potential.
function coupled_potential_force_dot(s::System, j::Int)
    load_forces!(s, j)
    F = s.work.forces
    dg = s.work.gradient
    n, dim = nparticles(s), s.dim
    total = 0.0
    @inbounds for p in 1:n # bounds: p ∈ 1:n ≤ capacity and j ∈ 1:M under the System shape invariant
        potential_and_gradient_parameter_derivative!(dg, s.potential, view(s.r, :, j, p))
        for d in 1:dim
            total += F[d, p] * dg[d]
        end
    end
    return 2.0 * total
end

# Coupled-force term Σ_j d_j (2 Σ_p F_{p,j} ⋅ ∂_θ F_{p,j}) on slice j for Parameter.Interaction:
# Σ_p F_p ⋅ Σ_{q≠p} (∂_θ g_{pq}) r_{pq} = Σ_{p<q} (F_p - F_q) ⋅ r_{pq} (∂_θ g_{pq}).
function coupled_interaction_force_dot(s::System, j::Int)
    load_forces!(s, j)
    F = s.work.forces
    n, dim, L = nparticles(s), s.dim, s.L
    total = 0.0
    @inbounds for p in 1:(n - 1), q in (p + 1):n # bounds: p, q ∈ 1:n ≤ capacity and j ∈ 1:M under the System shape invariant
        rr, rF = 0.0, 0.0
        for d in 1:dim
            Δ = min_image(s.r[d, j, p] - s.r[d, j, q], L)
            rr += Δ * Δ
            rF += Δ * (F[d, p] - F[d, q])
        end
        total += pair_gradient_parameter_derivative(s.interaction, rr) * rF
    end
    return 2.0 * total
end

# Sum (pot_part, force_part) for Parameter.Potential across all beads and slices:
#   ∂_θ S   = τ * pot_part + τ³ λ * force_part
#   ∂_θ E_th = (pot_part + 3 τ² λ * force_part) / M
function potential_action_derivative_parts(s::System)
    n, M, dim = nparticles(s), s.M, s.dim
    pot_part, force_part = 0.0, 0.0
    if s.action isa Primitive
        @inbounds for j in 1:M, p in 1:n # bounds: p ∈ 1:n ≤ capacity, j ∈ 1:M
            pot_part += potential_parameter_derivative(s.potential, view(s.r, :, j, p))
        end
        return pot_part, 0.0
    end
    if coupled_forces(s)
        @inbounds for j in 1:M # bounds: j ∈ 1:M
            c, d = action_slice_weights(s.action, j)
            for p in 1:n
                pot_part += c * potential_parameter_derivative(s.potential, view(s.r, :, j, p))
            end
            d != 0.0 && (force_part += d * coupled_potential_force_dot(s, j))
        end
        return pot_part, force_part
    end
    g = s.work.gradient
    dg = view(s.work.hessian, :, 1)
    @inbounds for j in 1:M # bounds: j ∈ 1:M, p ∈ 1:n ≤ capacity, d ∈ 1:dim on g and hessian[:, 1]
        c, d = action_slice_weights(s.action, j)
        for p in 1:n
            x = view(s.r, :, j, p)
            dv = potential_and_gradient_parameter_derivative!(dg, s.potential, x)
            pot_part += c * dv
            if d != 0.0
                potential_and_gradient!(g, s.potential, x)
                dot = 0.0
                for a in 1:dim
                    dot += g[a] * dg[a]
                end
                force_part += d * 2.0 * dot
            end
        end
    end
    return pot_part, force_part
end

function interaction_force_derivative_part(s::System)
    coupled_forces(s) || return 0.0
    total = 0.0
    for j in 1:s.M
        _, d = action_slice_weights(s.action, j)
        d != 0.0 && (total += d * coupled_interaction_force_dot(s, j))
    end
    return total
end

"""
    action_parameter_derivative(s::System, parameter::Parameter.T) -> Float64

Exact finite-`M` derivative ∂_θ S(X; θ) = -∂_θ ln W(X; θ) of the path-integral action of
the current closed configuration of `s` with respect to `parameter`. Zero-allocation on the
hot path. See [`FreeEnergyDerivative`](@ref) and [`ParameterDerivative`](@ref).
"""
function action_parameter_derivative(s::System, parameter::Parameter.T)
    if parameter == Parameter.ChemicalPotential
        return -s.β * Float64(nparticles(s))
    elseif parameter == Parameter.Potential
        pot_part, force_part = potential_action_derivative_parts(s)
        return s.τ * pot_part + s.τ^3 * s.λ * force_part
    else # Parameter.Interaction
        pair_du = sum_pair_link_derivatives(s, false)
        self_d = s.β * Float64(nparticles(s)) * interaction_self_energy_parameter_derivative(s.interaction)
        force_part = interaction_force_derivative_part(s)
        return -pair_du + self_d + s.τ^3 * s.λ * force_part
    end
end

# Exact finite-M explicit derivative ∂_θ E_th(X; θ) = (1/M) ∂_τ (∂_θ S(X; θ)).
function thermodynamic_energy_parameter_derivative(s::System, parameter::Parameter.T)
    if parameter == Parameter.ChemicalPotential
        return 0.0
    elseif parameter == Parameter.Potential
        pot_part, force_part = potential_action_derivative_parts(s)
        return (pot_part + 3.0 * s.τ^2 * s.λ * force_part) / s.M
    else # Parameter.Interaction
        pair_d2u = sum_pair_link_derivatives(s, true)
        self_d = Float64(nparticles(s)) * interaction_self_energy_parameter_derivative(s.interaction)
        force_part = interaction_force_derivative_part(s)
        return -pair_d2u / s.M + self_d + 3.0 * s.τ^2 * s.λ * force_part / s.M
    end
end

function check_parameter_support(s::System, parameter::Parameter.T)
    if parameter == Parameter.ChemicalPotential
        fixed_particle_number(s) && throw(ArgumentError("Parameter.ChemicalPotential requires the GrandCanonical ensemble"))
    elseif parameter == Parameter.Potential
        has_parameter_derivative(s.potential) || throw(ArgumentError("potential $(typeof(s.potential)) does not implement has_parameter_derivative"))
    else # Parameter.Interaction
        has_parameter_derivative(s.interaction) || throw(ArgumentError("interaction $(typeof(s.interaction)) does not implement has_parameter_derivative"))
        if s.interaction isa ScaledInteraction && s.interaction.scale == 0.0 && core_radius(s.interaction.interaction) > 0.0
            throw(ArgumentError("Parameter.Interaction on ScaledInteraction at scale = 0 is undefined when the wrapped interaction has a hard core"))
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# FreeEnergyDerivative

"""
    FreeEnergyDerivative(s; parameter = Parameter.Interaction)

Exact finite-`M` derivative of the free energy F = -(1/β) ln Z (or grand potential Ω in the
[`GrandCanonical`](@ref) ensemble) with respect to `parameter` ([`Parameter`](@ref)):

    ∂F/∂θ = (1/β) ⟨∂_θ S⟩,

with ∂_θ S = [`action_parameter_derivative`](@ref PIMC.action_parameter_derivative)`(s, parameter)`.

Notable physical cases:
- `LiebLinigerInteraction(g)` with `Parameter.Interaction`: ∂F/∂g, proportional to the
  exact finite-`M` 1D Tan contact;
- `ContactInteraction(g0)` with `Parameter.Interaction`: ∂F/∂(ln a) = (λ/2π) C_{2D}, the
  exact finite-`M` 2D Tan contact;
- `ScaledInteraction(U, scale)` with `Parameter.Interaction`: ∂F/∂scale for thermodynamic
  integration from the ideal gas (`scale = 0`) to the interacting system (`scale = 1`);
- `HarmonicTrap(k)` / `OpticalLattice(depth, ...)` with `Parameter.Potential`: ∂F/∂k or
  ∂F/∂depth (exact under [`Primitive`](@ref), [`TakahashiImada`](@ref) and [`Chin`](@ref));
- `GrandCanonical(μ)` with `Parameter.ChemicalPotential`: ∂Ω/∂μ = -⟨N⟩.

`estimate(d)` returns `(; mean, error, effective_samples)` via [`BinningAccumulator`](@ref).
Throws an `ArgumentError` at construction if `s` does not support `parameter`.
"""
struct FreeEnergyDerivative{A <: BinningAccumulator}
    parameter::Parameter.T
    acc::A
end

function FreeEnergyDerivative(s::System; parameter::Parameter.T = Parameter.Interaction)
    d = FreeEnergyDerivative(parameter, BinningAccumulator())
    check_observable(d, s)
    return d
end

check_observable(d::FreeEnergyDerivative, s::System) = check_parameter_support(s, d.parameter)

function observe!(d::FreeEnergyDerivative, s::System)
    push!(d.acc, action_parameter_derivative(s, d.parameter) / s.β)
    return nothing
end

estimate(d::FreeEnergyDerivative) = estimate(d.acc)
sample_count(d::FreeEnergyDerivative) = length(d.acc)
replica_error(d::FreeEnergyDerivative) = replica_error(d.acc)

# ---------------------------------------------------------------------------------------------
# ParameterDerivative

"""
    observable_sample_and_derivative(obs, s::System, parameter::Parameter.T) -> NTuple{4, Float64}

Configuration sample `(A, B, ∂_θ A, ∂_θ B)` for a scalar observable `obs` whose expectation
value is `⟨A⟩ / ⟨B⟩` (with `B = 1.0`, `∂_θ B = 0.0` for a direct average). Used by
[`ParameterDerivative`](@ref) to compute the exact finite-`M` derivative

    ∂_θ (⟨A⟩ / ⟨B⟩) = ⟨∂_θ A - A ∂_θ S⟩ / ⟨B⟩ - (⟨A⟩ / ⟨B⟩²) ⟨∂_θ B - B ∂_θ S⟩.

User-defined scalar observables can extend this function to support [`ParameterDerivative`](@ref).
"""
function observable_sample_and_derivative end

"""
    has_observable_derivative(obs) -> Bool

Whether `obs` implements [`observable_sample_and_derivative`](@ref
PIMC.observable_sample_and_derivative) for use with [`ParameterDerivative`](@ref). Default
`false`.
"""
has_observable_derivative(::Any) = false
has_observable_derivative(::ThermodynamicEnergy) = true
has_observable_derivative(::ParticleNumber) = true
has_observable_derivative(::PairDistance) = true
has_observable_derivative(::PermutationCycles) = true
has_observable_derivative(::WindingNumber) = true
has_observable_derivative(::WindingSuperfluidFraction) = true
has_observable_derivative(::RotationalSuperfluidFraction) = true

function check_observable_derivative_support(::ThermodynamicEnergy, s::System, parameter::Parameter.T)
    if parameter == Parameter.Interaction && !has_pair_action_mixed_derivative(s.interaction)
        throw(ArgumentError("ParameterDerivative of ThermodynamicEnergy with Parameter.Interaction requires has_pair_action_mixed_derivative(s.interaction) == true"))
    end
    return nothing
end
check_observable_derivative_support(::RotationalSuperfluidFraction, s::System, parameter::Parameter.T) =
    s.action isa Chin && parameter != Parameter.ChemicalPotential &&
    throw(ArgumentError("ParameterDerivative of RotationalSuperfluidFraction under Chin is supported only for Parameter.ChemicalPotential"))
check_observable_derivative_support(obs, ::System, ::Parameter.T) =
    has_observable_derivative(obs) ||
    throw(ArgumentError("ParameterDerivative does not support observable $(typeof(obs)); implement PIMC.has_observable_derivative and PIMC.observable_sample_and_derivative"))

function observable_sample_and_derivative(::ThermodynamicEnergy, s::System, parameter::Parameter.T)
    return (thermodynamic_energy(s), 1.0, thermodynamic_energy_parameter_derivative(s, parameter), 0.0)
end

function observable_sample_and_derivative(::ParticleNumber, s::System, ::Parameter.T)
    return (Float64(nparticles(s)), 1.0, 0.0, 0.0)
end

# PairDistance numerator Σ_j c_j Σ_{p<q} |x̃_{p,j} - x̃_{q,j}|² and its exact explicit derivative
# ∂_θ (non-zero under TakahashiImada/Chin where the shifted beads x̃ depend on θ through F).
function observable_sample_and_derivative(::PairDistance, s::System, parameter::Parameter.T)
    n, dim, L, M = nparticles(s), s.dim, s.L, s.M
    denom = Float64(M * n * (n - 1) ÷ 2)
    n >= 2 || return (0.0, denom, 0.0, 0.0)
    total, dtotal = 0.0, 0.0
    if s.action isa Primitive || parameter == Parameter.ChemicalPotential
        rr_buf = s.work.pair_rr
        @inbounds for j in 1:M # bounds: j ∈ 1:M, p, q ∈ 1:n ≤ capacity
            x = observed_slice(s, j)
            w = slice_position_weight(s, j)
            for p in 1:(n - 1)
                matrix_squared_distances!(rr_buf, x, p, L, n, dim)
                for q in (p + 1):n
                    total += w * rr_buf[q]
                end
            end
        end
        return (total, denom, 0.0, 0.0)
    end
    # TakahashiImada or Chin with Parameter.Potential or Parameter.Interaction:
    # x̃_{p,j} = wrap(x_{p,j} + s_j F_{p,j}, L), s_j = (2 d_j / c_j) τ² λ,
    # ∂_θ |Δ̃_{pq}|² = 2 s_j Δ̃_{pq} ⋅ (∂_θ F_{p,j} - ∂_θ F_{q,j}).
    dF = s.work.trial
    dg = s.work.gradient
    @inbounds for j in 1:M # bounds: j ∈ 1:M, p, q ∈ 1:n ≤ capacity, a ∈ 1:dim
        c, d = action_slice_weights(s.action, j)
        shift_factor = (2 * d / c) * s.τ^2 * s.λ
        x̃ = observed_slice(s, j)
        # Compute ∂_θ F_{p,j} for all p ∈ 1:n on slice j into dF (when coupled) or on the fly
        if parameter == Parameter.Potential
            if coupled_forces(s)
                for p in 1:n
                    potential_and_gradient_parameter_derivative!(dg, s.potential, view(s.r, :, j, p))
                    for a in 1:dim
                        dF[a, p] = dg[a]
                    end
                end
            else
                # s.work.trial is empty when !coupled_forces(s); use s.work.positions_trial[:, 1, :]? No:
                # evaluate pairwise with s.work.gradient and view(s.work.hessian, :, 1) directly.
                dg2 = view(s.work.hessian, :, 1)
                for p in 1:(n - 1)
                    potential_and_gradient_parameter_derivative!(dg, s.potential, view(s.r, :, j, p))
                    for q in (p + 1):n
                        potential_and_gradient_parameter_derivative!(dg2, s.potential, view(s.r, :, j, q))
                        rr, r_df = 0.0, 0.0
                        for a in 1:dim
                            Δ = min_image(x̃[a, p] - x̃[a, q], L)
                            rr += Δ * Δ
                            r_df += Δ * (dg[a] - dg2[a])
                        end
                        total += c * rr
                        dtotal += c * 2 * shift_factor * r_df
                    end
                end
                continue
            end
        else # Parameter.Interaction
            if !coupled_forces(s)
                # Exact pair propagator under TI/Chin: force F_{p,j} = ∇V does not depend on U.
                for p in 1:(n - 1), q in (p + 1):n
                    rr = 0.0
                    for a in 1:dim
                        Δ = min_image(x̃[a, p] - x̃[a, q], L)
                        rr += Δ * Δ
                    end
                    total += c * rr
                end
                continue
            end
            for p in 1:n, a in 1:dim
                dF[a, p] = 0.0
            end
            for p in 1:(n - 1), q in (p + 1):n
                rr = squared_distance(view(s.r, :, j, p), view(s.r, :, j, q), L)
                dg_pair = pair_gradient_parameter_derivative(s.interaction, rr)
                for a in 1:dim
                    Δ = min_image(s.r[a, j, p] - s.r[a, j, q], L)
                    f = dg_pair * Δ
                    dF[a, p] += f
                    dF[a, q] -= f
                end
            end
        end
        for p in 1:(n - 1), q in (p + 1):n
            rr, r_df = 0.0, 0.0
            for a in 1:dim
                Δ = min_image(x̃[a, p] - x̃[a, q], L)
                rr += Δ * Δ
                r_df += Δ * (dF[a, p] - dF[a, q])
            end
            total += c * rr
            dtotal += c * 2 * shift_factor * r_df
        end
    end
    return (total, denom, dtotal, 0.0)
end

function observable_sample_and_derivative(c::PermutationCycles, s::System, ::Parameter.T)
    fill!(c.visited, false)
    exchanged = 0
    for p in 1:nparticles(s)
        c.visited[p] && continue
        len = 0
        q = p
        while !c.visited[q]
            c.visited[q] = true
            len += 1
            q = s.next[q]
        end
        len >= 2 && (exchanged += len)
    end
    return (Float64(exchanged), Float64(nparticles(s)), 0.0, 0.0)
end

function observable_sample_and_derivative(w::WindingNumber, s::System, ::Parameter.T)
    reach = winding_sum!(w.total, s)
    return (mean_square_winding(GlobalWinding(), w.total, s, reach), 1.0, 0.0, 0.0)
end

function observable_sample_and_derivative(f::WindingSuperfluidFraction, s::System, ::Parameter.T)
    reach = winding_sum!(f.total, s)
    square = mean_square_winding(GlobalWinding(), f.total, s, reach)
    return (s.L^2 * square, 2 * s.dim * s.λ * s.β * nparticles(s), 0.0, 0.0)
end

function observable_sample_and_derivative(::RotationalSuperfluidFraction, s::System, ::Parameter.T)
    checkbounds(s.r, 1:2, :, :)
    if s.action isa Chin
        links, area, radii, shift_diff = 0.0, 0.0, 0.0, 0.0
        for j in 1:s.M
            x̃ = observed_slice(s, j)
            c = slice_position_weight(s, j)
            @inbounds for p in 1:nparticles(s) # bounds: coordinates 1:2 checked above; p ∈ 1:N, j ∈ 1:M
                x, y, Δx, Δy = plane_link(s, p, j)
                r̃² = x̃[1, p]^2 + x̃[2, p]^2
                links += Δx^2 + Δy^2
                area += x * Δy - y * Δx
                radii += c * r̃²
                shift_diff += c * r̃² - (x^2 + y^2)
            end
        end
        area /= 2
        return (links / (4 * s.λ * s.M) + shift_diff / (2 * s.λ * s.M) + area^2 / (s.λ^2 * s.β), radii / (2 * s.λ * s.M), 0.0, 0.0)
    end
    links, area, radii = 0.0, 0.0, 0.0
    @inbounds for p in 1:nparticles(s), j in 1:s.M # bounds: coordinates 1:2 checked above; p ∈ 1:N, j ∈ 1:M
        x, y, Δx, Δy = plane_link(s, p, j)
        links += Δx^2 + Δy^2
        area += x * Δy - y * Δx
        radii += x^2 + y^2
    end
    area /= 2
    return (links / (4 * s.λ * s.M) + area^2 / (s.λ^2 * s.β), radii / (2 * s.λ * s.M), 0.0, 0.0)
end

"""
    ParameterDerivative(s, observable; parameter = Parameter.Interaction)

Exact finite-`M` derivative ∂⟨O⟩/∂θ of the expectation value of a scalar `observable`
(such as [`ThermodynamicEnergy`](@ref), [`ParticleNumber`](@ref), [`PairDistance`](@ref),
[`PermutationCycles`](@ref), [`WindingNumber`](@ref), [`WindingSuperfluidFraction`](@ref),
or [`RotationalSuperfluidFraction`](@ref)) with respect to `parameter` ([`Parameter`](@ref)):

    ∂_θ (⟨A⟩ / ⟨B⟩) = ⟨∂_θ A - A ∂_θ S⟩ / ⟨B⟩ - (⟨A⟩ / ⟨B⟩²) ⟨∂_θ B - B ∂_θ S⟩,

which reduces to `⟨∂_θ O⟩ - Cov(O, ∂_θ S)` for direct observables (`B = 1`). Samples are
accumulated into a 4-channel [`HistogramAccumulator`](@ref) and read by `estimate(d)` via
the delete-one-block jackknife, giving both autocorrelation-corrected errors and O(1/k)
bias removal for the covariance product. `observable` is owned by `ParameterDerivative`
(its internal accumulators are not modified); pass a fresh instance if you also measure the
observable itself. Throws an `ArgumentError` at construction if `s`, `observable`, or
`parameter` are incompatible.
"""
struct ParameterDerivative{O, H <: HistogramAccumulator}
    parameter::Parameter.T
    observable::O
    moments::H
end

function ParameterDerivative(s::System, observable; parameter::Parameter.T = Parameter.Interaction)
    d = ParameterDerivative(parameter, observable, HistogramAccumulator(4))
    check_observable(d, s)
    return d
end

function check_observable(d::ParameterDerivative, s::System)
    check_parameter_support(s, d.parameter)
    check_observable(d.observable, s)
    check_observable_derivative_support(d.observable, s, d.parameter)
    return nothing
end

function observe!(d::ParameterDerivative, s::System)
    D = action_parameter_derivative(s, d.parameter)
    A, B, dA, dB = observable_sample_and_derivative(d.observable, s, d.parameter)
    add_numerator!(d.moments, 1, dA - A * D)
    add_numerator!(d.moments, 2, A)
    add_numerator!(d.moments, 3, dB - B * D)
    add_numerator!(d.moments, 4, B)
    add_denominator!(d.moments, 1, 1.0)
    end_sample!(d.moments)
    return nothing
end

function estimate(d::ParameterDerivative)
    return jackknife(d.moments) do R
        R[4] == 0.0 && throw(ArgumentError("the mean of the denominator is zero"))
        return R[1] / R[4] - R[2] * R[3] / R[4]^2
    end
end

sample_count(d::ParameterDerivative) = length(d.moments)
