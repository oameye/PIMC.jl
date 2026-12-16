"""
    observe!(o, s::System)

Accumulate one sample of observable `o` from the current configuration of `s`.
[`measure!`](@ref) calls it for every observable it is given. A user-defined observable is a
type with a method of this function.
"""
function observe! end

"""
Throw an `ArgumentError` unless observable `o`, built for one system, fits `s`. Observables
that size buffers from their system implement it; [`measure!`](@ref) calls it once.
"""
check_observable(o, s::System) = nothing

# Estimators per particle or per pair (docs/derivations.md §12.9). Each sample is a pair
# (a, b), with b a function of N, and the estimate is ⟨a⟩/⟨b⟩. In the canonical ensemble b is
# fixed, so the ratio of the means is the mean of the per-sample ratios a/b, which a
# `BinningAccumulator` takes. In the grand-canonical ensemble a `RatioAccumulator` takes the
# two series and divides their means. The ensemble type selects the accumulator.

"""Type of the accumulator of an estimator ⟨a⟩/⟨b⟩ whose denominator b depends on the particle number."""
per_particle_accumulator_type(::Canonical) = BinningAccumulator
per_particle_accumulator_type(::GrandCanonical) = RatioAccumulator

"""Accumulator of an estimator ⟨a⟩/⟨b⟩ in ensemble `e`."""
per_particle_accumulator(e::AbstractEnsemble) = per_particle_accumulator_type(e)()

"""Add the sample (a, b) to an accumulator of `per_particle_accumulator`."""
push_ratio!(acc::BinningAccumulator, a::Float64, b::Float64) = push!(acc, a / b)
push_ratio!(acc::RatioAccumulator, a::Float64, b::Float64) = push!(acc, a, b)

"""Whether `acc` is the accumulator that `per_particle_accumulator` gives for the ensemble of `s`."""
fits_ensemble(acc, s::System) = acc isa per_particle_accumulator_type(s.ensemble)

"""
    ThermodynamicEnergy(s)

Thermodynamic energy estimator, -∂ ln Z/∂β at fixed M:
E = dN/2τ - Σ⟨|Δx|²⟩/(4λτ²M) + ΣV/M - Σ ∂τ ln ρ_pair/M,
summed over all links, beads and pair links. ⟨|Δx|²⟩ is the squared length of a link
averaged over its periodic images with the weight of the free propagator on the torus; it
is the squared minimum-image distance unless one time step can carry a particle half way
across the box. Under the [`TakahashiImada`](@ref) action V is replaced by
∂(τW)/∂τ = V + (τ²λ/4)|∇V|², and with a pair potential the squared total force on every
particle replaces |∇V|² (summed over the particles of a slice). `estimate(e)` returns the mean and its
autocorrelation-corrected error.
"""
struct ThermodynamicEnergy{A <: BinningAccumulator}
    acc::A
end
ThermodynamicEnergy(::System) = ThermodynamicEnergy(BinningAccumulator())

"""
    VirialEnergy(s)

Virial energy estimator E = (1/M) Σ [V + x·∇V/2] + pair virial term - Σ X/(4λτ²M),
valid for systems confined by the external potential. A primitive pair potential contributes
`(1/M) Σ_pairs [U + r·∇U/2]`; an exact pair propagator contributes its link virial at
each pair link, divided by M. X is the part of the squared length
of a link that its other periodic images add and its virial does not contain; it vanishes
unless one time step can carry a particle half way across the box. The estimator rests on a
density that vanishes at the faces of the box; a cloud that reaches them adds a boundary
term of order L n(L/2)/2τ per face that it does not contain. Throws an `ArgumentError`
unless the potential of `s` confines ([`is_confining`](@ref PathIntegralMonteCarlo.is_confining): `HarmonicTrap`),
the half side L/2 is at least six thermal cloud sizes of one particle
([`cloud_size`](@ref PathIntegralMonteCarlo.cloud_size), which the potential must implement), and the
interaction has a virial term ([`has_virial`](@ref PathIntegralMonteCarlo.has_virial)). A primitive pair
potential contributes a bead term; an exact pair propagator may contribute a link term via
[`pair_action_virial`](@ref PathIntegralMonteCarlo.pair_action_virial). The bound on the box is necessary, not
sufficient: a repulsive interaction widens the cloud. Under the [`TakahashiImada`](@ref) action the bead
term is V + (τ²λ/4)|∇V|² + x·∇V/2 + (τ²λ/12) x·H∇V with H the Hessian of V
([`hessian!`](@ref PathIntegralMonteCarlo.hessian!), which the potential must declare with
[`has_hessian`](@ref PathIntegralMonteCarlo.has_hessian)), which makes it fourth order like
[`ThermodynamicEnergy`](@ref). With a pair potential (the forces are then coupled) the bead term above is
replaced by V + x·∇V/2, and every slice adds, in its place,
(τ²λ/12) (3 Σ_p |F_p|² + Σ_p x_p·H_V(x_p) F_p + Σ_{p<q} U″(r_pq) r_pq·(F_p - F_q)) with the total
forces F_p, which needs [`pair_hessian`](@ref PathIntegralMonteCarlo.pair_hessian) of the interaction
([`has_hessian`](@ref PathIntegralMonteCarlo.has_hessian)) at a cost of N(N - 1)/2 pair Hessians per slice.
"""
struct VirialEnergy{A <: BinningAccumulator}
    acc::A
end

function VirialEnergy(s::System)
    e = VirialEnergy(BinningAccumulator())
    check_observable(e, s)
    return e
end

"""
    CentroidVirialEnergy(s; window = 0)

Centroid virial energy estimator, valid in both periodic boxes and confining potentials,
with bosonic permutations and winding.

With the default `window = 0` (the full permutation cycle),

    E = dK/(2β) - Σ_C |W_C L|²/(4λβ² l_C)
        + (1/M) Σ_{p,j} [V(r_{p,j}) + δR_{p,j}·∇V(r_{p,j})/2]
        + (1/M) Σ_{j, p<q} [U(r_{pq,j}) + (δR_{p,j} - δR_{q,j})·∇U(r_{pq,j})/2],

where the permutation decomposes into `K` cycles `C` of `l_C` particles (`L_C = l_C M` beads)
with integer winding vectors `W_C`, and `δR_{p,j} = u_{p,j} - ū_C` is the deviation of bead
`(p, j)` from the centroid of its unwrapped Brownian-bridge fluctuation `u_k = R_k - R_0 - (k/L_C) W_C L`.

With a positive `window = W` (`1 ≤ W ≤ M`), each bead's reference point is instead the
centroid of the `W`-slice window along its worldline (following permutations),
`δR_{p,j}^{(W)} = R_{p,j} - (1/W) Σ_{m=0}^{W-1} R_{p,j+m}`, and the kinetic term becomes
`dN/(2Wτ) - Σ_{p,j} (R_{p,j+W} - R_{p,j})·(R_{p,j+1} - R_{p,j}) / (4λWτ²M)`.
This interpolates continuously between [`ThermodynamicEnergy`](@ref) (`window = 1`, where
`δR = 0`) and a per-particle `M`-slice centroid (`window = M`), bounding the thermal spread
of `δR` even on long bosonic exchange cycles.

Because the kinetic energy cancels without scaling coordinates across the box boundary,
`CentroidVirialEnergy` removes the `O(M)` variance growth of [`ThermodynamicEnergy`](@ref)
in periodic systems ([`NoPotential`](@ref), [`OpticalLattice`](@ref)) as well as in traps,
without requiring confinement or a large cloud margin.

Throws an `ArgumentError` unless `window` is `0` or in `1:M`, the box side satisfies
`L ≥ 8√(2λτ)` (so single-link periodic images have negligible weight), the external
potential implements its gradient ([`has_gradient`](@ref PathIntegralMonteCarlo.has_gradient)), and the
interaction is either absent, a smooth primitive pair potential implementing
[`pair_gradient`](@ref PathIntegralMonteCarlo.pair_gradient) ([`has_gradient`](@ref PathIntegralMonteCarlo.has_gradient)), or
an exact pair propagator implementing [`pair_action_gradients`](@ref PathIntegralMonteCarlo.pair_action_gradients)
([`has_pair_action_gradients`](@ref PathIntegralMonteCarlo.has_pair_action_gradients)) whose pair action
vanishes continuously at its outer cutoff `rmax`. For an exact pair propagator, each pair
link `(r, r′)` contributes `-∂τ u - (∇ᵣ u · δr + ∇ᵣ′ u · δr′)/(2τ)`. Under the
[`TakahashiImada`](@ref) action, the
bead term adds `(τ²λ/4)|∇V|² + (τ²λ/12) δR·H_V∇V` (requiring [`has_hessian`](@ref PathIntegralMonteCarlo.has_hessian)),
and with coupled pair forces every slice adds the total-force scaling derivative using
`δR` and both [`pair_gradient`](@ref PathIntegralMonteCarlo.pair_gradient) and [`pair_hessian`](@ref PathIntegralMonteCarlo.pair_hessian).
"""
struct CentroidVirialEnergy{A <: BinningAccumulator, B <: AbstractArray{Bool}, F3 <: AbstractArray{Float64}, F1 <: AbstractArray{Float64}}
    acc::A
    visited::B
    delta::F3
    pos::F1
    mean_u::F1
    window::Int
end

function CentroidVirialEnergy(s::System; window::Integer = 0)
    w = Int(window)
    cap = capacity(s)
    e = CentroidVirialEnergy(
        BinningAccumulator(),
        fill(false, cap),
        zeros(s.dim, s.M, cap),
        zeros(s.dim),
        zeros(s.dim),
        w,
    )
    check_observable(e, s)
    return e
end

estimate(e::ThermodynamicEnergy) = estimate(e.acc)
estimate(e::VirialEnergy) = estimate(e.acc)
estimate(e::CentroidVirialEnergy) = estimate(e.acc)

observe!(e::ThermodynamicEnergy, s::System) = (push!(e.acc, thermodynamic_energy(s)); nothing)

# Half box side, in single-particle cloud sizes, that an estimator derived for a cloud away
# from the box faces requires. A Gaussian cloud has the relative density exp(-18) there.
const CLOUD_MARGIN = 6.0

"""
Throw an `ArgumentError` unless the potential of `s` confines and the thermal cloud of one
particle stays `CLOUD_MARGIN` sizes away from the faces of the box, which `estimator` needs.
"""
function check_cloud_in_box(s::System, estimator::String)
    is_confining(s.potential) || throw(ArgumentError("the $estimator needs a confining potential (is_confining is false)"))
    size = cloud_size(s.potential, s.λ, s.β)
    isfinite(size) || throw(ArgumentError("the $estimator needs cloud_size of the potential, to compare the cloud with the box"))
    s.L / 2 >= CLOUD_MARGIN * size ||
        throw(ArgumentError("the box is too small for the $estimator: L/2 = $(s.L / 2) is below $CLOUD_MARGIN cloud sizes of $size, so the cloud reaches the faces of the box"))
    return nothing
end

function check_observable(::VirialEnergy, s::System)
    check_cloud_in_box(s, "virial estimator")
    check_virial(s.action, s.potential, s.interaction)
    has_virial(s.interaction) || throw(ArgumentError("the interaction has no pair virial (has_virial is false)"))
    check_virial_boundary(s.interaction)
    return nothing
end

function check_observable(e::CentroidVirialEnergy, s::System)
    s.action isa Chin && throw(ArgumentError("the centroid virial estimator is not supported for the Chin action; use ThermodynamicEnergy or VirialEnergy"))
    (e.window == 0 || 1 <= e.window <= s.M) ||
        throw(ArgumentError("CentroidVirialEnergy window must be 0 (full cycle) or in 1:$(s.M), got $(e.window)"))
    size(e.delta, 1) == s.dim && size(e.delta, 2) == s.M && size(e.delta, 3) >= capacity(s) &&
        length(e.visited) >= capacity(s) && length(e.pos) == s.dim && length(e.mean_u) == s.dim ||
        throw(ArgumentError("CentroidVirialEnergy was built for a different dimension, bead count or capacity"))
    Lmin = PAIR_PROPAGATOR_BOX * sqrt(2 * s.λ * s.τ)
    s.L >= Lmin || throw(ArgumentError("the box side L = $(s.L) is too small for the centroid virial estimator at τ = $(s.τ): L must be at least $(PAIR_PROPAGATOR_BOX)√(2λτ) = $Lmin"))
    has_gradient(s.potential) || throw(ArgumentError("the centroid virial estimator needs the gradient of the potential (has_gradient is false)"))
    !interacting(s.interaction) || has_gradient(s.interaction) || has_vector_gradient(s.interaction) || has_pair_action_gradients(s.interaction) ||
        throw(ArgumentError("the centroid virial estimator needs a smooth primitive pair potential with pair_gradient (has_gradient is false), an anisotropic interaction with pair_value_and_gradient_vec (has_vector_gradient is false), or an exact pair propagator with pair_action_gradients (has_pair_action_gradients is false)"))
    check_virial_boundary(s.interaction)
    check_virial(s.action, s.potential, s.interaction)
    return nothing
end

observe!(e::VirialEnergy, s::System) = (push!(e.acc, virial_energy(s)); nothing)
observe!(e::CentroidVirialEnergy, s::System) = (push!(e.acc, centroid_virial_energy(e, s)); nothing)

# ∂(τ·bead_potential)/∂τ at bead j of particle p: V for the primitive action, from the cache,
# and V + (τ²λ/4)|∇V|² for Takahashi-Imada, from one evaluation of V and ∇V. With coupled
# forces the bead holds V alone and `force_energy` adds the squared forces of the slices.
Base.@propagate_inbounds energy_potential(::Primitive, s::System, j::Int, p::Int) = s.pot[j, p]
function energy_potential(::TakahashiImada, s::System, j::Int, p::Int)
    coupled_forces(s) && return s.pot[j, p]
    v = potential_and_gradient!(s.work.gradient, s.potential, view(s.r, :, j, p))
    return v + interaction_self_energy(s.interaction) + s.τ^2 * s.λ / 4 * sum_abs2(s.work.gradient)
end

# ∂(τ U_j)/∂τ for Chin (docs/derivations.md §23): c V + 3 d τ²λ|∇V|² with the weights of slice j.
# With coupled forces the bead holds c V alone and `force_energy` adds the squared forces.
function energy_potential(a::Chin, s::System, j::Int, p::Int)
    coupled_forces(s) && return s.pot[j, p]
    c, d = slice_weights(a, j)
    v = potential_and_gradient!(s.work.gradient, s.potential, view(s.r, :, j, p))
    return c * (v + interaction_self_energy(s.interaction)) + 3d * s.τ^2 * s.λ * sum_abs2(s.work.gradient)
end

# The bead term of the virial estimator (docs/derivations.md §9 and §17): V + x·∇V/2 for the
# primitive action, and V + (τ²λ/4)|g|² + x·g/2 + (τ²λ/12) x·Hg for Takahashi-Imada, with
# g = ∇V and H the Hessian of V at the bead.
Base.@propagate_inbounds virial_potential(::Primitive, s::System, j::Int, p::Int) =
    s.pot[j, p] + virial(s.potential, view(s.r, :, j, p)) / 2
function virial_potential(::TakahashiImada, s::System, j::Int, p::Int)
    coupled_forces(s) && return s.pot[j, p] + virial(s.potential, view(s.r, :, j, p)) / 2
    x, g, H = view(s.r, :, j, p), s.work.gradient, s.work.hessian
    v = potential_and_gradient!(g, s.potential, x)
    hessian!(H, s.potential, x)
    c = s.τ^2 * s.λ / 12
    G, xg, xHg = 0.0, 0.0, 0.0
    for a in eachindex(g, x)
        G += g[a]^2
        xg += x[a] * g[a]
        for b in eachindex(g)
            xHg += x[a] * H[a, b] * g[b]
        end
    end
    return v + interaction_self_energy(s.interaction) + 3c * G + xg / 2 + c * xHg
end

# The bead term of the virial estimator for Chin (docs/derivations.md §23): the thermodynamic
# term c V + 3 d τ²λ G plus x·∇U_j/2 = c x·g/2 + d τ²λ x·Hg, with g = ∇V, G = |g|² and H the Hessian.
function virial_potential(a::Chin, s::System, j::Int, p::Int)
    c, d = slice_weights(a, j)
    coupled_forces(s) && return s.pot[j, p] + c * virial(s.potential, view(s.r, :, j, p)) / 2
    x, g, H = view(s.r, :, j, p), s.work.gradient, s.work.hessian
    v = potential_and_gradient!(g, s.potential, x)
    hessian!(H, s.potential, x)
    G, xg, xHg = 0.0, 0.0, 0.0
    for i in eachindex(g, x)
        G += g[i]^2
        xg += x[i] * g[i]
        for k in eachindex(g)
            xHg += x[i] * H[i, k] * g[k]
        end
    end
    return c * (v + interaction_self_energy(s.interaction)) + 3d * s.τ^2 * s.λ * G + c * xg / 2 + d * s.τ^2 * s.λ * xHg
end

# Σ_j ∂(τ · d_j τ²λ Σ_p |F_p|²)/∂τ = Σ_j 3 d_j τ²λ Σ_p |F_p|², the force term of the
# thermodynamic energy with a pair potential; zero otherwise.
function force_energy(s::System)
    coupled_forces(s) || return 0.0
    total = 0.0
    if s.action isa Chin
        for j in 1:s.M
            total += 3 * last(slice_weights(s.action, j)) * force_sum(s, j)
        end
        return s.τ^2 * s.λ * total
    end
    for j in 1:s.M
        total += force_sum(s, j)
    end
    return s.τ^2 * s.λ / 4 * total
end

"""
Weight of slice `j` in a position observable: 1 for [`Primitive`](@ref) and
[`TakahashiImada`](@ref), and c_j (2/3 on odd slices, 4/3 on even) for [`Chin`](@ref).
"""
slice_position_weight(s::System, j::Int) = slice_position_weight(s.action, j)
slice_position_weight(::AbstractAction, ::Int) = 1.0
slice_position_weight(a::Chin, j::Int) = first(slice_weights(a, j))

"""
The beads of slice `j` as a position observable reads them, a `dim × capacity` array whose
columns 1..N are the present particles: the beads themselves for [`Primitive`](@ref),
x + (τ²λ/6)∇V(x) for [`TakahashiImada`](@ref), and x + (2 d_j / c_j) τ²λ ∇V(x) for
[`Chin`](@ref), wrapped into the box, at which a function of the positions is fourth order;
with a pair potential the gradient is the total force on the bead. The result of the shifted
forms is a buffer of the system, valid until the next call.
"""
Base.@propagate_inbounds observed_slice(s::System, j::Int) = observed_slice(s.action, s, j)
Base.@propagate_inbounds observed_slice(::Primitive, s::System, j::Int) = view(s.r, :, j, :)
function observed_slice(::TakahashiImada, s::System, j::Int)
    checkbounds(s.r, :, j, :)
    x̃, g = s.work.slice, s.work.gradient
    c = s.τ^2 * s.λ / 6
    if coupled_forces(s)
        load_forces!(s, j)
        F = s.work.forces
        @inbounds for p in 1:nparticles(s), d in 1:s.dim # bounds: the check above; x̃ and F are dim × capacity
            x̃[d, p] = wrap(s.r[d, j, p] + c * F[d, p], s.L)
        end
        return x̃
    end
    @inbounds for p in 1:nparticles(s) # bounds: the check above and the System shape invariant
        potential_and_gradient!(g, s.potential, view(s.r, :, j, p))
        for d in 1:s.dim
            x̃[d, p] = wrap(s.r[d, j, p] + c * g[d], s.L)
        end
    end
    return x̃
end
function observed_slice(a::Chin, s::System, j::Int)
    checkbounds(s.r, :, j, :)
    x̃, g = s.work.slice, s.work.gradient
    c, d = slice_weights(a, j)
    shift = (2d / c) * s.τ^2 * s.λ
    if coupled_forces(s)
        load_forces!(s, j)
        F = s.work.forces
        @inbounds for p in 1:nparticles(s), i in 1:s.dim # bounds: the check above; x̃ and F are dim × capacity
            x̃[i, p] = wrap(s.r[i, j, p] + shift * F[i, p], s.L)
        end
        return x̃
    end
    @inbounds for p in 1:nparticles(s) # bounds: the check above and the System shape invariant
        potential_and_gradient!(g, s.potential, view(s.r, :, j, p))
        for i in 1:s.dim
            x̃[i, p] = wrap(s.r[i, j, p] + shift * g[i], s.L)
        end
    end
    return x̃
end

# The force term of the virial estimator with a pair potential (docs/derivations.md §17, §23):
# τ²λ Σ_j d_j [3 Σ_p |F_p|² + Q_j], with the scaling derivative Q_j of half the squared forces
# of slice j. Zero otherwise.
function force_virial(s::System)
    coupled_forces(s) || return 0.0
    total = 0.0
    if s.action isa Chin
        for j in 1:s.M
            total += last(slice_weights(s.action, j)) * (3 * load_forces!(s, j) + slice_force_scaling(s))
        end
        return s.τ^2 * s.λ * total
    end
    for j in 1:s.M
        total += 3 * load_forces!(s, j) + slice_force_scaling(s)
    end
    return s.τ^2 * s.λ / 12 * total
end

# Q of the slice that `load_forces!` has loaded.
function slice_force_scaling(s::System)
    x, F, present, H = s.work.trial, s.work.forces, s.work.present, s.work.hessian
    n, L, dim = nparticles(s), s.L, s.dim
    Q = 0.0
    # bounds: p, q ∈ 1:N ⊆ 1:capacity, a, b, d ∈ 1:dim, and the buffers are dim × capacity,
    # capacity and dim × dim by the System shape invariant
    @inbounds for p in 1:n
        present[p] || continue
        hessian!(H, s.potential, view(x, :, p))
        for a in 1:dim, b in 1:dim
            Q += x[a, p] * H[a, b] * F[b, p]
        end
    end
    if cells_active(s)
        jc = centre_slice(s)
        near = s.work.near
        # bounds: see above; near[1:nnear[]] ⊆ 1:N ⊆ 1:capacity
        @inbounds for p in 1:(n - 1)
            present[p] || continue
            mark_within!(s, view(s.r, :, jc, p), s.radius[p])
            for k in 1:s.work.nnear[]
                q = near[k]
                (q > p && present[q]) || continue
                rr, rF = 0.0, 0.0
                for d in 1:dim
                    Δ = min_image(x[d, p] - x[d, q], L)
                    rr += Δ^2
                    rF += Δ * (F[d, p] - F[d, q])
                end
                Q += pair_hessian(s.interaction, rr) * rF
            end
        end
    else
        # bounds: p, q ∈ 1:n ≤ capacity, d ∈ 1:dim on x, present, F by the System shape invariant
        @inbounds for p in 1:(n - 1)
            present[p] || continue
            for q in (p + 1):n
                present[q] || continue
                rr, rF = 0.0, 0.0
                for d in 1:dim
                    Δ = min_image(x[d, p] - x[d, q], L)
                    rr += Δ^2
                    rF += Δ * (F[d, p] - F[d, q])
                end
                Q += pair_hessian(s.interaction, rr) * rF
            end
        end
    end
    return Q
end

"""
`total` plus the τ-derivative of the pair action of every link of particle p against the link of
particle q on its slice. With bead terms the term of the bead pair that two consecutive links
share is evaluated once; the pair of beads that the link from slice M ends on belongs to the
next particles of the permutation and is evaluated with it.
"""
@inline function add_worldline_derivatives_dim(
        s::System, sx::AbstractVector{Float64}, sy::AbstractVector{Float64}, sz::AbstractVector{Float64},
        rr_buf::AbstractVector{Float64}, p::Int, q::Int, total::Float64, ::Val{D},
    ) where {D}
    U, r, L, M = s.interaction, s.r, s.L, s.M
    checkbounds(rr_buf, 1:M)
    checkbounds(sx, 1:M)
    D >= 2 && checkbounds(sy, 1:M)
    D >= 3 && checkbounds(sz, 1:M)
    checkbounds(r, 1:D, 1:M, p)
    checkbounds(r, 1:D, 1:M, q)
    # bounds: buffers and r indices checked above for j, j + 1 ∈ 1:M and p, q
    @inbounds for j in 1:(M - 1)
        rr, rr′, dd = worldline_link_geometry(U, sx, sy, sz, rr_buf, r, p, r, q, j, L, Val(D))
        total += slice_pair_action_derivative(s, rr, rr′, dd, j)
    end
    return total
end

function add_worldline_derivatives(
        s::System, sx::AbstractVector{Float64}, sy::AbstractVector{Float64}, sz::AbstractVector{Float64},
        rr_buf::AbstractVector{Float64}, p::Int, q::Int, total::Float64,
    )
    s.dim == 3 && return add_worldline_derivatives_dim(s, sx, sy, sz, rr_buf, p, q, total, Val(3))
    s.dim == 2 && return add_worldline_derivatives_dim(s, sx, sy, sz, rr_buf, p, q, total, Val(2))
    return add_worldline_derivatives_dim(s, sx, sy, sz, rr_buf, p, q, total, Val(1))
end

function add_pair_derivatives(s::System, p::Int, q::Int, total::Float64)
    U, M, dim = s.interaction, s.M, s.dim
    rr_buf = s.work.pair_rr
    # bounds: p, q ∈ 1:N and j ∈ 1:M under the System shape invariant
    if has_bead_terms(U)
        if is_anisotropic(U)
            g = @inbounds bead_term_at(U, view(s.r, :, 1, p), view(s.r, :, 1, q), s.L)
            @inbounds for j in 1:(M - 1)
                g′ = bead_term_at(U, view(s.r, :, j + 1, p), view(s.r, :, j + 1, q), s.L)
                total += slice_bead_pair_action_derivative(s, g, g′, j)
                g = g′
            end
            p′, q′ = @inbounds s.next[p], s.next[q]
            g′ = @inbounds bead_term_at(U, view(s.r, :, 1, p′), view(s.r, :, 1, q′), s.L)
            return total + slice_bead_pair_action_derivative(s, g, g′, M)
        end
        worldline_squared_distances!(rr_buf, s.r, p, s.r, q, s.L, M, dim)
        g = @inbounds bead_term(U, rr_buf[1])
        @inbounds for j in 1:(M - 1)
            g′ = bead_term(U, rr_buf[j + 1])
            total += slice_bead_pair_action_derivative(s, g, g′, j)
            g = g′
        end
        p′, q′ = @inbounds s.next[p], s.next[q]
        g′ = @inbounds bead_term(U, squared_distance(view(s.r, :, 1, p′), view(s.r, :, 1, q′), s.L))
        return total + slice_bead_pair_action_derivative(s, g, g′, M)
    end
    if dim <= 3
        sx, sy, sz = s.work.pair_sep
        worldline_separations!(sx, sy, sz, rr_buf, s.r, p, s.r, q, s.L, M, dim)
        total = add_worldline_derivatives(s, sx, sy, sz, rr_buf, p, q, total)
        p′, q′ = @inbounds s.next[p], s.next[q]
        rr, rr′, dd = @inbounds link_geometry(
            U, view(s.r, :, M, p), view(s.r, :, 1, p′), view(s.r, :, M, q), view(s.r, :, 1, q′), NoShift(), s.L,
        )
        return total + slice_pair_action_derivative(s, rr, rr′, dd, M)
    end
    @inbounds for j in 1:M
        p′, j′ = successor(s, p, j)
        q′, _ = successor(s, q, j)
        rr, rr′, dd = link_geometry(
            U, view(s.r, :, j, p), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), NoShift(), s.L,
        )
        total += slice_pair_action_derivative(s, rr, rr′, dd, j)
    end
    return total
end

function thermodynamic_energy(s::System)
    kinetic, reach, pot = 0.0, 0.0, 0.0
    # bounds: here and below, p, q ∈ 1:N and j ∈ 1:M under the System shape invariant
    @inbounds for p in 1:nparticles(s), j in 1:s.M
        p′, j′ = successor(s, p, j)
        rr, far = squared_distance_and_reach(view(s.r, :, j′, p′), view(s.r, :, j, p), s.L)
        kinetic += rr
        reach = ifelse(far > reach, far, reach) # as in squared_distance_and_reach
        pot += energy_potential(s.action, s, j, p)
    end
    # the links are longer than their minimum image when another image has weight
    images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ)) || (kinetic = link_image_sums(s)[1])
    pot += force_energy(s)
    pair = 0.0
    if interacting(s.interaction)
        if cells_active(s)
            jc = centre_slice(s)
            near = s.work.near
            @inbounds for p in 1:(nparticles(s) - 1) # bounds: see above; near[1:nnear[]] ⊆ 1:N
                mark_within!(s, view(s.r, :, jc, p), s.radius[p])
                for k in 1:s.work.nnear[]
                    q = near[k]
                    q > p || continue
                    pair = add_pair_derivatives(s, p, q, pair)
                end
            end
        else
            @inbounds for p in 1:(nparticles(s) - 1), q in (p + 1):nparticles(s) # bounds: see above
                apart(s, p, q, 0.0) && continue
                pair = add_pair_derivatives(s, p, q, pair)
            end
        end
    end
    return s.dim * nparticles(s) / (2s.τ) - kinetic / (4 * s.λ * s.τ^2 * s.M) + pot / s.M - pair / s.M
end

"""
Σ over the links of their image sums under the torus propagator (`link_image_moments`):
the mean squared length, for the thermodynamic energy, and the excess over the virial of the
links, for the virial energy, in a box that one link can cross.
"""
function link_image_sums(s::System)
    square, excess = 0.0, 0.0
    @inbounds for p in 1:nparticles(s), j in 1:s.M # bounds: p ∈ 1:N and j ∈ 1:M under the System shape invariant
        p′, j′ = successor(s, p, j)
        rr, ex = link_image_moments(view(s.r, :, j′, p′), view(s.r, :, j, p), s.L, s.λ, s.τ)
        square += rr
        excess += ex
    end
    return square, excess
end

function add_pair_virials(s::System, p::Int, q::Int, total::Float64)
    U = s.interaction
    # bounds: p, q ∈ 1:N and j ∈ 1:M under the System shape invariant
    if has_pair_action_virial(U)
        @inbounds for j in 1:s.M
            p′, j′ = successor(s, p, j)
            q′, _ = successor(s, q, j)
            rr, rr′, dd = link_geometry(
                U, view(s.r, :, j, p), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), NoShift(), s.L,
            )
            total += pair_action_virial(U, rr, rr′, dd, s.τ, s.λ)
        end
    else
        # bounds: p, q ∈ 1:N and j ∈ 1:s.M under the System shape invariant
        @inbounds for j in 1:s.M
            total += slice_position_weight(s, j) * pair_virial(U, squared_distance(view(s.r, :, j, p), view(s.r, :, j, q), s.L))
        end
    end
    return total
end

function virial_energy(s::System)
    total, reach = 0.0, 0.0
    # bounds: here and below, p, q ∈ 1:N and j ∈ 1:M under the System shape invariant
    @inbounds for p in 1:nparticles(s), j in 1:s.M
        total += virial_potential(s.action, s, j, p)
        p′, j′ = successor(s, p, j)
        _, far = squared_distance_and_reach(view(s.r, :, j′, p′), view(s.r, :, j, p), s.L)
        reach = ifelse(far > reach, far, reach)
    end
    if interacting(s.interaction)
        if cells_active(s)
            jc = centre_slice(s)
            near = s.work.near
            @inbounds for p in 1:(nparticles(s) - 1) # bounds: see above; near[1:nnear[]] ⊆ 1:N
                mark_within!(s, view(s.r, :, jc, p), s.radius[p])
                for k in 1:s.work.nnear[]
                    q = near[k]
                    q > p || continue
                    total = add_pair_virials(s, p, q, total)
                end
            end
        else
            @inbounds for p in 1:(nparticles(s) - 1), q in (p + 1):nparticles(s) # bounds: see above
                apart(s, p, q, 0.0) && continue
                total = add_pair_virials(s, p, q, total)
            end
        end
    end
    total += force_virial(s)
    # the virial of a link that another image can take falls short of its squared length
    excess = images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ)) ? 0.0 : link_image_sums(s)[2]
    return total / s.M - excess / (4 * s.λ * s.τ^2 * s.M)
end

# The bead term of the centroid virial estimator (docs/derivations.md §9.1):
# V + δR·∇V/2 for Primitive, and V + (τ²λ/4)|g|² + δR·g/2 + (τ²λ/12) δR·Hg for Takahashi-Imada.
function centroid_virial_potential(::Primitive, s::System, delta::AbstractArray{Float64, 3}, j::Int, p::Int)
    g = s.work.gradient
    v = potential_and_gradient!(g, s.potential, view(s.r, :, j, p))
    dg = 0.0
    @inbounds for d in 1:s.dim # bounds: delta is dim × M × capacity, g has length dim
        dg += delta[d, j, p] * g[d]
    end
    return v + dg / 2
end

function centroid_virial_potential(::TakahashiImada, s::System, delta::AbstractArray{Float64, 3}, j::Int, p::Int)
    g = s.work.gradient
    x = view(s.r, :, j, p)
    v = potential_and_gradient!(g, s.potential, x)
    if coupled_forces(s)
        dg = 0.0
        @inbounds for d in 1:s.dim # bounds: delta is dim × M × capacity, g has length dim
            dg += delta[d, j, p] * g[d]
        end
        return v + dg / 2
    end
    H = s.work.hessian
    hessian!(H, s.potential, x)
    c = s.τ^2 * s.λ / 12
    G, dg, dHg = 0.0, 0.0, 0.0
    @inbounds for a in 1:s.dim # bounds: delta is dim × M × capacity, g has length dim, H is dim × dim
        ga = g[a]
        da = delta[a, j, p]
        G += ga^2
        dg += da * ga
        for b in 1:s.dim
            dHg += da * H[a, b] * g[b]
        end
    end
    return v + 3c * G + dg / 2 + c * dHg
end

# The force term of the centroid virial estimator under Takahashi-Imada with a pair potential:
# (τ²λ/12) Σ_j [3 Σ_p |F_p|² + Q_j], with Q_j the scaling derivative along δR.
function centroid_force_virial(s::System, delta::AbstractArray{Float64, 3})
    coupled_forces(s) || return 0.0
    total = 0.0
    for j in 1:s.M
        total += 3 * load_forces!(s, j) + centroid_slice_force_scaling(s, delta, j)
    end
    return s.τ^2 * s.λ / 12 * total
end

# Q of slice j that `load_forces!` has loaded, using centroid displacements `delta[:, j, :]`.
function centroid_slice_force_scaling(s::System, delta::AbstractArray{Float64, 3}, j::Int)
    x, F, present, H = s.work.trial, s.work.forces, s.work.present, s.work.hessian
    n, L, dim = nparticles(s), s.L, s.dim
    checkbounds(delta, 1:dim, j, 1:n)
    Q = 0.0
    # bounds: delta checked above; s buffers follow the System shape invariant with p, q ∈ 1:n ≤ capacity, a, b, d ∈ 1:dim
    @inbounds for p in 1:n
        present[p] || continue
        hessian!(H, s.potential, view(x, :, p))
        for a in 1:dim, b in 1:dim
            Q += delta[a, j, p] * H[a, b] * F[b, p]
        end
    end
    if cells_active(s)
        jc = centre_slice(s)
        near = s.work.near
        # bounds: see above; near[1:nnear[]] ⊆ 1:n ⊆ 1:capacity
        @inbounds for p in 1:(n - 1)
            present[p] || continue
            mark_within!(s, view(s.r, :, jc, p), s.radius[p])
            for k in 1:s.work.nnear[]
                q = near[k]
                (q > p && present[q]) || continue
                rr, dRdF, dRr, dFr = 0.0, 0.0, 0.0, 0.0
                for d in 1:dim
                    r_d = min_image(x[d, p] - x[d, q], L)
                    dR_d = delta[d, j, p] - delta[d, j, q]
                    dF_d = F[d, p] - F[d, q]
                    rr += r_d^2
                    dRdF += dR_d * dF_d
                    dRr += dR_d * r_d
                    dFr += dF_d * r_d
                end
                g1 = pair_gradient(s.interaction, rr)
                g2 = pair_hessian(s.interaction, rr)
                if rr > 0.0
                    Q += g1 * dRdF + (g2 - g1) * (dRr * dFr / rr)
                else
                    Q += g1 * dRdF
                end
            end
        end
    else
        # bounds: delta checked above; s buffers follow the System shape invariant with p, q ∈ 1:n ≤ capacity, d ∈ 1:dim
        @inbounds for p in 1:(n - 1)
            present[p] || continue
            for q in (p + 1):n
                present[q] || continue
                rr, dRdF, dRr, dFr = 0.0, 0.0, 0.0, 0.0
                for d in 1:dim
                    r_d = min_image(x[d, p] - x[d, q], L)
                    dR_d = delta[d, j, p] - delta[d, j, q]
                    dF_d = F[d, p] - F[d, q]
                    rr += r_d^2
                    dRdF += dR_d * dF_d
                    dRr += dR_d * r_d
                    dFr += dF_d * r_d
                end
                g1 = pair_gradient(s.interaction, rr)
                g2 = pair_hessian(s.interaction, rr)
                if rr > 0.0
                    Q += g1 * dRdF + (g2 - g1) * (dRr * dFr / rr)
                else
                    Q += g1 * dRdF
                end
            end
        end
    end
    return Q
end

Base.@propagate_inbounds @inline function centroid_pair_virial_bead(
        U::AbstractInteraction, r::AbstractArray{Float64, 3}, delta::AbstractArray{Float64, 3},
        p::Int, q::Int, j::Int, dim::Int, L::Float64, invL::Float64, τ::Float64, λ::Float64,
    )
    if is_anisotropic(U)
        rx = min_image_inv(r[1, j, p] - r[1, j, q], L, invL)
        ry = min_image_inv(r[2, j, p] - r[2, j, q], L, invL)
        rz = min_image_inv(r[3, j, p] - r[3, j, q], L, invL)
        u, gx, gy, gz = pair_value_and_gradient_vec(U, rx, ry, rz)
        return u + 0.5 * (
            gx * (delta[1, j, p] - delta[1, j, q]) +
                gy * (delta[2, j, p] - delta[2, j, q]) +
                gz * (delta[3, j, p] - delta[3, j, q])
        )
    end
    if dim == 3
        rx = min_image_inv(r[1, j, p] - r[1, j, q], L, invL)
        ry = min_image_inv(r[2, j, p] - r[2, j, q], L, invL)
        rz = min_image_inv(r[3, j, p] - r[3, j, q], L, invL)
        rr = (rx * rx + ry * ry) + rz * rz
        dRr = (delta[1, j, p] - delta[1, j, q]) * rx +
            (delta[2, j, p] - delta[2, j, q]) * ry +
            (delta[3, j, p] - delta[3, j, q]) * rz
    elseif dim == 2
        rx = min_image_inv(r[1, j, p] - r[1, j, q], L, invL)
        ry = min_image_inv(r[2, j, p] - r[2, j, q], L, invL)
        rr = rx * rx + ry * ry
        dRr = (delta[1, j, p] - delta[1, j, q]) * rx +
            (delta[2, j, p] - delta[2, j, q]) * ry
    elseif dim == 1
        rx = min_image_inv(r[1, j, p] - r[1, j, q], L, invL)
        rr = rx * rx
        dRr = (delta[1, j, p] - delta[1, j, q]) * rx
    else
        rr, dRr = 0.0, 0.0
        for d in 1:dim
            r_d = min_image_inv(r[d, j, p] - r[d, j, q], L, invL)
            rr += r_d^2
            dRr += (delta[d, j, p] - delta[d, j, q]) * r_d
        end
    end
    u, g = pair_value_and_gradient(U, rr, τ, λ)
    return u + 0.5 * g * dRr
end

Base.@propagate_inbounds @inline function centroid_pair_virial_link(
        U::AbstractInteraction, r::AbstractArray{Float64, 3}, next::AbstractVector{Int},
        delta::AbstractArray{Float64, 3}, p::Int, q::Int, j::Int, M::Int, dim::Int,
        L::Float64, invL::Float64, τ::Float64, λ::Float64,
    )
    if j < M
        j′, p′, q′ = j + 1, p, q
    else
        j′, p′, q′ = 1, next[p], next[q]
    end
    rr, rr′, dd = 0.0, 0.0, 0.0
    for d in 1:dim
        r_d = min_image_inv(r[d, j, p] - r[d, j, q], L, invL)
        rp_d = min_image_inv(r[d, j′, p′] - r[d, j′, q′], L, invL)
        Δ = rp_d - r_d
        rr += r_d * r_d
        rr′ += rp_d * rp_d
        dd += Δ * Δ
    end
    R = interaction_range(U)
    isfinite(R) && (rr > R * R || rr′ > R * R) && return 0.0
    # Check if the relative link crosses the antipode (matching `joint_link` in `link_geometry`).
    possible = !isfinite(R)
    if !possible
        thresh = L - 2 * R
        for d in 1:dim
            possible |= abs(r[d, j′, p′] - r[d, j, p]) + abs(r[d, j′, q′] - r[d, j, q]) >= thresh
        end
    end
    joint = false
    far′, far, DD = 0.0, 0.0, 0.0
    if possible
        halfL = 0.5 * L
        for d in 1:dim
            r_d = min_image_inv(r[d, j, p] - r[d, j, q], L, invL)
            rp_d = min_image_inv(r[d, j′, p′] - r[d, j′, q′], L, invL)
            D = relative_displacement(r[d, j′, p′] - r[d, j, p], r[d, j′, q′] - r[d, j, q], L)
            joint |= abs(D - (rp_d - r_d)) > halfL
            far′ += (r_d + D)^2
            far += (rp_d - D)^2
            DD += D * D
        end
    end
    r_dot_dr, rp_dot_drp, rp_dot_dr, r_dot_drp = 0.0, 0.0, 0.0, 0.0
    if joint
        use_r = rr <= rr′
        rr_eff, rrp_eff, dd_eff = use_r ? (rr, far′, DD) : (far, rr′, DD)
        for d in 1:dim
            r_d = min_image_inv(r[d, j, p] - r[d, j, q], L, invL)
            rp_d = min_image_inv(r[d, j′, p′] - r[d, j′, q′], L, invL)
            D = relative_displacement(r[d, j′, p′] - r[d, j, p], r[d, j′, q′] - r[d, j, q], L)
            if use_r
                rp_d = r_d + D
            else
                r_d = rp_d - D
            end
            dr_d = delta[d, j, p] - delta[d, j, q]
            drp_d = delta[d, j′, p′] - delta[d, j′, q′]
            r_dot_dr += r_d * dr_d
            rp_dot_drp += rp_d * drp_d
            rp_dot_dr += rp_d * dr_d
            r_dot_drp += r_d * drp_d
        end
    else
        rr_eff, rrp_eff, dd_eff = rr, rr′, dd
        for d in 1:dim
            r_d = min_image_inv(r[d, j, p] - r[d, j, q], L, invL)
            rp_d = min_image_inv(r[d, j′, p′] - r[d, j′, q′], L, invL)
            dr_d = delta[d, j, p] - delta[d, j, q]
            drp_d = delta[d, j′, p′] - delta[d, j′, q′]
            r_dot_dr += r_d * dr_d
            rp_dot_drp += rp_d * drp_d
            rp_dot_dr += rp_d * dr_d
            r_dot_drp += r_d * drp_d
        end
    end
    du_dτ, A, B, C = pair_action_derivative_and_gradients(U, rr_eff, rrp_eff, dd_eff, τ, λ)
    grad_dot = A * r_dot_dr + B * rp_dot_drp + C * (rp_dot_dr + r_dot_drp)
    return -du_dτ - grad_dot / (2 * τ)
end

Base.@propagate_inbounds @inline function centroid_pair_virial_term(
        U::AbstractInteraction, r::AbstractArray{Float64, 3}, next::AbstractVector{Int},
        delta::AbstractArray{Float64, 3}, p::Int, q::Int, j::Int, M::Int, dim::Int,
        L::Float64, invL::Float64, τ::Float64, λ::Float64,
    )
    if has_pair_action_gradients(U)
        return centroid_pair_virial_link(U, r, next, delta, p, q, j, M, dim, L, invL, τ, λ)
    end
    return centroid_pair_virial_bead(U, r, delta, p, q, j, dim, L, invL, τ, λ)
end

function add_centroid_pair_virials(s::System, delta::AbstractArray{Float64, 3}, p::Int, q::Int, total::Float64)
    U, M, dim, L, τ, λ = s.interaction, s.M, s.dim, s.L, s.τ, s.λ
    invL = inv(L)
    checkbounds(delta, 1:dim, 1:M, 1:nparticles(s))
    # bounds: delta checked above; s.r and s.next follow the System shape invariant with p, q ∈ 1:N, j ∈ 1:M
    @inbounds for j in 1:M
        total += centroid_pair_virial_term(U, s.r, s.next, delta, p, q, j, M, dim, L, invL, τ, λ)
    end
    return total
end

# Single-pass O(N M) windowed centroid deviations δR_{p,j}^{(W)} = R_{p,j} - (1/W) Σ_{m=0}^{W-1} R_{p,j+m}
# and kinetic term dN/(2Wτ) - Σ_{p,j} (R_{p,j+W} - R_{p,j})·(R_{p,j+1} - R_{p,j})/(4λWτ²M)
# for a fixed window 1 ≤ W ≤ M along permutation cycles.
function centroid_window_kinetic!(e::CentroidVirialEnergy, s::System, W::Int)
    n = nparticles(s)
    n == 0 && return 0.0
    dim, M, L, λ, τ = s.dim, s.M, s.L, s.λ, s.τ
    visited, delta = e.visited, e.delta
    checkbounds(delta, 1:dim, 1:M, 1:n)
    checkbounds(visited, 1:n)
    invW = inv(Float64(W))
    # bounds: e's buffers checked above; s's arrays follow the System shape invariant
    @inbounds for p in 1:n
        visited[p] = false
    end
    t2_sum = 0.0
    @inbounds for p0 in 1:n
        visited[p0] && continue
        p = p0
        while true
            visited[p] = true
            p = s.next[p]
            p == p0 && break
        end
        for d in 1:dim
            u_tail = 0.0
            u_head = 0.0
            win_sum = 0.0
            ph, jh = p0, 1
            for _ in 1:W
                win_sum += u_head
                ph′, jh′ = successor(s, ph, jh)
                u_head += min_image(s.r[d, jh′, ph′] - s.r[d, jh, ph], L)
                ph, jh = ph′, jh′
            end
            pt, jt = p0, 1
            while true
                pt′, jt′ = successor(s, pt, jt)
                v1 = min_image(s.r[d, jt′, pt′] - s.r[d, jt, pt], L)
                vW = u_head - u_tail
                t2_sum += vW * v1
                delta[d, jt, pt] = u_tail - win_sum * invW
                win_sum += u_head - u_tail
                u_tail += v1
                ph′, jh′ = successor(s, ph, jh)
                u_head += min_image(s.r[d, jh′, ph′] - s.r[d, jh, ph], L)
                pt, jt = pt′, jt′
                ph, jh = ph′, jh′
                pt == p0 && jt == 1 && break
            end
        end
    end
    return dim * n / (2 * W * τ) - t2_sum / (4 * λ * W * τ^2 * M)
end

# Unwrap every permutation cycle of `s`, fill `e.delta` with the centroid deviations
# δR_{p,j} = u_{p,j} - ū_C (or δR_{p,j}^{(W)} when e.window > 0), and return the kinetic term.
function centroid_cycle_kinetic!(e::CentroidVirialEnergy, s::System)
    e.window > 0 && return centroid_window_kinetic!(e, s, e.window)
    n = nparticles(s)
    n == 0 && return 0.0
    dim, M, L, β, λ = s.dim, s.M, s.L, s.β, s.λ
    visited, delta, pos, mean_u = e.visited, e.delta, e.pos, e.mean_u
    checkbounds(delta, 1:dim, 1:M, 1:n)
    checkbounds(visited, 1:n)
    checkbounds(pos, 1:dim)
    checkbounds(mean_u, 1:dim)
    # bounds: e's buffers checked above; s's arrays follow the System shape invariant
    @inbounds for p in 1:n
        visited[p] = false
    end
    kinetic = 0.0
    @inbounds for p0 in 1:n
        visited[p0] && continue
        for d in 1:dim
            pos[d] = 0.0
        end
        p = p0
        l = 0
        while true
            visited[p] = true
            l += 1
            for j in 1:M
                for d in 1:dim
                    delta[d, j, p] = pos[d]
                end
                p′, j′ = successor(s, p, j)
                for d in 1:dim
                    pos[d] += min_image(s.r[d, j′, p′] - s.r[d, j, p], L)
                end
            end
            p = s.next[p]
            p == p0 && break
        end
        # Snap total unwrapped displacement to an exact integer multiple of L to avoid drift.
        w2 = 0.0
        for d in 1:dim
            wl = L * round(pos[d] / L)
            pos[d] = wl
            w2 += wl^2
            mean_u[d] = 0.0
        end
        kinetic += dim / (2 * β) - w2 / (4 * λ * β^2 * l)
        # Subtract linear winding drift (k / L_C) W_C L to form u_k, and accumulate its mean.
        L_C = l * M
        inv_LC = inv(Float64(L_C))
        k = 0
        p = p0
        while true
            for j in 1:M
                frac = k * inv_LC
                for d in 1:dim
                    u = delta[d, j, p] - frac * pos[d]
                    delta[d, j, p] = u
                    mean_u[d] += u
                end
                k += 1
            end
            p = s.next[p]
            p == p0 && break
        end
        for d in 1:dim
            mean_u[d] *= inv_LC
        end
        # Subtract cycle centroid ū_C to obtain δR_{p,j} = u_{p,j} - ū_C.
        p = p0
        while true
            for j in 1:M
                for d in 1:dim
                    delta[d, j, p] -= mean_u[d]
                end
            end
            p = s.next[p]
            p == p0 && break
        end
    end
    return kinetic
end

function centroid_virial_energy(e::CentroidVirialEnergy, s::System)
    n = nparticles(s)
    n == 0 && return 0.0
    M = s.M
    delta = e.delta
    kinetic = centroid_cycle_kinetic!(e, s)
    pot = n * M * interaction_self_energy(s.interaction)
    if !(s.potential isa NoPotential)
        # bounds: p ∈ 1:n, j ∈ 1:M; delta checked in centroid_cycle_kinetic! and s arrays by System shape invariant
        @inbounds for p in 1:n, j in 1:M
            pot += centroid_virial_potential(s.action, s, delta, j, p)
        end
    end
    if interacting(s.interaction)
        if cells_active(s)
            jc = centre_slice(s)
            near = s.work.near
            @inbounds for p in 1:(n - 1) # bounds: see above; near[1:nnear[]] ⊆ 1:N
                mark_within!(s, view(s.r, :, jc, p), s.radius[p])
                for k in 1:s.work.nnear[]
                    q = near[k]
                    q > p || continue
                    pot = add_centroid_pair_virials(s, delta, p, q, pot)
                end
            end
        else
            @inbounds for p in 1:(n - 1), q in (p + 1):n # bounds: see above
                apart(s, p, q, 0.0) && continue
                pot = add_centroid_pair_virials(s, delta, p, q, pot)
            end
        end
    end
    pot += centroid_force_virial(s, delta)
    return kinetic + pot / M
end

"""
    Density(s; nbins)

Histogram of bead positions on a regular grid of `nbins` per dimension over the box. Under
the [`TakahashiImada`](@ref) action every bead is binned at x + (τ²λ/6)∇V(x).
`distribution(d)` returns the bin-centre axes and the number density, which integrates to N,
with its error.

The histogram holds `nbins^dim` points, and its error analysis keeps 64 block histograms of
that size (`HistogramAccumulator`), 512 bytes per point. The default `nbins` keeps the grid at
no more than 10⁴ points: 100 per axis in one and two dimensions, 21 in three (9261 points),
⌊10^(4/dim)⌋ in general, about 5 MB. An `nbins` given explicitly is used as given up to 10⁶
points, 512 MB: `nbins = 64` in three dimensions takes 134 MB, and a larger grid throws an
`ArgumentError`.
"""
struct Density{H <: HistogramAccumulator}
    nbins::Int
    dim::Int
    L::Float64
    M::Int
    acc::H   # nbins^dim points over one shared denominator, the samples
end

"""Default bins per axis of `Density`: at most 100, and at most 10⁴ points in `dim` dimensions."""
default_density_bins(dim::Int) = min(100, floor(Int, 1.0e4^(1 / dim)))

function Density(s::System; nbins::Integer = default_density_bins(s.dim))
    h = Density(Int(nbins), s.dim, s.L, s.M, HistogramAccumulator(grid_points(nbins, s.dim)))
    check_observable(h, s)
    return h
end

function check_observable(h::Density, s::System)
    h.dim == s.dim && h.M == s.M && h.L == s.L ||
        throw(ArgumentError("Density was built for a different box, dimension or bead count"))
    return nothing
end

# The histogram index stays bounds-checked: `observe!` is public and may be called with a
# system other than the one the histogram was sized for.
function observe!(h::Density, s::System)
    # read once: N lives in a Ref, which the compiler reloads after every store to the
    # histogram unless it is a local
    N = nparticles(s)
    base = 1 / (h.M * (h.L / h.nbins)^h.dim)
    for j in 1:s.M
        x = observed_slice(s, j)
        weight = s.action isa Chin ? slice_position_weight(s, j) * base : base
        for p in 1:N
            add_numerator!(h.acc, box_bin(x, p, h.L, h.nbins), weight)
        end
    end
    add_denominator!(h.acc, 1, 1.0)
    end_sample!(h.acc)
    return nothing
end

"""
Linear index, in column-major order, of the bin of the regular grid of `nbins` per
coordinate over the box of side `L` that holds column `p` of the positions `x`. A position on
the upper face counts in the last bin.
"""
@inline function box_bin(x::AbstractMatrix{Float64}, p::Int, L::Float64, nbins::Int)
    Δ = L / nbins
    index, stride = 1, 1
    for d in axes(x, 1)
        i = clamp(floor(Int, (x[d, p] + L / 2) / Δ), 0, nbins - 1)
        index += i * stride
        stride *= nbins
    end
    return index
end

"""Centres of the `nbins` bins of a box coordinate, from -L/2 to L/2."""
function box_bin_centres(L::Float64, nbins::Int)
    Δ = L / nbins
    return range(-L / 2 + Δ / 2; step = Δ, length = nbins)
end

"""
    Cells(nbins)

The regular grid of `nbins` cells per axis over the box, `nbins^dim` cells in all: the
regions of a [`RegionDensityMatrix`](@ref) that resolve the one-body density matrix ρ(x, x′)
in position, and the grid of the local profile of a [`WindingSuperfluidFraction`](@ref). Cell
k is bin k of a [`Density`](@ref) with the same `nbins`, in column-major order. Throws an
`ArgumentError` unless `nbins` ≥ 1; the observable checks that the grid fits its memory
bound.
"""
struct Cells
    nbins::Int
    function Cells(nbins::Integer)
        nbins >= 1 || throw(ArgumentError("a grid of cells needs nbins ≥ 1, got $nbins"))
        return new(Int(nbins))
    end
end

"""
    OscillatorBasis(; length, nmax)

Cartesian product of three-dimensional harmonic-oscillator orbitals with quantum numbers
`0:nmax` on each axis. `length` is the oscillator length in the units of the system. The
orbitals are restricted to the finite simulation box; their overlap matrix is computed when
the basis is passed to [`RegionDensityMatrix`](@ref), which uses a generalized eigenproblem.
Throws an `ArgumentError` unless `length` is positive and finite and `nmax` is non-negative.
"""
struct OscillatorBasis{Q <: AbstractVector{NTuple{3, Int}}, V <: AbstractVector{Float64}}
    oscillator_length::Float64
    nmax::Int
    quantum_numbers::Q
    normalization::V
end

function OscillatorBasis(; length::Real, nmax::Integer)
    a = Float64(length)
    isfinite(a) && a > 0 || throw(ArgumentError("oscillator length must be positive and finite, got $length"))
    0 <= nmax <= 10 || throw(ArgumentError("nmax must be between 0 and 10, got $nmax"))
    n = Int(nmax)
    quantum_numbers = [(nx, ny, nz) for nz in 0:n for ny in 0:n for nx in 0:n]
    normalization = [1 / sqrt(2.0^j * factorial(j) * sqrt(π) * a) for j in 0:n]
    return OscillatorBasis(a, n, quantum_numbers, normalization)
end

"""Centres of the `nbins` bins of a distance from 0 to `rmax`."""
function radial_bin_centres(rmax::Float64, nbins::Int)
    Δ = rmax / nbins
    return range(Δ / 2; step = Δ, length = nbins)
end

"""
    distribution(o) -> (; axis, mean, error)

The histogram or profile an observable has accumulated: the axis of its points (bin
centres, times, lengths), the normalised value at each point, and the standard error of each
value, corrected for autocorrelation by batch means over 32 to 63 blocks of the run
(`HistogramAccumulator`). A value that is a ratio of two averages, a histogram normalised by
its total or a profile by a density, has the error of the ratio, covariance included. The
errors of different points are correlated through the shared configurations and the
normalisation. Destructuring into two names reads the axis and the values. Throws an
`ArgumentError` with fewer than two samples. The scalar summary of an observable, with its
error, is [`estimate`](@ref).
"""
function distribution end

"""
    covariance(o; points)

Covariance matrix of selected points of `distribution(o)`, in the order of `points`. The
matrix includes correlations from shared configurations, histogram normalisation and any
pointwise denominators. Select only points needed for a fit because storage grows
quadratically with their number.
"""
function covariance end

"""
    distribution(d::Density) -> (; axis, mean, error)

Bin centres along each coordinate (the same for every dimension) and the number density on
the `nbins^dim` grid as a vector in column-major order, with its error, so that
`reshape(mean, ntuple(_ -> length(axis), dim))` is `n[i₁, …, i_dim]`. It is normalised so
that its integral over the box is the particle number.
"""
function distribution(h::Density)
    mean, error = estimate(h.acc)
    return (; axis = box_bin_centres(h.L, h.nbins), mean, error)
end

"""
    PairDistance(s; nbins = 100, rmax = L / 2)

Histogram of minimum-image pair distances over all slices and pairs, and the mean square
pair distance ⟨|rₚ - r_q|²⟩ per pair. Under the [`TakahashiImada`](@ref) action every bead is
read at x + (τ²λ/6)∇V(x). `estimate(g)` returns the mean square distance with its error;
`distribution(g)` returns bin centres and the normalised distance distribution with its
error. In the [`GrandCanonical`](@ref) ensemble both are averages per pair over the ensemble,
⟨Σ_pairs |rₚ - r_q|²⟩/⟨N(N - 1)/2⟩ for the estimate, so a configuration counts with its
number of pairs. The system must be able to hold two particles.
"""
struct PairDistance{H <: HistogramAccumulator, A}
    rmax::Float64
    profile::H   # nbins points over one shared denominator, the pairs counted
    acc::A
end

function PairDistance(s::System; nbins::Integer = 100, rmax::Real = s.L / 2)
    nbins >= 1 || throw(ArgumentError("nbins must be positive"))
    rmax > 0 || throw(ArgumentError("rmax must be positive"))
    g = PairDistance(Float64(rmax), HistogramAccumulator(Int(nbins)), per_particle_accumulator(s.ensemble))
    check_observable(g, s)
    return g
end

function check_observable(g::PairDistance, s::System)
    capacity(s) >= 2 || throw(ArgumentError("pair correlations need at least two particles"))
    fits_ensemble(g.acc, s) || throw(ArgumentError("PairDistance was built for a different ensemble"))
    return nothing
end

function observe!(g::PairDistance, s::System)
    nbins = npoints(g.profile)
    Δ = g.rmax / nbins
    total, counted = 0.0, 0.0
    n, dim = nparticles(s), s.dim
    rr_buf = s.work.pair_rr
    # bounds: p, q ∈ 1:n and j ∈ 1:M under the System shape invariant; the bin i ≥ 1 as
    # rr ≥ 0, and i ≤ nbins is checked before it is added
    @inbounds for j in 1:s.M
        x = observed_slice(s, j)
        w = slice_position_weight(s, j)
        for p in 1:(n - 1)
            matrix_squared_distances!(rr_buf, x, p, s.L, n, dim)
            for q in (p + 1):n
                rr = rr_buf[q]
                total += w * rr
                i = floor(Int, sqrt(rr) / Δ) + 1
                if i <= nbins
                    add_numerator!(g.profile, i, w / Δ)
                    counted += w
                end
            end
        end
    end
    add_denominator!(g.profile, 1, counted)
    end_sample!(g.profile)
    push_ratio!(g.acc, total, Float64(s.M * n * (n - 1) ÷ 2))
    return nothing
end

estimate(g::PairDistance) = estimate(g.acc)

"""
    distribution(g::PairDistance) -> (; axis, mean, error)

Bin centres r and the probability density P(r) of the pair distance (per pair and slice),
conditioned on a distance below `rmax`, with its error: pairs farther apart are not counted.
It is the histogram summed over the samples divided by its sum, ⟨histogram⟩/⟨pairs below
rmax⟩, so in the [`GrandCanonical`](@ref) ensemble each configuration counts with its number
of pairs. On the torus distances reach L√dim/2, so the default `rmax = L/2` cuts off the
corners of the box. Throws an `ArgumentError` when no pair was ever closer than `rmax`.
"""
function distribution(g::PairDistance)
    mean, error = estimate(g.profile)
    return (; axis = radial_bin_centres(g.rmax, npoints(g.profile)), mean, error)
end

# Spherical shell volume V_shell(i) = ω_d ((i Δ)^d - ((i - 1) Δ)^d) for bin i of width Δ.
@inline function radial_shell_volume(dim::Int, Δ::Float64, i::Int)
    if dim == 1
        return 2.0 * Δ
    elseif dim == 2
        return Float64(π) * Δ * Δ * (2 * i - 1)
    elseif dim == 3
        return (4.0 * Float64(π) / 3.0) * Δ * Δ * Δ * (3 * i * i - 3 * i + 1)
    else
        r_hi = i * Δ
        r_lo = (i - 1) * Δ
        return unit_ball_volume(dim) * (r_hi^dim - r_lo^dim)
    end
end

"""
    PairCorrelation(s; nbins = 100, rmax = L / 2)

Radial distribution function g(r) over minimum-image pair distances r < `rmax` (with
`rmax ≤ L / 2`), normalised so that an uncorrelated uniform gas has g(r) = 1:
g(rᵢ) = (2 L^d / V_shell(i)) ⟨nᵢ⟩ / ⟨N(N - 1)⟩, where nᵢ is the number of unordered pairs
per slice in radial shell i of width Δ = rmax / nbins and volume V_shell(i). Under the
[`TakahashiImada`](@ref) action every bead is read at x + (τ²λ/6)∇V(x). When the system's
linked cell list is active under the [`Primitive`](@ref) action and the search neighborhood
for `rmax` covers at most 25 % of the grid, pairs are collected in O(N) per slice with
bit-identical histogram counts to the O(N²) scan. `distribution(g)` returns bin centres and
g(r) with its error. The system must be able to hold two particles.
"""
struct PairCorrelation{H <: HistogramAccumulator}
    rmax::Float64
    dim::Int
    L::Float64
    profile::H   # nbins points over one shared denominator: M * N * (N - 1)
end

function PairCorrelation(s::System; nbins::Integer = 100, rmax::Real = s.L / 2)
    nbins >= 1 || throw(ArgumentError("nbins must be positive"))
    0 < rmax <= s.L / 2 || throw(ArgumentError("rmax must satisfy 0 < rmax <= L / 2, got $rmax"))
    g = PairCorrelation(Float64(rmax), s.dim, s.L, HistogramAccumulator(Int(nbins)))
    check_observable(g, s)
    return g
end

function check_observable(g::PairCorrelation, s::System)
    capacity(s) >= 2 || throw(ArgumentError("pair correlations need at least two particles"))
    g.dim == s.dim && g.L == s.L ||
        throw(ArgumentError("PairCorrelation was built for a different box or dimension"))
    return nothing
end

@inline function pair_correlation_uses_cells(g::PairCorrelation, s::System)
    n = nparticles(s)
    (n >= 2 && cells_active(s) && s.action isa Primitive) || return false
    cl = s.cells
    nc = cl.ncells
    D_max = g.rmax * (1 + 1.0e-9) + 2.0 * cl.max_radius[]
    k_max = floor(Int, D_max * cl.inv_cell * (1 + 1.0e-9)) + 1
    span = 2 * k_max + 1
    return span < nc && 4 * span^s.dim <= length(cl.head)
end

@inline function bead_squared_distance(
        r::AbstractArray{Float64, 3}, p::Int, q::Int, j::Int, L::Float64, invL::Float64, dim::Int,
    )
    # bounds: p, q ∈ 1:N, j ∈ 1:M, d ∈ 1:dim under the System shape invariant
    @inbounds if dim == 3
        dx = min_image_inv(r[1, j, p] - r[1, j, q], L, invL)
        dy = min_image_inv(r[2, j, p] - r[2, j, q], L, invL)
        dz = min_image_inv(r[3, j, p] - r[3, j, q], L, invL)
        return (dx * dx + dy * dy) + dz * dz
    elseif dim == 2
        dx = min_image_inv(r[1, j, p] - r[1, j, q], L, invL)
        dy = min_image_inv(r[2, j, p] - r[2, j, q], L, invL)
        return dx * dx + dy * dy
    elseif dim == 1
        dx = min_image_inv(r[1, j, p] - r[1, j, q], L, invL)
        return dx * dx
    else
        return squared_distance(view(r, :, j, p), view(r, :, j, q), L)
    end
end

@inline function matrix_pair_squared_distance(
        x::AbstractMatrix{Float64}, p::Int, q::Int, L::Float64, invL::Float64, dim::Int,
    )
    # bounds: p, q ∈ 1:N, d ∈ 1:dim under the System shape invariant
    @inbounds if dim == 3
        dx = min_image_inv(x[1, p] - x[1, q], L, invL)
        dy = min_image_inv(x[2, p] - x[2, q], L, invL)
        dz = min_image_inv(x[3, p] - x[3, q], L, invL)
        return (dx * dx + dy * dy) + dz * dz
    elseif dim == 2
        dx = min_image_inv(x[1, p] - x[1, q], L, invL)
        dy = min_image_inv(x[2, p] - x[2, q], L, invL)
        return dx * dx + dy * dy
    elseif dim == 1
        dx = min_image_inv(x[1, p] - x[1, q], L, invL)
        return dx * dx
    else
        return squared_distance(view(x, :, p), view(x, :, q), L)
    end
end

function observe!(g::PairCorrelation, s::System)
    nbins = npoints(g.profile)
    Δ = g.rmax / nbins
    rmax2 = nextfloat(g.rmax * g.rmax)
    n, dim = nparticles(s), s.dim
    twoV = 2.0 * s.L^dim
    rr_buf = s.work.pair_rr
    use_cells = pair_correlation_uses_cells(g, s)
    if use_cells
        cl = s.cells
        near = s.work.near
        rmax_pad = g.rmax * (1 + 1.0e-9)
        max_rad = cl.max_radius[]
        inv_c_pad = cl.inv_cell * (1 + 1.0e-9)
        M = s.M
        # bounds: p, q ∈ 1:n, j ∈ 1:M, and near[1:n_cand] ⊆ 1:n; i ≤ nbins is checked before add
        @inbounds for p in 1:(n - 1)
            kp = floor(Int, (rmax_pad + s.radius[p] + max_rad) * inv_c_pad) + 1
            n_cand = collect_pairs_within_cells!(s, p, g.rmax, kp)
            for idx in 1:n_cand
                q = near[idx]
                worldline_squared_distances!(rr_buf, s.r, p, s.r, q, s.L, M, dim)
                for j in 1:M
                    rr = rr_buf[j]
                    rr <= rmax2 || continue
                    i = floor(Int, sqrt(rr) / Δ) + 1
                    if i <= nbins
                        add_numerator!(g.profile, i, twoV / radial_shell_volume(dim, Δ, i))
                    end
                end
            end
        end
    else
        # bounds: p, q ∈ 1:n and j ∈ 1:M under the System shape invariant; i ≤ nbins is checked
        @inbounds for j in 1:s.M
            wj = slice_position_weight(s, j)
            x = observed_slice(s, j)
            for p in 1:(n - 1)
                matrix_squared_distances!(rr_buf, x, p, s.L, n, dim)
                for q in (p + 1):n
                    rr = rr_buf[q]
                    rr <= rmax2 || continue
                    i = floor(Int, sqrt(rr) / Δ) + 1
                    if i <= nbins
                        add_numerator!(g.profile, i, wj * twoV / radial_shell_volume(dim, Δ, i))
                    end
                end
            end
        end
    end
    add_denominator!(g.profile, 1, Float64(s.M * n * (n - 1)))
    end_sample!(g.profile)
    return nothing
end

"""
    distribution(g::PairCorrelation) -> (; axis, mean, error)

Bin centres r and the radial distribution function g(r) (normalised to 1 for an uncorrelated
uniform gas) with its error. Throws an `ArgumentError` when the total pair denominator is
zero (for example, in a grand-canonical run that never visited N ≥ 2).
"""
function distribution(g::PairCorrelation)
    mean, error = estimate(g.profile)
    return (; axis = radial_bin_centres(g.rmax, npoints(g.profile)), mean, error)
end

"""
    PermutationCycles(s)

Distribution of permutation cycle lengths. `estimate(c)` returns the fraction of particles
in exchange cycles (length ≥ 2) with its error; `distribution(c)` returns the lengths
1..N and the fraction of particles in cycles of each length, with its error. In the
[`GrandCanonical`](@ref) ensemble the lengths run to the capacity and both are fractions of
the mean particle number, ⟨particles in cycles of length k⟩/⟨N⟩, so a configuration counts
with its number of particles.
"""
struct PermutationCycles{H <: HistogramAccumulator, A, B <: AbstractArray{Bool}}
    profile::H   # N (capacity) points over one shared denominator, N per sample
    acc::A
    visited::B
end

function PermutationCycles(s::System)
    c = PermutationCycles(HistogramAccumulator(capacity(s)), per_particle_accumulator(s.ensemble), fill(false, capacity(s)))
    check_observable(c, s)
    return c
end

function check_observable(c::PermutationCycles, s::System)
    length(c.visited) == npoints(c.profile) == capacity(s) && fits_ensemble(c.acc, s) ||
        throw(ArgumentError("PermutationCycles was built for a different particle number or ensemble"))
    return nothing
end

function observe!(c::PermutationCycles, s::System)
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
        add_numerator!(c.profile, len, Float64(len))
        len >= 2 && (exchanged += len)
    end
    add_denominator!(c.profile, 1, Float64(nparticles(s)))
    end_sample!(c.profile)
    push_ratio!(c.acc, Float64(exchanged), Float64(nparticles(s)))
    return nothing
end

estimate(c::PermutationCycles) = estimate(c.acc)

"""
    distribution(c::PermutationCycles) -> (; axis, mean, error)

The cycle lengths 1..N (1..capacity in the [`GrandCanonical`](@ref) ensemble) and the
fraction of particles in permutation cycles of each length, the counts summed over the
samples divided by their sum, with its error. Throws an `ArgumentError` when no sample held
a particle.
"""
function distribution(c::PermutationCycles)
    mean, error = estimate(c.profile)
    return (; axis = 1:npoints(c.profile), mean, error)
end

"""
Sum of the minimum-image displacements of every link, per coordinate, written to `total`
(`dim` entries); returns the largest coordinate of a link displacement in absolute value.
For a closed configuration each sum is L times an integer, the winding of the path that
takes the nearest image of every link: the links of a permutation cycle return to their
first bead.
"""
function winding_sum!(total::AbstractVector{Float64}, s::System)
    checkbounds(total, 1:s.dim)
    fill!(total, 0.0)
    reach = 0.0
    # bounds: p ∈ 1:N and j ∈ 1:M under the System shape invariant, and d ∈ 1:dim, checked above
    @inbounds for p in 1:nparticles(s), j in 1:s.M
        p′, j′ = successor(s, p, j)
        for d in 1:s.dim
            Δ = min_image(s.r[d, j′, p′] - s.r[d, j, p], s.L)
            total[d] += Δ
            reach = ifelse(abs(Δ) > reach, abs(Δ), reach)
        end
    end
    return reach
end

"""
Conditional mean and mean square (E[W | X], E[W² | X]) of the winding number along one
coordinate given the configuration, from its nearest-image winding W⁰ = `nearest` and the
sums over the links of the image shift ⟨X_l⟩ - Δ_l and of the image variance Var(X_l). The
displacement X_l = Δ_l + n_lL of each link is independent of the others given the beads, so
W = Σ_l X_l / L has the mean W⁰ + Σ_l (⟨X_l⟩ - Δ_l)/L and the variance Σ_l Var(X_l)/L², and
E[W² | X] is the mean squared plus the variance.
"""
@inline function winding_moments(nearest::Int, shift::Float64, variance::Float64, L::Float64)
    mean = nearest + shift / L
    return mean, mean^2 + variance / L^2
end

"""
Mean square of the winding number along coordinate `d` given the configuration, whose
nearest-image winding is `nearest`, with the image moments of every link
(`image_moments`, `winding_moments`). The conditional mean winding and the moments of each
link go to `sink` (`record_mean!`, `record_link!`).
"""
function coordinate_mean_square_winding(sink, s::System, d::Int, nearest::Int)
    checkbounds(s.r, d, :, :)
    c = 1 / (4 * s.λ * s.τ)
    shift, variance = 0.0, 0.0
    @inbounds for p in 1:nparticles(s), j in 1:s.M # bounds: d checked above; p ∈ 1:N and j ∈ 1:M under the System shape invariant
        p′, j′ = successor(s, p, j)
        Δ = min_image(s.r[d, j′, p′] - s.r[d, j, p], s.L)
        first, second, _ = image_moments(Δ, s.L, c)
        shift += first - Δ
        variance += second - first^2
        record_link!(sink, d, link_index(s, p, j), first, second - first^2)
    end
    mean, square = winding_moments(nearest, shift, variance, s.L)
    record_mean!(sink, d, mean)
    return square
end

"""
⟨Σ_a W_a²⟩ given the configuration, with the images of every link summed over, from the
link displacement sums `total` and the longest link coordinate `reach` that `winding_sum!`
returns. It is the squared nearest-image winding when no link has weight in another image.
The conditional mean winding along each coordinate, and the moments of each link where they
are computed, go to `sink`: `GlobalWinding()` keeps nothing.
"""
function mean_square_winding(sink, total::AbstractVector{Float64}, s::System, reach::Float64)
    checkbounds(total, 1:s.dim)
    exact = images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ))
    squared = 0.0
    for d in 1:s.dim
        nearest = round(Int, total[d] / s.L)
        if exact
            record_mean!(sink, d, Float64(nearest))
            squared += Float64(nearest^2)
        else
            squared += coordinate_mean_square_winding(sink, s, d, nearest)
        end
    end
    return squared
end

"""
Index of the link that leaves bead `j` of particle `p` in the per-link buffers of the local
winding profile: (p - 1)M + j, in the order in which `coordinate_mean_square_winding` runs
over the links.
"""
@inline link_index(s::System, p::Int, j::Int) = (p - 1) * s.M + j

"""
    WindingNumber(s; wmax = 8)

Winding number W of the paths around the periodic box: the number of times the worldlines,
followed through the permutation, go round it in each coordinate. `estimate(w)` returns the
mean square winding ⟨W²⟩ = ⟨Σ_a W_a²⟩ summed over the coordinates, with its error;
`distribution(w)` returns the windings -wmax..wmax and the probability of each along one
coordinate, averaged over the coordinates, which is meaningful for an isotropic system.

The configuration stores wrapped positions, and a link may have gone to any periodic image
of its end point. Each sample is therefore the average over those images given the beads.
Unless one time step can carry a particle half way across the box, only the nearest image
has weight and the sample is the integer winding of the stored path. `wmax` bounds the
windings that `distribution` reports and nothing else: `estimate` does not depend on it,
and the distribution within -wmax..wmax is exact for every wmax.
"""
struct WindingNumber{H <: HistogramAccumulator, V <: AbstractArray{Float64}, A <: BinningAccumulator}
    wmax::Int
    profile::H  # 2 wmax + 1 points, windings -wmax..wmax over all coordinates; one shared denominator
    total::V    # dim: link displacement sums of the current sample
    work::V     # 2 N M reach + 1: distribution of W - W⁰ along one coordinate
    scratch::V  # as work
    acc::A
end

"""
Length of the buffers that hold the distribution of W - W⁰ given the beads: each of the N M
links of one coordinate moves it by at most the image reach of the box, so it lies within
± N M reach.
"""
winding_span(s::System) = 2 * capacity(s) * s.M * image_reach(s.L, 1 / (4 * s.λ * s.τ)) + 1

function WindingNumber(s::System; wmax::Integer = 8)
    wmax >= 0 || throw(ArgumentError("wmax must be non-negative"))
    span = winding_span(s)
    return WindingNumber(Int(wmax), HistogramAccumulator(2 * Int(wmax) + 1), zeros(s.dim), zeros(span), zeros(span), BinningAccumulator())
end

function check_observable(w::WindingNumber, s::System)
    length(w.total) == s.dim && length(w.work) >= winding_span(s) ||
        throw(ArgumentError("WindingNumber was built for a different dimension, particle number, bead count or box"))
    return nothing
end

function observe!(w::WindingNumber, s::System)
    reach = winding_sum!(w.total, s)
    push!(w.acc, mean_square_winding(GlobalWinding(), w.total, s, reach))
    exact = images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ))
    counted = 0.0
    for d in eachindex(w.total)
        nearest = round(Int, w.total[d] / s.L)
        if !exact
            counted += count_windings!(w, s, d, nearest)
        elseif abs(nearest) <= w.wmax
            add_numerator!(w.profile, nearest + w.wmax + 1, 1.0)
            counted += 1
        end
    end
    add_denominator!(w.profile, 1, counted)
    end_sample!(w.profile)
    return nothing
end

"""
Add to the histogram the distribution of the winding along coordinate `d` given the
configuration: a unit weight at the nearest-image winding, convolved with the image
distribution of every link. The convolution is held on W - W⁰, whose range grows by at
most the image reach per link and so never leaves the buffers (`winding_span`): no weight
is dropped on the way, and the windings outside -wmax..wmax are left out only at the end.
The range carried is trimmed of exact zeros at each link (`spread_over_images!`), so its
length follows the spread of the distribution, not the N M reach the buffers allow. Returns
the weight added, that of the windings within -wmax..wmax.
"""
function count_windings!(w::WindingNumber, s::System, d::Int, nearest::Int)
    checkbounds(s.r, d, :, :)
    c = 1 / (4 * s.λ * s.τ)
    reach = image_reach(s.L, c)
    centre = nparticles(s) * s.M * reach + 1   # index of W - W⁰ = 0
    from, to = w.work, w.scratch
    from[centre] = 1.0
    lo, hi = centre, centre
    @inbounds for p in 1:nparticles(s), j in 1:s.M # bounds: d checked above; p ∈ 1:N and j ∈ 1:M under the System shape invariant
        p′, j′ = successor(s, p, j)
        Δ = min_image(s.r[d, j′, p′] - s.r[d, j, p], s.L)
        images_vanish(abs(Δ), s.L, c) && continue
        lo, hi = spread_over_images!(to, from, lo, hi, Δ, s.L, c, reach)
        from, to = to, from
    end
    added = 0.0
    for (i, W) in enumerate((-w.wmax):w.wmax)
        k = centre + W - nearest
        if lo <= k <= hi
            add_numerator!(w.profile, i, from[k])
            added += from[k]
        end
    end
    return added
end

estimate(w::WindingNumber) = estimate(w.acc)

"""
    distribution(w::WindingNumber) -> (; axis, mean, error)

The windings -wmax..wmax and the probability of each along one coordinate, averaged over the
coordinates and conditioned on |W| ≤ wmax, with its error: larger windings are not counted.
The average over the coordinates is the distribution along each of them only when the system
is isotropic; otherwise it mixes coordinates whose windings differ. Throws an
`ArgumentError` when no winding within -wmax..wmax was ever sampled.
"""
function distribution(w::WindingNumber)
    mean, error = estimate(w.profile)
    return (; axis = (-w.wmax):w.wmax, mean, error)
end

"""
    WindingSuperfluidFraction(s)
    WindingSuperfluidFraction(s, cells::Cells)

Superfluid fraction of a system in a periodic box from the winding-number estimator of
Pollock and Ceperley, ρ_s/ρ = L²⟨W²⟩/(2dλβN) with W the winding number of the paths
([`WindingNumber`](@ref)), each sample averaged over the periodic images of the links. It is
the response to a slow motion of the box walls, the fraction of the mass that does not
follow them, and applies to systems that are uniform or periodic in the box: free or
interacting bosons, and bosons in an [`OpticalLattice`](@ref). A confined system takes
[`RotationalSuperfluidFraction`](@ref); here an `ArgumentError` is thrown for a confining
potential ([`is_confining`](@ref PathIntegralMonteCarlo.is_confining)), whose paths never wind.

In an optical lattice the walls carry the lattice with them, so the estimator measures the
superfluid stiffness of the bosons in the lattice in units of the free mass, ρ_s/ρ = m/m*
for ideal bosons in the lowest band: it is below one even at zero temperature, as the
lattice suppresses the flow between its wells. It is the trace over the d box axes divided
by d of the superfluid tensor, so for a lattice that is not symmetric under exchange of the
axes it is their average. The lattice must have a whole number of periods in the box, or
the potential has a seam at the box edge that the paths must cross to wind.

`estimate(f)` returns the fraction with its error. In a finite box it is positive at every
temperature, also for ideal bosons. In the [`GrandCanonical`](@ref) ensemble it is the ratio
of ensemble averages L²⟨W²⟩/(2dλβ⟨N⟩), the superfluid density over the mean density.

`WindingSuperfluidFraction(s)` accumulates the global fraction only, and `distribution` has
no method for it (a `MethodError`). `WindingSuperfluidFraction(s, Cells(nbins))` also
accumulates the local superfluid fraction ρ_s(r)/ρ(r) on the regular grid of
[`Cells`](@ref), `nbins` per coordinate over the box, the grid of `Density(s; nbins)`, which
`distribution(f)` returns. Its error analysis
keeps 64 block histograms of the local weight and 64 of the density, 1024 bytes per point of
the `nbins^dim` grid: `nbins = 21` in three dimensions takes 9.5 MB, `nbins = 100` 1 GB, and a
grid of more than 10⁶ points throws an `ArgumentError`. The local
superfluid density is the winding analogue of the local area estimator of Draeger and
Ceperley for droplets (docs/derivations.md §14), the correlation of the total winding with
the displacements of the links that leave the beads at r,

    ρ_s(r) = (L/(2dλβ)) ⟨W · Σ_links X_l δ(r - r_l)⟩,

with X_l the displacement of link l and r_l its first bead, each sample taking W·X_l
averaged over the periodic images of the links given the beads, and ρ(r) is the density of
the same beads. Each sample splits its L²⟨W²⟩/(2dλβ) over the links exactly, so the profile
weighted by the density averages to the global fraction, configuration by configuration. A
link is binned at its first bead, as [`Density`](@ref) reads it; locally the fraction can be
negative, and only that weighted average is the response to moving walls. Under the
[`TakahashiImada`](@ref) action the beads are binned at the shifted positions that `Density`
reads. A one-particle cosine-lattice reference shows fourth-order convergence of the global
fraction but only second-order convergence of the local profile.
"""
struct WindingSuperfluidFraction{P, V <: AbstractArray{Float64}, A}
    total::V        # dim: link displacement sums of the current sample
    profile::P                    # `GlobalWinding`, or the `LocalWinding` histograms
    acc::A                        # of the samples (L²E[W² | X], 2dλβN), see `push_ratio!`
end

"""
What `WindingSuperfluidFraction(s)` accumulates besides the global estimate: nothing. As the
sink of `mean_square_winding` it keeps nothing.
"""
struct GlobalWinding end

"""
What `WindingSuperfluidFraction(s, Cells(nbins))` accumulates besides the global estimate: the
histograms of the local superfluid weight and of the bead density on the grid of `Density`,
and the moments and bins of every link of the current sample, so that the image sums of a
link are evaluated once for the global and the local estimate.
"""
struct LocalWinding{H <: HistogramAccumulator, F1 <: AbstractArray{Float64}, F2 <: AbstractArray{Float64}, Z <: AbstractArray{Int}}
    nbins::Int
    L::Float64
    profile::H # nbins^dim points: local superfluid weight over beads per slice, per bin
    mean::F1         # dim: E[W | X] of the current sample
    first::F2        # dim × capacity M: ⟨X_l⟩ of each link of the current sample
    spread::F1       # capacity M: Σ_a Var(X_la) of each link of the current sample
    bin::Z              # capacity M: the bin of the first bead of each link
end

function LocalWinding(s::System, cells::Cells)
    bins, links = grid_points(cells.nbins, s.dim), capacity(s) * s.M
    return LocalWinding(
        cells.nbins, s.L, HistogramAccumulator(bins; denominators = bins), zeros(s.dim), zeros(s.dim, links), zeros(links), zeros(Int, links),
    )
end

WindingSuperfluidFraction(s::System) = winding_superfluid_fraction(s, GlobalWinding())
WindingSuperfluidFraction(s::System, cells::Cells) = winding_superfluid_fraction(s, LocalWinding(s, cells))

function winding_superfluid_fraction(s::System, profile)
    f = WindingSuperfluidFraction(zeros(s.dim), profile, per_particle_accumulator(s.ensemble))
    check_observable(f, s)
    return f
end

function check_observable(f::WindingSuperfluidFraction, s::System)
    is_confining(s.potential) && throw(ArgumentError("the winding estimator needs paths free to go round the box (confining is true)"))
    length(f.total) == s.dim && fits(f.profile, s) && fits_ensemble(f.acc, s) ||
        throw(ArgumentError("WindingSuperfluidFraction was built for a different dimension, particle number, bead count, box or ensemble"))
    return nothing
end
fits(::GlobalWinding, ::System) = true
fits(h::LocalWinding, s::System) =
    h.L == s.L && npoints(h.profile) == h.nbins^s.dim && size(h.first) == (s.dim, capacity(s) * s.M)

function observe!(f::WindingSuperfluidFraction{GlobalWinding}, s::System)
    square = mean_square_winding(GlobalWinding(), f.total, s, winding_sum!(f.total, s))
    push_ratio!(f.acc, s.L^2 * square, 2 * s.dim * s.λ * s.β * nparticles(s))
    return nothing
end

# The global sample is that of `WindingSuperfluidFraction(s)`, bit for bit: the same function,
# `mean_square_winding`, which also leaves μ = E[W | X] and, where links have image weight,
# the moments of every link in the profile. The local weight of link l is
# Σ_a (L μ_a ⟨X_la⟩ + Var(X_la)) = L E[W·X_l | X], whose sum over the links is L² E[W² | X].
# When no link has image weight it is L W⁰·Δ_l, zero for every link unless the path winds.
function observe!(f::WindingSuperfluidFraction{<:LocalWinding}, s::System)
    h, N = f.profile, nparticles(s)
    links = N * s.M
    checkbounds(h.mean, 1:s.dim)
    checkbounds(h.first, 1:s.dim, 1:links)
    checkbounds(h.spread, 1:links)
    checkbounds(h.bin, 1:links)
    reach = winding_sum!(f.total, s)
    bin_links!(h, s)
    fill!(h.spread, 0.0)
    push_ratio!(f.acc, s.L^2 * mean_square_winding(h, f.total, s, reach), 2 * s.dim * s.λ * s.β * N)
    if images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ))
        any(!iszero, h.mean) || (end_sample!(h.profile); return nothing)  # every local weight is zero
        # bounds: d ∈ 1:dim and link_index(s, p, j) ∈ 1:N M, checked above; p ∈ 1:N and
        # j ∈ 1:M under the System shape invariant
        @inbounds for p in 1:N, j in 1:s.M
            p′, j′ = successor(s, p, j)
            for d in 1:s.dim
                h.first[d, link_index(s, p, j)] = min_image(s.r[d, j′, p′] - s.r[d, j, p], s.L)
            end
        end
    end
    scale = 1 / (2 * s.dim * s.λ * s.β)
    # The links of the present particles only: the buffers hold the capacity, and the entries
    # beyond N M are stale. The histogram stays bounds-checked: it is only sized for the
    # system by the keyword constructor. bounds: l ∈ 1:N M and d ∈ 1:dim, checked above
    for l in 1:links
        weight = @inbounds h.spread[l]
        for d in 1:s.dim
            weight += s.L * (@inbounds h.mean[d] * h.first[d, l])
        end
        add_numerator!(h.profile, (@inbounds h.bin[l]), weight * scale)
    end
    end_sample!(h.profile)
    return nothing
end

# What `mean_square_winding` leaves in the sink it is given: nothing for the global form, the
# conditional mean winding and the moments of every link for the profile.
record_mean!(::GlobalWinding, ::Int, ::Float64) = nothing
record_link!(::GlobalWinding, ::Int, ::Int, ::Float64, ::Float64) = nothing
record_mean!(h::LocalWinding, d::Int, mean::Float64) = (h.mean[d] = mean; nothing)
function record_link!(h::LocalWinding, d::Int, l::Int, first::Float64, variance::Float64)
    h.first[d, l] = first
    h.spread[l] += variance
    return nothing
end

"""
Write the bin of the first bead of every link and add each bead to the density histogram.
Under the [`TakahashiImada`](@ref) action the beads are binned where [`Density`](@ref) reads
them.
"""
function bin_links!(h::LocalWinding, s::System)
    N = nparticles(s)
    checkbounds(h.bin, 1:(N * s.M))
    for j in 1:s.M
        x = observed_slice(s, j)
        weight = slice_position_weight(s, j) / s.M
        for p in 1:N
            i = box_bin(x, p, h.L, h.nbins)
            @inbounds h.bin[link_index(s, p, j)] = i   # bounds: p ∈ 1:N, j ∈ 1:M, checked above
            add_denominator!(h.profile, i, weight)     # bounds-checked: sized by the constructor
        end
    end
    return nothing
end

estimate(f::WindingSuperfluidFraction) = estimate(f.acc)

"""
    distribution(f::WindingSuperfluidFraction) -> (; axis, mean, error)

For `WindingSuperfluidFraction(s, Cells(nbins))`: bin centres along each coordinate (the same for
every dimension) and the local superfluid fraction ρ_s(r)/ρ(r) on the `nbins^dim` grid as a
vector in column-major order, as for [`Density`](@ref), with the error of each bin, that of
the ratio of its superfluid weight to its density; zero in a bin no bead has reached.
Multiplied by the density of `Density(s; nbins)` on the same grid and integrated over the
box it gives N times `estimate(f)`, ⟨N⟩ times it in the [`GrandCanonical`](@ref) ensemble. `WindingSuperfluidFraction(s)` accumulates no profile,
and this function has no method for it.
"""
function distribution(f::WindingSuperfluidFraction{<:LocalWinding})
    h = f.profile
    mean, error = estimate(h.profile)
    return (; axis = box_bin_centres(h.L, h.nbins), mean, error)
end

"""
    RotationalSuperfluidFraction(s; nbins = 50, rmax = L / 2)

Superfluid fraction of a confined system from its response to a slow rotation, the
non-classical rotational inertia ρ_s/ρ = 1 - I/I_cl, for the rotation about the axis through
the origin normal to the plane of the first two coordinates. I = (1/β) ∂² ln Z/∂ω² at ω = 0
is the moment of inertia of the path integral whose links turn with angular velocity ω, and
I_cl = m⟨Σ r⊥²⟩ the classical one, with r⊥ the distance from the axis and m = 1/2λ. With
the area A = ½ Σ_links r⊥ × Δr⊥ swept by the paths (Sindzingre, Klein and Ceperley) it is

    ρ_s/ρ = ⟨Σ_links |Δr⊥|²/(4λM) + A²/(λ²β)⟩ / ⟨Σ_beads r⊥²/(2λM)⟩,

the curvature of ln Z at the bead count M of the system, not only in the limit τ → 0: the
first term vanishes as τ → 0 and is what makes it exact at finite M. It applies to a system
held by a confining potential, trapped bosons or a droplet; a trapped system has a positive
fraction at low temperature even without exchange. It is exact only when the box is far
larger than the cloud: no bead may come near a box edge, where the trap has a seam and the
stored coordinates are wrapped, and no link may have weight in another periodic image. The
constructor throws an `ArgumentError` unless the potential confines
([`is_confining`](@ref PathIntegralMonteCarlo.is_confining)), `dim ≥ 2`, and the half side L/2 is at least six
thermal cloud sizes of one particle ([`cloud_size`](@ref PathIntegralMonteCarlo.cloud_size), which the
potential must implement), and the potential is invariant under rotation about the origin
([`is_rotation_invariant`](@ref PathIntegralMonteCarlo.is_rotation_invariant)). That bound is necessary, not
sufficient: a repulsive interaction widens the cloud, and the box must then be chosen larger
by the user. A system in a periodic box takes [`WindingSuperfluidFraction`](@ref).

`estimate(f)` returns the fraction, a ratio of two averages, with its error.
`distribution(f)` returns the local fraction ρ_s(r)/ρ(r) at the centres of `nbins` bins of
r⊥ up to `rmax`: each link adds |Δr⊥|²/(4λM) + A a/(λ²β), with a its own share of the area,
to the numerator of the bin of its first bead, and each bead its r⊥²/(2λM) to the
denominator. The profile, weighted by the denominator, averages to the global fraction when
no bead lies beyond `rmax`; locally it can be negative, and only that average is the
response to a rotation. Its error analysis keeps 64 block histograms of the numerators and
64 of the denominators, 1024 bytes per bin; more than 10⁶ bins throw an `ArgumentError`.
"""
struct RotationalSuperfluidFraction{H <: HistogramAccumulator, A <: RatioAccumulator}
    rmax::Float64
    profile::H # nbins points: local numerator over local denominator, per bin
    acc::A
end

function RotationalSuperfluidFraction(s::System; nbins::Integer = 50, rmax::Real = s.L / 2)
    nbins >= 1 || throw(ArgumentError("nbins must be positive"))
    rmax > 0 || throw(ArgumentError("rmax must be positive"))
    f = RotationalSuperfluidFraction(Float64(rmax), HistogramAccumulator(Int(nbins); denominators = Int(nbins)), RatioAccumulator())
    check_observable(f, s)
    return f
end

function check_observable(::RotationalSuperfluidFraction, s::System)
    check_cloud_in_box(s, "area estimator")
    s.dim >= 2 || throw(ArgumentError("a rotation needs at least two dimensions"))
    is_rotation_invariant(s.potential) || throw(ArgumentError("the area estimator needs a potential invariant under rotation about the origin"))
    return nothing
end

"""
In-plane coordinates of bead `j` of particle `p` and the minimum-image in-plane displacement
of the link that leaves it.
"""
@inline function plane_link(s::System, p::Int, j::Int)
    p′, j′ = successor(s, p, j)
    x, y = s.r[1, j, p], s.r[2, j, p]
    return x, y, min_image(s.r[1, j′, p′] - x, s.L), min_image(s.r[2, j′, p′] - y, s.L)
end

function observe!(f::RotationalSuperfluidFraction, s::System)
    checkbounds(s.r, 1:2, :, :)
    if s.action isa Chin
        links, area, radii, shift_diff = 0.0, 0.0, 0.0, 0.0
        for j in 1:s.M
            x̃ = observed_slice(s, j)
            c = slice_position_weight(s, j)
            @inbounds for p in 1:nparticles(s) # bounds: coordinates 1:2 checked above; p ∈ 1:N and j ∈ 1:M under the System shape invariant
                x, y, Δx, Δy = plane_link(s, p, j)
                r̃² = x̃[1, p]^2 + x̃[2, p]^2
                links += Δx^2 + Δy^2
                area += x * Δy - y * Δx
                radii += c * r̃²
                shift_diff += c * r̃² - (x^2 + y^2)
            end
        end
        area /= 2
        push!(f.acc, links / (4 * s.λ * s.M) + shift_diff / (2 * s.λ * s.M) + area^2 / (s.λ^2 * s.β), radii / (2 * s.λ * s.M))
        nbins = npoints(f.profile)
        width = f.rmax / nbins
        for j in 1:s.M
            x̃ = observed_slice(s, j)
            c = slice_position_weight(s, j)
            for p in 1:nparticles(s)
                x, y, Δx, Δy = plane_link(s, p, j)
                r̃² = x̃[1, p]^2 + x̃[2, p]^2
                i = floor(Int, sqrt(r̃²) / width) + 1
                i <= nbins || continue
                add_numerator!(
                    f.profile, i,
                    (Δx^2 + Δy^2) / (4 * s.λ * s.M) + (c * r̃² - (x^2 + y^2)) / (2 * s.λ * s.M) + area * (x * Δy - y * Δx) / (2 * s.λ^2 * s.β),
                )
                add_denominator!(f.profile, i, c * r̃² / (2 * s.λ * s.M))
            end
        end
        end_sample!(f.profile)
        return nothing
    end
    links, area, radii = 0.0, 0.0, 0.0
    @inbounds for p in 1:nparticles(s), j in 1:s.M # bounds: coordinates 1:2 checked above; p ∈ 1:N and j ∈ 1:M under the System shape invariant
        x, y, Δx, Δy = plane_link(s, p, j)
        links += Δx^2 + Δy^2
        area += x * Δy - y * Δx
        radii += x^2 + y^2
    end
    area /= 2
    push!(f.acc, links / (4 * s.λ * s.M) + area^2 / (s.λ^2 * s.β), radii / (2 * s.λ * s.M))
    # The profile checks its own indices.
    nbins = npoints(f.profile)
    width = f.rmax / nbins
    for p in 1:nparticles(s), j in 1:s.M
        x, y, Δx, Δy = plane_link(s, p, j)
        r² = x^2 + y^2
        i = floor(Int, sqrt(r²) / width) + 1
        i <= nbins || continue
        add_numerator!(f.profile, i, (Δx^2 + Δy^2) / (4 * s.λ * s.M) + area * (x * Δy - y * Δx) / (2 * s.λ^2 * s.β))
        add_denominator!(f.profile, i, r² / (2 * s.λ * s.M))
    end
    end_sample!(f.profile)
    return nothing
end

estimate(f::RotationalSuperfluidFraction) = estimate(f.acc)

"""
    distribution(f::RotationalSuperfluidFraction) -> (; axis, mean, error)

Centres of the bins of the distance r⊥ from the rotation axis and the local superfluid
fraction ρ_s(r)/ρ(r) in each, with the error of that ratio; zero in a bin no bead has
reached.
"""
function distribution(f::RotationalSuperfluidFraction)
    mean, error = estimate(f.profile)
    return (; axis = radial_bin_centres(f.rmax, npoints(f.profile)), mean, error)
end

"""
    ParticleNumber(s)

Number of particles N of each configuration, which varies in the [`GrandCanonical`](@ref)
ensemble. `estimate(n)` returns ⟨N⟩ with its error, and `distribution(n)` the particle numbers
0..capacity and the probability of each, from which a run that reaches the capacity, where
the sampled ensemble is cut off, can be seen. In the [`Canonical`](@ref) ensemble N is fixed
and the estimate has no error.
"""
struct ParticleNumber{H <: HistogramAccumulator, A <: BinningAccumulator}
    profile::H # capacity + 1 points, N = 0..capacity, over one shared denominator, the samples
    acc::A
end

function ParticleNumber(s::System)
    n = ParticleNumber(HistogramAccumulator(capacity(s) + 1), BinningAccumulator())
    check_observable(n, s)
    return n
end

function check_observable(n::ParticleNumber, s::System)
    npoints(n.profile) == capacity(s) + 1 || throw(ArgumentError("ParticleNumber was built for a different capacity"))
    return nothing
end

function observe!(n::ParticleNumber, s::System)
    add_numerator!(n.profile, nparticles(s) + 1, 1.0)
    add_denominator!(n.profile, 1, 1.0)
    end_sample!(n.profile)
    push!(n.acc, Float64(nparticles(s)))
    return nothing
end

estimate(n::ParticleNumber) = estimate(n.acc)

"""
    distribution(n::ParticleNumber) -> (; axis, mean, error)

The particle numbers 0..capacity and the fraction of the samples with each, with its error.
"""
function distribution(n::ParticleNumber)
    mean, error = estimate(n.profile)
    return (; axis = 0:(npoints(n.profile) - 1), mean, error)
end

"""
Normalised weights of the log weight T x over the points, and the log-likelihood of the
probabilities `q`.
"""
function discrete_gaussian_model(T::Matrix{Float64}, q::Vector{Float64}, x::Vector{Float64})
    logw = T * x
    top = maximum(logw)
    weights = exp.(logw .- top)
    Z = sum(weights)
    return weights ./ Z, sum(q .* logw) - top - log(Z)
end

"""
Maximum-likelihood discrete Gaussian P(n) ∝ e^{-a(n - ν)²} on the integers `axis`, normalised
over `axis` alone, for the point probabilities `p`; returns `(; a, ν)`. Without `shifted` the
centre is ν = 0 and only `a` is fitted. P is an exponential family with the statistics
(-n², n) and natural parameters (a, 2aν), whose log-likelihood on the finite `axis` is concave
for every real a, so Newton's method with backtracking on it finds the maximum, where the
model's ⟨n²⟩ (and ⟨n⟩) equal the data's. Throws an `ArgumentError` when no fit with a > 0
exists: the data lie on two points or fewer (one without `shifted`), where the maximum is at
a = ∞; the data are as wide as the uniform distribution or wider, where it lies at a ≤ 0; or
the iteration does not converge, as for data on the extreme points of `axis` alone.
"""
function fit_discrete_gaussian(axis::AbstractVector{<:Integer}, p::AbstractVector{Float64}; shifted::Bool)
    free = shifted ? 2 : 1
    count(>(0), p) > free ||
        throw(ArgumentError("the maximum-likelihood discrete Gaussian does not exist when the distribution lies on $free points or fewer"))
    q = p ./ sum(p)
    n0 = shifted ? round(Int, sum(q .* axis)) : 0
    t = Float64.(axis .- n0)
    # the statistics (-t², t) of the log weight -a t² + η t, with η held at zero when not shifted
    T = hcat(-(t .^ 2), t)[:, 1:free]
    data = T' * q
    mean_t = sum(q .* t)
    a0 = 1 / (2 * max(sum(q .* t .^ 2) - mean_t^2, 0.1))
    x = [a0, 2a0 * mean_t][1:free]
    w, ℓ = discrete_gaussian_model(T, q, x)
    converged = false
    for _ in 1:500
        modelled = T' * w
        grad = data - modelled
        gmax = maximum(abs, grad)
        if gmax < 1.0e-8
            converged = true
            break
        end
        step = (T' * (w .* T) - modelled * modelled') \ grad
        α, moved = 1.0, false
        # Near the maximum Δℓ = O(‖grad‖²) can fall below floating-point rounding of ℓ while
        # grad is still above 1e-8; accept a step that stays on the flat top and lowers grad.
        ℓtol = 1.0e-12 * max(1.0, abs(ℓ))
        while α > 1.0e-12
            trial = x + α * step
            trial == x && break
            wt, ℓt = discrete_gaussian_model(T, q, trial)
            if ℓt > ℓ || (ℓt >= ℓ - ℓtol && maximum(abs, data - T' * wt) < gmax)
                x, w, ℓ, moved = trial, wt, ℓt, true
                break
            end
            α /= 2
        end
        # a step that no longer raises the log-likelihood in floating point has reached its resolution
        if !moved
            converged = gmax < 1.0e-6
            break
        end
    end
    converged || throw(ArgumentError("the maximum-likelihood discrete Gaussian did not converge: the distribution has no fit with a > 0"))
    x[1] > 0 || throw(ArgumentError("the distribution is as wide as the uniform one or wider, so it has no discrete Gaussian fit"))
    return (; a = x[1], ν = shifted ? n0 + x[2] / (2x[1]) : 0.0)
end

"""Probabilities `p` with the points of `support` raised to at least 10⁻⁹ and the others zero."""
supported(p::Vector{Float64}, support::BitVector) = ifelse.(support, max.(p, 1.0e-9), 0.0)

"""
    luttinger_parameter(n::ParticleNumber, w::WindingNumber) -> (; mean, error)

Luttinger parameter K of a one-dimensional gas on a ring, from the distributions of the
particle number N and of the winding number W that `distribution(n)` and `distribution(w)`
return. At low temperature the zero modes of a Luttinger liquid of length L at inverse
temperature β are the discrete Gaussians P(N) ∝ e^{-a(N - ν)²} and P(W) ∝ e^{-bW²} on the
integers, with a = πβv/(2KL), b = πL/(2Kβv) and v the sound velocity, so that
K = π/(2√(ab)) without v (docs/derivations.md §22). The function fits a, ν and b by maximum
likelihood, each normalised over the range of its histogram, 0..capacity for N and
-wmax..wmax for W, and returns K with the error of the delete-one-block jackknife over the
32 to 63 blocks that the error analysis keeps (docs/derivations.md §16), the bias-corrected
mean included. Both observables should have measured the same samples, and the error then
holds the correlation of N and W. Unlike π√(⟨W²⟩⟨δN²⟩), which is K only when both
distributions are wide, it holds when either is narrow: for hard points (a Tonks gas, K = 1)
at β = 1.7, L = 3, μ = 4.5, where ⟨δN²⟩ = 0.13, that product is 0.84 for the exact
distributions (test/scenarios/luttinger_tonks.jl).

A particle number or winding of the full histogram that a deleted block lacks enters the fit
of that block with the probability 10⁻⁹, so that a rare value in one block widens the error
and does not stop the call.

The form holds when the temperature is low against the Fermi energy of the gas and the ring is
long against the thermal length: the dispersion is then linear and only the zero modes
matter. The error of the fit is a statistical one; the systematic error of the form itself
is not included. The winding along one coordinate is read, so `w` must belong to a
one-dimensional system. Throws an `ArgumentError` when the system has more than one
coordinate, when the histograms differ in block length or in the number of complete blocks, as
they do when one observable has seen more samples than the other (a difference of less than
a block is not detected), when `n` lies on fewer than three particle numbers, as it does in
the [`Canonical`](@ref) ensemble, where N does not fluctuate and a is not defined, when `w`
lies on a single winding, and when a fit with a > 0 does not exist, as for a histogram as
wide as the uniform one.
"""
function luttinger_parameter(n::ParticleNumber, w::WindingNumber)
    length(w.total) == 1 || throw(ArgumentError("the Luttinger parameter needs a one-dimensional system, WindingNumber has $(length(w.total)) coordinates"))
    N, W = collect(0:(npoints(n.profile) - 1)), collect((-w.wmax):w.wmax)
    supportN, supportW = distribution(n).mean .> 0, distribution(w).mean .> 0
    return jackknife(n.profile, w.profile) do pN, pW
        a = fit_discrete_gaussian(N, supported(pN, supportN); shifted = true).a
        b = fit_discrete_gaussian(W, supported(pW, supportW); shifted = false).a
        return π / (2 * sqrt(a * b))
    end
end

"""
    Compressibility(s)

Isothermal compressibility from the fluctuations of the particle number in the
[`GrandCanonical`](@ref) ensemble,

    κ_T = β V ⟨δN²⟩ / ⟨N⟩²,    ⟨δN²⟩ = ⟨N²⟩ - ⟨N⟩²,

with V = L^d the volume of the box; it is (V/⟨N⟩²) ∂⟨N⟩/∂μ at fixed β and V. For a uniform
system in the periodic box it is the compressibility of the fluid. A trapped system has no
volume of its own, so there κ_T⟨N⟩²/V = β⟨δN²⟩ = ∂⟨N⟩/∂μ is the quantity to read. Throws an
`ArgumentError` in the [`Canonical`](@ref) ensemble, where N does not fluctuate.

`estimate(k)` returns κ_T with its error, from the blocked variance of the series
∂κ_T/∂⟨N²⟩ N² + ∂κ_T/∂⟨N⟩ N to first order in the errors of the two means (delta method), as for
the ratio of [`RatioAccumulator`](@ref).

The particle number moves only through insert and remove, and a worldline inside an exchange
cycle cannot be removed, so N mixes slowly near condensation: its autocorrelation time grows
with βμ, with the dimension and with the volume. The blocked error is reliable only when the
run spans about 10³ of those times. A shorter run that stays near the capacity reports a κ_T
that is too small together with an error that is too small; ideal bosons in a 2D trap at
β = 12 with ⟨N⟩ = 6.6 of 8 gave errors seven times too small after 4·10⁵ steps. Independent
replicas show it: compare their spread with the blocked error.
"""
struct Compressibility{A <: RatioAccumulator}
    βV::Float64               # β L^d, the factor of the variance in κ_T
    moments::A # the joint series N² and N
end

function Compressibility(s::System)
    k = Compressibility(s.β * s.L^s.dim, RatioAccumulator())
    check_observable(k, s)
    return k
end

function check_observable(k::Compressibility, s::System)
    fixed_particle_number(s) && throw(ArgumentError("the compressibility needs the grand-canonical ensemble, where N fluctuates"))
    k.βV == s.β * s.L^s.dim || throw(ArgumentError("Compressibility was built for a different box or temperature"))
    return nothing
end

function observe!(k::Compressibility, s::System)
    N = Float64(nparticles(s))
    push!(k.moments, N^2, N)
    return nothing
end

# a = ⟨N²⟩ and b = ⟨N⟩; the coefficients are ∂κ/∂⟨N²⟩ and ∂κ/∂⟨N⟩.
compressibility_terms(k::Compressibility) = (a, b) -> (k.βV * (a - b^2) / b^2, k.βV / b^2, -2 * k.βV * a / b^3, 1.0)
estimate(k::Compressibility) = delta_method(compressibility_terms(k), k.moments)
replica_error(k::Compressibility) = delta_replica_error(compressibility_terms(k), k.moments)

# G-sector estimators (docs/derivations.md §12.7). They take a sample at every scheduled step
# in either sector: a closed configuration adds one to their count of Z samples, an open one
# adds its worm with the weight 1/(C M), C the constant of the extended weight (§12). The
# ratio of the two is normalised against the Z sector, whatever the sector weight.

"""
The G-sector estimators: its subtypes, built with the moves whose [`OpenClose`](@ref) defines
the G sector and held in their field `worm`. Internal, as the rest of the G-sector interface
(docs/architecture/decisions/0040-no-public-g-sector-interface.md).
"""
abstract type GSectorEstimator end

"""
Whether observable `o` takes the samples that [`measure!`](@ref) schedules in `sector`. An
observable of closed configurations takes those of `Sector.Z` only; the G-sector estimators,
the subtypes of `GSectorEstimator`, take both.
"""
observes(o, sector::Sector.T) = sector == Sector.Z
observes(::GSectorEstimator, ::Sector.T) = true

"""
Throw an `ArgumentError` unless observable `o` fits `s` and the moves it is measured with.
Only the G-sector estimators depend on the moves.
"""
check_observable(o, s::System, ::Tuple) = check_observable(o, s)
function check_observable(o::GSectorEstimator, s::System, moves::Tuple)
    check_observable(o, s)
    return check_worm(o.worm, s, moves)
end

"""The [`OpenClose`](@ref) of a move tuple, which defines the G sector; throws when it holds none."""
worm_move(::Tuple{}) = throw(ArgumentError("a G-sector estimator needs the moves to hold an OpenClose, which defines the G sector"))
worm_move(moves::Tuple{OpenClose, Vararg}) = first(moves)
worm_move(moves::Tuple) = worm_move(Base.tail(moves))

"""
Throw an `ArgumentError` unless `worm`, the [`OpenClose`](@ref) a G-sector estimator was
built with, is the one among `moves`, and a worm open in `s` has its largest gap. Otherwise
the estimator would divide by the constant C of another extended ensemble than the one sampled.
"""
function check_worm(worm::OpenClose, s::System, moves::Tuple)
    worm_move(moves) === worm ||
        throw(ArgumentError("the G-sector estimator was built with another OpenClose than the one among the moves"))
    worm_open(s) && worm_state(s).limit != largest_gap(worm, s) &&
        throw(ArgumentError("the open worm has the largest gap $(worm_state(s).limit) and the OpenClose of the estimator $(largest_gap(worm, s)); bring the system to Sector.Z with the moves that opened it (to_sector!)"))
    return nothing
end

"""Weight 1/(C M) of one G sample of `s`, with C the constant of the G sector of `worm`."""
worm_sample_weight(worm::OpenClose, s::System) = 1 / (sector_constant(worm, s) * s.M)

"""
Candidates of the two ends of an open worm, over which the G-sector estimators average
(docs/derivations.md §12.7): column 1 of `heads` and `tails` is the stored end, the further
columns are regrown, and `a` and `b` hold their weights normalised to sum to one.
"""
struct EndCandidates{F2 <: AbstractArray{Float64}, F1 <: AbstractArray{Float64}}
    heads::F2 # dim × (regrowths + 1)
    tails::F2 # dim × (regrowths + 1)
    a::F1     # regrowths + 1: weights of the head candidates
    b::F1     # regrowths + 1: weights of the tail candidates
end

EndCandidates(dim::Int, regrowths::Int) = EndCandidates(zeros(dim, regrowths + 1), zeros(dim, regrowths + 1), ones(regrowths + 1), ones(regrowths + 1))

"""
    AbstractMomenta

The set of momenta k = 2πn/L at which [`GreensFunction`](@ref) and [`DensityITCF`](@ref)
sample: [`MomentumShells`](@ref) or [`MomentumGrid`](@ref). The set is closed.
"""
abstract type AbstractMomenta end

"""
    MomentumShells()

The momenta of a [`GreensFunction`](@ref) or [`DensityITCF`](@ref) averaged over each shell
of equal |n| of the ball |n| ≤ nmax, one value per shell, with the axis |k| = 2π|n|/L. The
default, and the right choice for an isotropic system, where the vectors of a shell are
equivalent and their mean has the smaller error.
"""
struct MomentumShells <: AbstractMomenta end

"""
    MomentumGrid()

Every momentum vector of the cube |n_a| ≤ nmax of a [`GreensFunction`](@ref) or
[`DensityITCF`](@ref), one value per vector, with the axis 2πm/L, m = -nmax..nmax, of one
component. It is the choice for a lattice or any potential that breaks the rotations of the
box, where vectors of one shell, such as (1, 0) and (0, 1) of a rectangular cell or (5, 0)
and (4, 3) of a square one, are inequivalent.
"""
struct MomentumGrid <: AbstractMomenta end

"""
    GreensFunction(s, moves, momenta = MomentumShells(); nmax = 0, regrowths = 4)

Matsubara Green's function of the plane waves of the box, G(k, t) = ⟨a_k†(t) a_k(0)⟩ with
a_k = L^(-d/2) ∫e^{-ik·x} ψ(x) dx, for the momenta k = 2πn/L of the torus with integer
vectors n, at the imaginary times t = gτ for every gap g = 1..m̄ of the worm, m̄ the largest
gap of the [`OpenClose`](@ref) among `moves`. With `momenta` = [`MomentumShells`](@ref)(), the
default, it is averaged over each shell of equal |n| of the ball |n| ≤ `nmax`; with
[`MomentumGrid`](@ref)() it is resolved at every vector of the cube |n_a| ≤ `nmax`. The default `nmax = 0` is the
uniform mode k = 0 alone in either. A particle is removed at time 0 and
restored at t, and the other N - 1 particles propagate in between; it is -G(k, -t) in the
convention G(k, t) = -⟨T a_k(t) a_k†(0)⟩. It is estimated from the gap and the head-tail
displacement h - t of the worm (docs/derivations.md §12.7):
G(k, gτ) = ⟨[gap = g] cos(k·(h - t))/(C M L^d)⟩/⟨[closed]⟩ over the samples of
[`measure!`](@ref), which takes them in both sectors, with C the constant of the G-sector
weight at the sector weight of the measurement. On a torus G(k, t → 0) is the occupation n_k
of the mode k, its momentum distribution, and for ideal bosons G(k, t) = e^{λk²t} n_k. The
estimator is even in k sample by sample, so the grid is symmetric under n → -n.

**End regrowth.** Given the rest of the configuration, the head depends only on the bead
before it and the tail only on the bead after it. At each sample the estimator draws
`regrowths` further positions of each end from the free link ρ₀(τ) out of that neighbour,
weighs every candidate with its potential and pair action, and averages cos(k·(x - y)) over
every head-tail pair of candidates, the stored ends included, with the product of their
normalised weights, as [`OneBodyDensityMatrix`](@ref) does at the gap of one link
(docs/derivations.md §12.7). This is a conditional expectation, unbiased for every number of
candidates. It applies at every gap except M - 1 when the links of the two ends couple, through
a pair interaction or as the one link of a head cycle of one particle; there the stored ends
are used. The gain grows with |k| and falls with the number of beads M, whose longer open
chains leave a smaller part of the displacement to the end links: for three bosons on a ring
or torus of side 2.5 at β = 1, `regrowths = 4` divides the CPU time of G(k ≠ 0, t) at fixed
error by about 10 on average at M = 4, 3 to 4 at M = 16 and 1.3 at M = 64, at 1.1 to 1.4 times
the run time; at M = 64 it breaks even at the lowest shell |n| = 1 and wins above it, and
`regrowths = 0` then saves the run time. The uniform mode does not depend on the ends, so
with `nmax = 0` nothing is regrown, and `regrowths = 0` keeps the stored ends at every k. With
regrowths the k = 0 row of `nmax > 0` equals that of `nmax = 0` up to the rounding of the
normalised weights, 10⁻¹² relative. The draws take the generator of the system, so a chain
that measures G(k ≠ 0, t) with `regrowths > 0`, on either set of momenta, differs in its
random numbers from one that does not. Each sample costs one complex exponential per axis
and candidate, nmax products for the other harmonics, and per vector of the ball (shells) or
the cube (grid) one product over the axes per candidate for the head and one for the tail.
The grid sums over all (2nmax + 1)^d vectors of the cube: as many as the shells in one
dimension and, at large nmax and every number of candidates, about 4/π (two dimensions) or
6/π (three) times as many.

In the grand-canonical ensemble ([`GrandCanonical`](@ref)) the same ratio is the average
Σₙ P(n) Gₙ(k, t) of the canonical Green's functions over the distribution P(n) of the
particle number, each propagated with the Hamiltonian H; the Green's function propagated with
H - μN is e^{-μt} times it (docs/derivations.md §12.8).

It is the G(k, t) of the discretised path integral: the head and the tail carry the full bead
weight e^{-τV} (the effective potential W of [`TakahashiImada`](@ref) under that action), not
the symmetric half weights of the operator e^{-τV/2} e^{-τK} e^{-τV/2}. The two agree for a
uniform system and differ by the factor e^{-τ[V(x) + V(y)]/2} under the integral otherwise,
a relative bias of order τ against the continuum G(k, t) at every order of the action: under
`TakahashiImada` it dominates the fourth-order error of the action. The tests compare with
exact finite-M values that contain this convention.

`nmax` is at most `largest_nmax(dim)`, the largest cut-off whose cube of integer vectors
|n_a| ≤ nmax holds no more than 10⁴ of them: 4999 in one dimension, 49 in two, 10 in three.
The shells are enumerated from that cube, and a sample sums over the vectors of the ball or
the cube. Each row (shell or grid vector) and gap is a point of the error analysis, which
keeps 64 block histograms of the rows × m̄ points (`HistogramAccumulator`), 512 bytes per
point and at most 10⁶ points: in one dimension a large `nmax` holds nmax + 1 shells, 2.5 MB
per gap at `nmax = 4999`, and the grid of 99² vectors at `nmax = 49` in two dimensions takes
5 MB per gap. The constructor throws an `ArgumentError` naming `nmax` and m̄ when the rows
and gaps exceed 10⁶ points.

Throws an `ArgumentError` for an `nmax` outside 0..`largest_nmax(dim)` or a negative
`regrowths`. `moves` must be the
tuple the estimator is measured with, and `measure!` throws an `ArgumentError` otherwise.
`distribution(G)` returns the momentum axis and the times gτ as its axes, and G(k, gτ) with
its errors as matrices, one row per shell or grid vector and one column per time.
"""
struct GreensFunction{
        S <: AbstractMomenta, W <: OpenClose,
        ZM <: AbstractArray{Int}, ZV <: AbstractArray{Int}, FK <: AbstractArray{Float64},
        E <: EndCandidates, CW <: AbstractArray{ComplexF64}, FT <: AbstractArray{Float64}, H <: HistogramAccumulator,
    } <: GSectorEstimator   # S records what the rows of `distribution` are; no field holds it
    worm::W
    τ::Float64
    L::Float64
    volume::Float64                 # L^d
    vectors::ZM                     # d × vectors: the integer vectors n sampled
    row::ZV                         # vectors: the row of each, its shell or itself
    multiplicity::ZV                # rows: number of vectors in the row
    k::FK                           # the momentum axis: |k| per shell, or the k_a of one grid axis
    ends::E                         # candidates of the head and the tail and their weights
    head_waves::CW                  # (2nmax + 1) × d × candidates buffer: e^{2πi m x_a/L} of the head candidates, m = -nmax..nmax
    tail_waves::CW                  # the same for the tail candidates
    terms::FT                       # rows buffer: Σ over the row of the regrown cos(k·Δ)
    profile::H                      # rows × m̄ points, row fastest: the row mean of the regrown cos(k·Δ)/(C M L^d) of the G samples with gap g, over the Z samples
end

function GreensFunction{S}(
        worm::W, τ::Float64, L::Float64, volume::Float64,
        vectors::ZM, row::ZV, multiplicity::ZV, k::FK,
        ends::E, head_waves::CW, tail_waves::CW, terms::FT, profile::H,
    ) where {
        S <: AbstractMomenta, W <: OpenClose,
        ZM <: AbstractArray{Int}, ZV <: AbstractArray{Int}, FK <: AbstractArray{Float64},
        E <: EndCandidates, CW <: AbstractArray{ComplexF64}, FT <: AbstractArray{Float64}, H <: HistogramAccumulator,
    }
    return GreensFunction{S, W, ZM, ZV, FK, E, CW, FT, H}(
        worm, τ, L, volume, vectors, row, multiplicity, k, ends, head_waves, tail_waves, terms, profile,
    )
end

"""
Largest momentum cut-off `nmax` of [`GreensFunction`](@ref) in `d` dimensions: the cube of
integer vectors with |n_a| ≤ nmax, which the shells are enumerated from and which bounds the
vectors of a sample, holds at most 10⁴ of them, (2nmax + 1)^d ≤ 10⁴.
"""
largest_nmax(d::Int) = (floor(Int, 1.0e4^(1 / d)) - 1) ÷ 2

function GreensFunction(
        s::System, moves::Tuple, momenta::AbstractMomenta = MomentumShells(); nmax::Integer = 0, regrowths::Integer = 4,
    )
    0 <= nmax <= largest_nmax(s.dim) ||
        throw(ArgumentError("nmax must lie in 0..$(largest_nmax(s.dim)) in $(s.dim) dimensions, got $nmax"))
    regrowths >= 0 || throw(ArgumentError("regrowths must be non-negative, got $regrowths"))
    n = Int(nmax)
    worm = worm_move(moves)
    vectors, row, multiplicity, k = momentum_rows(s.dim, n, s.L, momenta)
    rows, mbar = length(multiplicity), largest_gap(worm, s)
    rows * mbar <= MAX_POINTS || throw(
        ArgumentError(
            "GreensFunction at nmax = $n has $rows rows of momenta at each of $mbar gaps, more than the $MAX_POINTS points " *
                "of its histogram; lower nmax or the largest gap of the OpenClose"
        ),
    )
    # the uniform mode does not depend on the ends, so it alone needs no candidates
    candidates = n == 0 ? 1 : Int(regrowths) + 1
    return GreensFunction{typeof(momenta)}(
        worm, s.τ, s.L, s.L^s.dim, vectors, row, multiplicity, k, EndCandidates(s.dim, candidates - 1),
        zeros(ComplexF64, 2n + 1, s.dim, candidates), zeros(ComplexF64, 2n + 1, s.dim, candidates), zeros(rows),
        HistogramAccumulator(rows * mbar),
    )
end

"""
The integer vectors n of `d` components that `momenta` samples as the columns of a matrix,
the row of each, the number of vectors per row, and the momentum axis on the box of side `L`.
The cube |n_a| ≤ `nmax` is enumerated with the first component fastest. Shells keep the ball
|n| ≤ `nmax` and give each shell a row, in order of increasing |n|, with the axis |k|; the
grid keeps the cube and gives each vector its own row, with the axis k_a = 2πm/L,
m = -nmax..nmax, of every component.
"""
function momentum_rows(d::Int, nmax::Int, L::Float64, ::MomentumShells)
    side = 2nmax + 1
    norm2(index::Int) = sum(cube_component(index, a, nmax)^2 for a in 1:d)
    inside = [index for index in 0:(side^d - 1) if norm2(index) <= nmax^2]
    vectors = [cube_component(index, a, nmax) for a in 1:d, index in inside]
    norms = sort!(unique!(Int[norm2(index) for index in inside]))
    row = Int[searchsortedfirst(norms, norm2(index)) for index in inside]
    multiplicity = Int[count(==(i), row) for i in eachindex(norms)]
    return vectors, row, multiplicity, 2π .* sqrt.(norms) ./ L
end

function momentum_rows(d::Int, nmax::Int, L::Float64, ::MomentumGrid)
    vectors = [cube_component(index, a, nmax) for a in 1:d, index in 0:((2nmax + 1)^d - 1)]
    k = [2π * m / L for m in (-nmax):nmax]
    return vectors, collect(axes(vectors, 2)), ones(Int, size(vectors, 2)), k
end

"""Component `a` of the vector of the cube |n_a| ≤ `nmax` at the 0-based `index`, the first component fastest."""
cube_component(index::Int, a::Int, nmax::Int) = mod(div(index, (2nmax + 1)^(a - 1)), 2nmax + 1) - nmax

function check_observable(o::GreensFunction, s::System)
    o.τ == s.τ && o.L == s.L && size(o.vectors, 1) == s.dim &&
        npoints(o.profile) == length(o.multiplicity) * largest_gap(o.worm, s) ||
        throw(ArgumentError("GreensFunction was built for a different time step, box, dimension or largest gap"))
    return nothing
end

# The gap indexes the profile bounds-checked: `observe!` is public and may be called with a
# worm that another OpenClose opened.
function observe!(o::GreensFunction, s::System)
    if worm_open(s)
        row_terms!(o, s)
        weight = worm_sample_weight(o.worm, s) / o.volume
        offset = (worm_gap(s) - 1) * length(o.terms)
        for i in eachindex(o.terms)
            add_numerator!(o.profile, offset + i, weight * (o.terms[i] / o.multiplicity[i]))
        end
    else
        add_denominator!(o.profile, 1, 1.0)
    end
    end_sample!(o.profile)
    return nothing
end

"""
Fill `o.terms` with the sum over each row, a shell or a grid vector, of cos(k·(h - t)),
averaged over the end candidates. The plane waves have the period L of the box, so the ends
need no choice of image. Over the candidates, Σᵢⱼ aᵢ bⱼ cos(k·(xᵢ - yⱼ)) is the real part of
(Σᵢ aᵢ e^{ik·xᵢ})(Σⱼ bⱼ e^{ik·yⱼ})*, a cost linear in the candidates.
"""
function row_terms!(o::GreensFunction, s::System)
    # nmax = 0: the one vector k = 0 has cos = 1 whatever the ends, which are not read
    length(o.terms) == 1 && (o.terms[1] = 1.0; return o.terms)
    n = regrow_ends!(o.ends, s)
    plane_waves!(o.head_waves, o.ends.heads, n, o.L)
    plane_waves!(o.tail_waves, o.ends.tails, n, o.L)
    nmax = (size(o.head_waves, 1) - 1) ÷ 2
    fill!(o.terms, 0.0)
    for v in axes(o.vectors, 2)
        head, tail = zero(ComplexF64), zero(ComplexF64)
        for i in 1:n
            zh, zt = complex(o.ends.a[i]), complex(o.ends.b[i])
            for a in axes(o.vectors, 1)
                m = o.vectors[a, v] + nmax + 1
                zh *= o.head_waves[m, a, i]
                zt *= o.tail_waves[m, a, i]
            end
            head += zh
            tail += zt
        end
        o.terms[o.row[v]] += real(head * conj(tail))
    end
    return o.terms
end

"""
Fill `waves[m + nmax + 1, a, i]` with e^{2πi m x_a/L} for m = -nmax..nmax, the components a of
the first `n` columns x of `x`, by powers of one complex exponential per component.
"""
function plane_waves!(waves::AbstractArray{ComplexF64, 3}, x::AbstractMatrix{Float64}, n::Int, L::Float64)
    nmax = (size(waves, 1) - 1) ÷ 2
    for i in 1:n, a in axes(x, 1)
        z = cispi(2 * x[a, i] / L)
        w = one(ComplexF64)
        waves[nmax + 1, a, i] = w
        for m in 1:nmax
            w *= z
            waves[nmax + 1 + m, a, i] = w
            waves[nmax + 1 - m, a, i] = conj(w)
        end
    end
    return waves
end

"""
    distribution(G::GreensFunction) -> (; axis = (k, t), mean, error)

The momentum axis k and the imaginary times t = gτ for g = 1..m̄ as the axes, and the
Green's function with the error of each value as matrices, one row per momentum and one
column per time, of the same type for both sets of momenta. With [`MomentumShells`](@ref) the
rows are the shells and k their |k| = 2π|n|/L, so `mean[i, g]` is G(|k_i|, gτ). With
[`MomentumGrid`](@ref) k holds the 2nmax + 1 values 2πm/L of one
component (the same along every axis) and the rows are the (2nmax + 1)^d vectors in
column-major order, so that `reshape(mean, ntuple(_ -> length(k), d)..., :)[i₁, …, i_d, g]`
is G((k[i₁], …, k[i_d]), gτ). Each value is a ratio of the G-sector sum to the count of
closed samples. Throws an `ArgumentError` before the first sample of a closed configuration,
which the normalisation needs.
"""
function distribution(o::GreensFunction)
    mean, error = estimate(o.profile)
    rows = length(o.multiplicity)
    times = npoints(o.profile) ÷ rows
    t = range(o.τ; step = o.τ, length = times)
    return (; axis = (copy(o.k), t), mean = reshape(mean, rows, times), error = reshape(error, rows, times))
end

"""
    DensityITCF(s, momenta = MomentumShells(); nmax = 1)

Density imaginary-time correlation function (ITCF) F(q, t) = ⟨ρ(q, t) ρ(-q, 0)⟩ / ⟨N⟩ of a
closed configuration (Z sector), with Fourier density modes ρ_j(q) = Σ_{p=1}^N e^{-i q·r_{p,j}},
for the reciprocal-lattice wavevectors q = 2πn/L of the box and imaginary-time lags
t = kτ for k = 0, 1, …, ⌊M/2⌋ (using time-translation and time-reversal symmetry
F(q, t) = F(q, β - t); docs/derivations.md §30).

With `momenta` = [`MomentumShells`](@ref)(), the default, F(q, t) is averaged over each shell
of equal |n| of the ball |n| ≤ `nmax`; with [`MomentumGrid`](@ref)() it is resolved at every
vector of the cube |n_a| ≤ `nmax`. At t = 0, F(q, 0) = S(q) is the static structure factor,
and at q = 0, F(0, t) = ⟨N²⟩/⟨N⟩ (equal to N in [`Canonical`](@ref)). Under the
[`TakahashiImada`](@ref) action every bead is read at x + (τ²λ/6)∇V(x).

In the [`GrandCanonical`](@ref) ensemble the shared denominator of the
[`HistogramAccumulator`](@ref) is M N per Z-sector sample, giving
F(q, kτ) = ⟨(1/M) Σ_j Re[ρ_j(q) ρ*_{j+k}(q)]⟩ / ⟨N⟩ with ratio-estimator blocked errors;
in [`Canonical`](@ref) this reduces identically to (1/N) ⟨(1/M) Σ_j Re[ρ_j(q) ρ*_{j+k}(q)]⟩.

`nmax` must lie in 0..`largest_nmax(dim)` and the total number of points
(rows × (⌊M/2⌋ + 1)) must not exceed 10⁶; otherwise the constructor throws an
`ArgumentError`. `distribution(F)` returns the momentum axis and the lags t = kτ as its
axes, and F(q, kτ) with its errors as matrices, one row per shell or grid vector and one
column per lag.
"""
struct DensityITCF{
        S <: AbstractMomenta,
        ZM <: AbstractArray{Int}, ZV <: AbstractArray{Int}, FK <: AbstractArray{Float64},
        CW <: AbstractArray{ComplexF64}, CR <: AbstractArray{ComplexF64}, FT <: AbstractArray{Float64},
        H <: HistogramAccumulator,
    }   # S records what the rows of `distribution` are; no field holds it
    M::Int                          # number of time slices
    τ::Float64                      # imaginary time step β / M
    L::Float64                      # box side
    vectors::ZM                     # d × V: integer wavevectors n sampled
    row::ZV                         # V: row index (shell or grid vector) of each wavevector
    multiplicity::ZV                # rows: number of wavevectors in each row
    q::FK                           # momentum axis: |q| per shell, or q_a of one grid axis
    waves::CW                       # (2nmax + 1) × d buffer: e^{-2πi m x_a / L} for one bead
    rho::CR                         # V × M buffer: Fourier density modes ρ_j(q)
    terms::FT                       # rows buffer: row sums of Re[ρ_j(q) ρ*_{j+k}(q)]
    profile::H                      # rows × lags points (row fastest), shared denominator M * N
end

function DensityITCF{S}(
        M::Int, τ::Float64, L::Float64,
        vectors::ZM, row::ZV, multiplicity::ZV, q::FK,
        waves::CW, rho::CR, terms::FT, profile::H,
    ) where {
        S <: AbstractMomenta,
        ZM <: AbstractArray{Int}, ZV <: AbstractArray{Int}, FK <: AbstractArray{Float64},
        CW <: AbstractArray{ComplexF64}, CR <: AbstractArray{ComplexF64}, FT <: AbstractArray{Float64},
        H <: HistogramAccumulator,
    }
    return DensityITCF{S, ZM, ZV, FK, CW, CR, FT, H}(
        M, τ, L, vectors, row, multiplicity, q, waves, rho, terms, profile,
    )
end

function DensityITCF(s::System, momenta::AbstractMomenta = MomentumShells(); nmax::Integer = 1)
    0 <= nmax <= largest_nmax(s.dim) ||
        throw(ArgumentError("nmax must lie in 0..$(largest_nmax(s.dim)) in $(s.dim) dimensions, got $nmax"))
    n = Int(nmax)
    vectors, row, multiplicity, q = momentum_rows(s.dim, n, s.L, momenta)
    rows = length(multiplicity)
    lags = s.M ÷ 2 + 1
    rows * lags <= MAX_POINTS || throw(
        ArgumentError(
            "DensityITCF at nmax = $n has $rows rows of momenta at each of $lags time lags, more than the $MAX_POINTS points " *
                "of its histogram; lower nmax or M"
        ),
    )
    o = DensityITCF{typeof(momenta)}(
        s.M, s.τ, s.L, vectors, row, multiplicity, q,
        zeros(ComplexF64, 2n + 1, s.dim),
        zeros(ComplexF64, size(vectors, 2), s.M),
        zeros(rows),
        HistogramAccumulator(rows * lags),
    )
    check_observable(o, s)
    return o
end

function check_observable(o::DensityITCF, s::System)
    s.action isa Chin && throw(ArgumentError("DensityITCF is not supported for the Chin action because alternating slice weights break uniform time-translation invariance across lags"))
    o.M == s.M && o.τ == s.τ && o.L == s.L && size(o.vectors, 1) == s.dim &&
        npoints(o.profile) == length(o.multiplicity) * (s.M ÷ 2 + 1) ||
        throw(ArgumentError("DensityITCF was built for a different bead count, time step, box or dimension"))
    return nothing
end

# Fill `waves[m + nmax + 1, a]` with e^{-2πi m x_a / L} for m = -nmax..nmax and a = 1..d.
@inline function bead_plane_waves!(waves::AbstractMatrix{ComplexF64}, x::AbstractMatrix{Float64}, p::Int, L::Float64, d::Int, nmax::Int)
    invL = 1.0 / L
    checkbounds(waves, 1:(2 * nmax + 1), 1:d)
    checkbounds(x, 1:d, p)
    # bounds: waves and x indices checked at function entry above
    @inbounds for a in 1:d
        z = cispi(-2.0 * x[a, p] * invL)
        w = one(ComplexF64)
        waves[nmax + 1, a] = w
        for m in 1:nmax
            w *= z
            waves[nmax + 1 + m, a] = w
            waves[nmax + 1 - m, a] = conj(w)
        end
    end
    return waves
end

function observe!(o::DensityITCF, s::System)
    M = o.M
    d = size(o.vectors, 1)
    V = size(o.vectors, 2)
    rows = length(o.multiplicity)
    lags = M ÷ 2 + 1
    nmax = (size(o.waves, 1) - 1) ÷ 2
    s.M == M && s.dim == d ||
        throw(ArgumentError("DensityITCF was built for a different bead count or dimension"))
    n = nparticles(s)
    if n > 0
        waves = o.waves
        rho = o.rho
        vectors = o.vectors
        row = o.row
        terms = o.terms
        L = o.L
        # bounds: s.M == M, s.dim == d checked above; vectors entries lie in -nmax:nmax and
        # row entries in 1:rows by construction in momentum_rows; rho is V × M, waves is (2nmax+1) × d
        @inbounds for j in 1:M
            x = observed_slice(s, j)
            for v in 1:V
                rho[v, j] = zero(ComplexF64)
            end
            for p in 1:n
                bead_plane_waves!(waves, x, p, L, d, nmax)
                for v in 1:V
                    z = waves[vectors[1, v] + nmax + 1, 1]
                    for a in 2:d
                        z *= waves[vectors[a, v] + nmax + 1, a]
                    end
                    rho[v, j] += z
                end
            end
        end
        # bounds: k ∈ 0:(lags - 1), j, j2 ∈ 1:M, v ∈ 1:V, row[v] ∈ 1:rows, i ∈ 1:rows by construction
        @inbounds for k in 0:(lags - 1)
            for i in 1:rows
                terms[i] = 0.0
            end
            for j in 1:(M - k)
                j2 = j + k
                for v in 1:V
                    z1 = rho[v, j]
                    z2 = rho[v, j2]
                    terms[row[v]] += real(z1) * real(z2) + imag(z1) * imag(z2)
                end
            end
            for j in (M - k + 1):M
                j2 = j + k - M
                for v in 1:V
                    z1 = rho[v, j]
                    z2 = rho[v, j2]
                    terms[row[v]] += real(z1) * real(z2) + imag(z1) * imag(z2)
                end
            end
            offset = k * rows
            for i in 1:rows
                add_numerator!(o.profile, offset + i, terms[i] / o.multiplicity[i])
            end
        end
        add_denominator!(o.profile, 1, Float64(M * n))
    end
    end_sample!(o.profile)
    return nothing
end

"""
    distribution(F::DensityITCF) -> (; axis = (q, t), mean, error)

The momentum axis q and the imaginary-time lags t = kτ for k = 0..⌊M/2⌋ as the axes, and
the density imaginary-time correlation function F(q, kτ) with the error of each value as
matrices, one row per momentum and one column per lag. With [`MomentumShells`](@ref) the
rows are the shells and q their |q| = 2π|n|/L, so `mean[i, k + 1]` is F(|q_i|, kτ). With
[`MomentumGrid`](@ref) q holds the 2nmax + 1 values 2πm/L of one component (the same along
every axis) and the rows are the (2nmax + 1)^d vectors in column-major order, so that
`reshape(mean, ntuple(_ -> length(q), d)..., :)[i₁, …, i_d, k + 1]` is
F((q[i₁], …, q[i_d]), kτ). Throws an `ArgumentError` when the total denominator M N is zero
(for example, before two samples or in a grand-canonical run that only visited N = 0).
"""
function distribution(o::DensityITCF)
    mean, error = estimate(o.profile)
    rows = length(o.multiplicity)
    lags = o.M ÷ 2 + 1
    t = range(0.0; step = o.τ, length = lags)
    return (; axis = (copy(o.q), t), mean = reshape(mean, rows, lags), error = reshape(error, rows, lags))
end

"""Volume of the unit ball in `d` dimensions."""
function unit_ball_volume(d::Int)
    v = isodd(d) ? 2.0 : 1.0
    k = isodd(d) ? 3 : 2
    while k <= d
        v *= 2π / k
        k += 2
    end
    return v
end

"""
    OneBodyDensityMatrix(s, moves; nbins = 50, rmax = L / 2, regrowths = 4)

One-body density matrix in units of the density, n(r) = ⟨∫ G(x + r, x; τ) dx⟩/⟨N⟩, averaged
over the directions of r, at the centres of `nbins` bins of the distance r up to `rmax`.
G(x, y; t) = ⟨ψ†(y, t) ψ(x, 0)⟩ is the Green's function of [`GreensFunction`](@ref) at the
shortest time of the worm, one time step: n(r) is read from the minimum-image distance of
the head and the tail of worms with a gap of one link, normalised against the Z sector
through the constant C of the [`OpenClose`](@ref) among `moves` (docs/derivations.md §12.7).
Head and tail are read as stored, also under [`TakahashiImada`](@ref), and carry the full
bead weight e^{-τV}, as in `GreensFunction`. The averages run over the ensemble of the
system, so in the grand-canonical ensemble n(r) is Σₙ P(n) n nₙ(r)/⟨N⟩, the ratio of the
averaged integral to the mean particle number (docs/derivations.md §12.8).

**End regrowth.** Given the rest of the configuration, the head of a worm with a gap of one
link depends only on the bead before it and the tail only on the bead after it. At each such
sample the estimator draws `regrowths` further positions of each end from the free link
ρ₀(τ) out of that neighbour, weighs every candidate with its potential and pair action, and
bins every head-tail pair of candidates, the stored ends included, with the product of their
normalised weights (docs/derivations.md §12.7). This is a conditional expectation over the
candidates, unbiased for every number of them, with weights in [0, 1]. The gain falls with
the number of beads M, as the spread √(2λτ) of the candidates shrinks against the bins: for
three bosons on a ring or torus of side 2.5 at β = 1 with ten bins, `regrowths = 4` divides
the CPU time of n(r) at fixed error by 5 to 7 at M = 4, 4 to 6 at M = 16 and about 3 at
M = 64, where gap-one samples are rare and the regrowth costs under 1 % of the run time.
`regrowths = 0` is the histogram of the stored ends. The draws take the generator of the
system, so a chain that measures n(r) with `regrowths > 0` differs, in its random numbers,
from one that does not.

Reading at the hole time τ instead of 0 biases n(r) against the continuum equal-time density
matrix at order τ, at every order of the action, so under `TakahashiImada` this bias
dominates. For free bosons the k = 1 cycle term of n(0) is off by the factor
(β/(β - τ))^(d/2), about 1 + d/(2M), in a box much wider than the thermal wavelength; on a
torus of the size of the wavelength the images reduce it (d = 2, L = 2.5, β = 1, λ = 1/2:
0.20 at M = 4, 0.008 at M = 64). The tests compare with exact finite-M values at the hole
time τ, so they are exact; the bias is relative to the equal-time quantity of the continuum.

As τ → 0, n(0) → 1, and on a torus the integral of n(r) over the box tends to L^d times the
condensate fraction ([`CondensateFraction`](@ref)); in a large system n(r) approaches that
fraction at long range. Throws an `ArgumentError` unless 0 < `rmax` ≤ L/2, the radius of the
largest ball that the minimum-image cell holds, `nbins` ≥ 1, and `regrowths` ≥ 0. `moves`
must be the tuple the estimator is measured with. `distribution(n)` returns the bin centres
and n(r) with its error.
"""
struct OneBodyDensityMatrix{W <: OpenClose, E <: EndCandidates, H <: HistogramAccumulator} <: GSectorEstimator
    worm::W
    dim::Int
    L::Float64
    rmax::Float64
    ends::E             # candidates of the head and the tail and their weights
    profile::H          # nbins points: Σ over the candidate pairs (i, j) in the bin of aᵢbⱼ/(C M shell) of the G samples with gap 1, over N of the Z samples
end

function OneBodyDensityMatrix(s::System, moves::Tuple; nbins::Integer = 50, rmax::Real = s.L / 2, regrowths::Integer = 4)
    nbins >= 1 || throw(ArgumentError("nbins must be positive"))
    0 < rmax <= s.L / 2 || throw(ArgumentError("rmax must lie in (0, L/2], the radius the minimum-image cell holds, got $rmax"))
    regrowths >= 0 || throw(ArgumentError("regrowths must be non-negative, got $regrowths"))
    return OneBodyDensityMatrix(worm_move(moves), s.dim, s.L, Float64(rmax), EndCandidates(s.dim, Int(regrowths)), HistogramAccumulator(Int(nbins)))
end

function check_observable(o::OneBodyDensityMatrix, s::System)
    o.dim == s.dim && o.L == s.L || throw(ArgumentError("OneBodyDensityMatrix was built for a different box or dimension"))
    return nothing
end

function observe!(o::OneBodyDensityMatrix, s::System)
    if !worm_open(s)
        add_denominator!(o.profile, 1, Float64(nparticles(s)))
    elseif worm_gap(s) == 1
        c = o.ends
        n = regrow_ends!(c, s)
        nbins = npoints(o.profile)
        Δ = o.rmax / nbins
        weight = worm_sample_weight(o.worm, s)
        ball = unit_ball_volume(s.dim) * Δ^s.dim
        for i in 1:n, j in 1:n
            r = sqrt(squared_distance(view(c.heads, :, i), view(c.tails, :, j), s.L))
            k = floor(Int, r / Δ) + 1
            k <= nbins || continue
            shell = ball * (k^s.dim - (k - 1)^s.dim)
            add_numerator!(o.profile, k, weight * (c.a[i] * c.b[j]) / shell)
        end
    end
    end_sample!(o.profile)
    return nothing
end

"""
Fill the candidates `c` for the open worm of `s` and return how many of each end to average
over. Column 1 is the stored end. When the head and the tail are independent given the rest
of the configuration, columns 2.. are drawn from the free link ρ₀(τ) out of the bead before
the head and the bead after the tail, the weights are normalised to sum to one, and all
columns count. Otherwise, and without regrowths, the stored ends alone count, with weight one.
The ends are independent unless their present links lie on the same slice, at the gap M - 1,
and either couple through the pair action or are one link, the tail before the head
(docs/derivations.md §12.7).
"""
function regrow_ends!(c::EndCandidates, s::System)
    h, t = worm_head(s), worm_tail(s)
    hp, hj = h.slice > 1 ? (h.particle, h.slice - 1) : (predecessor(s, h.particle), s.M)
    tp, tj = successor(s, t.particle, t.slice)
    for d in 1:s.dim
        c.heads[d, 1] = s.r[d, h.slice, h.particle]
        c.tails[d, 1] = s.r[d, t.slice, t.particle]
    end
    independent = hj != t.slice || (!interacting(s.interaction) && hp != t.particle)
    if size(c.heads, 2) == 1 || !independent
        c.a[1] = c.b[1] = 1.0
        return 1
    end
    σ = sqrt(2 * s.λ * s.τ)
    for i in 2:size(c.heads, 2), d in 1:s.dim
        c.heads[d, i] = wrap(s.r[d, hj, hp] + σ * normal(s.rng), s.L)
        c.tails[d, i] = wrap(s.r[d, tj, tp] + σ * normal(s.rng), s.L)
    end
    for i in axes(c.heads, 2)
        head, tail = view(c.heads, :, i), view(c.tails, :, i)
        c.a[i] = end_log_weight(s, head, view(s.r, :, hj, hp), head, hp, hj, h.slice) + end_force_weight(s, head, h.particle, h.slice)
        c.b[i] = end_log_weight(s, tail, tail, view(s.r, :, tj, tp), t.particle, t.slice, t.slice) + end_force_weight(s, tail, t.particle, t.slice)
    end
    normalise_log_weights!(c.a)
    normalise_log_weights!(c.b)
    return size(c.heads, 2)
end

"""
Log weight of a worm end at `x` as a function of x alone: -τV(x) of its bead (the effective
potential under [`TakahashiImada`](@ref)) plus the pair action of its one present link, from
`a` on slice j to `a′`, against the present links of every other particle on slice j. `owner`
is the particle whose link it is; x is `a′` for the head and `a` for the tail, a bead of slice `k`.
"""
function end_log_weight(s::System, x::AbstractVector{Float64}, a::AbstractVector{Float64}, a′::AbstractVector{Float64}, owner::Int, j::Int, k::Int)
    logw = -s.τ * bead_potential(s, x, k)
    interacting(s.interaction) || return logw
    for q in 1:nparticles(s)
        (q == owner || !link_present(s, q, j)) && continue
        q′, j′ = successor(s, q, j)
        logw += pair_link(s, a, a′, view(s.r, :, j, q), view(s.r, :, j′, q′), j)
    end
    return logw
end

"""
The force term of the action, -`force_weight` Σ_p |F_p|², of the slice of the end bead of particle
`p` on slice `j` when it is at `x`: the end is a bead of its slice, so a candidate position
changes the forces of that slice. Zero unless the forces are coupled (`coupled_forces`). The
bead is the head or the tail itself, which is not the particle and slice of the link that
`end_log_weight` takes the pair action of.
"""
function end_force_weight(s::System, x::AbstractVector{Float64}, p::Int, j::Int)
    coupled_forces(s) || return 0.0
    total = load_forces!(s, j)
    total += move_bead!(s, p, x, true)
    return -force_weight(s, j) * total
end

"""Replace the log weights `w` by the weights normalised to sum to one; the largest is finite."""
function normalise_log_weights!(w::AbstractVector{Float64})
    top = -Inf
    for i in eachindex(w)
        w[i] > top && (top = w[i])
    end
    total = 0.0
    for i in eachindex(w)
        x = exp(w[i] - top)
        w[i] = x
        total += x
    end
    for i in eachindex(w)
        w[i] /= total
    end
    return w
end

"""
    distribution(n::OneBodyDensityMatrix) -> (; axis, mean, error)

Bin centres of the head-tail distance and the one-body density matrix n(r) in units of the
density, averaged over each bin, with the error of each value, a ratio of the G-sector sum to
the particle number summed over the closed samples. Throws an `ArgumentError` before the
first sample of a closed configuration with particles, which the normalisation needs.
"""
function distribution(o::OneBodyDensityMatrix)
    mean, error = estimate(o.profile)
    return (; axis = radial_bin_centres(o.rmax, npoints(o.profile)), mean, error)
end

"""
    Shell(centre; rmax, rmin = 0)

The spherical shell rmin ≤ |x - centre| < rmax of minimum-image distances around `centre`, a
region of a [`RegionDensityMatrix`](@ref): a ball for `rmin = 0`, an annulus such as a ring of
a lattice in two dimensions, a pair of intervals in one. Its dimension is that of `centre`.
Throws an `ArgumentError` unless 0 ≤ `rmin` < `rmax` and `centre` is not empty and finite;
the `RegionDensityMatrix` checks that the shell fits the box. Two shells are equal when their
centres and radii are.
"""
struct Shell{V <: AbstractVector{Float64}}
    centre::V
    rmin::Float64
    rmax::Float64
end

function Shell(centre::AbstractVector{<:Real}; rmax::Real, rmin::Real = 0.0)
    isempty(centre) && throw(ArgumentError("the centre of a shell needs at least one coordinate"))
    all(isfinite, centre) || throw(ArgumentError("every coordinate of the centre of a shell must be finite"))
    0 <= rmin < rmax || throw(ArgumentError("a shell needs 0 ≤ rmin < rmax, got rmin = $rmin, rmax = $rmax"))
    return Shell(collect(Float64, centre), Float64(rmin), Float64(rmax))
end

# Shells are values: two with the same centre and radii are the same region.
Base.:(==)(a::Shell, b::Shell) = a.centre == b.centre && a.rmin == b.rmin && a.rmax == b.rmax
Base.hash(a::Shell, h::UInt) = hash(a.rmax, hash(a.rmin, hash(a.centre, hash(Shell, h))))

"""
    RegionDensityMatrix(s, moves; regrowths = 4)
    RegionDensityMatrix(s, moves, regions; regrowths = 4)

One-body density matrix per particle in an orthonormal indicator basis or a finite-box
harmonic-oscillator basis:

    ρ_kl/⟨N⟩ = ⟨∫_{A_k} ∫_{A_l} G(x, y; τ) dx dy⟩ / (√(|A_k| |A_l|) ⟨N⟩),

with G(x, y; t) = ⟨ψ†(y, t) ψ(x, 0)⟩ the Green's function of [`GreensFunction`](@ref) at one
time step. `regions` is either a grid of [`Cells`](@ref) over the box, which resolves
ρ(x, x′) in position (its average over a pair of cells is ρ_kl/√(|A_k| |A_l|)), or a vector
of disjoint [`Shell`](@ref)s, such as the sites and the rings of a lattice. An
[`OscillatorBasis`](@ref) instead projects onto the Cartesian product of oscillator states in
three dimensions; its finite-box overlap matrix enters the generalized eigenproblem. The element of two
regions measures their phase coherence: ρ_kl/√(ρ_kk ρ_ll) lies in [-1, 1] and vanishes for
regions without a common phase. The largest eigenvalue of the matrix is the Penrose-Onsager
condensate fraction within the span of the regions, which [`natural_orbital`](@ref) reads
with its error and its orbital. It is a lower bound of the largest eigenvalue of the
one-step matrix G_M/⟨N⟩ itself, approached as the cells shrink, but not of the
Penrose-Onsager fraction: at finite τ the one-step matrix carries the bias of order τ stated
below, which in a trap is positive and lifts the eigenvalue above one at τ = 0.5
(docs/architecture/decisions/0044-region-density-matrix.md), and only as τ → 0 does it
become the fraction within the span. It applies in a trap or a lattice, where the uniform mode of
[`CondensateFraction`](@ref) is not the condensate; on a torus without a potential both are
the occupation of the zero-momentum mode per particle.

It is estimated from the head and the tail of worms with a gap of one link, as
[`OneBodyDensityMatrix`](@ref), normalised against the Z sector through the constant C of the
[`OpenClose`](@ref) among `moves` and by the particle number of the closed samples
(docs/derivations.md §12.7), so in the grand-canonical ensemble ρ_kl/⟨N⟩ is the ratio of the
ensemble averages Σₙ P(n) ρₙ,kl / Σₙ P(n) n. The head and the tail carry the full bead weight
e^{-τV} and are read as stored, also under [`TakahashiImada`](@ref), with the bias of order τ
against the equal-time continuum matrix that `OneBodyDensityMatrix` states. A sample adds to
the element of the regions of its head and its tail, symmetrised, because the path-integral
G is symmetric in x and y. For a gap of one link, `regrowths` further positions of each end
are drawn from the free link and weighted by the potential and pair action, as in
[`OneBodyDensityMatrix`](@ref). The default is four; zero uses the stored ends only. The
conditional average over candidate pairs is unbiased and reduces variance from end positions.

The matrix holds K(K + 1)/2 points for K basis functions, 512 bytes each for the error analysis of
`HistogramAccumulator`. The default grid keeps it at no more than 10⁴ points, about 5 MB:
140 cells in one dimension, 11 per axis in two, 5 in three. An explicit grid or set of
shells is used as given up to 10⁶ points, 512 MB, about 1413 regions: `Cells(37)` in two
dimensions; more throw an `ArgumentError`. Throws an `ArgumentError` unless every shell has the
dimension of `s`, has rmax ≤ L/2, so that it does not overlap its own image, and is disjoint
from the others. `regrowths` must be non-negative. `moves` must be the tuple the estimator is
measured with. `distribution(ρ)` returns the matrix with its errors.
"""
struct RegionDensityMatrix{R, W <: OpenClose, FS <: AbstractArray{Float64}, E <: EndCandidates, H <: HistogramAccumulator} <: GSectorEstimator
    worm::W
    dim::Int
    L::Float64
    regions::R                     # Cells, Vector{Shell}, or PreparedOscillator
    scale::FS                      # K: 1/√|A_k|, the normalisation of the indicator functions
    ends::E                        # candidates of the head and tail for end regrowth
    matrix::H                      # K(K + 1)/2 points, the packed upper triangle, over N of the Z samples
end

"""Default cells per axis of `RegionDensityMatrix`: the most for which K(K + 1)/2 ≤ 10⁴, K = nbins^dim."""
function default_cell_count(dim::Int)
    nbins = 1
    while (nbins + 1)^dim * ((nbins + 1)^dim + 1) ÷ 2 <= 10_000
        nbins += 1
    end
    return nbins
end

RegionDensityMatrix(s::System, moves::Tuple; regrowths::Integer = 4) =
    RegionDensityMatrix(s, moves, Cells(default_cell_count(s.dim)); regrowths)
RegionDensityMatrix(s::System, moves::Tuple, regions::Cells; regrowths::Integer = 4) = region_density_matrix(s, moves, regions, regrowths)
RegionDensityMatrix(s::System, moves::Tuple, regions::AbstractVector{<:Shell}; regrowths::Integer = 4) =
    region_density_matrix(s, moves, Shell{Vector{Float64}}[Shell(a.centre; a.rmin, a.rmax) for a in regions], regrowths)
RegionDensityMatrix(s::System, moves::Tuple, basis::OscillatorBasis; regrowths::Integer = 4) = region_density_matrix(s, moves, PreparedOscillator(basis, s), regrowths)

function region_density_matrix(s::System, moves::Tuple, regions, regrowths::Integer)
    regrowths >= 0 || throw(ArgumentError("regrowths must be non-negative, got $regrowths"))
    check_regions(regions, s)
    K = region_count(regions, s.dim)
    K * (K + 1) ÷ 2 <= MAX_POINTS ||
        throw(ArgumentError("$K regions make a matrix of $(K * (K + 1) ÷ 2) points, beyond the $MAX_POINTS a histogram holds"))
    scale = region_scale(regions, K, s)
    return RegionDensityMatrix(worm_move(moves), s.dim, s.L, regions, scale, EndCandidates(s.dim, Int(regrowths)), HistogramAccumulator(K * (K + 1) ÷ 2))
end

# The oscillator basis prepared for one RegionDensityMatrix: the Gram matrix of its functions
# restricted to the box, and the buffers of their values at the ends.
struct PreparedOscillator{B <: OscillatorBasis, O <: AbstractArray{Float64}, A <: AbstractArray{Float64}, V <: AbstractArray{Float64}}
    basis::B
    overlap::O                    # K × K: ∫ φ_k φ_l over the box
    axis::A                       # (nmax + 1) × 3: the one-dimensional functions at one end
    values::V                     # K: the basis functions at one end
    head::V                       # K: Σᵢ aᵢ φ(headᵢ) over the head candidates
    tail::V                       # K: Σⱼ bⱼ φ(tailⱼ) over the tail candidates
end

function PreparedOscillator(basis::OscillatorBasis, s::System)
    s.dim == 3 || throw(ArgumentError("OscillatorBasis requires a three-dimensional system"))
    K, n = length(basis.quantum_numbers), basis.nmax
    column = zeros(n + 1)
    S1 = [quadgk(x -> (axis_values!(column, basis, x); column[i] * column[j]), -s.L / 2, s.L / 2; rtol = 1.0e-12)[1] for i in 1:(n + 1), j in 1:(n + 1)]
    q = basis.quantum_numbers
    S = [S1[q[i][1] + 1, q[j][1] + 1] * S1[q[i][2] + 1, q[j][2] + 1] * S1[q[i][3] + 1, q[j][3] + 1] for i in 1:K, j in 1:K]
    λmin, λmax = extrema(eigvals(Symmetric(S)))
    λmin > 1.0e-12 * λmax || throw(ArgumentError("oscillator basis is numerically singular in this box"))
    return PreparedOscillator(basis, S, zeros(n + 1, 3), zeros(K), zeros(K), zeros(K))
end

# The one-dimensional oscillator functions of quantum numbers 0..nmax at x, by the Hermite
# recursion H_n = 2z H_{n-1} - 2(n - 1) H_{n-2}.
function axis_values!(v::AbstractVector{Float64}, basis::OscillatorBasis, x::Float64)
    z = x / basis.oscillator_length
    g = exp(-z^2 / 2)
    h₀, h₁ = 1.0, 2z
    v[1] = basis.normalization[1] * g
    basis.nmax >= 1 && (v[2] = basis.normalization[2] * h₁ * g)
    for n in 2:basis.nmax
        h₀, h₁ = h₁, 2z * h₁ - 2(n - 1) * h₀
        v[n + 1] = basis.normalization[n + 1] * h₁ * g
    end
    return v
end

# The K basis functions at the point x, products of the one-dimensional ones.
function oscillator_values!(p::PreparedOscillator, x::AbstractVector{Float64})
    for d in 1:3
        axis_values!(view(p.axis, :, d), p.basis, x[d])
    end
    for (i, (nx, ny, nz)) in enumerate(p.basis.quantum_numbers)
        p.values[i] = p.axis[nx + 1, 1] * p.axis[ny + 1, 2] * p.axis[nz + 1, 3]
    end
    return p.values
end

region_scale(regions, K::Int, s::System) = [1 / sqrt(region_volume(regions, k, s.dim, s.L)) for k in 1:K]
region_scale(::PreparedOscillator, K::Int, ::System) = ones(K)

region_count(c::Cells, dim::Int) = grid_points(c.nbins, dim)
region_count(shells::AbstractVector{<:Shell}, ::Int) = length(shells)
region_count(p::PreparedOscillator, ::Int) = length(p.basis.quantum_numbers)

region_volume(c::Cells, ::Int, dim::Int, L::Float64) = (L / c.nbins)^dim
region_volume(shells::AbstractVector{<:Shell}, k::Int, dim::Int, ::Float64) = unit_ball_volume(dim) * (shells[k].rmax^dim - shells[k].rmin^dim)

check_regions(::Cells, ::System) = nothing
check_regions(::PreparedOscillator, ::System) = nothing

"""
Throw an `ArgumentError` unless the shells are a non-empty set of disjoint regions of the box
of `s`: of its dimension, each within the minimum-image cell of its centre (rmax ≤ L/2), and
each pair either apart (centres at least the sum of their outer radii apart) or one inside
the hole of the other.
"""
function check_regions(shells::AbstractVector{<:Shell}, s::System)
    isempty(shells) && throw(ArgumentError("a RegionDensityMatrix needs at least one region"))
    for (k, a) in enumerate(shells)
        length(a.centre) == s.dim || throw(ArgumentError("shell $k has $(length(a.centre)) coordinates, the system $(s.dim)"))
        a.rmax <= s.L / 2 || throw(ArgumentError("shell $k has rmax = $(a.rmax) beyond L/2 = $(s.L / 2), where it would overlap its own image"))
        for l in 1:(k - 1)
            b = shells[l]
            d = sqrt(squared_distance(a.centre, b.centre, s.L))
            d >= a.rmax + b.rmax || d + a.rmax <= b.rmin || d + b.rmax <= a.rmin ||
                throw(ArgumentError("shells $l and $k overlap; the regions must be disjoint"))
        end
    end
    return nothing
end

"""
Region of the bead in column `p` of the positions `x` of one slice: its cell, or the shell
that holds it, and 0 when no shell does.
"""
region_of(c::Cells, x::AbstractMatrix{Float64}, p::Int, L::Float64) = box_bin(x, p, L, c.nbins)
function region_of(shells::AbstractVector{<:Shell}, x::AbstractMatrix{Float64}, p::Int, L::Float64)
    bead = view(x, :, p)
    for k in eachindex(shells)
        r² = squared_distance(bead, shells[k].centre, L)
        shells[k].rmin^2 <= r² < shells[k].rmax^2 && return k
    end
    return 0
end

function check_observable(o::RegionDensityMatrix, s::System)
    o.dim == s.dim && o.L == s.L || throw(ArgumentError("RegionDensityMatrix was built for a different box or dimension"))
    return nothing
end

"""Index of element (k, l), k ≤ l, of a symmetric matrix packed by its upper triangle in column-major order."""
packed_index(k::Int, l::Int) = k + l * (l - 1) ÷ 2

# A worm of one link with its head in region k and its tail in region l adds
# [φ_k(h) φ_l(t) + φ_l(h) φ_k(t)]/2 to element (k, l), the symmetrised product of the indicator
# functions, so a pair of distinct regions takes half the weight. The region indexes `scale`
# and the matrix bounds-checked: `observe!` is public and may be called with another system.
function observe!(o::RegionDensityMatrix, s::System)
    if !worm_open(s)
        add_denominator!(o.matrix, 1, Float64(nparticles(s)))
    elseif worm_gap(s) == 1
        n = regrow_ends!(o.ends, s)
        add_ends!(o, o.regions, n, worm_sample_weight(o.worm, s))
    end
    end_sample!(o.matrix)
    return nothing
end

# The n candidate pairs of the ends, each with its weights aᵢbⱼ, added to the elements of the
# regions that hold them.
function add_ends!(o::RegionDensityMatrix, regions, n::Int, weight::Float64)
    c = o.ends
    for i in 1:n
        k = region_of(regions, c.heads, i, o.L)
        k > 0 || continue
        for j in 1:n
            l = region_of(regions, c.tails, j, o.L)
            l > 0 || continue
            pair_weight = weight * c.a[i] * c.b[j] * o.scale[k] * o.scale[l]
            add_numerator!(o.matrix, packed_index(min(k, l), max(k, l)), k == l ? pair_weight : pair_weight / 2)
        end
    end
    return nothing
end

# A smooth basis adds to every element: the sum over the candidate pairs factorises into
# H_k = Σᵢ aᵢ φ_k(headᵢ) and T_l = Σⱼ bⱼ φ_l(tailⱼ), symmetrised.
function add_ends!(o::RegionDensityMatrix, p::PreparedOscillator, n::Int, weight::Float64)
    c = o.ends
    fill!(p.head, 0.0)
    fill!(p.tail, 0.0)
    for i in 1:n
        φ = oscillator_values!(p, view(c.heads, :, i))
        for k in eachindex(p.head, φ)
            p.head[k] += c.a[i] * φ[k]
        end
        φ = oscillator_values!(p, view(c.tails, :, i))
        for k in eachindex(p.tail, φ)
            p.tail[k] += c.b[i] * φ[k]
        end
    end
    for l in eachindex(p.head), k in 1:l
        add_numerator!(o.matrix, packed_index(k, l), weight * (p.head[k] * p.tail[l] + p.head[l] * p.tail[k]) / 2)
    end
    return nothing
end

"""The symmetric K × K matrix of the vector `v` packed by `packed_index`."""
function unpacked(v::AbstractVector{Float64}, K::Int)
    A = zeros(K, K)
    for l in 1:K, k in 1:l
        A[k, l] = A[l, k] = v[packed_index(k, l)]
    end
    return A
end

region_axis(c::Cells, L::Float64) = box_bin_centres(L, c.nbins)
region_axis(shells::AbstractVector{<:Shell}, ::Float64) = [Shell(a.centre; a.rmin, a.rmax) for a in shells]
region_axis(p::PreparedOscillator, ::Float64) = copy(p.basis.quantum_numbers)

"""
    distribution(ρ::RegionDensityMatrix) -> (; axis, mean, error, overlap)

The one-body density matrix per particle ρ_kl/⟨N⟩ in a symmetric K × K matrix, with the error
of each element, a ratio of the G-sector sum to the particle number summed over the closed
samples. `axis` holds cell centres, a copy of the vector of [`Shell`](@ref)s, or the oscillator
quantum numbers; `overlap` is the Gram matrix of the basis (identity for cells and shells).
Throws an
`ArgumentError` before the first sample of a closed configuration with particles.
"""
function distribution(o::RegionDensityMatrix)
    mean, error = estimate(o.matrix)
    K = length(o.scale)
    return (; axis = region_axis(o.regions, o.L), mean = unpacked(mean, K), error = unpacked(error, K), overlap = basis_overlap(o.regions, K))
end

# Indicator functions are orthonormal; the oscillator functions restricted to the box have the
# Gram matrix S, and their occupations solve A v = λ S v.
basis_overlap(regions, K::Int) = Matrix{Float64}(I, K, K)
basis_overlap(p::PreparedOscillator, ::Int) = copy(p.overlap)
density_eigenvalues(regions, A::Matrix{Float64}) = eigvals(Symmetric(A))
density_eigenvalues(p::PreparedOscillator, A::Matrix{Float64}) = eigvals(Symmetric(A), Symmetric(p.overlap))
density_eigensystem(regions, A::Matrix{Float64}) = eigen(Symmetric(A))
density_eigensystem(p::PreparedOscillator, A::Matrix{Float64}) = eigen(Symmetric(A), Symmetric(p.overlap))

"""
    natural_orbital(ρ::RegionDensityMatrix) -> (; fraction, error, orbital)

The largest eigenvalue of the matrix ρ_kl/⟨N⟩ of `distribution(ρ)`, with its standard error,
and the natural orbital that it occupies. The returned vector gives its coefficients in the
basis, normalised with the overlap matrix (Euclidean normalisation for cells and shells), and
is signed to a positive sum. The eigenvalue is per particle, not divided by
the trace of the matrix. It is the Penrose-Onsager condensate fraction within the span of the
regions only as τ → 0: at finite τ it is that of the one-step matrix G_M/⟨N⟩, with the bias
of order τ that [`RegionDensityMatrix`](@ref) states, neither a lower nor an upper bound of
the fraction, and in a trap it can exceed one. For ideal bosons on a torus without a
potential it is the occupation of the zero-momentum mode at every τ. The fraction and its error come from the
delete-one-block jackknife over the 32 to 63 blocks that the error analysis of the run keeps
(docs/derivations.md §16), which also removes the bias of order 1/n by which the largest
eigenvalue of a noisy matrix exceeds that of its mean. The error is calibrated once a block
is much longer than the autocorrelation time and the largest eigenvalue is separated from the
next by more than its error. Without a condensate, when several eigenvalues are equal within
their errors (an insulator with one orbital per site), the largest is the maximum of nearly
equal values, which is not a smooth function of the matrix, and neither the bias correction
nor the error holds; the fraction then only says that no orbital is macroscopically
occupied. The orbital is that of the matrix of all samples. Throws an `ArgumentError` before
two complete blocks, before the first sample of a closed configuration with particles, and
when every closed sample with particles lies in one block, so that leaving it out leaves no
normalisation.
"""
function natural_orbital(o::RegionDensityMatrix)
    K = length(o.scale)
    fraction, error = jackknife(ratios -> last(density_eigenvalues(o.regions, unpacked(ratios, K))), o.matrix)
    orbital = density_eigensystem(o.regions, unpacked(estimate(o.matrix).mean, K)).vectors[:, K]
    sum(orbital) < 0 && (orbital .*= -1)
    return (; fraction, error, orbital)
end

"""
    occupations(ρ::RegionDensityMatrix) -> (; mean, error)

All eigenvalues of the matrix returned by `distribution(ρ)`, in descending order, and their
delete-one-block jackknife errors. Each eigenvalue is bias-corrected by its jackknife. Errors
are reliable when the eigenvalue is separated from its neighbours by more than their errors;
degenerate occupations are not smooth functions of the matrix and their errors are not
calibrated. Throws an `ArgumentError` under the same conditions as [`natural_orbital`](@ref).
"""
function occupations(o::RegionDensityMatrix)
    K = length(o.scale)
    return jackknife(ratios -> reverse(density_eigenvalues(o.regions, unpacked(ratios, K))), o.matrix)
end

"""
    coherence(ρ::RegionDensityMatrix, k, l) -> (; mean, error)

The phase coherence ρₖₗ/√(ρₖₖρₗₗ) between regions `k` and `l`, and its delete-one-block
jackknife error. Region indices must be between one and the number of regions; equal indices
have coherence one and zero error. For distinct regions, throws an `ArgumentError` if either
diagonal element is not positive, in the full estimate or in any delete-one-block estimate.
"""
function coherence(o::RegionDensityMatrix, k::Integer, l::Integer)
    K = length(o.scale)
    1 <= k <= K && 1 <= l <= K || throw(ArgumentError("region indices must be between 1 and $K, got ($k, $l)"))
    k == l && return (; mean = 1.0, error = 0.0)
    result = jackknife(o.matrix) do ratios
        ρ = unpacked(ratios, K)
        product = ρ[k, k] * ρ[l, l]
        product > 0 || throw(ArgumentError("coherence is undefined unless both diagonal elements are positive"))
        return ρ[k, l] / sqrt(product)
    end
    return result
end

"""
    CondensateFraction(s, moves)

Condensate fraction of a system in a periodic box, the occupation of the zero-momentum mode
per particle, ⟨n₀⟩/⟨N⟩ = G(τ)/⟨N⟩ with G the [`GreensFunction`](@ref) of the uniform mode at
the shortest time of the worm, one time step (docs/derivations.md §12.7). In the
grand-canonical ensemble both averages run over the particle number, Σₙ P(n) Gₙ(τ)/Σₙ P(n) n
(docs/derivations.md §12.8). On a finite torus the
occupation of the zero-momentum mode is the integral of the one-body density matrix over the
box, and in the thermodynamic limit it is the long-range limit of n(r)
([`OneBodyDensityMatrix`](@ref)). For ideal bosons G does not depend on the time and the
estimate is ⟨n₀⟩/⟨N⟩ at every τ. With interactions or a periodic potential it differs from the
equal-time occupation by a term of order τ, the propagation of the system over one time step
and the full end weights of [`GreensFunction`](@ref), at every order of the action, so under
[`TakahashiImada`](@ref) this bias dominates the fourth-order error. The tests compare with
exact finite-M values at the hole time τ, which contain it.

The estimate depends on the open worm through its gap alone, not through the positions of
its ends, so it has no end regrowth: averaging over regrown ends, as `OneBodyDensityMatrix`
and `GreensFunction` at k ≠ 0 do, would return the same value (docs/derivations.md §12.7).

A confined system has no zero-momentum mode, and the constructor throws an `ArgumentError`
for a confining potential ([`is_confining`](@ref PathIntegralMonteCarlo.is_confining)); its condensate fraction
is the Penrose-Onsager fraction of [`natural_orbital`](@ref) of a
[`RegionDensityMatrix`](@ref). `moves` must be the
tuple the estimator is measured with. `estimate(f)` returns the fraction, a ratio of two
averages over the samples of both sectors, with its autocorrelation-corrected error.
"""
struct CondensateFraction{W <: OpenClose, A <: RatioAccumulator} <: GSectorEstimator
    worm::W
    acc::A
end

function CondensateFraction(s::System, moves::Tuple)
    f = CondensateFraction(worm_move(moves), RatioAccumulator())
    check_observable(f, s)
    return f
end

function check_observable(::CondensateFraction, s::System)
    is_confining(s.potential) && throw(ArgumentError("a condensate fraction needs the zero-momentum mode of a periodic box (confining is true)"))
    return nothing
end

function observe!(f::CondensateFraction, s::System)
    if worm_open(s)
        a = worm_gap(s) == 1 ? worm_sample_weight(f.worm, s) / s.L^s.dim : 0.0
        push!(f.acc, a, 0.0)
    else
        push!(f.acc, 0.0, Float64(nparticles(s)))
    end
    return nothing
end

estimate(f::CondensateFraction) = estimate(f.acc)

"""
    StructureFactor(s, momenta = MomentumShells(); nmax = 4)

Static structure factor of the particles at the wavevectors q = 2πn/L of the torus with
integer vectors n, S(q) = ⟨|ρ_q|²⟩/⟨N⟩ with ρ_q = Σᵢ e^{iq·rᵢ} the density mode of one time
slice, averaged over the M slices, and its connected part S_c(q) = (⟨|ρ_q|²⟩ - |⟨ρ_q⟩|²)/⟨N⟩
(docs/derivations.md §21). S_c is S without the Bragg peaks of a state that breaks the
translations of the box, such as a lattice or a trap; for a uniform system ⟨ρ_q⟩ = 0 at q ≠ 0
and the two agree. At q = 0, S = ⟨N²⟩/⟨N⟩ and S_c = (⟨N²⟩ - ⟨N⟩²)/⟨N⟩, which vanishes in the
[`Canonical`](@ref) ensemble. With `momenta` = [`MomentumShells`](@ref)(), the default, it is
averaged over each shell of equal |n| of the ball |n| ≤ `nmax`; with [`MomentumGrid`](@ref)()
it is resolved at every vector of the cube |n_a| ≤ `nmax`. The cost of a sample is
O(N M) per wavevector. Under [`TakahashiImada`](@ref) every bead is read at x + (τ²λ/6)∇V(x),
as for [`Density`](@ref). Both averages are ratios of means over the samples, so in the
[`GrandCanonical`](@ref) ensemble a configuration counts with its number of particles
(docs/derivations.md §12.9). Throws an `ArgumentError` unless 0 ≤ `nmax` ≤ the largest cut-off
that the histogram of the wavevectors holds.

The samples are those of the closed configurations of [`measure!`](@ref).
`distribution(S)` returns the axis and the two functions with their errors.
"""
struct StructureFactor{
        S <: AbstractMomenta,
        ZM <: AbstractArray{Int}, ZV <: AbstractArray{Int}, FK <: AbstractArray{Float64},
        CV <: AbstractArray{ComplexF64}, CW <: AbstractArray{ComplexF64}, H <: HistogramAccumulator,
    }
    L::Float64
    M::Int
    vectors::ZM                     # d × vectors: the integer vectors n sampled
    row::ZV                         # vectors: the row of each, its shell or itself
    multiplicity::ZV                # rows: number of vectors in the row
    q::FK                           # the wavevector axis: |q| per shell, or the q_a of one grid axis
    partner::ZV                     # vectors: the index of -n, the vector itself for n = 0
    modes::CV                       # vectors buffer: ρ_q of the slice
    waves::CW                       # (2nmax + 1) × d × capacity buffer: e^{2πi m x_a/L} of the slice, m = -nmax..nmax
    profile::H                      # 3 vectors + 1 points, each over its own denominator: |ρ_q|²/M over N, Re ρ_q/M and Im ρ_q/M over 1, then N over 1
end
function StructureFactor{S}(
        L::Float64, M::Int,
        vectors::ZM, row::ZV, multiplicity::ZV, q::FK,
        partner::ZV, modes::CV, waves::CW, profile::H,
    ) where {
        S <: AbstractMomenta,
        ZM <: AbstractArray{Int}, ZV <: AbstractArray{Int}, FK <: AbstractArray{Float64},
        CV <: AbstractArray{ComplexF64}, CW <: AbstractArray{ComplexF64}, H <: HistogramAccumulator,
    }
    return StructureFactor{S, ZM, ZV, FK, CV, CW, H}(L, M, vectors, row, multiplicity, q, partner, modes, waves, profile)
end

function StructureFactor(s::System, momenta::AbstractMomenta = MomentumShells(); nmax::Integer = 4)
    0 <= nmax <= largest_nmax(s.dim) ||
        throw(ArgumentError("nmax must lie in 0..$(largest_nmax(s.dim)) in $(s.dim) dimensions, got $nmax"))
    n = Int(nmax)
    vectors, row, multiplicity, q = momentum_rows(s.dim, n, s.L, momenta)
    points = 3 * size(vectors, 2) + 1
    index = Dict(vectors[:, v] => v for v in axes(vectors, 2))
    partner = [index[-vectors[:, v]] for v in axes(vectors, 2)]
    points <= MAX_POINTS || throw(
        ArgumentError(
            "StructureFactor at nmax = $n has $points points, more than the $MAX_POINTS of its histogram; lower nmax"
        ),
    )
    return StructureFactor{typeof(momenta)}(
        s.L, s.M, vectors, row, multiplicity, q, partner, zeros(ComplexF64, size(vectors, 2)), zeros(ComplexF64, 2n + 1, s.dim, capacity(s)),
        HistogramAccumulator(points; denominators = points),
    )
end

function check_observable(o::StructureFactor, s::System)
    o.L == s.L && o.M == s.M && size(o.vectors, 1) == s.dim && size(o.waves, 3) == capacity(s) ||
        throw(ArgumentError("StructureFactor was built for a different box, bead count, dimension or capacity"))
    return nothing
end

"""ρ_q of vector `v` on the slice whose plane waves `o.waves` hold: Σᵢ Πₐ e^{2πi nₐ xₐᵢ/L}, the first `N` particles."""
function density_mode(o::StructureFactor, v::Int, N::Int, nmax::Int)
    ρ = zero(ComplexF64)
    for i in 1:N
        z = one(ComplexF64)
        for a in axes(o.vectors, 1)
            z *= o.waves[o.vectors[a, v] + nmax + 1, a, i]
        end
        ρ += z
    end
    return ρ
end

# The histogram indices stay bounds-checked: `observe!` is public and may be called with a
# system other than the one the observable was sized for.
function observe!(o::StructureFactor, s::System)
    N = nparticles(s)
    V = size(o.vectors, 2)
    nmax = (size(o.waves, 1) - 1) ÷ 2
    for j in 1:s.M
        plane_waves!(o.waves, observed_slice(s, j), N, o.L)
        w = slice_position_weight(s, j)
        for v in 1:V
            # ρ_{-q} = conj(ρ_q), so the vector of the larger index takes it from its partner
            ρ = o.partner[v] < v ? conj(o.modes[o.partner[v]]) : density_mode(o, v, N, nmax)
            o.modes[v] = ρ
            if s.action isa Chin
                add_numerator!(o.profile, v, w * abs2(ρ) / o.M)
                add_numerator!(o.profile, V + v, w * real(ρ) / o.M)
                add_numerator!(o.profile, 2V + v, w * imag(ρ) / o.M)
            else
                add_numerator!(o.profile, v, abs2(ρ) / o.M)
                add_numerator!(o.profile, V + v, real(ρ) / o.M)
                add_numerator!(o.profile, 2V + v, imag(ρ) / o.M)
            end
        end
    end
    add_numerator!(o.profile, 3V + 1, Float64(N))
    for v in 1:V
        add_denominator!(o.profile, v, Float64(N))
        add_denominator!(o.profile, V + v, 1.0)
        add_denominator!(o.profile, 2V + v, 1.0)
    end
    add_denominator!(o.profile, 3V + 1, 1.0)
    end_sample!(o.profile)
    return nothing
end

"""
The mean over each row of S and S_c from the point ratios `R` of the histogram of a
[`StructureFactor`](@ref): S rows first, then S_c rows. With R_v = ⟨|ρ|²⟩/⟨N⟩,
⟨Re ρ⟩ and ⟨Im ρ⟩ of vector v and ⟨N⟩ last, S_c = R_v - (⟨Re ρ⟩² + ⟨Im ρ⟩²)/⟨N⟩.
"""
function structure_factors(o::StructureFactor, R::Vector{Float64})
    V, rows = size(o.vectors, 2), length(o.multiplicity)
    S, Sc = zeros(rows), zeros(rows)
    for v in 1:V
        S[o.row[v]] += R[v] / o.multiplicity[o.row[v]]
        Sc[o.row[v]] += (R[v] - (R[V + v]^2 + R[2V + v]^2) / R[3V + 1]) / o.multiplicity[o.row[v]]
    end
    return vcat(S, Sc)
end

"""
    distribution(S::StructureFactor) -> (; axis, mean, error, connected, connected_error)

The wavevector axis q and the structure factor S(q) and its connected part S_c(q) with their
errors, one value per row. With [`MomentumShells`](@ref) the rows are the shells and q their
|q| = 2π|n|/L. With [`MomentumGrid`](@ref) q holds the 2nmax + 1 values 2πm/L of one
component (the same along every axis) and the rows are the (2nmax + 1)^d vectors in
column-major order, so that `reshape(mean, ntuple(_ -> length(q), d)...)[i₁, …, i_d]` is
S((q[i₁], …, q[i_d])). S_c is a nonlinear function of the means, so the values are the
delete-one-block jackknife of the histogram of the observable, bias-corrected to order 1/n
(`PathIntegralMonteCarlo.jackknife`), with its errors. Throws an `ArgumentError` before two complete
blocks of samples.
"""
function distribution(o::StructureFactor)
    rows = length(o.multiplicity)
    r = jackknife(R -> structure_factors(o, R), o.profile)
    return (;
        axis = copy(o.q), mean = r.mean[1:rows], error = r.error[1:rows],
        connected = r.mean[(rows + 1):end], connected_error = r.error[(rows + 1):end],
    )
end

"""
    sample_count(o)

Number of samples accumulated by observable `o`, not the effective number of independent
samples. A sample counts when `observe!` records it; a scheduled sample skipped by
`measure!` because an observable does not observe the current sector does not count. A
G-sector estimator counts samples from both sectors, including samples that add zero to its
numerator or denominator.
"""
function sample_count end

sample_count(e::ThermodynamicEnergy) = length(e.acc)
sample_count(e::VirialEnergy) = length(e.acc)
sample_count(e::CentroidVirialEnergy) = length(e.acc)
sample_count(h::Density) = length(h.acc)
sample_count(g::PairDistance) = length(g.acc)
sample_count(g::PairCorrelation) = length(g.profile)
sample_count(c::PermutationCycles) = length(c.acc)
sample_count(w::WindingNumber) = length(w.acc)
sample_count(f::WindingSuperfluidFraction) = length(f.acc)
sample_count(f::RotationalSuperfluidFraction) = length(f.acc)
sample_count(n::ParticleNumber) = length(n.profile)
sample_count(k::Compressibility) = length(k.moments)
sample_count(o::GreensFunction) = length(o.profile)
sample_count(o::DensityITCF) = length(o.profile)
sample_count(o::OneBodyDensityMatrix) = length(o.profile)
sample_count(o::RegionDensityMatrix) = length(o.matrix)
sample_count(f::CondensateFraction) = length(f.acc)
sample_count(o::StructureFactor) = length(o.profile)

# the error of the scalar that `estimate` returns, from the spread of the pooled replicas
replica_error(o::ThermodynamicEnergy) = replica_error(o.acc)
replica_error(o::VirialEnergy) = replica_error(o.acc)
replica_error(o::CentroidVirialEnergy) = replica_error(o.acc)
replica_error(o::PairDistance) = replica_error(o.acc)
replica_error(o::PermutationCycles) = replica_error(o.acc)
replica_error(o::WindingNumber) = replica_error(o.acc)
replica_error(o::WindingSuperfluidFraction) = replica_error(o.acc)
replica_error(o::RotationalSuperfluidFraction) = replica_error(o.acc)
replica_error(o::ParticleNumber) = replica_error(o.acc)
replica_error(o::CondensateFraction) = replica_error(o.acc)

covariance(o::Density; points) = covariance(o.acc; points)
covariance(o::PairDistance; points) = covariance(o.profile; points)
covariance(o::PairCorrelation; points) = covariance(o.profile; points)
covariance(o::PermutationCycles; points) = covariance(o.profile; points)
covariance(o::WindingNumber; points) = covariance(o.profile; points)
covariance(o::WindingSuperfluidFraction{<:LocalWinding}; points) = covariance(o.profile.profile; points)
covariance(o::RotationalSuperfluidFraction; points) = covariance(o.profile; points)
covariance(o::ParticleNumber; points) = covariance(o.profile; points)
covariance(o::GreensFunction; points) = covariance(o.profile; points)
covariance(o::DensityITCF; points) = covariance(o.profile; points)
covariance(o::OneBodyDensityMatrix; points) = covariance(o.profile; points)
# the matrix is stored as its upper triangle: point (k, l) of the K × K matrix is entry
# packed_index(min(k, l), max(k, l)) of the accumulator
function covariance(o::RegionDensityMatrix; points)
    K = length(o.scale)
    entries = CartesianIndices((K, K))
    stored = [packed_index(minmax(Tuple(entries[p])...)...) for p in points]
    return covariance(o.matrix; points = stored)
end
