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

"""
    ThermodynamicEnergy(s)

Thermodynamic energy estimator, -∂ ln Z/∂β at fixed M:
E = dN/2τ - Σ⟨|Δx|²⟩/(4λτ²M) + ΣV/M - Σ ∂τ ln ρ_pair/M,
summed over all links, beads and pair links. ⟨|Δx|²⟩ is the squared length of a link
averaged over its periodic images with the weight of the free propagator on the torus; it
is the squared minimum-image distance unless one time step can carry a particle half way
across the box. `estimate(e)` returns the mean and its autocorrelation-corrected error.
"""
struct ThermodynamicEnergy
    acc::BinningAccumulator
end
ThermodynamicEnergy(::System) = ThermodynamicEnergy(BinningAccumulator())

"""
    VirialEnergy(s)

Virial energy estimator E = (1/M) Σ [V + x·∇V/2] + (1/M) Σ_pairs [U + r·∇U/2] - Σ X/(4λτ²M),
valid for systems confined by the external potential. X is the part of the squared length
of a link that its other periodic images add and its virial does not contain; it vanishes
unless one time step can carry a particle half way across the box. The estimator rests on a
density that vanishes at the faces of the box; a cloud that reaches them adds a boundary
term of order L n(L/2)/2τ per face that it does not contain. Throws an `ArgumentError`
unless the potential of `s` confines ([`confining`](@ref PIMC.confining): `HarmonicTrap`),
the half side L/2 is at least six thermal cloud sizes of one particle
([`cloud_size`](@ref PIMC.cloud_size), which the potential must implement), and the
interaction has a pair virial ([`supports_virial`](@ref PIMC.supports_virial):
`NoInteraction`, `HarmonicPair`). The bound on the box is necessary, not sufficient: a
repulsive interaction widens the cloud.
"""
struct VirialEnergy
    acc::BinningAccumulator
end

function VirialEnergy(s::System)
    e = VirialEnergy(BinningAccumulator())
    check_observable(e, s)
    return e
end

estimate(e::ThermodynamicEnergy) = estimate(e.acc)
estimate(e::VirialEnergy) = estimate(e.acc)

observe!(e::ThermodynamicEnergy, s::System) = (push!(e.acc, thermodynamic_energy(s)); nothing)

# Half box side, in single-particle cloud sizes, that an estimator derived for a cloud away
# from the box faces requires. A Gaussian cloud has the relative density exp(-18) there.
const CLOUD_MARGIN = 6.0

"""
Throw an `ArgumentError` unless the potential of `s` confines and the thermal cloud of one
particle stays `CLOUD_MARGIN` sizes away from the faces of the box, which `estimator` needs.
"""
function check_cloud_in_box(s::System, estimator::String)
    confining(s.potential) || throw(ArgumentError("the $estimator needs a confining potential (confining is false)"))
    size = cloud_size(s.potential, s.λ, s.β)
    isfinite(size) || throw(ArgumentError("the $estimator needs cloud_size of the potential, to compare the cloud with the box"))
    s.L / 2 >= CLOUD_MARGIN * size ||
        throw(ArgumentError("the box is too small for the $estimator: L/2 = $(s.L / 2) is below $CLOUD_MARGIN cloud sizes of $size, so the cloud reaches the faces of the box"))
    return nothing
end

function check_observable(::VirialEnergy, s::System)
    check_cloud_in_box(s, "virial estimator")
    supports_virial(s.interaction) || throw(ArgumentError("the interaction has no pair virial (supports_virial is false)"))
    return nothing
end

observe!(e::VirialEnergy, s::System) = (push!(e.acc, virial_energy(s)); nothing)

function thermodynamic_energy(s::System)
    kinetic, reach, pot = 0.0, 0.0, 0.0
    # bounds: here and below, p, q ∈ 1:N and j ∈ 1:M under the System shape invariant
    @inbounds for p in 1:s.N, j in 1:s.M
        p′, j′ = successor(s, p, j)
        rr, far = squared_distance_and_reach(view(s.r, :, j′, p′), view(s.r, :, j, p), s.L)
        kinetic += rr
        reach = ifelse(far > reach, far, reach) # as in squared_distance_and_reach
        pot += s.pot[j, p]
    end
    # the links are longer than their minimum image when another image has weight
    images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ)) || (kinetic = link_image_sums(s)[1])
    pair = 0.0
    if interacting(s.interaction)
        @inbounds for p in 1:(s.N - 1), q in (p + 1):s.N # bounds: see above
            apart(s, p, q, 0.0) && continue
            for j in 1:s.M
                p′, j′ = successor(s, p, j)
                q′, _ = successor(s, q, j)
                rr, rr′, dd = link_geometry(
                    view(s.r, :, j, p), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), NoShift(), s.L,
                )
                pair += pair_action_derivative(s.interaction, rr, rr′, dd, s.τ, s.λ)
            end
        end
    end
    return s.dim * s.N / (2s.τ) - kinetic / (4 * s.λ * s.τ^2 * s.M) + pot / s.M - pair / s.M
end

"""
Σ over the links of their image sums under the torus propagator (`link_image_moments`):
the mean squared length, for the thermodynamic energy, and the excess over the virial of the
links, for the virial energy, in a box that one link can cross.
"""
function link_image_sums(s::System)
    square, excess = 0.0, 0.0
    @inbounds for p in 1:s.N, j in 1:s.M # bounds: p ∈ 1:N and j ∈ 1:M under the System shape invariant
        p′, j′ = successor(s, p, j)
        rr, ex = link_image_moments(view(s.r, :, j′, p′), view(s.r, :, j, p), s.L, s.λ, s.τ)
        square += rr
        excess += ex
    end
    return square, excess
end

function virial_energy(s::System)
    total, reach = 0.0, 0.0
    # bounds: here and below, p, q ∈ 1:N and j ∈ 1:M under the System shape invariant
    @inbounds for p in 1:s.N, j in 1:s.M
        total += s.pot[j, p] + virial(s.potential, view(s.r, :, j, p)) / 2
        p′, j′ = successor(s, p, j)
        _, far = squared_distance_and_reach(view(s.r, :, j′, p′), view(s.r, :, j, p), s.L)
        reach = ifelse(far > reach, far, reach)
    end
    if interacting(s.interaction)
        @inbounds for j in 1:s.M, p in 1:(s.N - 1), q in (p + 1):s.N # bounds: see above
            total += pair_virial(s.interaction, squared_distance(view(s.r, :, j, p), view(s.r, :, j, q), s.L))
        end
    end
    # the virial of a link that another image can take falls short of its squared length
    excess = images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ)) ? 0.0 : link_image_sums(s)[2]
    return total / s.M - excess / (4 * s.λ * s.τ^2 * s.M)
end

"""
    Density(s; nbins = 100)

Histogram of bead positions on a regular grid of `nbins` per dimension over the box.
`distribution(d)` returns the bin-centre axes and the number density, which integrates to N.
"""
mutable struct Density
    const nbins::Int
    const dim::Int
    const L::Float64
    const M::Int
    const counts::Vector{Float64}
    samples::Int
end

function Density(s::System; nbins::Integer = 100)
    nbins >= 1 || throw(ArgumentError("nbins must be positive"))
    return Density(Int(nbins), s.dim, s.L, s.M, zeros(Int(nbins)^s.dim), 0)
end

function check_observable(h::Density, s::System)
    h.dim == s.dim && h.M == s.M && h.L == s.L ||
        throw(ArgumentError("Density was built for a different box, dimension or bead count"))
    return nothing
end

# The histogram index stays bounds-checked: `observe!` is public and may be called with a
# system other than the one the histogram was sized for.
function observe!(h::Density, s::System)
    Δ = h.L / h.nbins
    for p in 1:s.N, j in 1:s.M
        index, stride = 1, 1
        for d in 1:s.dim
            i = clamp(floor(Int, (s.r[d, j, p] + h.L / 2) / Δ), 0, h.nbins - 1)
            index += i * stride
            stride *= h.nbins
        end
        h.counts[index] += 1
    end
    h.samples += 1
    return nothing
end

"""
    distribution(o) -> (axis, values)

The histogram an observable has accumulated, as bin centres and normalised values. Throws an
`ArgumentError` before the first sample. The scalar summary of an observable, with its
error, is [`estimate`](@ref).
"""
function distribution end

"""
    distribution(d::Density) -> (axis, n)

Bin centres along each coordinate (the same for every dimension) and the number density on
the `nbins^dim` grid as a vector in column-major order, so that
`reshape(n, ntuple(_ -> length(axis), dim))` is `n[i₁, …, i_dim]`. It is normalised so that
its integral over the box is the particle number.
"""
function distribution(h::Density)
    h.samples > 0 || throw(ArgumentError("no samples taken"))
    Δ = h.L / h.nbins
    axis = range(-h.L / 2 + Δ / 2; step = Δ, length = h.nbins)
    return axis, h.counts ./ (h.samples * h.M * Δ^h.dim)
end

"""
    PairDistance(s; nbins = 100, rmax = L / 2)

Histogram of minimum-image pair distances over all slices and pairs, and the mean square
pair distance ⟨|rₚ - r_q|²⟩ per configuration. `estimate(g)` returns the mean square
distance with its error; `distribution(g)` returns bin centres and the normalised
distance distribution.
"""
struct PairDistance
    nbins::Int
    rmax::Float64
    counts::Vector{Float64}
    acc::BinningAccumulator
end

function PairDistance(s::System; nbins::Integer = 100, rmax::Real = s.L / 2)
    nbins >= 1 || throw(ArgumentError("nbins must be positive"))
    rmax > 0 || throw(ArgumentError("rmax must be positive"))
    g = PairDistance(Int(nbins), Float64(rmax), zeros(Int(nbins)), BinningAccumulator())
    check_observable(g, s)
    return g
end

check_observable(::PairDistance, s::System) =
    s.N >= 2 ? nothing : throw(ArgumentError("pair correlations need at least two particles"))

function observe!(g::PairDistance, s::System)
    Δ = g.rmax / g.nbins
    total = 0.0
    # bounds: p, q ∈ 1:N and j ∈ 1:M under the System shape invariant; i ≥ 1 as rr ≥ 0
    @inbounds for j in 1:s.M, p in 1:(s.N - 1), q in (p + 1):s.N
        rr = squared_distance(view(s.r, :, j, p), view(s.r, :, j, q), s.L)
        total += rr
        i = floor(Int, sqrt(rr) / Δ) + 1
        i <= length(g.counts) && (g.counts[i] += 1)
    end
    push!(g.acc, total / (s.M * s.N * (s.N - 1) ÷ 2))
    return nothing
end

estimate(g::PairDistance) = estimate(g.acc)

"""
    distribution(g::PairDistance) -> (r, P)

Bin centres and the probability density of the pair distance (per pair and slice),
conditioned on a distance below `rmax`: pairs farther apart are not counted. On the torus
distances reach L√dim/2, so the default `rmax = L/2` cuts off the corners of the box.
"""
function distribution(g::PairDistance)
    length(g.acc) > 0 || throw(ArgumentError("no samples taken"))
    Δ = g.rmax / g.nbins
    r = range(Δ / 2; step = Δ, length = g.nbins)
    total = sum(g.counts)
    return r, total > 0 ? g.counts ./ (total * Δ) : copy(g.counts)
end

"""
    PermutationCycles(s)

Distribution of permutation cycle lengths. `estimate(c)` returns the fraction of particles
in exchange cycles (length ≥ 2) with its error; `distribution(c)` returns the lengths
1..N and the fraction of particles in cycles of each length.
"""
struct PermutationCycles
    counts::Vector{Float64}
    acc::BinningAccumulator
    visited::Vector{Bool}
end

PermutationCycles(s::System) = PermutationCycles(zeros(s.N), BinningAccumulator(), fill(false, s.N))

check_observable(c::PermutationCycles, s::System) =
    length(c.visited) == s.N ? nothing : throw(ArgumentError("PermutationCycles was built for a different particle number"))

function observe!(c::PermutationCycles, s::System)
    fill!(c.visited, false)
    exchanged = 0
    for p in 1:s.N
        c.visited[p] && continue
        len = 0
        q = p
        while !c.visited[q]
            c.visited[q] = true
            len += 1
            q = s.next[q]
        end
        c.counts[len] += len
        len >= 2 && (exchanged += len)
    end
    push!(c.acc, exchanged / s.N)
    return nothing
end

estimate(c::PermutationCycles) = estimate(c.acc)

"""
    distribution(c::PermutationCycles) -> (lengths, fractions)

The cycle lengths 1..N and the fraction of particles in permutation cycles of each length.
"""
function distribution(c::PermutationCycles)
    length(c.acc) > 0 || throw(ArgumentError("no samples taken"))
    return eachindex(c.counts), c.counts ./ sum(c.counts)
end

"""
Sum of the minimum-image displacements of every link, per coordinate, written to `total`
(`dim` entries); returns the largest coordinate of a link displacement in absolute value.
For a closed configuration each sum is L times an integer, the winding of the path that
takes the nearest image of every link: the links of a permutation cycle return to their
first bead.
"""
function winding_sum!(total::Vector{Float64}, s::System)
    checkbounds(total, 1:s.dim)
    fill!(total, 0.0)
    reach = 0.0
    # bounds: p ∈ 1:N and j ∈ 1:M under the System shape invariant, and d ∈ 1:dim, checked above
    @inbounds for p in 1:s.N, j in 1:s.M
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
Mean square of the winding number along coordinate `d` given the configuration, whose
nearest-image winding is `nearest`. The displacement X_l = Δ_l + n_lL of each link is
independent of the others given the beads, with the moments of `image_moments`, so
W = Σ_l X_l / L has the conditional mean nearest + Σ_l (⟨X_l⟩ - Δ_l)/L and the conditional
variance Σ_l Var(X_l)/L², and E[W² | X] is their mean squared plus the variance.
"""
function mean_square_winding(s::System, d::Int, nearest::Int)
    checkbounds(s.r, d, :, :)
    c = 1 / (4 * s.λ * s.τ)
    shift, variance = 0.0, 0.0
    @inbounds for p in 1:s.N, j in 1:s.M # bounds: d checked above; p ∈ 1:N and j ∈ 1:M under the System shape invariant
        p′, j′ = successor(s, p, j)
        Δ = min_image(s.r[d, j′, p′] - s.r[d, j, p], s.L)
        first, second = image_moments(Δ, s.L, c)
        shift += first - Δ
        variance += second - first^2
    end
    return (nearest + shift / s.L)^2 + variance / s.L^2
end

"""
⟨Σ_a W_a²⟩ given the configuration, with the images of every link summed over; `total` is
scratch of `dim` entries. It is the squared nearest-image winding, at the cost of one pass
over the links, when no link has weight in another image.
"""
function mean_square_winding!(total::Vector{Float64}, s::System)
    reach = winding_sum!(total, s)
    exact = images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ))
    squared = 0.0
    for d in 1:s.dim
        nearest = round(Int, total[d] / s.L)
        squared += exact ? Float64(nearest^2) : mean_square_winding(s, d, nearest)
    end
    return squared
end

# The distribution of the winding along one coordinate is built on the windings up to
# wmax + WINDING_MARGIN, so that partial sums of the link images that leave -wmax..wmax and
# come back are counted.
const WINDING_MARGIN = 8

"""
    WindingNumber(s; wmax = 8)

Winding number W of the paths around the periodic box: the number of times the worldlines,
followed through the permutation, go round it in each coordinate. `estimate(w)` returns the
mean square winding ⟨W²⟩ = ⟨Σ_a W_a²⟩ summed over the coordinates, with its error;
`distribution(w)` returns the windings -wmax..wmax and the probability of each along one
coordinate.

The configuration stores wrapped positions, and a link may have gone to any periodic image
of its end point. Each sample is therefore the average over those images given the beads.
Unless one time step can carry a particle half way across the box, only the nearest image
has weight and the sample is the integer winding of the stored path.
"""
struct WindingNumber
    wmax::Int
    counts::Vector{Float64}   # 2 wmax + 1: windings -wmax..wmax, over all coordinates
    total::Vector{Float64}    # dim: link displacement sums of the current sample
    work::Vector{Float64}     # 2 (wmax + WINDING_MARGIN) + 1: winding distribution of one coordinate
    scratch::Vector{Float64}  # as work
    acc::BinningAccumulator
end

function WindingNumber(s::System; wmax::Integer = 8)
    wmax >= 0 || throw(ArgumentError("wmax must be non-negative"))
    window = 2 * (Int(wmax) + WINDING_MARGIN) + 1
    return WindingNumber(Int(wmax), zeros(2 * Int(wmax) + 1), zeros(s.dim), zeros(window), zeros(window), BinningAccumulator())
end

check_observable(w::WindingNumber, s::System) =
    length(w.total) == s.dim ? nothing : throw(ArgumentError("WindingNumber was built for a different dimension"))

function observe!(w::WindingNumber, s::System)
    reach = winding_sum!(w.total, s)
    exact = images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ))
    squared = 0.0
    for d in eachindex(w.total)
        nearest = round(Int, w.total[d] / s.L)
        if exact
            squared += Float64(nearest^2)
            abs(nearest) <= w.wmax && (w.counts[nearest + w.wmax + 1] += 1)
        else
            squared += mean_square_winding(s, d, nearest)
            count_windings!(w, s, d, nearest)
        end
    end
    push!(w.acc, squared)
    return nothing
end

"""
Add to the histogram the distribution of the winding along coordinate `d` given the
configuration: a unit weight at the nearest-image winding, convolved with the image
distribution of every link.
"""
function count_windings!(w::WindingNumber, s::System, d::Int, nearest::Int)
    half = w.wmax + WINDING_MARGIN
    abs(nearest) <= half || return nothing
    checkbounds(s.r, d, :, :)
    c = 1 / (4 * s.λ * s.τ)
    from, to = w.work, w.scratch
    fill!(from, 0.0)
    from[nearest + half + 1] = 1.0
    @inbounds for p in 1:s.N, j in 1:s.M # bounds: d checked above; p ∈ 1:N and j ∈ 1:M under the System shape invariant
        p′, j′ = successor(s, p, j)
        Δ = min_image(s.r[d, j′, p′] - s.r[d, j, p], s.L)
        images_vanish(abs(Δ), s.L, c) && continue
        spread_over_images!(to, from, Δ, s.L, c)
        from, to = to, from
    end
    for i in eachindex(w.counts)
        w.counts[i] += from[i + WINDING_MARGIN]
    end
    return nothing
end

estimate(w::WindingNumber) = estimate(w.acc)

"""
    distribution(w::WindingNumber) -> (windings, P)

The windings -wmax..wmax and the probability of each along one coordinate, averaged over the
coordinates and conditioned on |W| ≤ wmax: larger windings are not counted.
"""
function distribution(w::WindingNumber)
    length(w.acc) > 0 || throw(ArgumentError("no samples taken"))
    total = sum(w.counts)
    return (-w.wmax):w.wmax, total > 0 ? w.counts ./ total : copy(w.counts)
end
