"""
    AbstractPairPotential

Isotropic pair potential V(r) of two particles at separation r, from which
[`PairPotentialInteraction`](@ref) computes the pair propagator by matrix squaring and
[`PrimitivePairInteraction`](@ref) builds a primitive pair action. A subtype implements

- `pair_potential(V, r::Float64) -> Float64`: the value V(r), finite for every
  r > [`core_radius`](@ref PathIntegralMonteCarlo.core_radius)`(V)`;
- optionally `core_radius(V) -> Float64`: a radius a > 0 below which V is infinite (a hard
  core), so that the pair propagator vanishes whenever one end of a link lies inside it
  (default `0.0`, no hard core);
- optionally `pair_potential_derivative(V, r::Float64) -> Float64` together with
  `has_gradient(V) = true`: the first radial derivative V′(r) = dV/dr, which enables
  [`CutoffMode`](@ref)`.ShiftedForce` on [`PrimitivePairInteraction`](@ref) and with it
  [`VirialEnergy`](@ref), [`CentroidVirialEnergy`](@ref) and [`TakahashiImada`](@ref);
- optionally `pair_potential_second_derivative(V, r::Float64) -> Float64` together with
  `has_hessian(V) = true`: the second radial derivative V″(r) = d²V/dr², which enables
  [`VirialEnergy`](@ref) and [`CentroidVirialEnergy`](@ref) under [`TakahashiImada`](@ref).

`pair_potential` is called for radii above the core radius only, with one exception: in one
dimension without a core it is also called at contact, r = 0, where a potential that
diverges there returns `Inf` (an impenetrable contact). In two and three dimensions a
potential may diverge at the origin without a declared core: it is not called there.

The potential is in the units of the kinetic term λ∇² of the [`System`](@ref): energies
and λ/length² share one unit.
"""
abstract type AbstractPairPotential end

"""
    pair_potential(V::AbstractPairPotential, r::Float64) -> Float64

The value V(r) at separation `r` above the core radius, finite there; in one dimension
without a core also at contact, r = 0, where it may be `Inf`. Required for every
[`AbstractPairPotential`](@ref).
"""
function pair_potential end

"""
    pair_potential_derivative(V::AbstractPairPotential, r::Float64) -> Float64

The first radial derivative V′(r) = dV/dr at separation `r` above the core radius.
Implemented together with `has_gradient(V) = true` to enable
[`CutoffMode`](@ref)`.ShiftedForce` on [`PrimitivePairInteraction`](@ref).
"""
function pair_potential_derivative end

"""
    pair_potential_second_derivative(V::AbstractPairPotential, r::Float64) -> Float64

The second radial derivative V″(r) = d²V/dr² at separation `r` above the core radius.
Implemented together with `has_hessian(V) = true` to enable virial estimators under
[`TakahashiImada`](@ref) with a shifted-force [`PrimitivePairInteraction`](@ref).
"""
function pair_potential_second_derivative end

has_gradient(::AbstractPairPotential) = false
has_hessian(::AbstractPairPotential) = false

"""
    core_radius(V::AbstractPairPotential) -> Float64

The radius a of a hard core: V(r) = ∞ for r < a, and the pair propagator vanishes for every
link with an end inside the core. Default `0.0`, no hard core.
"""
core_radius(::AbstractPairPotential) = 0.0

"""
    AzizPotential()

The HFDHE2 helium pair potential of Aziz, Nain, Carley, Taylor and McConville,
J. Chem. Phys. 70, 4330 (1979), in kelvin with r in ångström:

    V(r) = ε [A exp(-α x) - F(x) (C₆/x⁶ + C₈/x⁸ + C₁₀/x¹⁰)],   x = r/r_m,
    F(x) = exp(-(D/x - 1)²) for x < D, and 1 otherwise,

with ε = 10.8 K, r_m = 2.9673 Å, A = 0.5448504·10⁶, α = 13.353384, C₆ = 1.3732412,
C₈ = 0.4253785, C₁₀ = 0.1781 and D = 1.241314. For ⁴He the kinetic scale is
λ = ħ²/2m = 6.0596 K Å² ([`System`](@ref) keyword `λ`). V is finite at every r (its value
at contact is εA = 5.9·10⁶ K), so it has no hard core.
"""
struct AzizPotential <: AbstractPairPotential end

function pair_potential(::AzizPotential, r::Float64)
    x = r / 2.9673
    repulsion = 0.5448504e6 * exp(-13.353384 * x)
    D = 1.241314
    # Below x = D/40 the damping exp(-(D/x - 1)²) is below e⁻¹⁵²¹: the dispersion is zero.
    x < D / 40 && return 10.8 * repulsion
    damping = x < D ? exp(-(D / x - 1)^2) : 1.0
    x2 = x^2
    dispersion = damping * (1.3732412 + (0.4253785 + 0.1781 / x2) / x2) / x2^3
    return 10.8 * (repulsion - dispersion)
end

# Fused V(r) and V′(r) from one evaluation of shared terms (such as exp(-αx) and the damping
# factor in AzizPotential). Custom potentials fall back to the two separate methods.
@inline pair_potential_and_derivative(V::AbstractPairPotential, r::Float64) =
    (pair_potential(V, r), has_gradient(V) ? pair_potential_derivative(V, r) : 0.0)

@inline function pair_potential_and_derivative(::AzizPotential, r::Float64)
    rm = 2.9673
    x = r / rm
    α = 13.353384
    repulsion = 0.5448504e6 * exp(-α * x)
    drepulsion = -α * repulsion
    D = 1.241314
    x < D / 40 && return (10.8 * repulsion, (10.8 / rm) * drepulsion)
    inv_x = 1.0 / x
    inv_x2 = inv_x * inv_x
    inv_x6 = inv_x2 * inv_x2 * inv_x2
    S = (1.3732412 + (0.4253785 + 0.1781 * inv_x2) * inv_x2) * inv_x6
    dS = -(6 * 1.3732412 + (8 * 0.4253785 + 10 * 0.1781 * inv_x2) * inv_x2) * inv_x6 * inv_x
    if x < D
        u = D * inv_x - 1.0
        F = exp(-u^2)
        dF = (2 * D * u * inv_x2) * F
        disp = F * S
        ddisp = dF * S + F * dS
    else
        disp = S
        ddisp = dS
    end
    return (10.8 * (repulsion - disp), (10.8 / rm) * (drepulsion - ddisp))
end

pair_potential_derivative(V::AzizPotential, r::Float64) = pair_potential_and_derivative(V, r)[2]

function pair_potential_second_derivative(::AzizPotential, r::Float64)
    rm = 2.9673
    x = r / rm
    α = 13.353384
    d2repulsion = α^2 * 0.5448504e6 * exp(-α * x)
    D = 1.241314
    x < D / 40 && return (10.8 / rm^2) * d2repulsion
    inv_x = 1.0 / x
    inv_x2 = inv_x * inv_x
    inv_x6 = inv_x2 * inv_x2 * inv_x2
    S = (1.3732412 + (0.4253785 + 0.1781 * inv_x2) * inv_x2) * inv_x6
    dS = -(6 * 1.3732412 + (8 * 0.4253785 + 10 * 0.1781 * inv_x2) * inv_x2) * inv_x6 * inv_x
    d2S = (42 * 1.3732412 + (72 * 0.4253785 + 110 * 0.1781 * inv_x2) * inv_x2) * inv_x6 * inv_x2
    if x < D
        u = D * inv_x - 1.0
        F = exp(-u^2)
        g = 2 * D * u * inv_x2
        dg = -2 * D * (3 * D * inv_x - 2.0) * inv_x2 * inv_x
        dF = g * F
        d2F = (dg + g^2) * F
        d2disp = d2F * S + 2 * dF * dS + F * d2S
    else
        d2disp = d2S
    end
    return (10.8 / rm^2) * (d2repulsion - d2disp)
end

"""
    HardCorePotential(a)

A hard core: V(r) = ∞ for r < a and 0 beyond, with a > 0 the closest distance of two
particles. That one number is the radius of the core of their relative coordinate
([`core_radius`](@ref PathIntegralMonteCarlo.core_radius)) and the diameter of each particle. With [`PairPotentialInteraction`](@ref) it gives hard spheres of diameter a in
three dimensions, whose s-wave scattering length is a, hard disks in two and hard rods of
length a in one (where [`HardRodInteraction`](@ref) has the exact closed form). A link with
an end beyond `rmax` is free, which for a core leaves out the reflection of links that reach
it from there: take rmax = a + 7√σ, σ = 2λτ, where the default grid gives the excluded volume
of a link within 10⁻⁴ for a ≥ √σ/4; at a + 4√σ it falls short by up to 1 %
(`docs/derivations.md` §20).
"""
struct HardCorePotential <: AbstractPairPotential
    a::Float64
    function HardCorePotential(a::Real)
        0 < a < Inf || throw(ArgumentError("the closest distance a must be positive and finite, got $a"))
        return new(Float64(a))
    end
end

pair_potential(::HardCorePotential, ::Float64) = 0.0
core_radius(V::HardCorePotential) = V.a

"""
    TabulatedPairPotential(r, u; core = 0.0)

Isotropic pair potential V(r) interpolated from tabulated separations `r` and potential values
`u` by a C² not-a-knot cubic spline. Both uniform and non-uniform radial grids are supported:
a uniform grid uses O(1) index lookup (`inv_dr > 0`), and a non-uniform grid uses O(log n)
binary search (`inv_dr == 0`).

Requires `length(r) == length(u) >= 4`, `0 <= r[1] < r[2] < ... < r[end]`, all entries finite,
and `0 <= core < r[end]` (throws `ArgumentError` otherwise).

Inside `[r[1], r[end]]`, `pair_potential`, `pair_potential_derivative` and
`pair_potential_second_derivative` evaluate the cubic spline and its exact first and second
derivatives (`has_gradient` and `has_hessian` are `true`), enabling
[`CutoffMode`](@ref)`.ShiftedForce`, [`VirialEnergy`](@ref), [`CentroidVirialEnergy`](@ref)
and [`TakahashiImada`](@ref). Below `r[1]`, the potential continues by C¹ linear extrapolation
`V(r[1]) + V′(r[1]) * (r - r[1])` so a repulsive inner wall stays repulsive; above `r[end]`,
the potential and its derivatives return `0.0`.
"""
struct TabulatedPairPotential{V <: AbstractVector{Float64}} <: AbstractPairPotential
    r::V
    a::V
    b::V
    c::V
    d::V
    rmin::Float64
    rmax::Float64
    inv_dr::Float64
    core::Float64
end

function not_a_knot_spline(r::Vector{Float64}, u::Vector{Float64})
    n = length(r)
    nm1 = n - 1
    m = n - 2
    h = Vector{Float64}(undef, nm1)
    δ = Vector{Float64}(undef, nm1)
    for i in 1:nm1
        hi = r[i + 1] - r[i]
        h[i] = hi
        δ[i] = (u[i + 1] - u[i]) / hi
    end

    # Strictly diagonally dominant (n - 2) x (n - 2) tridiagonal system for M[2:(n - 1)],
    # where M[i] = S″(r[i]) and M[1], M[n] are eliminated via the not-a-knot conditions
    # d[1] == d[2] and d[n - 2] == d[n - 1].
    sub = Vector{Float64}(undef, m)
    diag = Vector{Float64}(undef, m)
    sup = Vector{Float64}(undef, m)
    rhs = Vector{Float64}(undef, m)

    sub[1] = 0.0
    diag[1] = h[1] + 2.0 * h[2]
    sup[1] = h[2] - h[1]
    rhs[1] = (6.0 * h[2] / (h[1] + h[2])) * (δ[2] - δ[1])

    for k in 2:(m - 1)
        sub[k] = h[k]
        diag[k] = 2.0 * (h[k] + h[k + 1])
        sup[k] = h[k + 1]
        rhs[k] = 6.0 * (δ[k + 1] - δ[k])
    end

    sub[m] = h[m] - h[m + 1]
    diag[m] = 2.0 * h[m] + h[m + 1]
    sup[m] = 0.0
    rhs[m] = (6.0 * h[m] / (h[m] + h[m + 1])) * (δ[m + 1] - δ[m])

    # Thomas algorithm (unconditionally stable without pivoting by strict diagonal dominance).
    for k in 2:m
        w = sub[k] / diag[k - 1]
        diag[k] -= w * sup[k - 1]
        rhs[k] -= w * rhs[k - 1]
    end
    M = Vector{Float64}(undef, n)
    M[n - 1] = rhs[m] / diag[m]
    for k in (m - 1):-1:1
        M[k + 1] = (rhs[k] - sup[k] * M[k + 2]) / diag[k]
    end
    M[1] = ((h[1] + h[2]) * M[2] - h[1] * M[3]) / h[2]
    M[n] = ((h[n - 2] + h[n - 1]) * M[n - 1] - h[n - 1] * M[n - 2]) / h[n - 2]

    a = Vector{Float64}(undef, nm1)
    b = Vector{Float64}(undef, nm1)
    c = Vector{Float64}(undef, nm1)
    d = Vector{Float64}(undef, nm1)
    for i in 1:nm1
        hi = h[i]
        a[i] = u[i]
        b[i] = δ[i] - (hi / 6.0) * (2.0 * M[i] + M[i + 1])
        c[i] = 0.5 * M[i]
        d[i] = (M[i + 1] - M[i]) / (6.0 * hi)
    end
    return a, b, c, d
end

function TabulatedPairPotential(r::AbstractVector{<:Real}, u::AbstractVector{<:Real}; core::Real = 0.0)
    n = length(r)
    length(u) == n || throw(ArgumentError("r and u must have the same length, got $n and $(length(u))"))
    n >= 4 || throw(ArgumentError("TabulatedPairPotential requires at least 4 grid points, got $n"))
    rf = Vector{Float64}(undef, n)
    uf = Vector{Float64}(undef, n)
    k = 1
    for (ri, ui) in zip(r, u)
        rf_i = Float64(ri)
        uf_i = Float64(ui)
        isfinite(rf_i) || throw(ArgumentError("tabulated radii must be finite, got r[$k] = $rf_i"))
        isfinite(uf_i) || throw(ArgumentError("tabulated potential values must be finite, got u[$k] = $uf_i"))
        rf[k] = rf_i
        uf[k] = uf_i
        k += 1
    end
    rf[1] >= 0.0 || throw(ArgumentError("tabulated radii must be non-negative, got r[1] = $(rf[1])"))
    for i in 1:(n - 1)
        rf[i + 1] > rf[i] || throw(ArgumentError("tabulated radii must be strictly increasing, got r[$i] = $(rf[i]) >= r[$(i + 1)] = $(rf[i + 1])"))
    end
    core_f = Float64(core)
    0.0 <= core_f < rf[n] || throw(ArgumentError("core radius must satisfy 0 <= core < r[end] ($(rf[n])), got $core"))

    a, b, c, d = not_a_knot_spline(rf, uf)
    rmin = rf[1]
    rmax = rf[n]
    dr = (rmax - rmin) / (n - 1)
    tol = 1.0e-10 * dr
    uniform = true
    for i in 2:(n - 1)
        if abs(rf[i] - (rmin + (i - 1) * dr)) > tol
            uniform = false
            break
        end
    end
    inv_dr = uniform ? inv(dr) : 0.0
    return TabulatedPairPotential(rf, a, b, c, d, rmin, rmax, inv_dr, core_f)
end

@inline function spline_interval(V::TabulatedPairPotential, r::Float64)
    n = length(V.r)
    nm1 = n - 1
    r <= V.rmin && return 1
    r >= V.rmax && return nm1
    if V.inv_dr > 0.0
        i = unsafe_trunc(Int, (r - V.rmin) * V.inv_dr) + 1
        return i < 1 ? 1 : (i > nm1 ? nm1 : i)
    end
    lo = 1
    hi = n
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        # bounds: 1 <= lo < mid < hi <= n == length(V.r)
        if @inbounds V.r[mid] <= r
            lo = mid
        else
            hi = mid
        end
    end
    return lo
end

@inline function pair_potential(V::TabulatedPairPotential, r::Float64)
    r > V.rmax && return 0.0
    if r < V.rmin
        # bounds: constructor guarantees length(V.a) == length(V.b) >= 3
        @inbounds return V.a[1] + V.b[1] * (r - V.rmin)
    end
    i = spline_interval(V, r)
    # bounds: spline_interval returns 1 <= i <= length(V.r) - 1 == length(V.a) == length(V.b) == length(V.c) == length(V.d)
    @inbounds begin
        x = r - V.r[i]
        return V.a[i] + x * (V.b[i] + x * (V.c[i] + x * V.d[i]))
    end
end

@inline function pair_potential_derivative(V::TabulatedPairPotential, r::Float64)
    r > V.rmax && return 0.0
    if r < V.rmin
        # bounds: constructor guarantees length(V.b) >= 3
        @inbounds return V.b[1]
    end
    i = spline_interval(V, r)
    # bounds: spline_interval returns 1 <= i <= length(V.r) - 1 == length(V.b) == length(V.c) == length(V.d)
    @inbounds begin
        x = r - V.r[i]
        return V.b[i] + x * (2.0 * V.c[i] + 3.0 * x * V.d[i])
    end
end

@inline function pair_potential_second_derivative(V::TabulatedPairPotential, r::Float64)
    (r > V.rmax || r < V.rmin) && return 0.0
    i = spline_interval(V, r)
    # bounds: spline_interval returns 1 <= i <= length(V.r) - 1 == length(V.c) == length(V.d)
    @inbounds begin
        x = r - V.r[i]
        return 2.0 * V.c[i] + 6.0 * x * V.d[i]
    end
end

@inline function pair_potential_and_derivative(V::TabulatedPairPotential, r::Float64)
    r > V.rmax && return (0.0, 0.0)
    if r < V.rmin
        # bounds: constructor guarantees length(V.a) == length(V.b) >= 3
        @inbounds return (V.a[1] + V.b[1] * (r - V.rmin), V.b[1])
    end
    i = spline_interval(V, r)
    # bounds: spline_interval returns 1 <= i <= length(V.r) - 1 == length(V.a) == length(V.b) == length(V.c) == length(V.d)
    @inbounds begin
        x = r - V.r[i]
        ai = V.a[i]
        bi = V.b[i]
        ci = V.c[i]
        di = V.d[i]
        v = ai + x * (bi + x * (ci + x * di))
        dv = bi + x * (2.0 * ci + 3.0 * x * di)
        return (v, dv)
    end
end

has_gradient(::TabulatedPairPotential) = true
has_hessian(::TabulatedPairPotential) = true
core_radius(V::TabulatedPairPotential) = V.core

function next_table_line(io::IO)
    while !eof(io)
        s = strip(readline(io))
        if !isempty(s) && !startswith(s, '#')
            return (true, String(s))
        end
    end
    return (false, "")
end

function parse_table_int(tok::AbstractString, label::String)
    v = tryparse(Int, tok)
    v === nothing && throw(ArgumentError("invalid $label in LAMMPS table: \"$tok\""))
    return v
end

function parse_table_float(tok::AbstractString, label::String)
    v = tryparse(Float64, tok)
    v === nothing && throw(ArgumentError("invalid $label in LAMMPS table: \"$tok\""))
    return v
end

function parse_lammps_header(line::String, title::String)
    tokens = split(line)
    n = 0
    has_n = false
    idx = 1
    while idx <= length(tokens)
        key = tokens[idx]
        if key == "N"
            idx + 1 <= length(tokens) || throw(ArgumentError("missing count after N in LAMMPS table section \"$title\""))
            n = parse_table_int(tokens[idx + 1], "N")
            has_n = true
            idx += 2
        elseif key == "R" || key == "RSQ" || key == "FPRIME"
            idx + 2 <= length(tokens) || throw(ArgumentError("missing values after $key in LAMMPS table section \"$title\""))
            v1 = parse_table_float(tokens[idx + 1], "$key low")
            v2 = parse_table_float(tokens[idx + 2], "$key high")
            if (key == "R" || key == "RSQ") && !(isfinite(v1) && isfinite(v2) && v1 < v2)
                throw(ArgumentError("invalid $key bounds ($v1, $v2) in LAMMPS table section \"$title\""))
            end
            idx += 3
        elseif key == "EQ"
            idx + 1 <= length(tokens) || throw(ArgumentError("missing value after EQ in LAMMPS table section \"$title\""))
            parse_table_float(tokens[idx + 1], "EQ")
            idx += 2
        elseif key == "BITMAP"
            idx + 1 <= length(tokens) || throw(ArgumentError("missing value after BITMAP in LAMMPS table section \"$title\""))
            parse_table_int(tokens[idx + 1], "BITMAP")
            idx += 2
        else
            throw(ArgumentError("unrecognized parameter \"$key\" in LAMMPS table section \"$title\""))
        end
    end
    has_n || throw(ArgumentError("missing required N parameter in LAMMPS table section \"$title\""))
    n >= 4 || throw(ArgumentError("LAMMPS table section \"$title\" needs at least 4 entries, got N = $n"))
    return n
end

"""
    read_lammps_table(io_or_path; section = "", core = 0.0) -> TabulatedPairPotential

Read a standard LAMMPS `pair_style table` file or `IO` stream into a
[`TabulatedPairPotential`](@ref). Each section consists of a header keyword line, a parameter
line containing `N <n>` (and optionally `R <rlo> <rhi>`, `RSQ <rlo> <rhi>`, `FPRIME <f1> <f2>`,
`EQ <req>` or `BITMAP <m>`), and `n` data rows of the form `idx r energy force`. Comment lines
starting with `#` and blank lines are skipped.

When `section` is empty (the default), the first section is read; otherwise sections are
scanned until one matching `section` is found. The spline is constructed from the `(r, energy)`
columns so that `pair_potential`, `pair_potential_derivative` and
`pair_potential_second_derivative` are mutually exact derivatives of one C² spline. Throws
`ArgumentError` if the file or section is missing or malformed.
"""
function read_lammps_table(io::IO; section::AbstractString = "", core::Real = 0.0)
    want_any = isempty(section)
    found_any = false
    while true
        found, title = next_table_line(io)
        if !found
            if want_any && !found_any
                throw(ArgumentError("no sections found in LAMMPS table"))
            end
            throw(ArgumentError("LAMMPS table section \"$section\" not found"))
        end
        found_any = true
        has_params, param_line = next_table_line(io)
        has_params || throw(ArgumentError("missing parameter line in LAMMPS table section \"$title\""))
        n = parse_lammps_header(param_line, title)
        if want_any || title == section
            r = Vector{Float64}(undef, n)
            u = Vector{Float64}(undef, n)
            for k in 1:n
                ok, row = next_table_line(io)
                ok || throw(ArgumentError("unexpected end of LAMMPS table in section \"$title\": expected $n rows, got $(k - 1)"))
                cols = split(row)
                length(cols) >= 4 || throw(ArgumentError("expected 4 columns (index r energy force) in LAMMPS table section \"$title\" row $k, got $(length(cols))"))
                parse_table_int(cols[1], "row index")
                r[k] = parse_table_float(cols[2], "radius")
                u[k] = parse_table_float(cols[3], "energy")
                parse_table_float(cols[4], "force")
            end
            return TabulatedPairPotential(r, u; core)
        else
            for k in 1:n
                ok, _ = next_table_line(io)
                ok || throw(ArgumentError("unexpected end of LAMMPS table in section \"$title\": expected $n rows, got $(k - 1)"))
            end
        end
    end
    return
end

function read_lammps_table(path::AbstractString; section::AbstractString = "", core::Real = 0.0)
    isfile(path) || throw(ArgumentError("LAMMPS table file not found: \"$path\""))
    return open(path, "r") do io
        read_lammps_table(io; section, core)
    end
end

"""
    CutoffMode

Truncation mode at `rmax` for [`PrimitivePairInteraction`](@ref) and
[`PairPotentialInteraction`](@ref):

- `CutoffMode.Hard`: hard truncation, V(r) for r ≤ rmax and 0 beyond. Because a nonzero step
  at `rmax` carries a Dirac-delta force impulse, virial estimators and [`TakahashiImada`](@ref)
  are not available for `PrimitivePairInteraction` in this mode, and for
  `PairPotentialInteraction` virial estimators require the tabulated pair action to vanish
  continuously at `rmax`.
- `CutoffMode.ShiftedForce`: C¹ shifted-force cutoff,
  V_sf(r) = V(r) - V(rmax) - (r - rmax) V′(rmax) for r < rmax and 0 beyond. Both V_sf and
  its radial derivative V′_sf(r) = V′(r) - V′(rmax) vanish continuously at `rmax`, enabling
  unbiased [`VirialEnergy`](@ref), [`CentroidVirialEnergy`](@ref) and
  [`TakahashiImada`](@ref). For [`PairPotentialInteraction`](@ref), the tabulated pair action
  and its τ-derivative are also smoothly tapered to zero at `rmax` so that the exact pair
  propagator vanishes continuously across `rmax` with zero boundary impulse.
"""
@enumx CutoffMode Hard ShiftedForce

"""
    PairPotentialInteraction(V; rmax, ngrid = 100, nangle = 32, nsquare = 10, cutoff = CutoffMode.Hard)

Pair interaction by the isotropic pair potential `V` ([`AbstractPairPotential`](@ref)), in
the pair-product approximation with the pair propagator of V computed by matrix squaring
(Storer, J. Math. Phys. 9, 964 (1968); Klemm and Storer, Aust. J. Phys. 26, 43 (1973);
Ceperley, Rev. Mod. Phys. 67, 279 (1995)). A [`System`](@ref) of dimension 1, 2 or 3
tabulates the pair action u = ln(ρ/ρ₀) of the relative coordinate for its own time step τ
and kinetic scale λ when it is built ([`PairPotentialPropagator`](@ref PathIntegralMonteCarlo.PairPotentialPropagator)).

In two and three dimensions the propagator is expanded in partial waves (cosines of the
angle in two, Legendre polynomials in three); in one it is squared on the line, or on the
half-line beyond a hard core. Each propagator is squared `nsquare` times (at most 20) from
the primitive approximation at τ/2^nsquare, with the free radial propagator exact and, for
a hard core, the image factor of a flat wall (`docs/derivations.md` §20). The error of the
squaring falls by a factor 4 per squaring. The table holds u and ∂u/∂τ on `ngrid` radii
from the core radius to `rmax` and `nangle` values of sin(θ/2), with θ the angle between
the two ends of the link, and interpolates them by cubic Lagrange polynomials. The radial
step (rmax - a)/(ngrid - 1) also sets the quadrature of the last squarings, so it must
resolve the scale on which V varies.

The table is the pair action of V cut off at `rmax` (V = 0 beyond it), and `rmax`, which
[`System`](@ref) requires below L/2, is the range of the interaction: a link with an end
beyond it is free, except that in one dimension a link across a hard core has zero weight
at any length, so pairs are not pruned there. That differs from the pair action of the cut V by the paths of such a
link that reach inside `rmax`, by at most about τ|V(rmax)|, so `rmax` must lie where V is
negligible; tail corrections are not applied. Links with an end inside a hard core have
zero weight. A link whose weight ρ/ρ₀ is below e⁻²⁵ (a deep overlap of a soft core) reads
u = -25 and ∂u/∂τ = 0.

It prepares into an exact propagator ([`is_exact_propagator`](@ref PathIntegralMonteCarlo.is_exact_propagator)),
so a [`System`](@ref) requires a box of side L ≥ 8√σ with σ = 2λτ, and in one dimension with a
core of radius a also a free length L - 2a ≥ 8√σ beside it, as for hard rods of length a.
"""
struct PairPotentialInteraction{P <: AbstractPairPotential} <: AbstractInteraction
    potential::P
    rmax::Float64
    ngrid::Int
    nangle::Int
    nsquare::Int
    cutoff::CutoffMode.T
    v_rmax::Float64
    dv_rmax::Float64
end

function PairPotentialInteraction(
        V::AbstractPairPotential; rmax::Real, ngrid::Integer = 100, nangle::Integer = 32, nsquare::Integer = 10,
        cutoff::CutoffMode.T = CutoffMode.Hard,
    )
    a = core_radius(V)
    0 <= a < Inf || throw(ArgumentError("the core radius must be non-negative and finite, got $a"))
    a < rmax < Inf || throw(ArgumentError("rmax must be finite and exceed the core radius $a, got $rmax"))
    ngrid >= 6 || throw(ArgumentError("ngrid must be at least 6, got $ngrid"))
    nangle >= 4 || throw(ArgumentError("nangle must be at least 4, got $nangle"))
    0 <= nsquare <= MAX_NSQUARE || throw(ArgumentError("nsquare must lie in 0:$MAX_NSQUARE, got $nsquare"))
    rmax_f = Float64(rmax)
    v_rmax, dv_rmax = 0.0, 0.0
    if cutoff == CutoffMode.ShiftedForce
        has_gradient(V) || throw(
            ArgumentError("CutoffMode.ShiftedForce needs the radial derivative of the pair potential: implement PathIntegralMonteCarlo.pair_potential_derivative and declare PathIntegralMonteCarlo.has_gradient(V) = true"),
        )
        v_rmax = pair_potential(V, rmax_f)
        dv_rmax = pair_potential_derivative(V, rmax_f)
        isfinite(v_rmax) && isfinite(dv_rmax) || throw(
            ArgumentError("the pair potential and its derivative must be finite at rmax = $rmax_f, got V = $v_rmax, V′ = $dv_rmax"),
        )
    end
    return PairPotentialInteraction(V, rmax_f, Int(ngrid), Int(nangle), Int(nsquare), cutoff, v_rmax, dv_rmax)
end

"""
    PrimitivePairInteraction(V; rmax, cutoff = CutoffMode.Hard)

Pair interaction by the isotropic pair potential `V` ([`AbstractPairPotential`](@ref)) in the
primitive approximation: the link action is -τ/2 (U(r) + U(r′)), with r and r′ the minimum-image
separations of the two ends of the link, and U = 0 beyond the cutoff `rmax`. Unlike
[`PairPotentialInteraction`](@ref) it needs no table, is correct to first order in τ only,
and is not an exact propagator, so it takes no hard core (`core_radius(V) > 0` throws an
`ArgumentError`) and its range is infinite: pairs are not pruned, and `rmax` is a cut of the
minimum-image distance, not a bound that the box must exceed. V is evaluated at every
separation below `rmax`, contact included, so it must be finite there.

With `cutoff = CutoffMode.Hard` (the default), U(r) = V(r) for r ≤ rmax and 0 beyond. With
`cutoff = CutoffMode.ShiftedForce`, U(r) = V(r) - V(rmax) - (r - rmax) V′(rmax) for r < rmax
and 0 beyond, which is C¹ across `rmax` and enables [`VirialEnergy`](@ref),
[`CentroidVirialEnergy`](@ref) and [`TakahashiImada`](@ref) when `V` implements
[`pair_potential_derivative`](@ref PathIntegralMonteCarlo.pair_potential_derivative) (and
[`pair_potential_second_derivative`](@ref PathIntegralMonteCarlo.pair_potential_second_derivative) for
`TakahashiImada` virials). V(rmax) and V′(rmax) are precomputed at construction.

It declares bead terms ([`has_bead_terms`](@ref PathIntegralMonteCarlo.has_bead_terms)), so the moves evaluate
U once per pair of beads rather than once for each of the two links that share it.
"""
struct PrimitivePairInteraction{P <: AbstractPairPotential} <: AbstractInteraction
    potential::P
    rmax::Float64
    cutoff::CutoffMode.T
    v_rmax::Float64
    dv_rmax::Float64
    function PrimitivePairInteraction(V::P, rmax::Float64, cutoff::CutoffMode.T, v_rmax::Float64, dv_rmax::Float64) where {P <: AbstractPairPotential}
        return new{P}(V, rmax, cutoff, v_rmax, dv_rmax)
    end
    function PrimitivePairInteraction(V::P, rmax::Float64, cutoff::CutoffMode.T) where {P <: AbstractPairPotential}
        core_radius(V) == 0 ||
            throw(ArgumentError("a hard core has no primitive pair action: use PairPotentialInteraction"))
        0 < rmax < Inf || throw(ArgumentError("the cutoff rmax must be positive and finite, got $rmax"))
        if cutoff == CutoffMode.ShiftedForce
            has_gradient(V) || throw(
                ArgumentError("CutoffMode.ShiftedForce needs the radial derivative of the pair potential: implement PathIntegralMonteCarlo.pair_potential_derivative and declare PathIntegralMonteCarlo.has_gradient(V) = true"),
            )
            v_rmax = pair_potential(V, rmax)
            dv_rmax = pair_potential_derivative(V, rmax)
            isfinite(v_rmax) && isfinite(dv_rmax) || throw(
                ArgumentError("the pair potential and its derivative must be finite at rmax = $rmax, got V = $v_rmax, V′ = $dv_rmax"),
            )
            return new{P}(V, rmax, cutoff, v_rmax, dv_rmax)
        end
        return new{P}(V, rmax, cutoff, 0.0, 0.0)
    end
end

PrimitivePairInteraction(V::P; rmax::Real, cutoff::CutoffMode.T = CutoffMode.Hard) where {P <: AbstractPairPotential} =
    PrimitivePairInteraction(V, Float64(rmax), cutoff)

has_bead_terms(::PrimitivePairInteraction) = true
pair_cutoff(U::PrimitivePairInteraction) = U.rmax
has_virial(U::PrimitivePairInteraction) = U.cutoff == CutoffMode.ShiftedForce && has_gradient(U.potential)
has_gradient(U::PrimitivePairInteraction) = U.cutoff == CutoffMode.ShiftedForce && has_gradient(U.potential)
has_hessian(U::PrimitivePairInteraction) = U.cutoff == CutoffMode.ShiftedForce && has_hessian(U.potential)

@inline function bead_term(U::PrimitivePairInteraction, rr)
    if U.cutoff == CutoffMode.Hard
        return rr > U.rmax^2 ? 0.0 : pair_potential(U.potential, sqrt(rr))
    end
    rr >= U.rmax^2 && return 0.0
    r = sqrt(rr)
    return pair_potential(U.potential, r) - U.v_rmax - (r - U.rmax) * U.dv_rmax
end
bead_pair_action(::PrimitivePairInteraction, g, g′, τ) = -τ / 2 * (g + g′)
bead_pair_action_derivative(::PrimitivePairInteraction, g, g′, τ) = -(g + g′) / 2
pair_action(U::PrimitivePairInteraction, rr, rr′, dd, τ, λ) = bead_pair_action(U, bead_term(U, rr), bead_term(U, rr′), τ)
pair_action_derivative(U::PrimitivePairInteraction, rr, rr′, dd, τ, λ) =
    bead_pair_action_derivative(U, bead_term(U, rr), bead_term(U, rr′), τ)

has_gradient(::AzizPotential) = true
has_hessian(::AzizPotential) = true

@inline function pair_virial(U::PrimitivePairInteraction, rr)
    rr >= U.rmax^2 && return 0.0
    r = sqrt(rr)
    v_raw, dv_raw = pair_potential_and_derivative(U.potential, r)
    v = v_raw - U.v_rmax - (r - U.rmax) * U.dv_rmax
    dv = dv_raw - U.dv_rmax
    return v + 0.5 * r * dv
end

# Fused U(r) and U′(r)/r for CentroidVirialEnergy.
@inline function pair_value_and_gradient(U::PrimitivePairInteraction, rr, τ, λ)
    rr >= U.rmax^2 && return (0.0, 0.0)
    r = sqrt(rr)
    v_raw, dv_raw = pair_potential_and_derivative(U.potential, r)
    v = v_raw - U.v_rmax - (r - U.rmax) * U.dv_rmax
    g = rr == 0.0 ? 0.0 : (dv_raw - U.dv_rmax) / r
    return (v, g)
end

@inline pair_value_and_gradient(U::AbstractInteraction, rr, τ, λ) =
    (-pair_action_derivative(U, rr, rr, 0.0, τ, λ), pair_gradient(U, rr))

@inline function pair_gradient(U::PrimitivePairInteraction, rr)
    (rr >= U.rmax^2 || rr == 0.0) && return 0.0
    r = sqrt(rr)
    return (pair_potential_derivative(U.potential, r) - U.dv_rmax) / r
end

@inline function pair_hessian(U::PrimitivePairInteraction, rr)
    rr >= U.rmax^2 && return 0.0
    return pair_potential_second_derivative(U.potential, sqrt(rr))
end

"""
    PairPotentialPropagator

The pair action of a [`PairPotentialInteraction`](@ref) tabulated for one dimension, time
step τ and kinetic scale λ, built by [`prepare_interaction`](@ref PathIntegralMonteCarlo.prepare_interaction).
Prepare it once to share the table between systems with the same dimension, τ and λ;
preparing it again checks that they match.
"""
struct PairPotentialPropagator{A <: AbstractArray{Float64, 3}} <: AbstractInteraction
    dim::Int
    grid::PairTableGrid
    rmax::Float64    # last radius of the table
    # v = u - ln W at (sin(θ/2), r, r′) on the grid, W the image factor of a hard core (1 without)
    action::A
    # ∂v/∂τ on the same grid
    derivative::A
    function PairPotentialPropagator(dim::Int, grid::PairTableGrid, rmax::Float64, action::A, derivative::A) where {A <: AbstractArray{Float64, 3}}
        return new{A}(dim, grid, rmax, action, derivative)
    end
    function PairPotentialPropagator(dim::Int, τ::Float64, λ::Float64, a::Float64, Δr::Float64, rmax::Float64, action::Array{Float64, 3}, derivative::Array{Float64, 3})
        n = size(action, 2)
        n >= 4 && size(action, 3) == n && size(derivative) == size(action) && size(action, 1) >= (dim == 1 ? 2 : 4) ||
            throw(ArgumentError("the tables must be equal in size, square in the radii, with at least 4 radii and enough angles"))
        return new{Array{Float64, 3}}(dim, PairTableGrid(τ, λ, a, Δr, rmax), rmax, action, derivative)
    end
end

is_exact_propagator(::PairPotentialPropagator) = true
has_virial(::PairPotentialPropagator) = true
has_pair_action_virial(::PairPotentialPropagator) = true
has_pair_action_gradients(::PairPotentialPropagator) = true
# A one-dimensional hard core forbids crossing at any length, so pairs are not pruned there
# (as for `HardRodInteraction`); the potential still ends at rmax, which `System` requires
# below L/2.
interaction_range(U::PairPotentialPropagator) = U.dim == 1 && U.grid.a > 0 ? Inf : U.rmax
potential_range(U::PairPotentialPropagator) = U.rmax
core_radius(U::PairPotentialPropagator) = U.grid.a

function check_virial_boundary(U::PairPotentialPropagator)
    g = U.grid
    n = size(U.action, 2)
    max_jump = 0.0
    for i in 1:n
        ri = g.a + (i - 1) * g.Δr
        u_edge = U.action[1, i, n]
        if g.a > 0 && i > 1
            u_edge += wall_log_weight((ri - g.a) * (U.rmax - g.a) / g.σ)
        end
        jump = abs(u_edge) * exp(-(U.rmax - ri)^2 / (4 * g.σ))
        jump > max_jump && (max_jump = jump)
    end
    max_jump <= VIRIAL_BOUNDARY_TOL || throw(
        ArgumentError(
            "PairPotentialPropagator has a discontinuity of $max_jump at rmax = $(U.rmax) " *
                "(limit $VIRIAL_BOUNDARY_TOL), which would bias virial estimators; " *
                "use cutoff = CutoffMode.ShiftedForce or increase rmax so the pair action vanishes at the table boundary",
        ),
    )
    return nothing
end

function prepare_interaction(U::PairPotentialPropagator, dim::Int, τ::Float64, λ::Float64)
    dim == U.dim || throw(ArgumentError("PairPotentialPropagator was tabulated for dim = $(U.dim); the system has dim = $dim"))
    check_table_step("PairPotentialPropagator", U.grid, τ, λ)
    return U
end

# Smooth C² quintic taper over the outer 15% of [a, rmax] so that u and ∂u/∂τ vanish
# continuously at r = rmax and r′ = rmax with zero boundary impulse for virial estimators.
# Because the window w(r) w(r′) is independent of τ, ∂τ[w(r) w(r′) v] = w(r) w(r′) ∂τ v exactly.
const PAIR_TAPER_FRAC = 0.85

function taper_pair_action!(action::Array{Float64, 3}, derivative::Array{Float64, 3}, a::Float64, Δr::Float64, rmax::Float64)
    n = size(action, 2)
    nangle = size(action, 1)
    r0 = a + PAIR_TAPER_FRAC * (rmax - a)
    inv_span = inv(rmax - r0)
    w = ones(n)
    for i in 1:n
        r = a + (i - 1) * Δr
        if i == n || r >= rmax
            w[i] = 0.0
        elseif r > r0
            t = (r - r0) * inv_span
            w[i] = 1.0 - t^3 * (10.0 + t * (-15.0 + 6.0 * t))
        end
    end
    for j in 1:n, i in 1:n
        wij = w[i] * w[j]
        wij == 1.0 && continue
        for k in 1:nangle
            action[k, i, j] *= wij
            derivative[k, i, j] *= wij
        end
    end
    return nothing
end

function prepare_interaction(U::PairPotentialInteraction, dim::Int, τ::Float64, λ::Float64)
    1 <= dim <= 3 || throw(ArgumentError("PairPotentialInteraction needs dim = 1, 2 or 3, got $dim"))
    0 < τ < Inf && 0 < λ < Inf || throw(ArgumentError("τ and λ must be positive and finite"))
    action, derivative = squared_pair_action(U, dim, 2λ * τ, λ)
    a = core_radius(U.potential)
    Δr = (U.rmax - a) / (U.ngrid - 1)
    if U.cutoff == CutoffMode.ShiftedForce
        taper_pair_action!(action, derivative, a, Δr, U.rmax)
    end
    return PairPotentialPropagator(dim, τ, λ, a, Δr, U.rmax, action, derivative)
end

# ---------------------------------------------------------------------------------------
# Construction by matrix squaring (docs/derivations.md §20)

# Squaring grids keep at most SQUARING_STEP √σₖ between radii at time σₖ, where the
# trapezoidal sum of the Gaussian integrand of one squaring is exact to exp(-2π²/0.25) for
# a free propagator. Bands reach BAND √σₖ, where the free factor exp(-r²/(4σₖ)) is e⁻³⁶,
# and the domain MARGIN √σ beyond rmax, where a wall changes the table by exp(-MARGIN²).
const SQUARING_STEP = 0.5
const BAND = 12.0
const MARGIN = 7.0
# Partial waves are kept while the free channel weighs at least CHANNEL_CUTOFF of the
# lowest one at the largest tabulated z = rmax²/(2σ).
const CHANNEL_CUTOFF = 1.0e-17
# The ratio ρ/ρ₀ is a partial-wave sum that cancels to e⁻ᵗ of its terms on a link with
# free weight e⁻ᵗ below the shortest link between the same radii, t = r r′ sin²(θ/2)/σ, so
# rounding grows as eᵗ 10⁻¹⁶ (10⁻⁵ at t = 20 on the harmonic pair). Entries with t above
# ANGLE_CUTOFF continue linearly in t, with a slope of at most 1, so that ρ does not grow
# with the angle there. The last two entries blend into that continuation over the preceding
# two units of t, so the action and its τ-derivative stay continuous as an entry crosses the
# cutoff.
const ANGLE_CUTOFF = 20.0
const ANGLE_BLEND_START = 18.0
# Entries where ρ/(ρ₀ W) < exp(ACTION_FLOOR), resolved by the sums to no relative
# accuracy, hold ACTION_FLOOR and a zero derivative. Deep overlaps of a soft core then lie
# on a flat plateau of weight e⁻²⁵ per link, above their true weight: a chain started there
# leaves it by diffusion, and the equilibrium distribution, which gives the plateau at most
# that weight relative to a free link, is unaffected at any measurable level.
const ACTION_FLOOR = -25.0
# At 20 squarings the error of the squaring, 4⁻ⁿ of the primitive one (5.6·10⁻⁹ at 12 on
# the harmonic pair), is 10⁻¹³, far below what the interpolation of the table resolves,
# while every further squaring refines the start grid by √2 and adds a stage (a
# three-dimensional table of 71 radii takes 1.1 s at 10 squarings and 23 s at 20).
const MAX_NSQUARE = 20

# Corrections to the trapezoidal weights of the first radii, for an integrand c E(c) with E
# even: exact for odd polynomials up to degree 15 (Euler-Maclaurin, derivations §20). Only
# the two-dimensional channels without a core have such an integrand at the origin.
const ODD_END_CORRECTION = (
    14334414125131 / 91462481510400, -949437300568649 / 16005934264320000, 13043845962023 / 592812380160000,
    -4436541947807 / 640237370572800, 1096193632393 / 640237370572800, -660473357 / 2155681382400,
    80168657839 / 2286562037760000, -61430943169 / 32011868528640000,
)

# One stage of the squaring: time σ, grid step h, number of grid points n, band half-width W
# in grid points, the refinement of the table grid, and the index `centre` of the grid point
# at the core radius a. The grid is a radial one from the core radius (centre 1), or in one
# dimension without a core the whole line from -X to X (a = 0 at the middle point), so that
# grid point p lies at a + (p - centre) h, at contact exactly.
struct SquaringStage
    σ::Float64
    h::Float64
    n::Int
    W::Int
    refine::Int
    centre::Int
end

function squaring_stages(hT::Float64, nT::Int, σ::Float64, K::Int, line::Bool)
    stages = Vector{SquaringStage}(undef, K + 1)
    for k in 0:K
        σk = σ / 2.0^(K - k)
        refine = k == K ? 1 : 2^max(0, ceil(Int, log2(hT / (SQUARING_STEP * sqrt(σk)))))
        h = hT / refine
        n = (line ? 2 : 1) * (nT - 1) * refine + 1
        centre = line ? (nT - 1) * refine + 1 : 1
        stages[k + 1] = SquaringStage(σk, h, n, min(n - 1, ceil(Int, BAND * sqrt(σk) / h)), refine, centre)
    end
    return stages
end

# The start of the squaring reads V on its grid points only through the Boltzmann factor
# B = exp(-τ₀V/2) of each end of a link, and σ₀ ∂B/∂σ₀ = -(τ₀V/2) B (τ₀ ∝ σ₀), which is 0
# where B is (V = Inf). V is cut off at rmax: V(r) for a < r < rmax, V(rmax)/2 on the grid
# point at rmax, where the cut V jumps and the trapezoidal sums of the squaring take the
# mean of the two sides (with V(rmax) whole there the helium table at rmax = 3.5 Å errs by
# 9·10⁻⁴ next to it, against 4·10⁻⁶), and 0 beyond. At the core radius, and at the origin in
# two and three dimensions, V is not read: the start vanishes there through the wall factor
# or the free radial propagator, whatever V is. At contact on the line V(0) is read and may
# be Inf, an impenetrable contact (derivations §20).
function start_factors(U::PairPotentialInteraction, st::SquaringStage, line::Bool, λ::Float64)
    a = core_radius(U.potential)
    τ0 = st.σ / (2λ)
    cut = (U.ngrid - 1) * st.refine   # grid points from the core radius to rmax
    B, dB = ones(st.n), zeros(st.n)
    for p in 1:st.n
        i = abs(p - st.centre)
        i > cut && continue
        if i == 0
            line || continue
            V = pair_potential(U.potential, 0.0)
            (isnan(V) || V == -Inf) && throw(
                ArgumentError("in one dimension without a core the pair potential is read at contact, where it must be finite or Inf, got V(0) = $V; a hard core is declared by core_radius"),
            )
            if U.cutoff == CutoffMode.ShiftedForce && isfinite(V)
                V = V - U.v_rmax + U.rmax * U.dv_rmax
            end
        else
            r = i == cut ? U.rmax : a + i * st.h
            V = pair_potential(U.potential, r)
            isfinite(V) || throw(
                ArgumentError("the pair potential must be finite above its core radius, got V($r) = $V; a hard core is declared by core_radius"),
            )
            if U.cutoff == CutoffMode.ShiftedForce
                V = i == cut ? 0.0 : V - U.v_rmax - (r - U.rmax) * U.dv_rmax
            else
                i == cut && (V /= 2)
            end
        end
        B[p] = exp(-τ0 * V / 2)
        dB[p] = B[p] == 0 ? 0.0 : -τ0 * V / 2 * B[p]
    end
    return B, dB
end

# The free radial propagator of channel n in `dim` = 2 or 3 dimensions, scaled by
# exp((r - r′)²/(4σ)), and σ times its σ-derivative: R⁰ = φ(z)/√(4πσ) with z = r r′/(2σ),
# ν = n + (dim - 2)/2 and φ = √(2πz) e⁻ᶻ I_ν(z), and σ ∂R⁰/∂σ = -R⁰/2 - z φ′/√(4πσ), with
# φ and z φ′ from `scaled_besseli_slope`.
function free_radial(dim::Int, n::Int, r::Float64, r′::Float64, σ::Float64)
    z = r * r′ / (2σ)
    z == 0 && return 0.0, 0.0   # ν ≥ 0 here: φ vanishes as √z
    I, slope = scaled_besseli_slope(n + (dim - 2) / 2, z)
    c = sqrt(2π * z) / sqrt(4π * σ)
    R = c * I
    return R, -R / 2 - c * slope
end

# Number of channels beyond the lowest that carry weight at z = zmax.
function channel_count(dim::Int, zmax::Float64)
    ν0 = (dim - 2) / 2
    lowest = scaled_besseli(ν0, zmax)
    n = 0
    while scaled_besseli(n + 1 + ν0, zmax) >= CHANNEL_CUTOFF * lowest
        n += 1
    end
    return n
end

# Angular weight of channel n at cos θ = x in `dim` = 2 or 3 dimensions, with
# ρ = (r r′)^(-(dim-1)/2) Σₙ wₙ(θ) ρₙ: (2 - δₙ₀) cos(nθ)/(2π) in two dimensions and
# (2n + 1) Pₙ(cos θ)/(4π) in three, by the Chebyshev and Legendre recurrences.
function angular_weight(dim::Int, n::Int, x::Float64)
    if dim == 2
        n == 0 && return 1 / (2π)
        t0, t1 = 1.0, x
        for _ in 2:n
            t0, t1 = t1, 2x * t1 - t0
        end
        return t1 / π
    end
    n == 0 && return 1 / (4π)
    p0, p1 = 1.0, x
    for l in 1:(n - 1)
        p0, p1 = p1, ((2l + 1) * x * p1 - l * p0) / (l + 1)
    end
    return (2n + 1) * p1 / (4π)
end

# Image factor of a hard wall at a for a link from r to r′: W = 1 - exp(-(r - a)(r′ - a)/σ),
# and σ ∂ ln W/∂σ (`wall_log_derivative`).
@inline function wall_factor(a::Float64, r::Float64, r′::Float64, σ::Float64)
    x = (r - a) * (r′ - a) / σ
    return -expm1(-x), wall_log_derivative(x)
end

# The propagator of one channel at the start σ₀ = σ/2^K of the squaring, in the band
# storage of `squaring_step!`: the free propagator times the factors B = exp(-τ₀V/2) of both
# ends (`start_factors`, with dB = σ₀ ∂B/∂σ₀) and, for a hard core, the wall factor; D holds
# σ₀ ∂/∂σ₀. In one dimension the free propagator of the line, scaled: 1/√(4πσ₀); above, the
# free radial propagator of channel n.
function start_channel!(R::Matrix{Float64}, D::Matrix{Float64}, st::SquaringStage, B::Vector{Float64}, dB::Vector{Float64}, dim::Int, n::Int, a::Float64)
    σ0, h, W = st.σ, st.h, st.W
    fill!(R, 0.0)
    fill!(D, 0.0)
    for p in 1:st.n, o in 0:min(W, st.n - p)
        q = p + o
        r, r′ = a + (p - st.centre) * h, a + (q - st.centre) * h
        R0, D0 = dim == 1 ? (1 / sqrt(4π * σ0), -1 / (2sqrt(4π * σ0))) : free_radial(dim, n, r, r′, σ0)
        v, dv = R0 * B[p] * B[q], D0 * B[p] * B[q] + R0 * (dB[p] * B[q] + B[p] * dB[q])
        if a > 0
            w, dlnw = wall_factor(a, r, r′, σ0)
            v, dv = v * w, dv * w + v * w * dlnw
        end
        R[W + 1 + o, p], D[W + 1 + o, p] = v, dv
        R[W + 1 - o, q], D[W + 1 - o, q] = v, dv
    end
    return R, D
end

# One squaring: the radial propagator of stage `old` (band storage R[o, p] = R(p, p + o - W - 1),
# scaled by exp((r - r′)²/(4σ)), and D = σ ∂R/∂σ) to stage `new`, whose radii are every
# m-th of the old ones. With the midpoint m̄ = (r + r′)/2,
#   R′(r, r′) = Σ_c w_c R(r, c) R(c, r′) exp(-(c - m̄)²/(2σ)),
#   D′(r, r′) = Σ_c w_c exp(-(c - m̄)²/(2σ)) [D R + R D + R R (c - m̄)²/(2σ)],
# where σ is the old time and the new one is 2σ (derivations §20).
function squaring_step!(
        Rn::Matrix{Float64}, Dn::Matrix{Float64}, new::SquaringStage,
        R::Matrix{Float64}, D::Matrix{Float64}, old::SquaringStage, w::Vector{Float64},
    )
    W, n, Wn = old.W, old.n, new.W
    m = old.refine ÷ new.refine
    size(R) == size(D) == (2W + 1, n) && length(w) == n && size(Rn) == size(Dn) == (2Wn + 1, new.n) ||
        throw(ArgumentError("squaring buffers do not match their stages"))
    (new.n - 1) * m + 1 == n || throw(ArgumentError("the new grid is not a subgrid of the old one"))
    # Gaussian factor and its σ-derivative term at c - m̄ = e h/2, e = 2c - p - q in -2W..2W
    G = [exp(-(e * old.h / 2)^2 / (2old.σ)) for e in (-2W):(2W)]
    Q = [(e * old.h / 2)^2 / (2old.σ) for e in (-2W):(2W)]
    fill!(Rn, 0.0)
    fill!(Dn, 0.0)
    for p′ in 1:new.n, o in 0:min(Wn, new.n - p′)
        p = (p′ - 1) * m + 1
        q = p + o * m
        lo, hi = max(1, q - W), min(n, p + W)
        acc, dacc = 0.0, 0.0
        # bounds: lo ≥ q - W ≥ p - W and hi ≤ p + W, so both band offsets lie in 1:2W+1;
        # 1 ≤ lo ≤ c ≤ hi ≤ n; e + 2W + 1 = 2c - p - q + 2W + 1 lies in 1:4W+1 for such c.
        # No @simd: its reassociation depends on the vector width of the machine, and the
        # rounding of the table must not, so that a seeded chain is the same everywhere.
        @inbounds for c in lo:hi
            x, y = R[c - p + W + 1, p], R[c - q + W + 1, q]
            e = 2c - p - q + 2W + 1
            g = w[c] * G[e]
            acc += g * x * y
            dacc += g * (D[c - p + W + 1, p] * y + x * D[c - q + W + 1, q] + x * y * Q[e])
        end
        Rn[Wn + 1 + o, p′], Dn[Wn + 1 + o, p′] = acc, dacc
        Rn[Wn + 1 - o, p′ + o], Dn[Wn + 1 - o, p′ + o] = acc, dacc
    end
    return Rn, Dn
end

# Quadrature weights of the integral over the intermediate point on a squaring grid: the
# trapezoidal rule. It is spectrally accurate where the integrand continues evenly beyond the
# lower end: on the whole line, whose ends lie beyond every band; at a flat wall where V is
# flat (the image solution ρ₀W is odd in c - a, so a product of two is even); at the origin
# in three dimensions for a V even in r. A curved core in two and three dimensions, or a V
# with V′(0) ≠ 0 at the origin, keeps the evenness to a finite order only, and the error is
# algebraic (derivations §20). Two-dimensional channels at the origin have an odd integrand
# and get the end correction.
function radial_weights(st::SquaringStage, dim::Int, a::Float64)
    w = fill(st.h, st.n)
    w[1] = w[end] = st.h / 2
    if dim == 2 && a == 0
        for i in eachindex(ODD_END_CORRECTION)
            i < st.n && (w[i + 1] += st.h * ODD_END_CORRECTION[i])
        end
    end
    return w
end

# The propagator of channel n at σ on the extended table grid, in band storage.
function square_channel(stages::Vector{SquaringStage}, B::Vector{Float64}, dB::Vector{Float64}, weights::Vector{Vector{Float64}}, dim::Int, n::Int, a::Float64)
    first_stage = stages[1]
    R = zeros(2first_stage.W + 1, first_stage.n)
    D = similar(R)
    start_channel!(R, D, first_stage, B, dB, dim, n, a)
    for k in 1:(length(stages) - 1)
        new = stages[k + 1]
        Rn, Dn = zeros(2new.W + 1, new.n), zeros(2new.W + 1, new.n)
        squaring_step!(Rn, Dn, new, R, D, stages[k], weights[k])
        R, D = Rn, Dn
    end
    return R, D
end

# The ratio entry v = ln(F/W) and ∂v/∂τ from F = ρ/ρ₀, σ ∂F/∂σ and the wall factor, or the
# floor where F/W is not resolved.
function ratio_entry(F::Float64, σdF::Float64, W::Float64, dlnW::Float64, σ::Float64, λ::Float64)
    F / W > exp(ACTION_FLOOR) || return ACTION_FLOOR, 0.0
    return log(F / W), 2λ / σ * (σdF / F - dlnW)
end

# The tables of v = ln(ρ/(ρ₀ W)) and ∂v/∂τ on (sin(θ/2), r, r′) for a System of dimension
# `dim`, σ = 2λτ (derivations §20).
function squared_pair_action(U::PairPotentialInteraction, dim::Int, σ::Float64, λ::Float64)
    a = core_radius(U.potential)
    ngrid = U.ngrid
    hT = (U.rmax - a) / (ngrid - 1)
    nT = ngrid + ceil(Int, MARGIN * sqrt(σ) / hT)
    line = dim == 1 && a == 0
    stages = squaring_stages(hT, nT, σ, U.nsquare, line)
    B, dB = start_factors(U, stages[1], line, λ)
    weights = [radial_weights(st, dim, a) for st in stages]
    rs = [a + (i - 1) * hT for i in 1:ngrid]
    if dim == 1
        v, dv = line_action(stages, B, dB, weights, rs, a, σ, λ)
    else
        v, dv = partial_wave_action(stages, B, dB, weights, rs, U.nangle, dim, a, σ, λ, U.rmax)
    end
    # The first radius, the hard core or the origin in two and three dimensions, where ρ and
    # ρ₀ W both vanish or the partial waves divide by r: cubic extrapolation from the next
    # four radii, the corner last from the row before it. Contact on the line is a grid point
    # of the squaring and needs none. An entry extrapolated from the floor is the floor: there
    # the table does not resolve the rise of a steep core, and a cubic through the floor and
    # the rise overshoots to any value (+124 for a Lennard-Jones table of step 0.25).
    line && return v, dv
    for j in [2:ngrid; 1], k in axes(v, 1)
        if ACTION_FLOOR in view(v, k, 2:5, j)
            v[k, 1, j] = v[k, j, 1] = ACTION_FLOOR
            dv[k, 1, j] = dv[k, j, 1] = 0.0
        else
            for T in (v, dv)
                T[k, 1, j] = T[k, j, 1] = 4T[k, 2, j] - 6T[k, 3, j] + 4T[k, 4, j] - T[k, 5, j]
            end
        end
    end
    return v, dv
end

# One dimension: the propagator of the relative coordinate is squared on the line (or the
# half-line beyond a hard core), so F = ρ/ρ₀ = √(4πσ) R for the link on one side (angle 1)
# and across contact (angle 2) without a partial-wave sum. A link from contact lies on both
# sides, and is read once. A crossing pair beyond the band, of free weight below e⁻³⁶ of a
# link of zero length, takes the value of the same side, as does every pair with a core.
function line_action(stages::Vector{SquaringStage}, B::Vector{Float64}, dB::Vector{Float64}, weights::Vector{Vector{Float64}}, rs::Vector{Float64}, a::Float64, σ::Float64, λ::Float64)
    ngrid = length(rs)
    R, D = square_channel(stages, B, dB, weights, 1, 0, a)
    final = stages[end]
    W = final.W
    v = zeros(2, ngrid, ngrid)
    dv = zeros(2, ngrid, ngrid)
    c = sqrt(4π * σ)
    # the first radius is extrapolated with a core and read at contact without one
    for j in 2:ngrid, i in (a > 0 ? 2 : 1):j
        Wl, dlnW = a > 0 ? wall_factor(a, rs[i], rs[j], σ) : (1.0, 0.0)
        p = final.centre + i - 1   # the grid point at rs[i]
        if j - i <= W
            Rp, Dp = R[W + 1 + j - i, p], D[W + 1 + j - i, p]
            v[1, i, j], dv[1, i, j] = ratio_entry(c * Rp, c * (Dp + Rp / 2), Wl, dlnW, σ, λ)
        end
        q = final.centre - (j - 1)   # the partner on the other side, at -rs[j]
        if a == 0 && i > 1 && p - q <= W
            Rp, Dp = R[W + 1 + q - p, p], D[W + 1 + q - p, p]
            v[2, i, j], dv[2, i, j] = ratio_entry(c * Rp, c * (Dp + Rp / 2), 1.0, 0.0, σ, λ)
        else
            v[2, i, j], dv[2, i, j] = v[1, i, j], dv[1, i, j]
        end
    end
    if a == 0   # the link of zero length at contact
        Rp, Dp = R[W + 1, final.centre], D[W + 1, final.centre]
        v[1, 1, 1], dv[1, 1, 1] = ratio_entry(c * Rp, c * (Dp + Rp / 2), 1.0, 0.0, σ, λ)
        v[2, 1, 1], dv[2, 1, 1] = v[1, 1, 1], dv[1, 1, 1]
    end
    for j in 2:ngrid, i in 1:(j - 1), k in 1:2
        v[k, j, i], dv[k, j, i] = v[k, i, j], dv[k, i, j]
    end
    return v, dv
end

# Two and three dimensions: the partial-wave sum of the squared radial propagators at nangle
# values of η = sin(θ/2), as F = 1 + eᵗ (4πσ)^(d/2) (r r′)^(-(d-1)/2) Σₙ wₙ(θ) (Rₙ - Rₙ⁰) with
# t = r r′ η²/σ.
function partial_wave_action(stages::Vector{SquaringStage}, B::Vector{Float64}, dB::Vector{Float64}, weights::Vector{Vector{Float64}}, rs::Vector{Float64}, nangle::Int, dim::Int, a::Float64, σ::Float64, λ::Float64, rmax::Float64)
    ngrid = length(rs)
    final = stages[end]
    ηs = collect(range(0.0, 1.0; length = nangle))
    S = zeros(nangle, ngrid, ngrid)
    DS = zeros(nangle, ngrid, ngrid)
    wn = zeros(nangle)
    for n in 0:channel_count(dim, rmax^2 / (2σ))
        R, D = square_channel(stages, B, dB, weights, dim, n, a)
        for k in 1:nangle
            wn[k] = angular_weight(dim, n, 1 - 2ηs[k]^2)
        end
        for j in 1:ngrid, i in 1:j
            j - i <= final.W || continue
            R0, D0 = free_radial(dim, n, rs[i], rs[j], σ)
            δ, dδ = R[final.W + 1 + j - i, i] - R0, D[final.W + 1 + j - i, i] - D0
            for k in 1:nangle
                S[k, i, j] += wn[k] * δ
                DS[k, i, j] += wn[k] * dδ
            end
        end
    end
    v = zeros(nangle, ngrid, ngrid)
    dv = zeros(nangle, ngrid, ngrid)
    for j in 2:ngrid, i in 2:j
        j - i <= final.W || continue
        r, r′ = rs[i], rs[j]
        pref = (4π * σ)^(dim / 2) / (r * r′)^((dim - 1) / 2)
        Wl, dlnW = a > 0 ? wall_factor(a, r, r′, σ) : (1.0, 0.0)
        for k in 1:nangle
            t = r * r′ * ηs[k]^2 / σ
            if t >= ANGLE_CUTOFF
                v[k, i, j], dv[k, i, j] = continued_action(v, dv, ηs, k - 1, k, i, j, r * r′ / σ, 2λ / σ)
                continue
            end
            F = 1 + exp(t) * pref * S[k, i, j]
            σdF = exp(t) * pref * ((dim / 2 - t) * S[k, i, j] + DS[k, i, j])
            direct, ddirect = ratio_entry(F, σdF, Wl, dlnW, σ, λ)
            if t <= ANGLE_BLEND_START
                v[k, i, j], dv[k, i, j] = direct, ddirect
            else
                continued, dcontinued = continued_action(v, dv, ηs, k - 1, k, i, j, r * r′ / σ, 2λ / σ)
                x = (t - ANGLE_BLEND_START) / (ANGLE_CUTOFF - ANGLE_BLEND_START)
                weight = x^3 * (10 + x * (-15 + 6x))
                dweight = 30x^2 * (1 - x)^2 / (ANGLE_CUTOFF - ANGLE_BLEND_START)
                v[k, i, j] = muladd(weight, continued - direct, direct)
                dv[k, i, j] = (1 - weight) * ddirect + weight * dcontinued -
                    (continued - direct) * t * dweight * (2λ / σ)
            end
        end
    end
    for j in 2:ngrid, i in 1:(j - 1), k in 1:nangle
        v[k, j, i], dv[k, j, i] = v[k, i, j], dv[k, i, j]
    end
    return v, dv
end

# The entry at angle k, continued linearly in t = c η² from the two preceding angles (b and
# b - 1), with a slope of at most 1, and its τ-derivative; `dlnt` = -∂ ln t/∂τ = 2λ/σ. The
# weights of a slope below 1 do not depend on τ, so the continued derivative is the derivative
# of the continued action.
function continued_action(v::Array{Float64, 3}, dv::Array{Float64, 3}, ηs::Vector{Float64}, b::Int, k::Int, i::Int, j::Int, c::Float64, dlnt::Float64)
    b >= 2 || return v[b, i, j], dv[b, i, j]
    a = b - 1
    f = (ηs[k]^2 - ηs[b]^2) / (ηs[b]^2 - ηs[a]^2)
    Δt = c * (ηs[k]^2 - ηs[b]^2)
    slope = (v[b, i, j] - v[a, i, j]) / (c * (ηs[b]^2 - ηs[a]^2))
    slope <= 1 && return v[b, i, j] + f * (v[b, i, j] - v[a, i, j]), dv[b, i, j] + f * (dv[b, i, j] - dv[a, i, j])
    return v[b, i, j] + Δt, dv[b, i, j] - Δt * dlnt
end

# ---------------------------------------------------------------------------------------
# Evaluation

# The four-point stencil of cubic Lagrange interpolation at x (in grid steps from the first
# of n ≥ 4 nodes, clamped to the grid): first node index and the four weights.
@inline function cubic_stencil(x::Float64, n::Int)
    x = clamp(x, 0.0, Float64(n - 1))
    s = clamp(floor(Int, x) - 1, 0, n - 4)
    y = x - s
    return s + 1, (-(y - 1) * (y - 2) * (y - 3) / 6, y * (y - 2) * (y - 3) / 2, -y * (y - 1) * (y - 3) / 2, y * (y - 1) * (y - 2) / 6)
end

# The angular node(s) of a link: in one dimension the same side (1) or the crossing (2) node
# exactly; above, the cubic stencil in η = sin(θ/2).
@inline function angle_stencil(U::PairPotentialPropagator, r::Float64, r′::Float64, rr, rr′, dd)
    if U.dim == 1
        return (rr + rr′ >= dd ? 1 : 2), (1.0, 0.0, 0.0, 0.0), 1
    end
    η2 = r * r′ > 0 ? clamp((dd - (r - r′)^2) / (4r * r′), 0.0, 1.0) : 0.0
    nη = size(U.action, 1)
    k, w = cubic_stencil(sqrt(η2) * (nη - 1), nη)
    return k, w, 4
end

# Interpolation of `table` (v or ∂v/∂τ) at one link inside the table.
@inline function interpolate_link(table::AbstractArray{Float64, 3}, U::PairPotentialPropagator, r::Float64, r′::Float64, rr, rr′, dd)
    n = size(table, 2)
    i, wi = cubic_stencil((r - U.grid.a) / U.grid.Δr, n)
    j, wj = cubic_stencil((r′ - U.grid.a) / U.grid.Δr, n)
    k, wk, nk = angle_stencil(U, r, r′, rr, rr′, dd)
    checkbounds(table, k, i, j)
    checkbounds(table, k + nk - 1, i + 3, j + 3)
    total = 0.0
    # bounds: the two corners checked above span the stencil
    @inbounds for b in 1:4, c in 1:4
        wbc = wi[c] * wj[b]
        for e in 1:nk
            total += wbc * wk[e] * table[k + e - 1, i + c - 1, j + b - 1]
        end
    end
    return total
end

# The value enters every move's acceptance as the pair factor exp(Σ_links Δu) of the ratio of
# new to old weights (docs/derivations.md §20): the tabulated u is a fixed function of the
# link, so each move keeps the detailed balance it has for any pair action, and -Inf rejects.
function pair_action(U::PairPotentialPropagator, rr, rr′, dd, τ, λ)
    g = U.grid
    inside_core(g, rr, rr′) && return -Inf
    # In one dimension a link that crosses a hard core has zero weight, however long.
    U.dim == 1 && g.a > 0 && rr + rr′ < dd && return -Inf
    beyond_table(g, rr, rr′) && return 0.0
    r, r′ = sqrt(rr), sqrt(rr′)
    v = interpolate_link(U.action, U, r, r′, rr, rr′, dd)
    g.a > 0 || return v
    return v + wall_log_weight((r - g.a) * (r′ - g.a) / g.σ)
end

# The four-point stencil of cubic Lagrange interpolation and its derivative with respect to x.
@inline function cubic_stencil_and_derivative(x::Float64, n::Int)
    x = clamp(x, 0.0, Float64(n - 1))
    s = clamp(floor(Int, x) - 1, 0, n - 4)
    y = x - s
    w = (-(y - 1) * (y - 2) * (y - 3) / 6, y * (y - 2) * (y - 3) / 2, -y * (y - 1) * (y - 3) / 2, y * (y - 1) * (y - 2) / 6)
    dw = (-(3y^2 - 12y + 11) / 6, (3y^2 - 10y + 6) / 2, -(3y^2 - 8y + 3) / 2, (3y^2 - 6y + 2) / 6)
    return s + 1, w, dw
end

# Fused evaluation of ∂u/∂τ, ∂u/∂r, ∂u/∂r′, ∂u/∂η (and r, r′, η) from the exact analytical
# derivative of the cubic Lagrange interpolant and the hard-core wall factor.
@inline function pair_action_radial_derivatives(U::PairPotentialPropagator, rr, rr′, dd)
    g = U.grid
    r, r′ = sqrt(rr), sqrt(rr′)
    n = size(U.action, 2)
    invΔr = inv(g.Δr)
    i, wi, dwi = cubic_stencil_and_derivative((r - g.a) * invΔr, n)
    j, wj, dwj = cubic_stencil_and_derivative((r′ - g.a) * invΔr, n)
    if U.dim == 1
        k = rr + rr′ >= dd ? 1 : 2
        wk = (1.0, 0.0, 0.0, 0.0)
        dwk = (0.0, 0.0, 0.0, 0.0)
        nk = 1
        η = 0.0
        nη = 1
    else
        η2 = r * r′ > 0.0 ? clamp((dd - (r - r′)^2) / (4 * r * r′), 0.0, 1.0) : 0.0
        η = sqrt(η2)
        nη = size(U.action, 1)
        k, wk, dwk = cubic_stencil_and_derivative(η * (nη - 1), nη)
        nk = 4
    end
    checkbounds(U.action, k, i, j)
    checkbounds(U.action, k + nk - 1, i + 3, j + 3)
    checkbounds(U.derivative, k, i, j)
    checkbounds(U.derivative, k + nk - 1, i + 3, j + 3)
    du_dτ, dudr, dudr′, dudη = 0.0, 0.0, 0.0, 0.0
    # bounds: the two corners checked above span the stencil on both U.action and U.derivative
    @inbounds for b in 1:4, c in 1:4
        wbc = wi[c] * wj[b]
        dwic_wjb = dwi[c] * wj[b]
        wic_dwjb = wi[c] * dwj[b]
        for e in 1:nk
            val = U.action[k + e - 1, i + c - 1, j + b - 1]
            dval = U.derivative[k + e - 1, i + c - 1, j + b - 1]
            wke = wk[e]
            du_dτ += wbc * wke * dval
            dudr += dwic_wjb * wke * val
            dudr′ += wic_dwjb * wke * val
            dudη += wbc * dwk[e] * val
        end
    end
    dudr *= invΔr
    dudr′ *= invΔr
    dudη *= (nη - 1)
    if g.a > 0.0
        x = (r - g.a) * (r′ - g.a) / g.σ
        du_dτ += 2 * g.λ / g.σ * wall_log_derivative(x)
        if x > 0.0
            # d/dx ln(1 - e^{-x}) = e^{-x} / (1 - e^{-x}); overflow-free for all x > 0
            dwdx = exp(-x) / (-expm1(-x))
            dudr += dwdx * (r′ - g.a) / g.σ
            dudr′ += dwdx * (r - g.a) / g.σ
        end
    end
    return du_dτ, dudr, dudr′, dudη, r, r′, η
end

@inline function pair_action_derivative_and_gradients(U::PairPotentialPropagator, rr, rr′, dd, τ, λ)
    g = U.grid
    inside_core(g, rr, rr′) && return 0.0, 0.0, 0.0, 0.0
    U.dim == 1 && g.a > 0.0 && rr + rr′ < dd && return 0.0, 0.0, 0.0, 0.0
    beyond_table(g, rr, rr′) && return 0.0, 0.0, 0.0, 0.0
    du_dτ, dudr, dudr′, dudη, r, r′, η = pair_action_radial_derivatives(U, rr, rr′, dd)
    if U.dim == 1 || η <= 1.0e-6 || r <= 0.0 || r′ <= 0.0
        C = 0.0
        A = r > 0.0 ? dudr / r : 0.0
        B = r′ > 0.0 ? dudr′ / r′ : 0.0
    else
        cosθ = 1.0 - 2.0 * η * η
        inv_4η = 0.25 / η
        C = -dudη * inv_4η / (r * r′)
        A = (dudr + dudη * cosθ * inv_4η / r) / r
        B = (dudr′ + dudη * cosθ * inv_4η / r′) / r′
    end
    return du_dτ, A, B, C
end

function pair_action_gradients(U::PairPotentialPropagator, rr, rr′, dd, τ, λ)
    _, A, B, C = pair_action_derivative_and_gradients(U, rr, rr′, dd, τ, λ)
    return A, B, C
end

function pair_action_virial(U::PairPotentialPropagator, rr, rr′, dd, τ, λ)
    g = U.grid
    inside_core(g, rr, rr′) && return 0.0
    U.dim == 1 && g.a > 0.0 && rr + rr′ < dd && return 0.0
    beyond_table(g, rr, rr′) && return 0.0
    du_dτ, dudr, dudr′, _, r, r′, _ = pair_action_radial_derivatives(U, rr, rr′, dd)
    # η = sin(θ/2) is invariant under uniform scaling (r, r′) → (αr, αr′), so r·∇ᵣu + r′·∇ᵣ′u = r ∂ᵣu + r′ ∂ᵣ′u.
    return -du_dτ - (r * dudr + r′ * dudr′) / (2 * τ)
end

function pair_action_derivative(U::PairPotentialPropagator, rr, rr′, dd, τ, λ)
    g = U.grid
    inside_core(g, rr, rr′) && return 0.0
    U.dim == 1 && g.a > 0 && rr + rr′ < dd && return 0.0
    beyond_table(g, rr, rr′) && return 0.0
    r, r′ = sqrt(rr), sqrt(rr′)
    dv = interpolate_link(U.derivative, U, r, r′, rr, rr′, dd)
    g.a > 0 || return dv
    x = (r - g.a) * (r′ - g.a) / g.σ
    return dv + 2g.λ / g.σ * wall_log_derivative(x)   # ∂τ ln W, with ∂σ/∂τ = 2λ
end
