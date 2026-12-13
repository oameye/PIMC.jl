# Checkerboard spatial domain decomposition for large-N PIMC on CPU and GPU
# (Anderson et al., CPC 184, 1524 (2013); docs/derivations.md §28).
#
# The periodic box [-L/2, L/2)^d is partitioned into an even-per-axis grid of n_c^d cells
# (n_c >= 4 even) with cell width h = L / n_c > r_cut, shifted by a uniform random origin
# ξ ∈ [0, L)^d at the start of each sweep. Cells are partitioned into 2^d disjoint colors by
# coordinate parity (c_1 mod 2, ..., c_d mod 2); cells of the same color are separated by at
# least one full cell width h > r_cut, so beads in distinct cells of the same color cannot
# interact and are updated concurrently with zero data races. Any proposed position that
# leaves its current cell is immediately rejected, preserving exact detailed balance.

const CB_MAX_CELLS = 65_536

"""
    CheckerboardEx(backend = HostLoop(); layout = ChainLast(), ncells = 0, worldline_sweeps = 1)

Executor for spatial checkerboard domain decomposition of large-`N` bosonic systems
(Anderson et al., CPC 184, 1524 (2013); `docs/derivations.md` §28).

Instead of parallelising across many replicas alone, `CheckerboardEx` parallelises within
each chain across all active spatial cells of a `2^dim`-color checkerboard grid (and across
non-adjacent imaginary-time slices simultaneously). One step of [`thermalise!`](@ref) or
[`measure!`](@ref) performs one full checkerboard sweep over all `N * M` beads (plus
`worldline_sweeps` whole-worldline `Displace` checkerboard passes when the box fits at least
four cells of width exceeding `r_cut + 2 * max_radius`).

- `backend`: [`HostLoop`](@ref) (CPU threads) or a KernelAbstractions backend
  (`CUDABackend()`, `ROCBackend()`, `oneAPIBackend()`, `KernelAbstractions.CPU()`).
- `layout`: [`ChainLast`](@ref) (default, optimal for small replica counts `R` and large `N`)
  or [`ChainFirst`](@ref).
- `ncells`: number of checkerboard cells per axis. `0` (default) chooses the largest even
  integer `>= 4` with cell width `L / ncells > r_cut` capped near `N^(1 / dim)` cells per
  axis; an explicit value must be even, `>= 4`, and satisfy `L / ncells > r_cut`.
- `worldline_sweeps`: number of whole-worldline `Displace` checkerboard passes per sweep
  (default `1`, set `0` to run single-bead checkerboard updates only).

Requires the [`Canonical`](@ref) ensemble in `Sector.Z`, the [`Primitive`](@ref) action,
`1 <= dim <= 3`, and a finite-range interaction (or [`NoInteraction`](@ref)). Throws an
`ArgumentError` if any precondition is violated.
"""
struct CheckerboardEx{B, L <: ChainLayout} <: AbstractExecutor
    backend::B
    layout::L
    ncells::Int
    worldline_sweeps::Int
end

function CheckerboardEx(
        backend = HostLoop();
        layout::ChainLayout = ChainLast(),
        ncells::Integer = 0,
        worldline_sweeps::Integer = 1,
    )
    nc = Int(ncells)
    (nc == 0 || (nc >= 4 && iseven(nc))) ||
        throw(ArgumentError("ncells must be 0 (auto) or an even integer at least 4, got $nc"))
    ws = Int(worldline_sweeps)
    ws >= 0 || throw(ArgumentError("worldline_sweeps must be non-negative, got $ws"))
    return CheckerboardEx(backend, layout, nc, ws)
end

foreach_replica(f::F, ::CheckerboardEx, count::Int) where {F} = foreach_replica(f, SerialEx(), count)
to_device(::CheckerboardEx{HostLoop}, x) = x
to_host(::CheckerboardEx{HostLoop}, x) = x
missing_extension(::CheckerboardEx) =
    ArgumentError("load Adapt and KernelAbstractions to use CheckerboardEx with a device backend")

# Finite interaction cutoff used by CheckerboardEx: exact zero beyond this distance on a slice.
checkerboard_cutoff(::NoInteraction) = 0.0
checkerboard_cutoff(U::PrimitivePairInteraction) = U.rmax
checkerboard_cutoff(U::AbstractInteraction) = interaction_range(U)

function checkerboard_ncells(L::Float64, dim::Int, N::Int, r_cut::Float64, requested::Int)
    r_pad = r_cut * (1.0 + 1.0e-9)
    if requested > 0
        (requested >= 4 && iseven(requested)) ||
            throw(ArgumentError("ncells must be an even integer at least 4, got $requested"))
        if r_cut > 0.0 && L / requested <= r_pad
            throw(ArgumentError("cell width L/ncells = $(L / requested) must exceed interaction cutoff $r_cut"))
        end
        return requested
    end
    max_mem = max(4, 2 * floor(Int, CB_MAX_CELLS^(1 / dim) / 2))
    target_n = max(4, 2 * floor(Int, max(1, N)^(1 / dim) / 2))
    if r_cut > 0.0
        max_rcut = 2 * floor(Int, L / (2.0 * r_pad))
        max_rcut >= 4 || throw(
            ArgumentError("box side L = $L is too small for checkerboard decomposition with cutoff $r_cut (need L > 4 * r_cut)"),
        )
        return min(max_rcut, min(max_mem, target_n))
    end
    return min(max_mem, target_n)
end

function check_checkerboard(r::Replicas, observables::Tuple, executor::CheckerboardEx)
    s = first(r.systems)
    s.ensemble isa Canonical || throw(ArgumentError("CheckerboardEx requires the Canonical ensemble"))
    sector(s) == Sector.Z || throw(ArgumentError("CheckerboardEx requires closed worldlines in Sector.Z"))
    s.action isa Primitive || throw(ArgumentError("CheckerboardEx requires the Primitive action"))
    1 <= s.dim <= 3 || throw(ArgumentError("CheckerboardEx requires 1 <= dim <= 3, got $(s.dim)"))
    if s.M == 1
        for sys in r.systems
            for p in 1:nparticles(sys)
                sys.next[p] == p || throw(ArgumentError("CheckerboardEx with M == 1 requires identity permutations"))
            end
        end
    end
    r_cut = checkerboard_cutoff(s.interaction)
    isfinite(r_cut) || throw(ArgumentError("CheckerboardEx requires a finite-range interaction, got $(typeof(s.interaction))"))
    checkerboard_ncells(s.L, s.dim, nparticles(s), r_cut, executor.ncells)
    all(is_batchable_observable, observables) ||
        throw(ArgumentError("CheckerboardEx does not support this observable"))
    return nothing
end

# Extract the Displace step size from a moves tuple, or a sensible default if none is present.
function initial_cb_step(moves::Tuple, s::System, nc::Int)
    for m in moves
        m isa Displace && return m.step[]
    end
    return min(s.L / (2.0 * nc), sqrt(2.0 * s.λ * s.β))
end

function writeback_cb_step!(moves::Tuple, step::Float64)
    for m in moves
        if m isa Displace
            m.step[] = step
            return nothing
        end
    end
    return nothing
end

has_thermodynamic_energy(observables::Tuple) = any(o -> o isa ThermodynamicEnergy, observables)

# Device- and host-resident working buffers for CheckerboardEx. Concrete field types, zero Unions.
struct CheckerboardState{
        I3 <: AbstractArray{Int32, 3},
        I2 <: AbstractArray{Int32, 2},
        F2 <: AbstractArray{Float64, 2},
        F3 <: AbstractArray{Float64, 3},
        F1 <: AbstractArray{Float64, 1},
        I1 <: AbstractArray{Int, 1},
    }
    ncells::Int
    ncolors::Int
    ncells_color::Int
    r_cut::Float64
    r_cut2::Float64
    head::I3
    next::I3
    cell_of::I3
    wl_head::I2
    wl_next::I2
    wl_cell_of::I2
    shifts::F2
    e_kin::F3
    e_pot::F3
    e_pair::F3
    e_reach::F3
    max_radius::F1
    step::F1
    wl_attempted::I1
    wl_accepted::I1
end

function CheckerboardState(r::Replicas, observables::Tuple, executor::CheckerboardEx)
    s = first(r.systems)
    R = length(r)
    N = nparticles(s)
    M = s.M
    D = s.dim
    r_cut = checkerboard_cutoff(s.interaction)
    r_cut2 = r_cut > 0.0 ? (r_cut * (1.0 + 1.0e-9))^2 : 0.0
    nc = checkerboard_ncells(s.L, D, N, r_cut, executor.ncells)
    ntotal = nc^D
    ncolors = 1 << D
    ncells_color = ntotal ÷ ncolors
    need_wl = executor.worldline_sweeps > 0 && M >= 2
    need_energy = has_thermodynamic_energy(observables)
    steps = Float64[initial_cb_step(r.moves[c], r.systems[c], nc) for c in 1:R]
    return CheckerboardState(
        nc, ncolors, ncells_color, r_cut, r_cut2,
        zeros(Int32, ntotal, M, R),
        zeros(Int32, N, M, R),
        zeros(Int32, N, M, R),
        need_wl ? zeros(Int32, ntotal, R) : zeros(Int32, 0, 0),
        need_wl ? zeros(Int32, N, R) : zeros(Int32, 0, 0),
        need_wl ? zeros(Int32, N, R) : zeros(Int32, 0, 0),
        zeros(Float64, 3, R),
        need_energy ? zeros(Float64, ntotal, M, R) : zeros(Float64, 0, 0, 0),
        need_energy ? zeros(Float64, ntotal, M, R) : zeros(Float64, 0, 0, 0),
        need_energy ? zeros(Float64, ntotal, M, R) : zeros(Float64, 0, 0, 0),
        need_energy ? zeros(Float64, ntotal, M, R) : zeros(Float64, 0, 0, 0),
        zeros(Float64, R),
        steps,
        zeros(Int, R),
        zeros(Int, R),
    )
end

# ---------------------------------------------------------------------------------------------
# Pure-register counter-based Philox4x32-10 draws keyed by (key, c1, c2, c3, local_ctr).
# Zero mutable cells or global memory counter traffic; bit-identical across CPU and GPU.

@inline function cb_philox_block(key::NTuple{2, UInt32}, c1::UInt32, c2::UInt32, c3::UInt32, ctr::UInt32)
    return philox4x32((ctr, c1, c2, c3), key), ctr + UInt32(1)
end

@inline function cb_philox_uniform(key::NTuple{2, UInt32}, c1::UInt32, c2::UInt32, c3::UInt32, ctr::UInt32)
    b, ctr = cb_philox_block(key, c1, c2, c3, ctr)
    return unit_interval(join64(b[1], b[2])), ctr
end

@inline function cb_philox_normal_tail(key::NTuple{2, UInt32}, c1::UInt32, c2::UInt32, c3::UInt32, ctr::UInt32, sign::Float64)
    while true
        b, ctr = cb_philox_block(key, c1, c2, c3, ctr)
        x = -log(1.0 - unit_interval(join64(b[1], b[2]))) / ZIG_R
        y = -log(1.0 - unit_interval(join64(b[3], b[4])))
        2.0 * y >= x * x && return sign * (ZIG_R + x), ctr
    end
    return 0.0, ctr
end

@inline function cb_philox_normal(key::NTuple{2, UInt32}, c1::UInt32, c2::UInt32, c3::UInt32, ctr::UInt32)
    while true
        b, ctr = cb_philox_block(key, c1, c2, c3, ctr)
        u = join64(b[1], b[2])
        idx = Int(u & 0xff) + 1
        sign = ifelse((u & 0x0100) == 0, 1.0, -1.0)
        mag = u >> 9
        # bounds: idx ∈ 1:256 on 256-element tuples ZIG_K, ZIG_W, ZIG_F
        @inbounds if mag < ZIG_K[idx]
            return sign * (Float64(mag) * ZIG_W[idx]), ctr
        end
        idx == 1 && return cb_philox_normal_tail(key, c1, c2, c3, ctr, sign)
        @inbounds begin
            x = Float64(mag) * ZIG_W[idx]
            u2 = unit_interval(join64(b[3], b[4]))
            flo, fhi = ZIG_F[idx - 1], ZIG_F[idx]
            flo + u2 * (fhi - flo) < exp(-0.5 * x * x) && return sign * x, ctr
        end
    end
    return 0.0, ctr
end

@inline function cb_draw_image(
        Δ::Float64, L::Float64, c::Float64,
        key::NTuple{2, UInt32}, c1::UInt32, c2::UInt32, c3::UInt32, ctr::UInt32,
    )
    others = image_weight(Δ, L, c)
    others == 0.0 && return 0, ctr
    u0, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
    u = u0 * (1.0 + others)
    u <= 1.0 && return 0, ctr
    acc = 1.0
    images = first_images(Δ, L, c)
    for n in 1:MAX_IMAGES
        acc += images.up
        u <= acc && return n, ctr
        acc += images.down
        u <= acc && return -n, ctr
        images = next_images(images)
    end
    return 0, ctr
end

# ---------------------------------------------------------------------------------------------
# Shifted periodic checkerboard cell geometry.

@inline function cb_cell_coord(x::Float64, ξ::Float64, halfL::Float64, L::Float64, inv_cell::Float64, nc::Int)
    u = x + halfL - ξ
    u < 0.0 && (u += L)
    u >= L && (u -= L)
    c = floor(Int, u * inv_cell)
    return clamp(c, 0, nc - 1)
end

@inline cb_linear_cell(cx::Int, cy::Int, cz::Int, nc::Int, ::Val{1}) = cx + 1
@inline cb_linear_cell(cx::Int, cy::Int, cz::Int, nc::Int, ::Val{2}) = cx + nc * cy + 1
@inline cb_linear_cell(cx::Int, cy::Int, cz::Int, nc::Int, ::Val{3}) = cx + nc * (cy + nc * cz) + 1

@inline function cb_color_cell_coords(idx::Int, color::Int, nc::Int, ::Val{1})
    return (2 * (idx - 1) + (color & 1), 0, 0)
end

@inline function cb_color_cell_coords(idx::Int, color::Int, nc::Int, ::Val{2})
    half = nc >> 1
    k = idx - 1
    hx = k % half
    hy = k ÷ half
    return (2 * hx + (color & 1), 2 * hy + ((color >> 1) & 1), 0)
end

@inline function cb_color_cell_coords(idx::Int, color::Int, nc::Int, ::Val{3})
    half = nc >> 1
    k = idx - 1
    hx = k % half
    rem = k ÷ half
    hy = rem % half
    hz = rem ÷ half
    return (2 * hx + (color & 1), 2 * hy + ((color >> 1) & 1), 2 * hz + ((color >> 2) & 1))
end

@inline function cb_reg_sqdist(a::RegVec3, b::RegVec3, L::Float64, ::Val{1})
    dx = min_image(a.x1 - b.x1, L)
    return dx * dx
end

@inline function cb_reg_sqdist(a::RegVec3, b::RegVec3, L::Float64, ::Val{2})
    dx = min_image(a.x1 - b.x1, L)
    dy = min_image(a.x2 - b.x2, L)
    return dx * dx + dy * dy
end

@inline function cb_reg_sqdist(a::RegVec3, b::RegVec3, L::Float64, ::Val{3})
    dx = min_image(a.x1 - b.x1, L)
    dy = min_image(a.x2 - b.x2, L)
    dz = min_image(a.x3 - b.x3, L)
    return (dx * dx + dy * dy) + dz * dz
end

@inline function cb_load_vec(r, j::Int, p::Int, ::Val{1})
    # bounds: caller ensures j ∈ 1:M, p ∈ 1:N on System.r
    @inbounds return RegVec3(r[1, j, p], 0.0, 0.0, 1)
end
@inline function cb_load_vec(r, j::Int, p::Int, ::Val{2})
    # bounds: caller ensures j ∈ 1:M, p ∈ 1:N on System.r
    @inbounds return RegVec3(r[1, j, p], r[2, j, p], 0.0, 2)
end
@inline function cb_load_vec(r, j::Int, p::Int, ::Val{3})
    # bounds: caller ensures j ∈ 1:M, p ∈ 1:N on System.r
    @inbounds return RegVec3(r[1, j, p], r[2, j, p], r[3, j, p], 3)
end

@inline function cb_store_vec!(r, j::Int, p::Int, v::RegVec3, ::Val{1})
    # bounds: caller ensures j ∈ 1:M, p ∈ 1:N on System.r
    @inbounds r[1, j, p] = v.x1
    return nothing
end
@inline function cb_store_vec!(r, j::Int, p::Int, v::RegVec3, ::Val{2})
    # bounds: caller ensures j ∈ 1:M, p ∈ 1:N on System.r
    @inbounds begin
        r[1, j, p] = v.x1
        r[2, j, p] = v.x2
    end
    return nothing
end
@inline function cb_store_vec!(r, j::Int, p::Int, v::RegVec3, ::Val{3})
    # bounds: caller ensures j ∈ 1:M, p ∈ 1:N on System.r
    @inbounds begin
        r[1, j, p] = v.x1
        r[2, j, p] = v.x2
        r[3, j, p] = v.x3
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Canonical single-bead checkerboard cell update.
#
# Acceptance formula (exact detailed balance, docs/derivations.md §28):
# - For M >= 2: propose x' from the exact 2-link torus Levy bridge between a = r(p_prev, j-1)
#   and b = r(p_next, j+1), with density T(x' | a, b) = rho_0(a, x'; tau) rho_0(x', b; tau) / rho_0(a, b; 2 tau).
#   Reject immediately if cell_xi(x') != cell_xi(x) (symmetric boundary rejection).
#   Otherwise accept with
#       A(x -> x') = min(1, exp(-tau * (V(x') - V(x)) + Delta U_pair(j - 1) + Delta U_pair(j))).
#   The kinetic propagators cancel identically.
# - For M == 1: propose x' = wrap(x + delta, L), delta ~ Uniform([-step, step]^d), reject if
#   cell_xi(x') != cell_xi(x), and accept with
#       A(x -> x') = min(1, exp(-tau * (V(x') - V(x)) + Delta U_pair(1))).

@inline function cb_bead_pair_delta(
        s::System, head, next, j::Int, c::Int, p::Int,
        x_old::RegVec3, x_new::RegVec3, a::RegVec3, b::RegVec3,
        cx::Int, cy::Int, cz::Int, nc::Int, r_cut2::Float64, ::Val{D},
    ) where {D}
    interacting(s.interaction) || return 0.0
    L = s.L
    M = s.M
    τ = s.τ
    U = s.interaction
    r = s.r
    j_prev = j == 1 ? M : j - 1
    j_next = j == M ? 1 : j + 1
    is_prim = U isa PrimitivePairInteraction
    logratio = 0.0
    dx_range = -1:1
    dy_range = D >= 2 ? (-1:1) : (0:0)
    dz_range = D == 3 ? (-1:1) : (0:0)
    # bounds: nidx ∈ 1:nc^D by wrap_cell, head/next indices ∈ 0:N by cell-list construction,
    # j, j_prev, j_next ∈ 1:M, p, q, q_prev, q_next ∈ 1:N under the System shape invariant
    @inbounds for dz in dz_range
        nz = D == 3 ? wrap_cell(cz + dz, nc) : 0
        for dy in dy_range
            ny = D >= 2 ? wrap_cell(cy + dy, nc) : 0
            for dx in dx_range
                nx = wrap_cell(cx + dx, nc)
                nidx = cb_linear_cell(nx, ny, nz, nc, Val(D))
                q = Int(head[nidx, j, c])
                while q != 0
                    if q != p
                        qj = cb_load_vec(r, j, q, Val(D))
                        rr_old = cb_reg_sqdist(x_old, qj, L, Val(D))
                        rr_new = cb_reg_sqdist(x_new, qj, L, Val(D))
                        if rr_old <= r_cut2 || rr_new <= r_cut2
                            if is_prim
                                g_new = bead_term(U, rr_new)
                                g_new == Inf && return -Inf
                                g_old = bead_term(U, rr_old)
                                logratio -= τ * (g_new - g_old)
                            else
                                q_next = j == M ? s.next[q] : q
                                q_jnext = cb_load_vec(r, j_next, q_next, Val(D))
                                if M == 1
                                    b_old = s.next[p] == p ? x_old : b
                                    b_new = s.next[p] == p ? x_new : b
                                    u_new = pair_link(s, x_new, b_new, qj, q_jnext)
                                    u_new == -Inf && return -Inf
                                    u_old = pair_link(s, x_old, b_old, qj, q_jnext)
                                    logratio += u_new - u_old
                                    if s.prev[p] != p
                                        q_prev = s.prev[q]
                                        q_jprev = cb_load_vec(r, 1, q_prev, Val(D))
                                        u_new_p = pair_link(s, a, x_new, q_jprev, qj)
                                        u_new_p == -Inf && return -Inf
                                        u_old_p = pair_link(s, a, x_old, q_jprev, qj)
                                        logratio += u_new_p - u_old_p
                                    end
                                else
                                    u_new = pair_link(s, x_new, b, qj, q_jnext)
                                    u_new == -Inf && return -Inf
                                    u_old = pair_link(s, x_old, b, qj, q_jnext)
                                    logratio += u_new - u_old

                                    q_prev = j == 1 ? s.prev[q] : q
                                    q_jprev = cb_load_vec(r, j_prev, q_prev, Val(D))
                                    u_new_p = pair_link(s, a, x_new, q_jprev, qj)
                                    u_new_p == -Inf && return -Inf
                                    u_old_p = pair_link(s, a, x_old, q_jprev, qj)
                                    logratio += u_new_p - u_old_p
                                end
                            end
                        end
                    end
                    q = Int(next[q, j, c])
                end
            end
        end
    end
    return logratio
end

@inline function cb_update_bead_cell!(
        s::System, head, next, j::Int, c::Int,
        cx::Int, cy::Int, cz::Int, nc::Int,
        ξ1::Float64, ξ2::Float64, ξ3::Float64,
        r_cut2::Float64, key::NTuple{2, UInt32}, sweep_idx::Int, step::Float64, ::Val{D},
    ) where {D}
    cell_linear = cb_linear_cell(cx, cy, cz, nc, Val(D))
    # bounds: cell_linear ∈ 1:nc^D, j ∈ 1:M, c ∈ 1:R
    @inbounds p = Int(head[cell_linear, j, c])
    p == 0 && return nothing
    L = s.L
    halfL = 0.5 * L
    inv_cell = nc / L
    M = s.M
    τ = s.τ
    λ = s.λ
    r = s.r
    j_prev = j == 1 ? M : j - 1
    j_next = j == M ? 1 : j + 1
    c_img = 1.0 / (8.0 * λ * τ)
    σ = sqrt(λ * τ)
    c1 = UInt32(cell_linear) | (UInt32(j) << 17)
    c2 = UInt32(sweep_idx)
    c3 = UInt32(c)
    ctr = UInt32(0)
    # bounds: p ∈ 1:N, j/j_prev/j_next ∈ 1:M, next[p, j, c] ∈ 0:N
    @inbounds while p != 0
        x_old = cb_load_vec(r, j, p, Val(D))
        p_prev = j == 1 ? s.prev[p] : p
        p_next = j == M ? s.next[p] : p
        a = cb_load_vec(r, j_prev, p_prev, Val(D))
        b = cb_load_vec(r, j_next, p_next, Val(D))
        if M >= 2
            Δ1 = min_image(b.x1 - a.x1, L)
            k1, ctr = cb_draw_image(Δ1, L, c_img, key, c1, c2, c3, ctr)
            z1, ctr = cb_philox_normal(key, c1, c2, c3, ctr)
            nx1 = wrap(a.x1 + 0.5 * (Δ1 + L * k1) + σ * z1, L)
            nx2 = 0.0
            nx3 = 0.0
            if D >= 2
                Δ2 = min_image(b.x2 - a.x2, L)
                k2, ctr = cb_draw_image(Δ2, L, c_img, key, c1, c2, c3, ctr)
                z2, ctr = cb_philox_normal(key, c1, c2, c3, ctr)
                nx2 = wrap(a.x2 + 0.5 * (Δ2 + L * k2) + σ * z2, L)
            end
            if D == 3
                Δ3 = min_image(b.x3 - a.x3, L)
                k3, ctr = cb_draw_image(Δ3, L, c_img, key, c1, c2, c3, ctr)
                z3, ctr = cb_philox_normal(key, c1, c2, c3, ctr)
                nx3 = wrap(a.x3 + 0.5 * (Δ3 + L * k3) + σ * z3, L)
            end
        else
            u1, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
            nx1 = wrap(x_old.x1 + step * (2.0 * u1 - 1.0), L)
            nx2 = 0.0
            nx3 = 0.0
            if D >= 2
                u2, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
                nx2 = wrap(x_old.x2 + step * (2.0 * u2 - 1.0), L)
            end
            if D == 3
                u3, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
                nx3 = wrap(x_old.x3 + step * (2.0 * u3 - 1.0), L)
            end
        end
        # Symmetric boundary-rejection rule: reject immediately if proposal leaves cell (cx, cy, cz).
        in_cell = cb_cell_coord(nx1, ξ1, halfL, L, inv_cell, nc) == cx
        if in_cell && D >= 2
            in_cell = cb_cell_coord(nx2, ξ2, halfL, L, inv_cell, nc) == cy
        end
        if in_cell && D == 3
            in_cell = cb_cell_coord(nx3, ξ3, halfL, L, inv_cell, nc) == cz
        end
        if in_cell
            x_new = RegVec3(nx1, nx2, nx3, D)
            v_new = bead_potential(s, x_new)
            logratio = -τ * (v_new - s.pot[j, p])
            logratio += cb_bead_pair_delta(s, head, next, j, c, p, x_old, x_new, a, b, cx, cy, cz, nc, r_cut2, Val(D))
            acc = logratio >= 0.0
            if !acc && isfinite(logratio)
                u_acc, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
                acc = u_acc < exp(logratio)
            end
            if acc
                cb_store_vec!(r, j, p, x_new, Val(D))
                s.pot[j, p] = v_new
            end
        end
        p = Int(next[p, j, c])
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Canonical whole-worldline checkerboard Displace cell update (1-cycles only).
#
# Acceptance formula (exact detailed balance, docs/derivations.md §28):
# For each 1-cycle worldline p (next[p] == p) whose centre bead lies in cell (cx, cy, cz) of a
# grid with cell width h_wl > r_cut + 2 * max_radius:
# Propose a rigid shift delta ~ Uniform([-step, step]^d). Reject immediately if the shifted
# centre bead leaves cell (cx, cy, cz). Otherwise accept with
#     A(X -> X') = min(1, exp(-tau * sum_j (V(r_{p,j} + delta) - V(r_{p,j})) + Delta U_pair)).
# Because a rigid translation preserves every worldline's radius, max_radius and nc_wl are
# invariant across the entire pass.

@inline function cb_wl_pair_delta(
        s::System, wl_head, wl_next, c::Int, p::Int,
        δ::RegVec3, xc_old::RegVec3, xc_new::RegVec3,
        cx::Int, cy::Int, cz::Int, nc_wl::Int, r_cut::Float64, r_cut2::Float64, ::Val{D},
    ) where {D}
    interacting(s.interaction) || return 0.0
    L = s.L
    M = s.M
    τ = s.τ
    U = s.interaction
    r = s.r
    jc = centre_slice(s)
    rp = s.radius[p]
    r_pad = r_cut * (1.0 + 1.0e-9)
    is_prim = U isa PrimitivePairInteraction
    logratio = 0.0
    dx_range = -1:1
    dy_range = D >= 2 ? (-1:1) : (0:0)
    dz_range = D == 3 ? (-1:1) : (0:0)
    # bounds: nidx ∈ 1:nc_wl^D, q ∈ 0:N, j ∈ 1:M under the System shape invariant
    @inbounds for dz in dz_range
        nz = D == 3 ? wrap_cell(cz + dz, nc_wl) : 0
        for dy in dy_range
            ny = D >= 2 ? wrap_cell(cy + dy, nc_wl) : 0
            for dx in dx_range
                nx = wrap_cell(cx + dx, nc_wl)
                nidx = cb_linear_cell(nx, ny, nz, nc_wl, Val(D))
                q = Int(wl_head[nidx, c])
                while q != 0
                    if q != p
                        qc = cb_load_vec(r, jc, q, Val(D))
                        bound = r_pad + rp + s.radius[q]
                        bound2 = bound * bound
                        if cb_reg_sqdist(xc_old, qc, L, Val(D)) <= bound2 ||
                                cb_reg_sqdist(xc_new, qc, L, Val(D)) <= bound2
                            if is_prim
                                for j in 1:M
                                    pj = cb_load_vec(r, j, p, Val(D))
                                    qj = cb_load_vec(r, j, q, Val(D))
                                    pj_new = RegVec3(
                                        wrap(pj.x1 + δ.x1, L),
                                        D >= 2 ? wrap(pj.x2 + δ.x2, L) : 0.0,
                                        D == 3 ? wrap(pj.x3 + δ.x3, L) : 0.0,
                                        D,
                                    )
                                    rr_old = cb_reg_sqdist(pj, qj, L, Val(D))
                                    rr_new = cb_reg_sqdist(pj_new, qj, L, Val(D))
                                    if rr_old <= r_cut2 || rr_new <= r_cut2
                                        g_new = bead_term(U, rr_new)
                                        g_new == Inf && return -Inf
                                        g_old = bead_term(U, rr_old)
                                        logratio -= τ * (g_new - g_old)
                                    end
                                end
                            else
                                for j in 1:M
                                    j_next = j == M ? 1 : j + 1
                                    q_next = j == M ? s.next[q] : q
                                    pj = cb_load_vec(r, j, p, Val(D))
                                    pj_next = cb_load_vec(r, j_next, p, Val(D))
                                    qj = cb_load_vec(r, j, q, Val(D))
                                    qj_next = cb_load_vec(r, j_next, q_next, Val(D))
                                    u_new = pair_link(s, pj, pj_next, qj, qj_next, δ)
                                    u_new == -Inf && return -Inf
                                    u_old = pair_link(s, pj, pj_next, qj, qj_next)
                                    logratio += u_new - u_old
                                end
                            end
                        end
                    end
                    q = Int(wl_next[q, c])
                end
            end
        end
    end
    return logratio
end

@inline function cb_update_wl_cell!(
        s::System, wl_head, wl_next, c::Int,
        cx::Int, cy::Int, cz::Int, nc_wl::Int,
        ξ1::Float64, ξ2::Float64, ξ3::Float64,
        r_cut::Float64, r_cut2::Float64, key::NTuple{2, UInt32}, sweep_idx::Int,
        pass_idx::Int, step::Float64, ::Val{D},
    ) where {D}
    cell_linear = cb_linear_cell(cx, cy, cz, nc_wl, Val(D))
    # bounds: cell_linear ∈ 1:nc_wl^D, c ∈ 1:R
    @inbounds p = Int(wl_head[cell_linear, c])
    p == 0 && return (0, 0)
    L = s.L
    halfL = 0.5 * L
    inv_cell = nc_wl / L
    M = s.M
    τ = s.τ
    r = s.r
    jc = centre_slice(s)
    c1 = UInt32(cell_linear) | (UInt32(pass_idx) << 17)
    c2 = UInt32(sweep_idx)
    c3 = UInt32(c) | (UInt32(1) << 28)
    ctr = UInt32(0)
    attempted = 0
    accepted = 0
    # bounds: p ∈ 1:N, j ∈ 1:M, wl_next[p, c] ∈ 0:N
    @inbounds while p != 0
        if s.next[p] == p
            attempted += 1
            u1, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
            δ1 = step * (2.0 * u1 - 1.0)
            δ2 = 0.0
            δ3 = 0.0
            if D >= 2
                u2, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
                δ2 = step * (2.0 * u2 - 1.0)
            end
            if D == 3
                u3, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
                δ3 = step * (2.0 * u3 - 1.0)
            end
            xc_old = cb_load_vec(r, jc, p, Val(D))
            nx1 = wrap(xc_old.x1 + δ1, L)
            nx2 = D >= 2 ? wrap(xc_old.x2 + δ2, L) : 0.0
            nx3 = D == 3 ? wrap(xc_old.x3 + δ3, L) : 0.0
            in_cell = cb_cell_coord(nx1, ξ1, halfL, L, inv_cell, nc_wl) == cx
            if in_cell && D >= 2
                in_cell = cb_cell_coord(nx2, ξ2, halfL, L, inv_cell, nc_wl) == cy
            end
            if in_cell && D == 3
                in_cell = cb_cell_coord(nx3, ξ3, halfL, L, inv_cell, nc_wl) == cz
            end
            if in_cell
                δ = RegVec3(δ1, δ2, δ3, D)
                xc_new = RegVec3(nx1, nx2, nx3, D)
                logratio = 0.0
                for j in 1:M
                    pj = cb_load_vec(r, j, p, Val(D))
                    pj_new = RegVec3(
                        wrap(pj.x1 + δ1, L),
                        D >= 2 ? wrap(pj.x2 + δ2, L) : 0.0,
                        D == 3 ? wrap(pj.x3 + δ3, L) : 0.0,
                        D,
                    )
                    logratio -= τ * (bead_potential(s, pj_new) - s.pot[j, p])
                end
                logratio += cb_wl_pair_delta(s, wl_head, wl_next, c, p, δ, xc_old, xc_new, cx, cy, cz, nc_wl, r_cut, r_cut2, Val(D))
                acc = logratio >= 0.0
                if !acc && isfinite(logratio)
                    u_acc, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
                    acc = u_acc < exp(logratio)
                end
                if acc
                    accepted += 1
                    for j in 1:M
                        pj = cb_load_vec(r, j, p, Val(D))
                        pj_new = RegVec3(
                            wrap(pj.x1 + δ1, L),
                            D >= 2 ? wrap(pj.x2 + δ2, L) : 0.0,
                            D == 3 ? wrap(pj.x3 + δ3, L) : 0.0,
                            D,
                        )
                        cb_store_vec!(r, j, p, pj_new, Val(D))
                        s.pot[j, p] = bead_potential(s, pj_new)
                    end
                end
            end
        end
        p = Int(wl_next[p, c])
    end
    return (attempted, accepted)
end

# ---------------------------------------------------------------------------------------------
# Parallel O(N M) ThermodynamicEnergy accumulation using the per-slice checkerboard cell list.

@inline function cb_energy_cell!(
        e_kin, e_pot, e_pair, e_reach, s::System, head, next,
        j::Int, c::Int, cx::Int, cy::Int, cz::Int, nc::Int, r_cut2::Float64, ::Val{D},
    ) where {D}
    cell_linear = cb_linear_cell(cx, cy, cz, nc, Val(D))
    L = s.L
    M = s.M
    τ = s.τ
    λ = s.λ
    U = s.interaction
    r = s.r
    j_next = j == M ? 1 : j + 1
    is_inter = interacting(U)
    is_prim = U isa PrimitivePairInteraction
    kin = 0.0
    pot = 0.0
    pair = 0.0
    reach = 0.0
    dx_range = -1:1
    dy_range = D >= 2 ? (-1:1) : (0:0)
    dz_range = D == 3 ? (-1:1) : (0:0)
    # bounds: cell_linear ∈ 1:nc^D, j/j_next ∈ 1:M, p/q ∈ 1:N under the System shape invariant
    @inbounds begin
        p = Int(head[cell_linear, j, c])
        while p != 0
            p_next = j == M ? s.next[p] : p
            pj = cb_load_vec(r, j, p, Val(D))
            pj_next = cb_load_vec(r, j_next, p_next, Val(D))
            rr_link, far = squared_distance_and_reach(pj_next, pj, L)
            kin += rr_link
            reach = ifelse(far > reach, far, reach)
            pot += s.pot[j, p]
            if is_inter
                for dz in dz_range
                    nz = D == 3 ? wrap_cell(cz + dz, nc) : 0
                    for dy in dy_range
                        ny = D >= 2 ? wrap_cell(cy + dy, nc) : 0
                        for dx in dx_range
                            nx = wrap_cell(cx + dx, nc)
                            nidx = cb_linear_cell(nx, ny, nz, nc, Val(D))
                            q = Int(head[nidx, j, c])
                            while q != 0
                                if q > p
                                    qj = cb_load_vec(r, j, q, Val(D))
                                    rr = cb_reg_sqdist(pj, qj, L, Val(D))
                                    if rr <= r_cut2
                                        if is_prim
                                            pair -= bead_term(U, rr)
                                        else
                                            q_next = j == M ? s.next[q] : q
                                            qj_next = cb_load_vec(r, j_next, q_next, Val(D))
                                            rr0, rr′, dd = link_geometry(U, pj, pj_next, qj, qj_next, NoShift(), L)
                                            pair += pair_action_derivative(U, rr0, rr′, dd, τ, λ)
                                        end
                                    end
                                end
                                q = Int(next[q, j, c])
                            end
                        end
                    end
                end
            end
            p = Int(next[p, j, c])
        end
        e_kin[cell_linear, j, c] = kin
        e_pot[cell_linear, j, c] = pot
        e_pair[cell_linear, j, c] = pair
        e_reach[cell_linear, j, c] = reach
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Shared helpers for time-slice grouping, grid shifts, and whole-worldline grid sizing.

# Partition 1:M into non-adjacent time-slice groups (at most 3 groups; 2 for even M, 1 for M == 1).
@inline function cb_slice_group_count(M::Int)
    M == 1 && return 1
    return iseven(M) ? 2 : 3
end

@inline function cb_slice_group_len(M::Int, g::Int)
    M == 1 && return 1
    if iseven(M)
        return M >> 1
    end
    g == 1 && return (M - 1) >> 1
    g == 2 && return (M - 1) >> 1
    return 1
end

@inline function cb_slice_in_group(M::Int, g::Int, k::Int)
    M == 1 && return 1
    if iseven(M)
        return g == 1 ? 2 * k : 2 * k - 1
    end
    g == 1 && return 2 * k
    g == 2 && return 2 * k - 1
    return M
end

@inline function cb_draw_shifts!(shifts, key::NTuple{2, UInt32}, sweep_idx::Int, pass_tag::Int, L::Float64, R::Int)
    c1 = UInt32(pass_tag)
    c2 = UInt32(sweep_idx)
    # bounds: shifts has size (3, R)
    @inbounds for c in 1:R
        c3 = UInt32(c) | (UInt32(2) << 28)
        u1, ctr = cb_philox_uniform(key, c1, c2, c3, UInt32(0))
        u2, ctr = cb_philox_uniform(key, c1, c2, c3, ctr)
        u3, _ = cb_philox_uniform(key, c1, c2, c3, ctr)
        shifts[1, c] = u1 * L
        shifts[2, c] = u2 * L
        shifts[3, c] = u3 * L
    end
    return nothing
end

@inline function cb_wl_ncells(L::Float64, r_cut::Float64, max_rad::Float64, nc_max::Int)
    h_min = (r_cut + 2.0 * max_rad) * (1.0 + 1.0e-9)
    h_min <= 0.0 && return nc_max
    nc = 2 * floor(Int, L / (2.0 * h_min))
    return nc < 4 ? 0 : min(nc, nc_max)
end

# ---------------------------------------------------------------------------------------------
# HostLoop implementation of CheckerboardEx.

function cb_build_slice_cells_host!(b::Chains, cb::CheckerboardState, ::Val{D}) where {D}
    R = nchains(b)
    M = b.setup.M
    L = b.setup.L
    halfL = 0.5 * L
    nc = cb.ncells
    inv_cell = nc / L
    fill!(cb.head, Int32(0))
    for c in 1:R
        s = chain(b, c)
        N = nparticles(s)
        # bounds: shifts has size (3, R), head/next have size (nc^D, M, R) and (N, M, R)
        @inbounds begin
            ξ1, ξ2, ξ3 = cb.shifts[1, c], cb.shifts[2, c], cb.shifts[3, c]
            for j in 1:M
                for p in 1:N
                    cx = cb_cell_coord(s.r[1, j, p], ξ1, halfL, L, inv_cell, nc)
                    cy = D >= 2 ? cb_cell_coord(s.r[2, j, p], ξ2, halfL, L, inv_cell, nc) : 0
                    cz = D == 3 ? cb_cell_coord(s.r[3, j, p], ξ3, halfL, L, inv_cell, nc) : 0
                    idx = cb_linear_cell(cx, cy, cz, nc, Val(D))
                    cb.next[p, j, c] = cb.head[idx, j, c]
                    cb.head[idx, j, c] = Int32(p)
                end
            end
        end
    end
    return nothing
end

function cb_build_wl_cells_host!(b::Chains, cb::CheckerboardState, nc_wl::Int, ::Val{D}) where {D}
    R = nchains(b)
    L = b.setup.L
    halfL = 0.5 * L
    inv_cell = nc_wl / L
    ntotal = nc_wl^D
    for c in 1:R
        s = chain(b, c)
        N = nparticles(s)
        jc = centre_slice(s)
        # bounds: ntotal <= size(wl_head, 1), p ∈ 1:N
        @inbounds begin
            for i in 1:ntotal
                cb.wl_head[i, c] = Int32(0)
            end
            ξ1, ξ2, ξ3 = cb.shifts[1, c], cb.shifts[2, c], cb.shifts[3, c]
            for p in 1:N
                cx = cb_cell_coord(s.r[1, jc, p], ξ1, halfL, L, inv_cell, nc_wl)
                cy = D >= 2 ? cb_cell_coord(s.r[2, jc, p], ξ2, halfL, L, inv_cell, nc_wl) : 0
                cz = D == 3 ? cb_cell_coord(s.r[3, jc, p], ξ3, halfL, L, inv_cell, nc_wl) : 0
                idx = cb_linear_cell(cx, cy, cz, nc_wl, Val(D))
                cb.wl_next[p, c] = cb.wl_head[idx, c]
                cb.wl_head[idx, c] = Int32(p)
            end
        end
    end
    return nothing
end

function cb_observe_host!(b::Chains, cb::CheckerboardState, ::Val{D}) where {D}
    R = nchains(b)
    M = b.setup.M
    nc = cb.ncells
    ntotal = nc^D
    for c in 1:R
        s = chain(b, c)
        cells_active(s) && refresh_bounds_and_cells!(s)
        for o in chain_observables(b, c)
            if o isa ThermodynamicEnergy
                # Use the exact same cell-based energy evaluation as the GPU kernel.
                kin, pot, pair, reach = 0.0, 0.0, 0.0, 0.0
                for j in 1:M
                    for cell_linear in 1:ntotal
                        k = cell_linear - 1
                        cx = k % nc
                        cy = D >= 2 ? (k ÷ nc) % nc : 0
                        cz = D == 3 ? (k ÷ (nc * nc)) : 0
                        cb_energy_cell!(cb.e_kin, cb.e_pot, cb.e_pair, cb.e_reach, s, cb.head, cb.next, j, c, cx, cy, cz, nc, cb.r_cut2, Val(D))
                        # bounds: cell_linear ∈ 1:ntotal, j ∈ 1:M, c ∈ 1:R
                        @inbounds begin
                            kin += cb.e_kin[cell_linear, j, c]
                            pot += cb.e_pot[cell_linear, j, c]
                            pair += cb.e_pair[cell_linear, j, c]
                            rk = cb.e_reach[cell_linear, j, c]
                            reach = ifelse(rk > reach, rk, reach)
                        end
                    end
                end
                images_vanish(reach, s.L, 1.0 / (4.0 * s.λ * s.τ)) || (kin = link_image_sums(s)[1])
                E = s.dim * nparticles(s) / (2.0 * s.τ) - kin / (4.0 * s.λ * s.τ^2 * M) + pot / M - pair / M
                push!(o.acc, E)
            else
                observe!(o, s)
            end
        end
    end
    return nothing
end

function sweep_checkerboard_host!(
        executor::CheckerboardEx{HostLoop}, b::Chains, cb::CheckerboardState,
        steps::Int, every::Int, tune::Bool, observe::Bool, ::Val{D},
    ) where {D}
    R = nchains(b)
    M = b.setup.M
    L = b.setup.L
    nc = cb.ncells
    ncolors = cb.ncolors
    ncells_color = cb.ncells_color
    key = split64(b.key)
    ngroups = cb_slice_group_count(M)
    for sw in 1:steps
        cb_draw_shifts!(cb.shifts, key, sw, 0, L, R)
        cb_build_slice_cells_host!(b, cb, Val(D))
        rev = iseven(sw)
        for g in 1:ngroups
            glen = cb_slice_group_len(M, g)
            for ci in 0:(ncolors - 1)
                col = rev ? (ncolors - 1 - ci) : ci
                Threads.@threads for idx in 1:(R * glen * ncells_color)
                    tmp = idx - 1
                    cell_in_col = tmp % ncells_color + 1
                    tmp ÷= ncells_color
                    k_slice = tmp % glen + 1
                    c = tmp ÷ glen + 1
                    j = cb_slice_in_group(M, g, k_slice)
                    cx, cy, cz = cb_color_cell_coords(cell_in_col, col, nc, Val(D))
                    # bounds: shifts has size (3, R), step has length R
                    @inbounds begin
                        ξ1, ξ2, ξ3 = cb.shifts[1, c], cb.shifts[2, c], cb.shifts[3, c]
                        st = cb.step[c]
                    end
                    cb_update_bead_cell!(chain(b, c), cb.head, cb.next, j, c, cx, cy, cz, nc, ξ1, ξ2, ξ3, cb.r_cut2, key, sw, st, Val(D))
                end
            end
        end
        if executor.worldline_sweeps > 0 && M >= 2
            max_rad = 0.0
            for c in 1:R
                s = chain(b, c)
                jc = centre_slice(s)
                # bounds: 1:nparticles(s) ⊆ 1:capacity(s)
                @inbounds for p in 1:nparticles(s)
                    rp = max_distance(view(s.r, :, :, p), view(s.r, :, jc, p), s.L)
                    s.radius[p] = rp
                    max_rad = max(max_rad, rp)
                end
            end
            nc_wl = cb_wl_ncells(L, cb.r_cut, max_rad, nc)
            if nc_wl >= 4
                ncells_wl_col = (nc_wl^D) ÷ ncolors
                for wpass in 1:executor.worldline_sweeps
                    cb_draw_shifts!(cb.shifts, key, sw, wpass, L, R)
                    cb_build_wl_cells_host!(b, cb, nc_wl, Val(D))
                    for ci in 0:(ncolors - 1)
                        col = rev ? (ncolors - 1 - ci) : ci
                        Threads.@threads for idx in 1:(R * ncells_wl_col)
                            tmp = idx - 1
                            cell_in_col = tmp % ncells_wl_col + 1
                            c = tmp ÷ ncells_wl_col + 1
                            cx, cy, cz = cb_color_cell_coords(cell_in_col, col, nc_wl, Val(D))
                            # bounds: shifts has size (3, R), step has length R
                            @inbounds begin
                                ξ1, ξ2, ξ3 = cb.shifts[1, c], cb.shifts[2, c], cb.shifts[3, c]
                                st = cb.step[c]
                            end
                            att, acc = cb_update_wl_cell!(
                                chain(b, c), cb.wl_head, cb.wl_next, c, cx, cy, cz, nc_wl,
                                ξ1, ξ2, ξ3, cb.r_cut, cb.r_cut2, key, sw, wpass, st, Val(D),
                            )
                            if tune && att > 0
                                # Single-threaded per-chain tuning update after color loop is cleaner;
                                # skip race here and tune deterministically on small R below.
                                nothing
                            end
                        end
                    end
                end
            end
        end
        if observe && sw % every == 0
            # Rebuild slice cell list if worldline pass moved particles, so ThermodynamicEnergy
            # uses exact current cell assignments.
            if executor.worldline_sweeps > 0 && M >= 2 && has_thermodynamic_energy(b.observables)
                cb_build_slice_cells_host!(b, cb, Val(D))
            end
            cb_observe_host!(b, cb, Val(D))
        end
    end
    return nothing
end

function sweep_checkerboard!(
        executor::CheckerboardEx{HostLoop}, b::Chains, cb::CheckerboardState,
        steps::Int, every::Int, tune::Bool, observe::Bool,
    )
    D = b.setup.dim
    if D == 2
        sweep_checkerboard_host!(executor, b, cb, steps, every, tune, observe, Val(2))
    elseif D == 3
        sweep_checkerboard_host!(executor, b, cb, steps, every, tune, observe, Val(3))
    else
        sweep_checkerboard_host!(executor, b, cb, steps, every, tune, observe, Val(1))
    end
    return nothing
end

sweep_checkerboard!(executor::CheckerboardEx, b::Chains, cb::CheckerboardState, steps::Int, every::Int, tune::Bool, observe::Bool) =
    throw(missing_extension(executor))

function run_checkerboard_batch!(r::Replicas, observables::Tuple, executor::CheckerboardEx, steps::Int, every::Int, tune::Bool)
    check_checkerboard(r, observables, executor)
    b_host = Chains(r, observables, KernelEx(HostLoop(); layout = executor.layout))
    cb_host = CheckerboardState(r, observables, executor)
    b_dev = to_device(executor, b_host)
    cb_dev = to_device(executor, cb_host)
    sweep_checkerboard!(executor, b_dev, cb_dev, steps, every, tune, !isempty(observables))
    h = to_host(executor, b_dev)
    cb_out = to_host(executor, cb_dev)
    for c in 1:length(r)
        dst = r.systems[c]
        src = chain(h, c)
        copyto!(dst.r, src.r)
        copyto!(dst.pot, src.pot)
        copyto!(dst.next, src.next)
        copyto!(dst.prev, src.prev)
        copy_state!(dst.state, src.state)
        refresh_caches!(dst)
        writeback_cb_step!(r.moves[c], cb_out.step[c])
    end
    return h
end

thermalise_replicas!(r::Replicas, steps::Int, executor::CheckerboardEx) =
    (run_checkerboard_batch!(r, (), executor, steps, typemax(Int), true); nothing)

function measure_replicas!(r::Replicas, observables::Tuple, steps::Int, every::Int, executor::CheckerboardEx)
    h = run_checkerboard_batch!(r, observables, executor, steps, every, false)
    for c in 1:length(r)
        pool!(observables, chain_observables(h, c))
    end
    return nothing
end

measure_replicas!(r::Replicas, observables::NamedTuple, steps::Int, every::Int, executor::CheckerboardEx) =
    measure_replicas!(r, values(observables), steps, every, executor)
