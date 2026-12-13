# Pair pruning. Every bead of worldline p lies within torus distance radius[p] of its centre
# bead (maintained by refresh_bounds! in system.jl). By the triangle inequality on the torus,
# two bead sets whose centres are farther apart than the sum of their radii plus the
# interaction range have no pair within range. Every link of p against q then starts out of
# range (the link from slice M ends on the next particle of the permutation, which the bounds
# do not cover, but its start is bounded), so by the interaction_range contract (zero when
# either end is beyond R) its pair action is exactly zero and can be skipped.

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

"""
Bound on the change of the torus distance between two beads that one common shift of at most
`step` per coordinate moves. `wrap(x + δ, L)` with |x| ≤ L/2 and |δ| ≤ step rounds each
coordinate by at most 1.5 units in the last place of L + step: half a unit for x + δ, half for
the period L k it subtracts (|L k| ≤ L + step, and the difference is then exact), half for
the period it may add back. The separation of two shifted beads changes by at most 3√dim of
them. The bound holds for every step `Displace` accepts, also before `tune!` clamps it to L/2.
"""
shift_rounding(s::System, step::Float64) = 4 * sqrt(s.dim) * eps(s.L + step)

"""Largest torus distance from `centre` to the first `m + 1` columns of `window`."""
window_radius(s::System, centre::AbstractVector{Float64}, m::Int, window::AbstractMatrix{Float64}) =
    max_distance(view(window, :, 1:(m + 1)), centre, s.L)

# The windows a move marks: one (a regrown gap, or the links a worm removes), an old and a
# new one (Reshape, Swap), or two of each (Permute). A system that does not prune keeps the
# identity list and sets its length to N. The radius is computed after that check, so such a
# system does not measure its windows.
function mark_near!(s::System, centre::AbstractVector{Float64}, m::Int, a::AbstractMatrix{Float64})
    pruned(s) || return mark_all!(s)
    return mark_within!(s, centre, window_radius(s, centre, m, a))
end
function mark_near!(s::System, centre::AbstractVector{Float64}, m::Int, a::AbstractMatrix{Float64}, b::AbstractMatrix{Float64})
    pruned(s) || return mark_all!(s)
    return mark_within!(s, centre, max(window_radius(s, centre, m, a), window_radius(s, centre, m, b)))
end
function mark_near!(
        s::System, centre::AbstractVector{Float64}, m::Int,
        a::AbstractMatrix{Float64}, b::AbstractMatrix{Float64}, c::AbstractMatrix{Float64}, d::AbstractMatrix{Float64},
    )
    pruned(s) || return mark_all!(s)
    R = max(window_radius(s, centre, m, a), window_radius(s, centre, m, b), window_radius(s, centre, m, c), window_radius(s, centre, m, d))
    return mark_within!(s, centre, R)
end

"""Every particle is near: `work.near` holds the identity when pairs are not pruned."""
function mark_all!(s::System)
    s.work.nnear[] = nparticles(s)
    return nothing
end

"""
List in `s.work.near`, in ascending order, the particles that may interact with a window of
beads that lies within distance `R` of `centre`, old and new positions included. Every pair
action that a move reads or writes for a particle outside the list is an exact zero, so the
moves sum over the list and `commit_pairs!` writes it alone: the sums keep the order and the
nonzero terms of a scan over all particles, and are bit-identical to it.
"""
function mark_within!(s::System, centre::AbstractVector{Float64}, R::Float64)
    N = nparticles(s)
    if N == 0
        s.work.nnear[] = 0
        return nothing
    end
    if cells_active(s)
        cl = s.cells
        nc = cl.ncells
        D = R + interaction_range(s.interaction) * (1 + 1.0e-9) + cl.max_radius[]
        if D * cl.inv_cell < nc / 2
            k = floor(Int, D * cl.inv_cell * (1 + 1.0e-9)) + 1
            span = 2k + 1
            if span < nc && 4 * span^s.dim <= length(cl.head)
                return mark_within_cells!(s, centre, R, k)
            end
        end
    end
    jc = centre_slice(s)
    rr_buf = s.work.pair_rr
    slice_squared_distances!(rr_buf, centre, s.r, jc, s.L, N, s.dim)
    n = 0
    # bounds: q ∈ 1:N, rr_buf filled over 1:N, and n ≤ q, System shape invariant
    @inbounds for q in 1:N
        gap = sqrt(rr_buf[q]) - R - s.radius[q]
        beyond_range(s, gap) && continue
        n += 1
        s.work.near[n] = q
    end
    s.work.nnear[] = n
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Linked cell list over worldline centre beads (1 to 3 dimensions).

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

@inline function insertion_sort!(a::AbstractVector{Int}, n::Int)
    checkbounds(a, 1:n)
    @inbounds for i in 2:n # bounds: checkbounds above
        key = a[i]
        j = i - 1
        while j >= 1 && a[j] > key
            a[j + 1] = a[j]
            j -= 1
        end
        a[j + 1] = key
    end
    return nothing
end

@inline function visit_cell!(
        s::System, idx::Int, centre::AbstractVector{Float64}, R::Float64, jc::Int, invL::Float64, n::Int, ::Val{D},
    ) where {D}
    cl = s.cells
    near = s.work.near
    L = s.L
    # bounds: idx ∈ 1:ncells^dim (from wrap_cell), every particle q in the cell list lies in
    # 1:N ⊆ 1:capacity, centre has D entries, and each present particle appears in at most one cell so n ≤ N
    @inbounds begin
        q = cl.head[idx]
        if D == 3
            cx, cy, cz = centre[1], centre[2], centre[3]
            while q != 0
                dx = min_image_inv(cx - s.r[1, jc, q], L, invL)
                dy = min_image_inv(cy - s.r[2, jc, q], L, invL)
                dz = min_image_inv(cz - s.r[3, jc, q], L, invL)
                gap = sqrt((dx * dx + dy * dy) + dz * dz) - R - s.radius[q]
                if !beyond_range(s, gap)
                    n += 1
                    near[n] = q
                end
                q = cl.next[q]
            end
        elseif D == 2
            cx, cy = centre[1], centre[2]
            while q != 0
                dx = min_image_inv(cx - s.r[1, jc, q], L, invL)
                dy = min_image_inv(cy - s.r[2, jc, q], L, invL)
                gap = sqrt(dx * dx + dy * dy) - R - s.radius[q]
                if !beyond_range(s, gap)
                    n += 1
                    near[n] = q
                end
                q = cl.next[q]
            end
        else
            cx = centre[1]
            while q != 0
                dx = min_image_inv(cx - s.r[1, jc, q], L, invL)
                gap = abs(dx) - R - s.radius[q]
                if !beyond_range(s, gap)
                    n += 1
                    near[n] = q
                end
                q = cl.next[q]
            end
        end
    end
    return n
end

function mark_within_cells!(s::System, centre::AbstractVector{Float64}, R::Float64, k::Int)
    cl = s.cells
    nc, inv_c, halfL, invL = cl.ncells, cl.inv_cell, s.L / 2, inv(s.L)
    jc = centre_slice(s)
    n = 0
    checkbounds(centre, 1:s.dim)
    # bounds: centre has s.dim entries by the check above, s.dim ∈ 1:3 when cells_active(s),
    # and wrap_cell keeps every cell coordinate in 0:(nc - 1) since 2k + 1 < nc
    @inbounds if s.dim == 1
        cx0 = cell_coord(centre[1], halfL, inv_c, nc)
        for dx in -k:k
            wx = wrap_cell(cx0 + dx, nc)
            n = visit_cell!(s, wx + 1, centre, R, jc, invL, n, Val(1))
        end
    elseif s.dim == 2
        cx0 = cell_coord(centre[1], halfL, inv_c, nc)
        cy0 = cell_coord(centre[2], halfL, inv_c, nc)
        for dy in -k:k
            wy = wrap_cell(cy0 + dy, nc)
            base = nc * wy + 1
            for dx in -k:k
                wx = wrap_cell(cx0 + dx, nc)
                n = visit_cell!(s, wx + base, centre, R, jc, invL, n, Val(2))
            end
        end
    else
        cx0 = cell_coord(centre[1], halfL, inv_c, nc)
        cy0 = cell_coord(centre[2], halfL, inv_c, nc)
        cz0 = cell_coord(centre[3], halfL, inv_c, nc)
        for dz in -k:k
            wz = wrap_cell(cz0 + dz, nc)
            for dy in -k:k
                wy = wrap_cell(cy0 + dy, nc)
                base = nc * (wy + nc * wz) + 1
                for dx in -k:k
                    wx = wrap_cell(cx0 + dx, nc)
                    n = visit_cell!(s, wx + base, centre, R, jc, invL, n, Val(3))
                end
            end
        end
    end
    n > 1 && insertion_sort!(s.work.near, n)
    s.work.nnear[] = n
    return nothing
end

@inline function visit_pair_cell!(
        s::System, idx::Int, p::Int, centre::AbstractVector{Float64}, R_pad::Float64, jc::Int, invL::Float64, n::Int, ::Val{D},
    ) where {D}
    cl = s.cells
    near = s.work.near
    L = s.L
    # bounds: idx ∈ 1:ncells^dim (from wrap_cell), every particle q in the cell list lies in
    # 1:N ⊆ 1:capacity, centre has D entries, and each present particle appears in at most one cell so n ≤ N
    @inbounds begin
        q = cl.head[idx]
        if D == 3
            cx, cy, cz = centre[1], centre[2], centre[3]
            while q != 0
                if q > p
                    dx = min_image_inv(cx - s.r[1, jc, q], L, invL)
                    dy = min_image_inv(cy - s.r[2, jc, q], L, invL)
                    dz = min_image_inv(cz - s.r[3, jc, q], L, invL)
                    if sqrt((dx * dx + dy * dy) + dz * dz) <= R_pad + s.radius[q]
                        n += 1
                        near[n] = q
                    end
                end
                q = cl.next[q]
            end
        elseif D == 2
            cx, cy = centre[1], centre[2]
            while q != 0
                if q > p
                    dx = min_image_inv(cx - s.r[1, jc, q], L, invL)
                    dy = min_image_inv(cy - s.r[2, jc, q], L, invL)
                    if sqrt(dx * dx + dy * dy) <= R_pad + s.radius[q]
                        n += 1
                        near[n] = q
                    end
                end
                q = cl.next[q]
            end
        else
            cx = centre[1]
            while q != 0
                if q > p
                    dx = min_image_inv(cx - s.r[1, jc, q], L, invL)
                    if abs(dx) <= R_pad + s.radius[q]
                        n += 1
                        near[n] = q
                    end
                end
                q = cl.next[q]
            end
        end
    end
    return n
end

"""
Collect into `s.work.near[1:n]` every particle `q > p` whose worldline can have a bead within
torus distance `rmax` of a bead of particle `p` on any slice, returning `n`.
"""
function collect_pairs_within_cells!(s::System, p::Int, rmax::Float64, k::Int)
    cl = s.cells
    nc, inv_c, halfL, invL = cl.ncells, cl.inv_cell, s.L / 2, inv(s.L)
    jc = centre_slice(s)
    centre = view(s.r, :, jc, p)
    R_pad = rmax * (1 + 1.0e-9) + @inbounds(s.radius[p]) # bounds: p ∈ 1:N
    n = 0
    # bounds: centre has s.dim entries (System shape invariant), s.dim ∈ 1:3 when cells_active(s),
    # and wrap_cell keeps every cell coordinate in 0:(nc - 1) since 2k + 1 < nc
    @inbounds if s.dim == 1
        cx0 = cell_coord(centre[1], halfL, inv_c, nc)
        for dx in -k:k
            wx = wrap_cell(cx0 + dx, nc)
            n = visit_pair_cell!(s, wx + 1, p, centre, R_pad, jc, invL, n, Val(1))
        end
    elseif s.dim == 2
        cx0 = cell_coord(centre[1], halfL, inv_c, nc)
        cy0 = cell_coord(centre[2], halfL, inv_c, nc)
        for dy in -k:k
            wy = wrap_cell(cy0 + dy, nc)
            base = nc * wy + 1
            for dx in -k:k
                wx = wrap_cell(cx0 + dx, nc)
                n = visit_pair_cell!(s, wx + base, p, centre, R_pad, jc, invL, n, Val(2))
            end
        end
    else
        cx0 = cell_coord(centre[1], halfL, inv_c, nc)
        cy0 = cell_coord(centre[2], halfL, inv_c, nc)
        cz0 = cell_coord(centre[3], halfL, inv_c, nc)
        for dz in -k:k
            wz = wrap_cell(cz0 + dz, nc)
            for dy in -k:k
                wy = wrap_cell(cy0 + dy, nc)
                base = nc * (wy + nc * wz) + 1
                for dx in -k:k
                    wx = wrap_cell(cx0 + dx, nc)
                    n = visit_pair_cell!(s, wx + base, p, centre, R_pad, jc, invL, n, Val(3))
                end
            end
        end
    end
    return n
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
# Cell-list-guided candidate selection for Swap (ADR 0100).

# Cutoff radius in units of σ = √(2λt) for Swap partner selection when the cell list is active:
# at 6σ the free propagator exp(-r²/(4λt)) = exp(-18) ≈ 1.5e-8.
const SWAP_CUTOFF_SIGMA = 6.0

@inline swap_cutoff(s::System, t::Float64) = SWAP_CUTOFF_SIGMA * sqrt(2 * s.λ * t)

# Static predicate (independent of particle positions and max_radius) deciding whether Swap
# restricts its partner set to d_torus(origin, α_k) ≤ R_swap. Because it depends only on static
# grid and move parameters, forward and reverse configurations always agree on the candidate
# set definition, preserving exact detailed balance.
function swap_uses_cutoff(s::System, R_swap::Float64)
    cells_active(s) || return false
    cl = s.cells
    k_min = floor(Int, R_swap * cl.inv_cell) + 1
    span_min = 2 * k_min + 1
    return span_min < cl.ncells && 4 * span_min^s.dim <= length(cl.head)
end

@inline function visit_swap_cell!(
        s::System, idx::Int, origin::AbstractVector{Float64}, slice_α::Int, wrap_slice::Bool,
        t::Float64, R_sq::Float64, skip1::Int, skip2::Int, n::Int,
    )
    cl = s.cells
    near = s.work.near
    logw = s.work.logweights
    # bounds: idx ∈ 1:ncells^dim (from wrap_cell), every particle q in the cell list lies in
    # 1:N ⊆ 1:capacity, slice_α ∈ 1:M, and each present particle appears in at most one cell so
    # n ≤ N (with n0 = 0 skipping 1 particle, or n0 = 1 skipping 2 particles)
    @inbounds begin
        q = cl.head[idx]
        while q != 0
            k = wrap_slice ? s.prev[q] : q
            if k != skip1 && k != skip2
                xα = view(s.r, :, slice_α, q)
                if squared_distance(origin, xα, s.L) <= R_sq
                    n += 1
                    near[n] = k
                    logw[n] = free_log_propagator(s, origin, xα, t)
                end
            end
            q = cl.next[q]
        end
    end
    return n
end

"""
Collect into `s.work.near[(n0 + 1):n]` and `s.work.logweights[(n0 + 1):n]` every particle
`k ∉ {skip1, skip2}` whose bead `α_k = chain_end(s, k, jm)` lies within torus distance `R_swap`
of `origin`, returning the new count `n`. Uses the linked cell list when the conservative
neighborhood covers at most 25% of the grid, and falls back to a filtered scan over `1:N`
producing the exact same candidate set otherwise.
"""
function collect_swap_candidates!(
        s::System, origin::AbstractVector{Float64}, jm::Int, t::Float64, R_swap::Float64,
        skip1::Int, skip2::Int, n0::Int,
    )
    wrap_slice = jm > s.M
    slice_α = wrap_slice ? jm - s.M : jm
    R_sq = R_swap * R_swap
    cl = s.cells
    nc, inv_c, halfL = cl.ncells, cl.inv_cell, s.L / 2
    n = n0
    checkbounds(origin, 1:s.dim)
    checkbounds(s.r, :, slice_α, :)
    D = R_swap * (1 + 1.0e-9) + cl.max_radius[]
    k = D * inv_c < nc / 2 ? floor(Int, D * inv_c * (1 + 1.0e-9)) + 1 : nc
    span = 2k + 1
    if span < nc && 4 * span^s.dim <= length(cl.head)
        # bounds: origin has s.dim entries by checkbounds above, s.dim ∈ 1:3 when cells_active(s),
        # and wrap_cell keeps every cell coordinate in 0:(nc - 1) since 2k + 1 < nc
        @inbounds if s.dim == 1
            cx0 = cell_coord(origin[1], halfL, inv_c, nc)
            for dx in -k:k
                wx = wrap_cell(cx0 + dx, nc)
                n = visit_swap_cell!(s, wx + 1, origin, slice_α, wrap_slice, t, R_sq, skip1, skip2, n)
            end
        elseif s.dim == 2
            cx0 = cell_coord(origin[1], halfL, inv_c, nc)
            cy0 = cell_coord(origin[2], halfL, inv_c, nc)
            for dy in -k:k
                wy = wrap_cell(cy0 + dy, nc)
                base = nc * wy + 1
                for dx in -k:k
                    wx = wrap_cell(cx0 + dx, nc)
                    n = visit_swap_cell!(s, wx + base, origin, slice_α, wrap_slice, t, R_sq, skip1, skip2, n)
                end
            end
        else
            cx0 = cell_coord(origin[1], halfL, inv_c, nc)
            cy0 = cell_coord(origin[2], halfL, inv_c, nc)
            cz0 = cell_coord(origin[3], halfL, inv_c, nc)
            for dz in -k:k
                wz = wrap_cell(cz0 + dz, nc)
                for dy in -k:k
                    wy = wrap_cell(cy0 + dy, nc)
                    base = nc * (wy + nc * wz) + 1
                    for dx in -k:k
                        wx = wrap_cell(cx0 + dx, nc)
                        n = visit_swap_cell!(s, wx + base, origin, slice_α, wrap_slice, t, R_sq, skip1, skip2, n)
                    end
                end
            end
        end
        return n
    end
    near = s.work.near
    logw = s.work.logweights
    # bounds: q ∈ 1:N ⊆ 1:capacity, slice_α checked above, and n ≤ N
    @inbounds for q in 1:nparticles(s)
        cand = wrap_slice ? s.prev[q] : q
        if cand != skip1 && cand != skip2
            xα = view(s.r, :, slice_α, q)
            if squared_distance(origin, xα, s.L) <= R_sq
                n += 1
                near[n] = cand
                logw[n] = free_log_propagator(s, origin, xα, t)
            end
        end
    end
    return n
end
