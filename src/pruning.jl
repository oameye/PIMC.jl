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
window_radius(s::System, centre::AbstractVector{Float64}, m::Int, window::Matrix{Float64}) =
    max_distance(view(window, :, 1:(m + 1)), centre, s.L)

# The windows a move marks: one (a regrown gap, or the links a worm removes), an old and a
# new one (Reshape, Swap), or two of each (Permute). A system that does not prune keeps the
# identity list and sets its length to N. The radius is computed after that check, so such a
# system does not measure its windows.
function mark_near!(s::System, centre::AbstractVector{Float64}, m::Int, a::Matrix{Float64})
    pruned(s) || return mark_all!(s)
    return mark_within!(s, centre, window_radius(s, centre, m, a))
end
function mark_near!(s::System, centre::AbstractVector{Float64}, m::Int, a::Matrix{Float64}, b::Matrix{Float64})
    pruned(s) || return mark_all!(s)
    return mark_within!(s, centre, max(window_radius(s, centre, m, a), window_radius(s, centre, m, b)))
end
function mark_near!(
        s::System, centre::AbstractVector{Float64}, m::Int,
        a::Matrix{Float64}, b::Matrix{Float64}, c::Matrix{Float64}, d::Matrix{Float64},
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
    n = 0
    # bounds: q ∈ 1:N, jc = (M + 1) ÷ 2 ∈ 1:M and n ≤ q, System shape invariant
    @inbounds for q in 1:N
        gap = torus_distance(s, centre, view(s.r, :, jc, q)) - R - s.radius[q]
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

@inline function insertion_sort!(a::Vector{Int}, n::Int)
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

@inline function visit_cell!(s::System, idx::Int, centre::AbstractVector{Float64}, R::Float64, jc::Int, n::Int)
    cl = s.cells
    near = s.work.near
    # bounds: idx ∈ 1:ncells^dim (from wrap_cell), every particle q in the cell list lies in
    # 1:N ⊆ 1:capacity, and each present particle appears in at most one cell so n ≤ N
    @inbounds begin
        q = cl.head[idx]
        while q != 0
            gap = torus_distance(s, centre, view(s.r, :, jc, q)) - R - s.radius[q]
            if !beyond_range(s, gap)
                n += 1
                near[n] = q
            end
            q = cl.next[q]
        end
    end
    return n
end

function mark_within_cells!(s::System, centre::AbstractVector{Float64}, R::Float64, k::Int)
    cl = s.cells
    nc, inv_c, halfL = cl.ncells, cl.inv_cell, s.L / 2
    jc = centre_slice(s)
    n = 0
    checkbounds(centre, 1:s.dim)
    # bounds: centre has s.dim entries by the check above, s.dim ∈ 1:3 when cells_active(s),
    # and wrap_cell keeps every cell coordinate in 0:(nc - 1) since 2k + 1 < nc
    @inbounds if s.dim == 1
        cx0 = cell_coord(centre[1], halfL, inv_c, nc)
        for dx in -k:k
            wx = wrap_cell(cx0 + dx, nc)
            n = visit_cell!(s, wx + 1, centre, R, jc, n)
        end
    elseif s.dim == 2
        cx0 = cell_coord(centre[1], halfL, inv_c, nc)
        cy0 = cell_coord(centre[2], halfL, inv_c, nc)
        for dy in -k:k
            wy = wrap_cell(cy0 + dy, nc)
            base = nc * wy + 1
            for dx in -k:k
                wx = wrap_cell(cx0 + dx, nc)
                n = visit_cell!(s, wx + base, centre, R, jc, n)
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
                    n = visit_cell!(s, wx + base, centre, R, jc, n)
                end
            end
        end
    end
    n > 1 && insertion_sort!(s.work.near, n)
    s.work.nnear[] = n
    return nothing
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
