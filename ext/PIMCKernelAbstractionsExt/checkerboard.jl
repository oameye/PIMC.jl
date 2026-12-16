# ---------------------------------------------------------------------------------------------
# Checkerboard spatial domain decomposition kernels (CheckerboardEx).

PathIntegralMonteCarlo.to_device(executor::CheckerboardEx{<:Backend}, b::Chains) = adapt(executor.backend, b)
PathIntegralMonteCarlo.to_host(::CheckerboardEx{<:Backend}, b::Chains) = adapt(Array, b)
PathIntegralMonteCarlo.to_device(executor::CheckerboardEx{<:Backend}, cb::PathIntegralMonteCarlo.CheckerboardState) = adapt(executor.backend, cb)
PathIntegralMonteCarlo.to_host(::CheckerboardEx{<:Backend}, cb::PathIntegralMonteCarlo.CheckerboardState) = adapt(Array, cb)

@kernel function cb_draw_shifts_kernel!(shifts, stream::PathIntegralMonteCarlo.SweepStream, pass_tag::Int, L::Float64)
    c = @index(Global, Linear)
    s1, s2, s3 = PathIntegralMonteCarlo.cb_shift_vec(stream, pass_tag, c, L)
    # bounds: shifts has size (3, R) and c ∈ 1:R
    @inbounds begin
        shifts[1, c] = s1
        shifts[2, c] = s2
        shifts[3, c] = s3
    end
end

@kernel function cb_assign_slice_cells_kernel!(b, cb, N::Int, M::Int, ::Val{D}) where {D}
    idx = @index(Global, Linear)
    tmp = idx - 1
    p = tmp % N + 1
    tmp ÷= N
    j = tmp % M + 1
    c = tmp ÷ M + 1
    s = PathIntegralMonteCarlo.chain(b, c)
    L = s.L
    halfL = 0.5 * L
    nc = cb.ncells
    inv_cell = nc / L
    # bounds: p ∈ 1:N, j ∈ 1:M, c ∈ 1:R on CheckerboardState and System.r
    @inbounds begin
        cx = PathIntegralMonteCarlo.cb_cell_coord(s.r[1, j, p], cb.shifts[1, c], halfL, L, inv_cell, nc)
        cy = D >= 2 ? PathIntegralMonteCarlo.cb_cell_coord(s.r[2, j, p], cb.shifts[2, c], halfL, L, inv_cell, nc) : 0
        cz = D == 3 ? PathIntegralMonteCarlo.cb_cell_coord(s.r[3, j, p], cb.shifts[3, c], halfL, L, inv_cell, nc) : 0
        cb.cell_of[p, j, c] = Int32(PathIntegralMonteCarlo.cb_linear_cell(cx, cy, cz, nc, Val(D)))
    end
end

@kernel function cb_link_slice_cells_kernel!(cb, N::Int, M::Int)
    idx = @index(Global, Linear)
    tmp = idx - 1
    j = tmp % M + 1
    c = tmp ÷ M + 1
    # bounds: cell_of ∈ 1:nc^D, p ∈ 1:N, j ∈ 1:M, c ∈ 1:R
    @inbounds for p in 1:N
        cell = Int(cb.cell_of[p, j, c])
        cb.next[p, j, c] = cb.head[cell, j, c]
        cb.head[cell, j, c] = Int32(p)
    end
end

@kernel function cb_bead_color_kernel!(
        b, cb, g::Int, glen::Int, col::Int, stream::PathIntegralMonteCarlo.SweepStream, tune::Bool, ::Val{D},
    ) where {D}
    idx = @index(Global, Linear)
    ncells_color = cb.ncells_color
    tmp = idx - 1
    cell_in_col = tmp % ncells_color + 1
    tmp ÷= ncells_color
    k_slice = tmp % glen + 1
    c = tmp ÷ glen + 1
    s = PathIntegralMonteCarlo.chain(b, c)
    j = PathIntegralMonteCarlo.cb_slice_in_group(s.M, g, k_slice)
    grid = PathIntegralMonteCarlo.CheckerboardGrid{D}(cb)
    cell = PathIntegralMonteCarlo.cb_color_cell(cell_in_col, col, grid.ncells, Val(D))
    # bounds: shifts has size (3, R), step has length R, c ∈ 1:R
    @inbounds begin
        ξ = PathIntegralMonteCarlo.cb_load_shift(cb.shifts, c)
        st = cb.step[c]
    end
    att, acc = PathIntegralMonteCarlo.cb_update_bead_cell!(
        s, cb.head, cb.next, j, c, cell, grid, ξ, stream, st,
    )
    if tune && s.M == 1
        # bounds: cell_in_col ∈ 1:ncells_color, c ∈ 1:R; when M == 1, glen == 1 so (cell_in_col, c) is unique
        @inbounds begin
            cb.tune_att[cell_in_col, c] += Int32(att)
            cb.tune_acc[cell_in_col, c] += Int32(acc)
        end
    end
end

@kernel function cb_refresh_radii_kernel!(b, N::Int)
    idx = @index(Global, Linear)
    tmp = idx - 1
    p = tmp % N + 1
    c = tmp ÷ N + 1
    s = PathIntegralMonteCarlo.chain(b, c)
    jc = PathIntegralMonteCarlo.centre_slice(s)
    # bounds: p ∈ 1:N on s.radius and s.r
    @inbounds s.radius[p] = PathIntegralMonteCarlo.max_distance(view(s.r, :, :, p), view(s.r, :, jc, p), s.L)
end

@kernel function cb_max_radius_kernel!(b, cb, N::Int)
    c = @index(Global, Linear)
    s = PathIntegralMonteCarlo.chain(b, c)
    m = 0.0
    # bounds: p ∈ 1:N on s.radius, c ∈ 1:R on cb.max_radius
    @inbounds begin
        for p in 1:N
            rp = s.radius[p]
            m = ifelse(rp > m, rp, m)
        end
        cb.max_radius[c] = m
    end
end

@kernel function cb_assign_wl_cells_kernel!(b, cb, N::Int, ::Val{D}) where {D}
    idx = @index(Global, Linear)
    tmp = idx - 1
    p = tmp % N + 1
    c = tmp ÷ N + 1
    s = PathIntegralMonteCarlo.chain(b, c)
    L = s.L
    @inbounds max_rad = cb.max_radius[c] # bounds: c ∈ 1:R on cb.max_radius
    nc_wl = PathIntegralMonteCarlo.cb_wl_ncells(L, cb.r_cut, max_rad, cb.ncells)
    if nc_wl >= 4
        halfL = 0.5 * L
        inv_cell = nc_wl / L
        jc = PathIntegralMonteCarlo.centre_slice(s)
        # bounds: p ∈ 1:N, c ∈ 1:R, jc ∈ 1:M
        @inbounds begin
            cx = PathIntegralMonteCarlo.cb_cell_coord(s.r[1, jc, p], cb.shifts[1, c], halfL, L, inv_cell, nc_wl)
            cy = D >= 2 ? PathIntegralMonteCarlo.cb_cell_coord(s.r[2, jc, p], cb.shifts[2, c], halfL, L, inv_cell, nc_wl) : 0
            cz = D == 3 ? PathIntegralMonteCarlo.cb_cell_coord(s.r[3, jc, p], cb.shifts[3, c], halfL, L, inv_cell, nc_wl) : 0
            cb.wl_cell_of[p, c] = Int32(PathIntegralMonteCarlo.cb_linear_cell(cx, cy, cz, nc_wl, Val(D)))
        end
    end
end

@kernel function cb_link_wl_cells_kernel!(cb, N::Int, L::Float64, ::Val{D}) where {D}
    c = @index(Global, Linear)
    @inbounds max_rad = cb.max_radius[c] # bounds: c ∈ 1:R on cb.max_radius
    nc_wl = PathIntegralMonteCarlo.cb_wl_ncells(L, cb.r_cut, max_rad, cb.ncells)
    if nc_wl >= 4
        ntotal = nc_wl^D
        # bounds: ntotal <= cb.ncells^D == size(wl_head, 1), p ∈ 1:N, c ∈ 1:R
        @inbounds begin
            for i in 1:ntotal
                cb.wl_head[i, c] = Int32(0)
            end
            for p in 1:N
                cell = Int(cb.wl_cell_of[p, c])
                cb.wl_next[p, c] = cb.wl_head[cell, c]
                cb.wl_head[cell, c] = Int32(p)
            end
        end
    end
end

@kernel function cb_wl_color_kernel!(
        b, cb, col::Int,
        stream::PathIntegralMonteCarlo.SweepStream, pass_idx::Int, tune::Bool, ::Val{D},
    ) where {D}
    idx = @index(Global, Linear)
    tmp = idx - 1
    ncells_color = cb.ncells_color
    cell_in_col = tmp % ncells_color + 1
    c = tmp ÷ ncells_color + 1
    s = PathIntegralMonteCarlo.chain(b, c)
    @inbounds max_rad = cb.max_radius[c] # bounds: c ∈ 1:R on cb.max_radius
    nc_wl = PathIntegralMonteCarlo.cb_wl_ncells(s.L, cb.r_cut, max_rad, cb.ncells)
    if nc_wl >= 4
        ncells_wl_col = (nc_wl^D) ÷ cb.ncolors
        if cell_in_col <= ncells_wl_col
            wl_grid = PathIntegralMonteCarlo.CheckerboardGrid{D}(nc_wl, cb)
            cell = PathIntegralMonteCarlo.cb_color_cell(cell_in_col, col, nc_wl, Val(D))
            # bounds: shifts has size (3, R), step has length R, c ∈ 1:R
            @inbounds begin
                ξ = PathIntegralMonteCarlo.cb_load_shift(cb.shifts, c)
                st = cb.step[c]
            end
            att, acc = PathIntegralMonteCarlo.cb_update_wl_cell!(
                s, cb.wl_head, cb.wl_next, c, cell, wl_grid, ξ, stream, pass_idx, st,
            )
            if tune
                # bounds: cell_in_col ∈ 1:ncells_wl_col ≤ ncells_color, c ∈ 1:R; unique per launch
                @inbounds begin
                    cb.tune_att[cell_in_col, c] += Int32(att)
                    cb.tune_acc[cell_in_col, c] += Int32(acc)
                end
            end
        end
    end
end

@kernel function cb_tune_step_kernel!(cb, ncells_active::Int, step_min::Float64, step_max::Float64, ::Val{W}) where {W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Int (W,)
    local_att = 0
    local_acc = 0
    # bounds: i ∈ 1:ncells_active ≤ size(cb.tune_att, 1), c ∈ 1:R
    @inbounds for i in lane:W:ncells_active
        local_att += Int(cb.tune_att[i, c])
        local_acc += Int(cb.tune_acc[i, c])
        cb.tune_att[i, c] = Int32(0)
        cb.tune_acc[i, c] = Int32(0)
    end
    att = wg_sum(smem, local_att, lane, Val(W))
    acc = wg_sum(smem, local_acc, lane, Val(W))
    if lane == 1
        # bounds: c ∈ 1:R on cb.wl_attempted, cb.wl_accepted, cb.step
        @inbounds begin
            total_att = cb.wl_attempted[c] + att
            total_acc = cb.wl_accepted[c] + acc
            if total_att >= PathIntegralMonteCarlo.CB_TUNE_WINDOW
                cb.step[c] = PathIntegralMonteCarlo.cb_tune_step(cb.step[c], total_att, total_acc, step_min, step_max)
                cb.wl_attempted[c] = 0
                cb.wl_accepted[c] = 0
            else
                cb.wl_attempted[c] = total_att
                cb.wl_accepted[c] = total_acc
            end
        end
    end
end

@kernel function cb_energy_cell_kernel!(b, cb, ntotal::Int, M::Int, ::Val{D}) where {D}
    idx = @index(Global, Linear)
    tmp = idx - 1
    cell_linear = tmp % ntotal + 1
    tmp ÷= ntotal
    j = tmp % M + 1
    c = tmp ÷ M + 1
    grid = PathIntegralMonteCarlo.CheckerboardGrid{D}(cb)
    cell = PathIntegralMonteCarlo.cb_cell_from_linear(cell_linear, grid.ncells, Val(D))
    PathIntegralMonteCarlo.cb_energy_cell!(
        cb.e_kin, cb.e_pot, cb.e_pair, cb.e_reach,
        PathIntegralMonteCarlo.chain(b, c), cb.head, cb.next, j, c, cell, grid,
    )
end

@kernel function cb_energy_reduce_kernel!(b, cb, observable, ntotal::Int, M::Int, ::Val{W}) where {W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    local_kin = 0.0
    local_pot = 0.0
    local_pair = 0.0
    local_reach = 0.0
    total_items = ntotal * M
    # bounds: cell ∈ 1:ntotal, j ∈ 1:M, c ∈ 1:R on e_kin, e_pot, e_pair, e_reach
    @inbounds for idx in lane:W:total_items
        cell = (idx - 1) % ntotal + 1
        j = (idx - 1) ÷ ntotal + 1
        local_kin += cb.e_kin[cell, j, c]
        local_pot += cb.e_pot[cell, j, c]
        local_pair += cb.e_pair[cell, j, c]
        rk = cb.e_reach[cell, j, c]
        local_reach = ifelse(rk > local_reach, rk, local_reach)
    end
    kin = wg_sum(smem, local_kin, lane, Val(W))
    pot = wg_sum(smem, local_pot, lane, Val(W))
    pair = wg_sum(smem, local_pair, lane, Val(W))
    reach = wg_max(smem, local_reach, lane, Val(W))
    if lane == 1
        s = PathIntegralMonteCarlo.chain(b, c)
        o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
        PathIntegralMonteCarlo.images_vanish(reach, s.L, 1.0 / (4.0 * s.λ * s.τ)) || (kin = PathIntegralMonteCarlo.link_image_sums(s)[1])
        E = s.dim * PathIntegralMonteCarlo.nparticles(s) / (2.0 * s.τ) - kin / (4.0 * s.λ * s.τ^2 * M) + pot / M - pair / M
        push!(o.acc, E)
    end
end

@kernel function cb_permute_color_kernel!(
        b, cb, col::Int, pm::Int, stream::PathIntegralMonteCarlo.SweepStream, pass_idx::Int, ::Val{D},
    ) where {D}
    idx = @index(Global, Linear)
    ncells_color = cb.ncells_color
    tmp = idx - 1
    cell_in_col = tmp % ncells_color + 1
    c = tmp ÷ ncells_color + 1
    s = PathIntegralMonteCarlo.chain(b, c)
    grid = PathIntegralMonteCarlo.CheckerboardGrid{D}(cb)
    cell = PathIntegralMonteCarlo.cb_color_cell(cell_in_col, col, grid.ncells, Val(D))
    # bounds: shifts has size (3, R), c ∈ 1:R
    @inbounds ξ = PathIntegralMonteCarlo.cb_load_shift(cb.shifts, c)
    PathIntegralMonteCarlo.cb_update_permute_cell!(
        s, cb.head, cb.next, cb.perm_buf, cb.perm_pot,
        cell_in_col, c, cell, grid, pm, ξ, stream, pass_idx,
    )
end

@kernel function cb_winding_particle_kernel!(b, cb, N::Int, ::Val{D}) where {D}
    idx = @index(Global, Linear)
    tmp = idx - 1
    p = tmp % N + 1
    c = tmp ÷ N + 1
    s1, s2, s3, reach = PathIntegralMonteCarlo.cb_winding_particle(PathIntegralMonteCarlo.chain(b, c), p, Val(D))
    # bounds: w_buf has shape (4, N, R) with p ∈ 1:N, c ∈ 1:R
    @inbounds begin
        cb.w_buf[1, p, c] = s1
        cb.w_buf[2, p, c] = s2
        cb.w_buf[3, p, c] = s3
        cb.w_buf[4, p, c] = reach
    end
end

@kernel function cb_winding_reduce_kernel!(b, cb, observable, N::Int, ::Val{D}, ::Val{W}) where {D, W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    local_s1 = 0.0
    local_s2 = 0.0
    local_s3 = 0.0
    local_reach = 0.0
    # bounds: p ∈ 1:N, c ∈ 1:R on cb.w_buf
    @inbounds for p in lane:W:N
        local_s1 += cb.w_buf[1, p, c]
        D >= 2 && (local_s2 += cb.w_buf[2, p, c])
        D == 3 && (local_s3 += cb.w_buf[3, p, c])
        rk = cb.w_buf[4, p, c]
        local_reach = ifelse(rk > local_reach, rk, local_reach)
    end
    s1 = wg_sum(smem, local_s1, lane, Val(W))
    s2 = D >= 2 ? wg_sum(smem, local_s2, lane, Val(W)) : 0.0
    s3 = D == 3 ? wg_sum(smem, local_s3, lane, Val(W)) : 0.0
    reach = wg_max(smem, local_reach, lane, Val(W))
    if lane == 1
        s = PathIntegralMonteCarlo.chain(b, c)
        o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
        PathIntegralMonteCarlo.cb_finish_winding!(o, s, s1, s2, s3, reach, Val(D))
    end
end

@kernel function cb_cv_unwrap_kernel!(b, cb, observable)
    c = @index(Global, Linear)
    s = PathIntegralMonteCarlo.chain(b, c)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    # bounds: c ∈ 1:R on cb.cv_kin
    @inbounds cb.cv_kin[c] = PathIntegralMonteCarlo.centroid_cycle_kinetic!(o, s)
end

@kernel function cb_cv_cell_kernel!(b, cb, observable, ntotal::Int, M::Int, ::Val{D}, ::Val{W}) where {D, W}
    idx = @index(Global, Linear)
    lane = @index(Local, Linear)
    g_smem = @localmem Float64 (3, W)
    tmp = idx - 1
    cell_linear = tmp % ntotal + 1
    tmp ÷= ntotal
    j = tmp % M + 1
    c = tmp ÷ M + 1
    grid = PathIntegralMonteCarlo.CheckerboardGrid{D}(cb)
    cell = PathIntegralMonteCarlo.cb_cell_from_linear(cell_linear, grid.ncells, Val(D))
    s = PathIntegralMonteCarlo.chain(b, c)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    PathIntegralMonteCarlo.cb_cv_cell!(
        cb.cv_pot, s, o, cb.head, cb.next, j, c, cell, grid,
        view(g_smem, 1:D, lane),
    )
end

@kernel function cb_cv_reduce_kernel!(b, cb, observable, ntotal::Int, M::Int, ::Val{W}) where {W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    local_pot = 0.0
    total_items = ntotal * M
    # bounds: cell ∈ 1:ntotal, j ∈ 1:M, c ∈ 1:R on cb.cv_pot
    @inbounds for idx in lane:W:total_items
        cell = (idx - 1) % ntotal + 1
        j = (idx - 1) ÷ ntotal + 1
        local_pot += cb.cv_pot[cell, j, c]
    end
    pot = wg_sum(smem, local_pot, lane, Val(W))
    if lane == 1
        s = PathIntegralMonteCarlo.chain(b, c)
        o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
        N = PathIntegralMonteCarlo.nparticles(s)
        @inbounds kin = cb.cv_kin[c] # bounds: c ∈ 1:R
        push!(o.acc, N == 0 ? 0.0 : kin + pot / M)
    end
end

@kernel function cb_gr_tile_kernel!(
        b, cb, observable, ntotal::Int, M::Int, gr_tiles::Int,
        k_span::Int, full_box::Bool, ::Val{D}, ::Val{W}, ::Val{B},
    ) where {D, W, B}
    gid = @index(Group, Linear)
    lane = @index(Local, Linear)
    hist_smem = @localmem Int32 (W, B)
    tmp = gid - 1
    tile = tmp % gr_tiles + 1
    tmp ÷= gr_tiles
    j = tmp % M + 1
    c = tmp ÷ M + 1
    group_slot = (j - 1) * gr_tiles + tile
    s = PathIntegralMonteCarlo.chain(b, c)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    N = PathIntegralMonteCarlo.nparticles(s)
    nbins = PathIntegralMonteCarlo.npoints(o.profile)
    Δ = o.rmax / nbins
    rmax2 = nextfloat(o.rmax * o.rmax)
    L = s.L
    nc = cb.ncells
    dx_lo, dx_hi = full_box ? (0, nc - 1) : (-k_span, k_span)
    dy_lo, dy_hi = D >= 2 ? (dx_lo, dx_hi) : (0, 0)
    dz_lo, dz_hi = D == 3 ? (dx_lo, dx_hi) : (0, 0)
    stride = gr_tiles * W
    start_cell = (tile - 1) * W + lane

    bin_lo = 1
    while bin_lo <= nbins
        bin_hi = min(nbins, bin_lo + B - 1)
        tile_len = bin_hi - bin_lo + 1
        # bounds: lane ∈ 1:W, b_idx ∈ 1:tile_len ≤ B on hist_smem
        @inbounds for b_idx in 1:tile_len
            hist_smem[lane, b_idx] = Int32(0)
        end
        if N >= 2
            # bounds: cell_linear ∈ 1:ntotal, j ∈ 1:M, c ∈ 1:R, p, q ∈ 1:N, i - bin_lo + 1 ∈ 1:tile_len
            @inbounds for cell_linear in start_cell:stride:ntotal
                p = Int(cb.head[cell_linear, j, c])
                p == 0 && continue
                cell = PathIntegralMonteCarlo.cb_cell_from_linear(cell_linear, nc, Val(D))
                while p != 0
                    pj = PathIntegralMonteCarlo.cb_load_vec(s.r, j, p, Val(D))
                    for dz in dz_lo:dz_hi
                        nz = D == 3 ? (full_box ? dz : mod(cell.cz + dz, nc)) : 0
                        for dy in dy_lo:dy_hi
                            ny = D >= 2 ? (full_box ? dy : mod(cell.cy + dy, nc)) : 0
                            for dx in dx_lo:dx_hi
                                nx = full_box ? dx : mod(cell.cx + dx, nc)
                                nidx = PathIntegralMonteCarlo.cb_linear_cell(nx, ny, nz, nc, Val(D))
                                q = Int(cb.head[nidx, j, c])
                                while q != 0
                                    if q > p
                                        qj = PathIntegralMonteCarlo.cb_load_vec(s.r, j, q, Val(D))
                                        rr = PathIntegralMonteCarlo.cb_reg_sqdist(pj, qj, L, Val(D))
                                        if rr <= rmax2
                                            i = floor(Int, sqrt(rr) / Δ) + 1
                                            if bin_lo <= i <= bin_hi
                                                hist_smem[lane, i - bin_lo + 1] += Int32(1)
                                            end
                                        end
                                    end
                                    q = Int(cb.next[q, j, c])
                                end
                            end
                        end
                    end
                    p = Int(cb.next[p, j, c])
                end
            end
        end
        @synchronize()
        # bounds: l ∈ 1:W, b_idx ∈ 1:tile_len ≤ B, bin_lo + b_idx - 1 ∈ 1:nbins
        @inbounds for b_idx in lane:W:tile_len
            cnt = Int32(0)
            for l in 1:W
                cnt += hist_smem[l, b_idx]
            end
            cb.gr_hist[bin_lo + b_idx - 1, group_slot, c] = cnt
        end
        @synchronize()
        bin_lo += B
    end
end

@kernel function cb_gr_reduce_kernel!(b, cb, observable, n_groups::Int, ::Val{D}, ::Val{W}) where {D, W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    s = PathIntegralMonteCarlo.chain(b, c)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    N = PathIntegralMonteCarlo.nparticles(s)
    M = s.M
    nbins = PathIntegralMonteCarlo.npoints(o.profile)
    Δ = o.rmax / nbins
    twoV = 2.0 * s.L^D
    if N >= 2
        # bounds: i ∈ 1:nbins, g ∈ 1:n_groups, c ∈ 1:R; lanes own disjoint bins i
        @inbounds for i in lane:W:nbins
            cnt = Int64(0)
            for g in 1:n_groups
                cnt += Int64(cb.gr_hist[i, g, c])
            end
            if cnt != 0
                PathIntegralMonteCarlo.add_numerator!(o.profile, i, Float64(cnt) * (twoV / PathIntegralMonteCarlo.radial_shell_volume(D, Δ, i)))
            end
        end
    end
    @synchronize()
    if lane == 1
        PathIntegralMonteCarlo.add_denominator!(o.profile, 1, Float64(M * N * (N - 1)))
        PathIntegralMonteCarlo.end_sample!(o.profile)
    end
end

@kernel function cb_itcf_rho_kernel!(
        b, observable, N::Int, M::Int, V::Int, ::Val{D}, ::Val{W},
    ) where {D, W}
    gid = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    tmp = gid - 1
    v = tmp % V + 1
    tmp ÷= V
    j = tmp % M + 1
    c = tmp ÷ M + 1
    s = PathIntegralMonteCarlo.chain(b, c)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    invL = 1.0 / o.L
    # bounds: vectors is D × V, r is D × M × N, rho is V × M
    @inbounds begin
        n1 = o.vectors[1, v]
        n2 = D >= 2 ? o.vectors[2, v] : 0
        n3 = D == 3 ? o.vectors[3, v] : 0
        re_acc = 0.0
        im_acc = 0.0
        for p in lane:W:N
            z = cispi(-2.0 * PathIntegralMonteCarlo.cb_itcf_phase(s.r, j, p, n1, n2, n3, Val(D)) * invL)
            re_acc += real(z)
            im_acc += imag(z)
        end
    end
    re = wg_sum(smem, re_acc, lane, Val(W))
    im = wg_sum(smem, im_acc, lane, Val(W))
    if lane == 1
        @inbounds o.rho[v, j] = ComplexF64(re, im) # bounds: v ∈ 1:V, j ∈ 1:M
    end
end

@kernel function cb_itcf_corr_kernel!(
        b, observable, M::Int, V::Int, rows::Int, lags::Int, ::Val{W},
    ) where {W}
    gid = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    tmp = gid - 1
    k = tmp % lags
    c = tmp ÷ lags + 1
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    rho = o.rho
    row = o.row
    mult = o.multiplicity
    offset = k * rows
    # bounds: v ∈ 1:V, j, j2 ∈ 1:M, row[v] ∈ 1:rows, offset + i ∈ 1:(rows * lags)
    @inbounds for v in 1:V
        local_acc = 0.0
        for j in lane:W:M
            j2 = j + k
            j2 > M && (j2 -= M)
            z1 = rho[v, j]
            z2 = rho[v, j2]
            local_acc += real(z1) * real(z2) + imag(z1) * imag(z2)
        end
        acc = wg_sum(smem, local_acc, lane, Val(W))
        if lane == 1
            i = row[v]
            PathIntegralMonteCarlo.add_numerator!(o.profile, offset + i, acc / mult[i])
        end
    end
end

@kernel function cb_itcf_finish_kernel!(b, observable, N::Int)
    c = @index(Global, Linear)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    if N > 0
        PathIntegralMonteCarlo.add_denominator!(o.profile, 1, Float64(o.M * N))
    end
    PathIntegralMonteCarlo.end_sample!(o.profile)
end

@kernel function cb_refresh_system_cells_kernel!(b)
    c = @index(Global, Linear)
    s = PathIntegralMonteCarlo.chain(b, c)
    PathIntegralMonteCarlo.cells_active(s) && PathIntegralMonteCarlo.refresh_bounds_and_cells!(s)
end

function cb_launch_observable!(backend, b_state, cb, obs::ThermodynamicEnergy, ::Val{D}) where {D}
    R = PathIntegralMonteCarlo.nchains(b_state)
    M = b_state.setup.M
    ntotal = size(cb.head, 1)
    cb_energy_cell_kernel!(backend)(b_state, cb, ntotal, M, Val(D); ndrange = R * M * ntotal)
    cb_energy_reduce_kernel!(backend, 64)(b_state, cb, obs, ntotal, M, Val(64); ndrange = R * 64)
    return nothing
end

function cb_launch_observable!(
        backend, b_state, cb, obs::WindingSuperfluidFraction{PathIntegralMonteCarlo.GlobalWinding}, ::Val{D},
    ) where {D}
    R = PathIntegralMonteCarlo.nchains(b_state)
    N = size(cb.next, 1)
    cb_winding_particle_kernel!(backend)(b_state, cb, N, Val(D); ndrange = R * N)
    cb_winding_reduce_kernel!(backend, 64)(b_state, cb, obs, N, Val(D), Val(64); ndrange = R * 64)
    return nothing
end

function cb_launch_observable!(backend, b_state, cb, obs::WindingNumber, ::Val{D}) where {D}
    R = PathIntegralMonteCarlo.nchains(b_state)
    N = size(cb.next, 1)
    cb_winding_particle_kernel!(backend)(b_state, cb, N, Val(D); ndrange = R * N)
    cb_winding_reduce_kernel!(backend, 64)(b_state, cb, obs, N, Val(D), Val(64); ndrange = R * 64)
    return nothing
end

function cb_launch_observable!(backend, b_state, cb, obs::CentroidVirialEnergy, ::Val{D}) where {D}
    R = PathIntegralMonteCarlo.nchains(b_state)
    M = b_state.setup.M
    ntotal = size(cb.head, 1)
    cb_cv_unwrap_kernel!(backend)(b_state, cb, obs; ndrange = R)
    cb_cv_cell_kernel!(backend, 64)(b_state, cb, obs, ntotal, M, Val(D), Val(64); ndrange = R * M * ntotal)
    cb_cv_reduce_kernel!(backend, 64)(b_state, cb, obs, ntotal, M, Val(64); ndrange = R * 64)
    return nothing
end

function cb_launch_observable!(backend, b_state, cb, obs::PairCorrelation, ::Val{D}) where {D}
    R = PathIntegralMonteCarlo.nchains(b_state)
    M = b_state.setup.M
    ntotal = size(cb.head, 1)
    gr_tiles = cb.gr_tiles
    k_span, full_box = PathIntegralMonteCarlo.cb_gr_span(obs.rmax, b_state.setup.L, cb.ncells)
    cb_gr_tile_kernel!(backend, 64)(
        b_state, cb, obs, ntotal, M, gr_tiles, k_span, full_box, Val(D), Val(64), Val(64);
        ndrange = R * M * gr_tiles * 64,
    )
    cb_gr_reduce_kernel!(backend, 64)(b_state, cb, obs, M * gr_tiles, Val(D), Val(64); ndrange = R * 64)
    return nothing
end

function cb_launch_observable!(backend, b_state, cb, obs::DensityITCF, ::Val{D}) where {D}
    R = PathIntegralMonteCarlo.nchains(b_state)
    N = size(cb.next, 1)
    M = b_state.setup.M
    V = size(obs.vectors, 2)
    rows = length(obs.multiplicity)
    lags = M ÷ 2 + 1
    if N > 0
        cb_itcf_rho_kernel!(backend, 64)(b_state, obs, N, M, V, Val(D), Val(64); ndrange = R * M * V * 64)
        cb_itcf_corr_kernel!(backend, 64)(b_state, obs, M, V, rows, lags, Val(64); ndrange = R * lags * 64)
    end
    cb_itcf_finish_kernel!(backend)(b_state, obs, N; ndrange = R)
    return nothing
end

function cb_launch_observable!(backend, b_state, cb, obs, ::Val{D}) where {D}
    observe_kernel!(backend)(b_state, obs; ndrange = PathIntegralMonteCarlo.nchains(b_state))
    return nothing
end

cb_launch_observables!(backend, b_state, cb, ::Tuple{}, ::Val{D}) where {D} = nothing
function cb_launch_observables!(backend, b_state, cb, observables::Tuple, ::Val{D}) where {D}
    cb_launch_observable!(backend, b_state, cb, first(observables), Val(D))
    return cb_launch_observables!(backend, b_state, cb, Base.tail(observables), Val(D))
end

function sweep_checkerboard_backend!(
        executor::CheckerboardEx{<:Backend}, b::Chains, cb::PathIntegralMonteCarlo.CheckerboardState,
        steps::Int, every::Int, tune::Bool, observe::Bool, ::Val{D},
    ) where {D}
    backend = executor.backend
    R = PathIntegralMonteCarlo.nchains(b)
    M = b.setup.M
    L = b.setup.L
    N = size(cb.next, 1)
    nc = cb.ncells
    ncolors = cb.ncolors
    ncells_color = cb.ncells_color
    key = PathIntegralMonteCarlo.split64(b.key)
    ngroups = PathIntegralMonteCarlo.cb_slice_group_count(M)
    b_state = PathIntegralMonteCarlo.without_observables(b)
    need_sys_cells = observe && any(!PathIntegralMonteCarlo.is_checkerboard_parallel, b.observables)
    need_slice_cells_obs = observe && any(PathIntegralMonteCarlo.uses_slice_cells, b.observables)

    draw_shifts! = cb_draw_shifts_kernel!(backend)
    assign_slice! = cb_assign_slice_cells_kernel!(backend)
    link_slice! = cb_link_slice_cells_kernel!(backend)
    bead_color! = cb_bead_color_kernel!(backend)
    refresh_radii! = cb_refresh_radii_kernel!(backend)
    max_rad! = cb_max_radius_kernel!(backend)
    assign_wl! = cb_assign_wl_cells_kernel!(backend)
    link_wl! = cb_link_wl_cells_kernel!(backend)
    wl_color! = cb_wl_color_kernel!(backend)
    tune_step! = cb_tune_step_kernel!(backend, 64)
    perm_color! = cb_permute_color_kernel!(backend)
    refresh_sys_cells! = cb_refresh_system_cells_kernel!(backend)
    step_max = 0.5 * L / nc
    step_min = 1.0e-3 * step_max

    for sw in 1:steps
        stream = PathIntegralMonteCarlo.SweepStream(key, sw)
        draw_shifts!(cb.shifts, stream, 0, L; ndrange = R)
        assign_slice!(b_state, cb, N, M, Val(D); ndrange = R * M * N)
        fill!(cb.head, Int32(0))
        link_slice!(cb, N, M; ndrange = R * M)
        rev = iseven(sw)
        for g in 1:ngroups
            glen = PathIntegralMonteCarlo.cb_slice_group_len(M, g)
            for ci in 0:(ncolors - 1)
                col = rev ? (ncolors - 1 - ci) : ci
                bead_color!(b_state, cb, g, glen, col, stream, tune, Val(D); ndrange = R * glen * ncells_color)
            end
        end
        if tune && M == 1
            tune_step!(cb, ncells_color, step_min, step_max, Val(64); ndrange = R * 64)
        end
        if executor.worldline_sweeps > 0 && M >= 2
            refresh_radii!(b_state, N; ndrange = R * N)
            max_rad!(b_state, cb, N; ndrange = R)
            for wpass in 1:executor.worldline_sweeps
                draw_shifts!(cb.shifts, stream, wpass, L; ndrange = R)
                assign_wl!(b_state, cb, N, Val(D); ndrange = R * N)
                link_wl!(cb, N, L, Val(D); ndrange = R)
                for ci in 0:(ncolors - 1)
                    col = rev ? (ncolors - 1 - ci) : ci
                    wl_color!(
                        b_state, cb, col, stream, wpass, tune, Val(D);
                        ndrange = R * ncells_color,
                    )
                end
            end
            if tune
                tune_step!(cb, ncells_color, step_min, step_max, Val(64); ndrange = R * 64)
            end
        end
        if executor.permute_sweeps > 0
            pm = cb.permute_m
            for ppass in 1:executor.permute_sweeps
                draw_shifts!(cb.shifts, stream, 1000 + ppass, L; ndrange = R)
                assign_slice!(b_state, cb, N, M, Val(D); ndrange = R * M * N)
                fill!(cb.head, Int32(0))
                link_slice!(cb, N, M; ndrange = R * M)
                for ci in 0:(ncolors - 1)
                    col = rev ? (ncolors - 1 - ci) : ci
                    perm_color!(b_state, cb, col, pm, stream, ppass, Val(D); ndrange = R * ncells_color)
                end
            end
        end
        if observe && sw % every == 0
            if executor.permute_sweeps == 0 && executor.worldline_sweeps > 0 && M >= 2 && need_slice_cells_obs
                assign_slice!(b_state, cb, N, M, Val(D); ndrange = R * M * N)
                fill!(cb.head, Int32(0))
                link_slice!(cb, N, M; ndrange = R * M)
            end
            if need_sys_cells
                refresh_sys_cells!(b_state; ndrange = R)
            end
            cb_launch_observables!(backend, b_state, cb, b.observables, Val(D))
        end
    end
    synchronize(backend)
    return nothing
end

function PathIntegralMonteCarlo.sweep_checkerboard!(
        executor::CheckerboardEx{<:Backend}, b::Chains, cb::PathIntegralMonteCarlo.CheckerboardState,
        steps::Int, every::Int, tune::Bool, observe::Bool,
    )
    D = b.setup.dim
    dim = D == 2 ? 2 : D == 3 ? 3 : 1
    sweep_checkerboard_backend!(executor, b, cb, steps, every, tune, observe, Val(dim))
    return nothing
end
