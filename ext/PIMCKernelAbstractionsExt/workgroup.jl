# Workgroup-per-chain move kernel: `W` lanes cooperate on chain `c = @index(Group, Linear)`.
# Lane 1 draws from the chain's PhiloxStreams and writes state updates; all `W` lanes split the
# O(N) / O(nnear * M) particle and pair-action loops and reduce via `@localmem` + `@synchronize()`.

# Workgroup scratch bundle for `move_workgroup_kernel!`: holds the lane index and the 9 `@localmem`
# buffers allocated for a workgroup of `W` lanes. On GPU backends where `@localmem` yields `isbits`
# device views, `WorkgroupScratch` is `isbits`; on `KernelAbstractions.CPU()`, it is fully concrete
# and scalar-replaced with zero boxing.
struct WorkgroupScratch{W, SM, IM, IS, FS, TS, TU, TL, LC, U6}
    lane::Int
    smem::SM
    imem::IM
    iscratch::IS
    fscratch::FS
    trial_shifts::TS
    trial_u::TU
    trial_lw::TL
    lane_ctr::LC
    u64scratch::U6
end

@inline function WorkgroupScratch(
        ::Val{W}, lane::Int, smem::SM, imem::IM, iscratch::IS, fscratch::FS,
        trial_shifts::TS, trial_u::TU, trial_lw::TL, lane_ctr::LC, u64scratch::U6,
    ) where {W, SM, IM, IS, FS, TS, TU, TL, LC, U6}
    return WorkgroupScratch{W, SM, IM, IS, FS, TS, TU, TL, LC, U6}(
        lane, smem, imem, iscratch, fscratch, trial_shifts, trial_u, trial_lw, lane_ctr, u64scratch,
    )
end

@inline function wg_sum(smem, val::T, lane::Int, ::Val{W}) where {T <: Real, W}
    # bounds: smem has W entries and lane ∈ 1:W from workgroupsize = W
    @inbounds smem[lane] = val
    @synchronize()
    stride = W >> 1
    while stride >= 1
        if lane <= stride
            # bounds: lane + stride <= 2 * stride <= W on W-element smem
            @inbounds smem[lane] += smem[lane + stride]
        end
        @synchronize()
        stride >>= 1
    end
    @inbounds res = smem[1] # bounds: W >= 1 on smem
    @synchronize()
    return res
end

@inline function wg_max(smem, val::Float64, lane::Int, ::Val{W}) where {W}
    # bounds: smem has W entries and lane ∈ 1:W from workgroupsize = W
    @inbounds smem[lane] = val
    @synchronize()
    stride = W >> 1
    while stride >= 1
        if lane <= stride
            # bounds: lane + stride <= 2 * stride <= W on W-element smem
            @inbounds begin
                a = smem[lane]
                b = smem[lane + stride]
                smem[lane] = ifelse(a >= b, a, b)
            end
        end
        @synchronize()
        stride >>= 1
    end
    @inbounds res = smem[1] # bounds: W >= 1 on smem
    @synchronize()
    return res
end

@inline function wg_argmin(smem, imem, val::Float64, idx::Int, lane::Int, ::Val{W}) where {W}
    # bounds: smem and imem have W entries and lane ∈ 1:W from workgroupsize = W
    @inbounds begin
        smem[lane] = val
        imem[lane] = idx
    end
    @synchronize()
    stride = W >> 1
    while stride >= 1
        if lane <= stride
            # bounds: lane + stride <= 2 * stride <= W on W-element smem and imem
            @inbounds begin
                a = smem[lane]
                b = smem[lane + stride]
                ia = imem[lane]
                ib = imem[lane + stride]
                if (b < a) || (b == a && ib != 0 && (ia == 0 || ib < ia))
                    smem[lane] = b
                    imem[lane] = ib
                end
            end
        end
        @synchronize()
        stride >>= 1
    end
    # bounds: W >= 1 on smem and imem
    @inbounds res_val = smem[1]
    @inbounds res_idx = imem[1]
    @synchronize()
    return res_val, res_idx
end

@inline wg_sum(wg::WorkgroupScratch{W}, val::T) where {W, T <: Real} = wg_sum(wg.smem, val, wg.lane, Val(W))
@inline wg_max(wg::WorkgroupScratch{W}, val::Float64) where {W} = wg_max(wg.smem, val, wg.lane, Val(W))
@inline wg_argmin(wg::WorkgroupScratch{W}, val::Float64, idx::Int) where {W} = wg_argmin(wg.smem, wg.imem, val, idx, wg.lane, Val(W))

# Typed lane-1 → all-lanes broadcasts over `wg.iscratch` (8 Int slots), `wg.fscratch` (4 Float64
# slots) and `wg.u64scratch` (2 UInt64 slots when `EventChainDisplace` is active).
@inline function wg_store_tuple!(buf, vals::NTuple{N, T}) where {N, T}
    # bounds: used only with wg.iscratch (8 slots, N ≤ 7) and wg.fscratch (4 slots, N ≤ 2)
    @inbounds for i in 1:N
        buf[i] = vals[i]
    end
    return nothing
end

@inline wg_load_tuple(buf, ::Val{0}) = ()
@inline function wg_load_tuple(buf, ::Val{N}) where {N}
    # bounds: used only with wg.iscratch (8 slots, N ≤ 7) and wg.fscratch (4 slots, N ≤ 2)
    @inbounds return (wg_load_tuple(buf, Val(N - 1))..., buf[N])
end

@inline function wg_bcast_ints(wg::WorkgroupScratch, vals::NTuple{N, Int}) where {N}
    if wg.lane == 1
        wg_store_tuple!(wg.iscratch, vals)
    end
    @synchronize()
    res = wg_load_tuple(wg.iscratch, Val(N))
    @synchronize()
    return res
end

@inline function wg_bcast_floats(wg::WorkgroupScratch, vals::NTuple{N, Float64}) where {N}
    if wg.lane == 1
        wg_store_tuple!(wg.fscratch, vals)
    end
    @synchronize()
    res = wg_load_tuple(wg.fscratch, Val(N))
    @synchronize()
    return res
end

@inline function wg_bcast(wg::WorkgroupScratch, val::Int)
    if wg.lane == 1
        @inbounds wg.iscratch[1] = val # bounds: iscratch has 8 entries
    end
    @synchronize()
    @inbounds res = wg.iscratch[1] # bounds: iscratch has 8 entries
    @synchronize()
    return res
end

@inline function wg_bcast(wg::WorkgroupScratch, val::Float64)
    if wg.lane == 1
        @inbounds wg.fscratch[1] = val # bounds: fscratch has 4 entries
    end
    @synchronize()
    @inbounds res = wg.fscratch[1] # bounds: fscratch has 4 entries
    @synchronize()
    return res
end

@inline function wg_bcast(wg::WorkgroupScratch, ivals::NTuple{NI, Int}, fvals::NTuple{NF, Float64}) where {NI, NF}
    if wg.lane == 1
        wg_store_tuple!(wg.iscratch, ivals)
        wg_store_tuple!(wg.fscratch, fvals)
    end
    @synchronize()
    ires = wg_load_tuple(wg.iscratch, Val(NI))
    fres = wg_load_tuple(wg.fscratch, Val(NF))
    @synchronize()
    return ires, fres
end

@inline function wg_bcast(wg::WorkgroupScratch, ival::Int, u1::UInt64, u2::UInt64)
    if wg.lane == 1
        # bounds: iscratch has 8 entries; u64scratch has 2 entries when EventChainDisplace is active
        @inbounds begin
            wg.iscratch[1] = ival
            wg.u64scratch[1] = u1
            wg.u64scratch[2] = u2
        end
    end
    @synchronize()
    # bounds: iscratch has 8 entries; u64scratch has 2 entries when EventChainDisplace is active
    @inbounds begin
        r1 = wg.iscratch[1]
        r2 = wg.u64scratch[1]
        r3 = wg.u64scratch[2]
    end
    @synchronize()
    return r1, r2, r3
end

function attempt_wg!(move::Displace, s, tune::Bool, wg::WorkgroupScratch{W}) where {W}
    lane = wg.lane
    N = PathIntegralMonteCarlo.nparticles(s)
    if N < 1
        if lane == 1
            PathIntegralMonteCarlo.record!(move.stats, false)
            tune && PathIntegralMonteCarlo.tune!(move, s)
        end
        return nothing
    end
    w = s.work
    M = s.M
    ncycle = 0
    lr = 0.0
    δ = 0.0
    if lane == 1
        p = rand(PathIntegralMonteCarlo.fixed_particle_number(s) ? s.choices : s.rng, 1:N)
        while true
            ncycle += 1
            # bounds: ncycle ≤ N and p ∈ 1:N by the System shape invariant
            @inbounds begin
                w.cycle[ncycle] = p
                w.incycle[p] = true
                p = s.next[p]
                p == w.cycle[1] && break
            end
        end
        for d in 1:s.dim
            # bounds: d ∈ 1:s.dim on w.shift
            @inbounds w.shift[d] = move.step[] * (2 * PathIntegralMonteCarlo.uniform(s.rng) - 1)
        end
        # bounds: c ∈ 1:ncycle ≤ N, j ∈ 1:M, d ∈ 1:s.dim on System arrays
        @inbounds for c in 1:ncycle, j in 1:M
            pc = w.cycle[c]
            for d in 1:s.dim
                x = PathIntegralMonteCarlo.wrap(s.r[d, j, pc] + w.shift[d], s.L)
                w.point[d] = x
                w.moved_cycle[d, j, c] = x
            end
            v = PathIntegralMonteCarlo.bead_potential(s, w.point, j)
            w.pot_cycle[j, c] = v
            PathIntegralMonteCarlo.bead_present(s, pc, j) && (lr -= s.τ * (v - s.pot[j, pc]))
        end
        lr += PathIntegralMonteCarlo.force_change_shifted(s, ncycle)
        δ = sqrt(PathIntegralMonteCarlo.sum_abs2(w.shift))
    end
    (ncycle,), (logratio, δ) = wg_bcast(wg, (ncycle,), (lr, δ))

    if PathIntegralMonteCarlo.interacting(s.interaction)
        cached = PathIntegralMonteCarlo.pair_cached(s)
        use_cells = PathIntegralMonteCarlo.cells_active(s)
        jc = PathIntegralMonteCarlo.centre_slice(s)
        local_sum = 0.0
        for c in 1:ncycle
            # bounds: c ∈ 1:ncycle ≤ N
            @inbounds p = w.cycle[c]
            c′ = c == ncycle ? 1 : c + 1
            if cached
                if lane == 1
                    if use_cells
                        PathIntegralMonteCarlo.mark_within!(s, view(s.r, :, jc, p), nextfloat(s.radius[p] + δ))
                        n_cand = w.nnear[]
                    else
                        n_cand = N
                    end
                    # bounds: each partner q ∉ cycle is added at most once, so npartners[c] ≤ N - 1
                    @inbounds begin
                        w.npartners[c] = 0
                        for k in 1:n_cand
                            q = use_cells ? w.near[k] : k
                            (w.incycle[q] || PathIntegralMonteCarlo.apart(s, p, q, δ)) && continue
                            w.npartners[c] += 1
                            w.partners[w.npartners[c], c] = q
                        end
                    end
                end
                @synchronize()
                @inbounds np = w.npartners[c] # bounds: c ∈ 1:ncycle ≤ N
                if local_sum != -Inf
                    total_items = np * M
                    # bounds: k ∈ 1:np, j ∈ 1:M, q ∈ 1:N
                    @inbounds for idx in lane:W:total_items
                        k = (idx - 1) ÷ M + 1
                        j = idx - (k - 1) * M
                        q = w.partners[k, c]
                        present = PathIntegralMonteCarlo.link_present(s, p, j) && PathIntegralMonteCarlo.link_present(s, q, j)
                        j′, cj′ = j < M ? (j + 1, c) : (1, c′)
                        q′, _ = PathIntegralMonteCarlo.successor(s, q, j)
                        a, a′ = view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′)
                        b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                        u = PathIntegralMonteCarlo.pair_link(s, a, a′, b, b′, j)
                        w.pair_trial[q, j, c] = present ? u : 0.0
                        if present
                            if u == -Inf
                                local_sum = -Inf
                                break
                            end
                            local_sum += u - s.pairs[q, p, j]
                        end
                    end
                end
                @synchronize()
            else
                if use_cells
                    c > 1 && @synchronize()
                    if lane == 1
                        PathIntegralMonteCarlo.mark_within!(s, view(s.r, :, jc, p), nextfloat(s.radius[p] + δ))
                    end
                    @synchronize()
                    n_cand = w.nnear[]
                else
                    n_cand = N
                end
                if local_sum != -Inf
                    total_items = n_cand * M
                    # bounds: k ∈ 1:n_cand, j ∈ 1:M, q ∈ 1:N
                    @inbounds for idx in lane:W:total_items
                        k = (idx - 1) ÷ M + 1
                        j = idx - (k - 1) * M
                        q = use_cells ? w.near[k] : k
                        (w.incycle[q] || PathIntegralMonteCarlo.apart(s, p, q, δ)) && continue
                        present = PathIntegralMonteCarlo.link_present(s, p, j) && PathIntegralMonteCarlo.link_present(s, q, j)
                        present || continue
                        j′, cj′ = j < M ? (j + 1, c) : (1, c′)
                        q′, _ = PathIntegralMonteCarlo.successor(s, q, j)
                        p′, _ = PathIntegralMonteCarlo.successor(s, p, j)
                        a, a′ = view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′)
                        b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                        u = PathIntegralMonteCarlo.pair_link(s, a, a′, b, b′, j)
                        if u == -Inf
                            local_sum = -Inf
                            break
                        end
                        u_old = PathIntegralMonteCarlo.pair_link(s, view(s.r, :, j, p), view(s.r, :, j′, p′), b, b′, j)
                        local_sum += u - u_old
                    end
                end
            end
        end

        if ncycle > 1
            ε = PathIntegralMonteCarlo.shift_rounding(s, move.step[])
            # bounds: c, e ∈ 1:ncycle ≤ N, j ∈ 1:M
            @inbounds for c in 1:(ncycle - 1), e in (c + 1):ncycle
                p, q = w.cycle[c], w.cycle[e]
                PathIntegralMonteCarlo.apart(s, p, q, ε) && continue
                c′, e′ = c + 1, e == ncycle ? 1 : e + 1
                if cached && lane == 1
                    w.npartners[c] += 1
                    w.partners[w.npartners[c], c] = q
                    w.npartners[e] += 1
                    w.partners[w.npartners[e], e] = p
                end
                if local_sum != -Inf
                    for j in lane:W:M
                        present = PathIntegralMonteCarlo.link_present(s, p, j) && PathIntegralMonteCarlo.link_present(s, q, j)
                        !cached && !present && continue
                        j′, cj′, ej′ = j < M ? (j + 1, c, e) : (1, c′, e′)
                        u = PathIntegralMonteCarlo.pair_link(
                            s, view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′),
                            view(w.moved_cycle, :, j, e), view(w.moved_cycle, :, j′, ej′), j,
                        )
                        if cached
                            w.pair_trial[q, j, c] = present ? u : 0.0
                            w.pair_trial[p, j, e] = present ? u : 0.0
                            if present
                                if u == -Inf
                                    local_sum = -Inf
                                    break
                                end
                                local_sum += u - s.pairs[q, p, j]
                            end
                        else
                            if u == -Inf
                                local_sum = -Inf
                                break
                            end
                            p′, _ = PathIntegralMonteCarlo.successor(s, p, j)
                            q′, _ = PathIntegralMonteCarlo.successor(s, q, j)
                            u_old = PathIntegralMonteCarlo.pair_link(
                                s, view(s.r, :, j, p), view(s.r, :, j′, p′),
                                view(s.r, :, j, q), view(s.r, :, j′, q′), j,
                            )
                            local_sum += u - u_old
                        end
                    end
                end
            end
        end
        logratio += wg_sum(wg, local_sum)
    end

    if lane == 1
        accepted = PathIntegralMonteCarlo.metropolis(s.rng, logratio)
        if accepted
            # bounds: c ∈ 1:ncycle ≤ N
            @inbounds for c in 1:ncycle
                pc = w.cycle[c]
                PathIntegralMonteCarlo.move_worldline!(s, pc, view(w.moved_cycle, :, :, c), view(w.pot_cycle, :, c))
                PathIntegralMonteCarlo.commit_worldline_pairs!(s, pc, c)
            end
        end
        PathIntegralMonteCarlo.finish_force_proposal!(s, accepted)
        # bounds: c ∈ 1:ncycle ≤ N
        @inbounds for c in 1:ncycle
            w.incycle[w.cycle[c]] = false
        end
        PathIntegralMonteCarlo.record!(move.stats, accepted)
        tune && PathIntegralMonteCarlo.tune!(move, s)
    end
    return nothing
end

function attempt_wg!(move::Reshape, s, tune::Bool, wg::WorkgroupScratch{W}) where {W}
    lane = wg.lane
    N = PathIntegralMonteCarlo.nparticles(s)
    if N < 1
        if lane == 1
            PathIntegralMonteCarlo.record!(move.stats, false)
            tune && PathIntegralMonteCarlo.tune!(move, s)
        end
        return nothing
    end
    w = s.work
    m = 0
    p0 = 0
    j0 = 0
    ok = 0
    lr = 0.0
    if lane == 1
        choice_rng = PathIntegralMonteCarlo.fixed_particle_number(s) ? s.choices : s.rng
        m = rand(choice_rng, 2:clamp(move.slices[], 2, s.M - 1))
        p0 = rand(choice_rng, 1:N)
        j0 = rand(choice_rng, 1:s.M)
        ok = PathIntegralMonteCarlo.window_present(s, p0, j0, m) ? 1 : 0
        if ok == 1
            old, new = w.old_a, w.bridge_a
            PathIntegralMonteCarlo.gather_chain!(old, s, p0, j0, m)
            PathIntegralMonteCarlo.propose_bridge!(s, new, view(old, :, 1), view(old, :, m + 1), m)
            lr = PathIntegralMonteCarlo.interior_potential_change!(w.pot_a, s, new, p0, j0, m) +
                PathIntegralMonteCarlo.force_change_placed(s, new, p0, j0, 2:m)
            if PathIntegralMonteCarlo.interacting(s.interaction)
                PathIntegralMonteCarlo.mark_near!(s, view(old, :, 1), m, new, old)
            end
        else
            PathIntegralMonteCarlo.record!(move.stats, false)
            tune && PathIntegralMonteCarlo.tune!(move, s)
        end
    end
    (m, p0, j0, ok), (logratio,) = wg_bcast(wg, (m, p0, j0, ok), (lr,))
    ok == 1 || return nothing

    if PathIntegralMonteCarlo.interacting(s.interaction)
        new = w.bridge_a
        near = w.near
        nnear = w.nnear[]
        cached = PathIntegralMonteCarlo.pair_cached(s)
        total_items = m * nnear
        local_sum = 0.0
        # bounds: i ∈ 1:m, k ∈ 1:nnear, near[k] ∈ 1:N
        @inbounds for idx in lane:W:total_items
            i = (idx - 1) ÷ nnear + 1
            k = idx - (i - 1) * nnear
            q = near[k]
            p, j = PathIntegralMonteCarlo.chain_bead(s, p0, j0 + i - 1)
            if q == p || !PathIntegralMonteCarlo.link_present(s, q, j)
                cached && (w.pair_trial[q, i, 1] = 0.0)
                continue
            end
            q′, j′ = PathIntegralMonteCarlo.successor(s, q, j)
            b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
            u_new = PathIntegralMonteCarlo.pair_link(s, view(new, :, i), view(new, :, i + 1), b, b′, j)
            if u_new == -Inf
                local_sum = -Inf
                break
            end
            cached && (w.pair_trial[q, i, 1] = u_new)
            u_old = if cached
                s.pairs[q, p, j]
            else
                p′, _ = PathIntegralMonteCarlo.successor(s, p, j)
                PathIntegralMonteCarlo.pair_link(s, view(s.r, :, j, p), view(s.r, :, j′, p′), b, b′, j)
            end
            local_sum += u_new - u_old
        end
        logratio += wg_sum(wg, local_sum)
    end

    if lane == 1
        accepted = PathIntegralMonteCarlo.metropolis(s.rng, logratio)
        if accepted
            PathIntegralMonteCarlo.write_chain!(s, w.bridge_a, w.pot_a, p0, j0, m)
            PathIntegralMonteCarlo.commit_pairs!(s, p0, j0, m, 1, 0, 0, 1)
        end
        PathIntegralMonteCarlo.finish_force_proposal!(s, accepted)
        PathIntegralMonteCarlo.record!(move.stats, accepted)
        tune && PathIntegralMonteCarlo.tune!(move, s)
    end
    return nothing
end

function attempt_wg!(move::Permute, s, ::Bool, wg::WorkgroupScratch{W}) where {W}
    lane = wg.lane
    N = PathIntegralMonteCarlo.nparticles(s)
    if N < 2
        if lane == 1
            PathIntegralMonteCarlo.record!(move.stats, false)
        end
        return nothing
    end
    w = s.work
    m = clamp(move.slices, 2, s.M - 1)
    n1 = 0
    j0 = 0
    if lane == 1
        n1 = rand(s.choices, 1:N)
        j0 = rand(s.choices, 1:s.M)
    end
    n1, j0 = wg_bcast_ints(wg, (n1, j0))
    jm = j0 + m
    t = m * s.τ
    x1 = view(s.r, :, j0, n1)
    E1 = PathIntegralMonteCarlo.chain_end(s, n1, jm)

    # Parallel forward weights and normalisation
    local_max = -Inf
    # bounds: k ∈ 1:N on w.logweights and s.r
    @inbounds for k in lane:W:N
        lw = PathIntegralMonteCarlo.free_log_propagator(s, x1, PathIntegralMonteCarlo.chain_end(s, k, jm), t) +
            PathIntegralMonteCarlo.free_log_propagator(s, view(s.r, :, j0, k), E1, t)
        w.logweights[k] = lw
        local_max = ifelse(lw > local_max, lw, local_max)
    end
    maxw = wg_max(wg, local_max)
    local_tot = 0.0
    # bounds: k ∈ 1:N on w.logweights
    @inbounds for k in lane:W:N
        ew = exp(w.logweights[k] - maxw)
        w.logweights[k] = ew
        local_tot += ew
    end
    total = wg_sum(wg, local_tot)

    n2 = 0
    if lane == 1
        u = PathIntegralMonteCarlo.uniform(s.rng) * total
        n2 = N
        acc = 0.0
        # bounds: k ∈ 1:N on w.logweights
        @inbounds for k in 1:N
            acc += w.logweights[k]
            if u <= acc
                n2 = k
                break
            end
        end
        n2 == n1 && PathIntegralMonteCarlo.record!(move.stats, false)
    end
    n2 = wg_bcast(wg, n2)
    n2 == n1 && return nothing
    logΣ = maxw + log(total)

    # Parallel backward weights Σ′(n1)
    E2 = PathIntegralMonteCarlo.chain_end(s, n2, jm)
    local_max′ = -Inf
    # bounds: k ∈ 1:N on w.logweights and s.r
    @inbounds for k in lane:W:N
        Ek = k == n1 ? E2 : (k == n2 ? E1 : PathIntegralMonteCarlo.chain_end(s, k, jm))
        lw = PathIntegralMonteCarlo.free_log_propagator(s, x1, Ek, t) +
            PathIntegralMonteCarlo.free_log_propagator(s, view(s.r, :, j0, k), E2, t)
        w.logweights[k] = lw
        local_max′ = ifelse(lw > local_max′, lw, local_max′)
    end
    maxw′ = wg_max(wg, local_max′)
    local_tot′ = 0.0
    # bounds: k ∈ 1:N on w.logweights
    @inbounds for k in lane:W:N
        local_tot′ += exp(w.logweights[k] - maxw′)
    end
    total′ = wg_sum(wg, local_tot′)
    logΣ′ = maxw′ + log(total′)

    lr = 0.0
    if lane == 1
        oldA = PathIntegralMonteCarlo.gather_chain!(w.old_a, s, n1, j0, m)
        oldB = PathIntegralMonteCarlo.gather_chain!(w.old_b, s, n2, j0, m)
        newA = PathIntegralMonteCarlo.propose_bridge!(s, w.bridge_a, view(oldA, :, 1), view(oldB, :, m + 1), m)
        newB = PathIntegralMonteCarlo.propose_bridge!(s, w.bridge_b, view(oldB, :, 1), view(oldA, :, m + 1), m)
        lr = logΣ - logΣ′ +
            PathIntegralMonteCarlo.interior_potential_change!(w.pot_a, s, newA, n1, j0, m) +
            PathIntegralMonteCarlo.interior_potential_change!(w.pot_b, s, newB, n2, j0, m) +
            PathIntegralMonteCarlo.force_change_placed(s, newA, n1, newB, n2, j0, 2:m)
        if PathIntegralMonteCarlo.interacting(s.interaction)
            PathIntegralMonteCarlo.mark_near!(s, view(oldA, :, 1), m, newA, oldA, newB, oldB)
            cached = PathIntegralMonteCarlo.pair_cached(s)
            # bounds: i ∈ 1:m on bridge_a, bridge_b, pair_mutual
            @inbounds for i in 1:m
                pa, j = PathIntegralMonteCarlo.chain_bead(s, n1, j0 + i - 1)
                pb, _ = PathIntegralMonteCarlo.chain_bead(s, n2, j0 + i - 1)
                u_mut = PathIntegralMonteCarlo.pair_link(s, view(newA, :, i), view(newA, :, i + 1), view(newB, :, i), view(newB, :, i + 1), j)
                w.pair_mutual[i] = u_mut
                old_mut = cached ? s.pairs[pb, pa, j] : PathIntegralMonteCarlo.link_action(s, pa, pb, j)
                lr += u_mut - old_mut
            end
        end
    end
    logratio = wg_bcast(wg, lr)

    if PathIntegralMonteCarlo.interacting(s.interaction) && logratio != -Inf
        newA, newB = w.bridge_a, w.bridge_b
        near = w.near
        nnear = w.nnear[]
        cached = PathIntegralMonteCarlo.pair_cached(s)
        total_items = m * nnear
        local_sum = 0.0
        # bounds: i ∈ 1:m, k ∈ 1:nnear, near[k] ∈ 1:N
        @inbounds for idx in lane:W:total_items
            i = (idx - 1) ÷ nnear + 1
            k = idx - (i - 1) * nnear
            q = near[k]
            pa, j = PathIntegralMonteCarlo.chain_bead(s, n1, j0 + i - 1)
            pb, _ = PathIntegralMonteCarlo.chain_bead(s, n2, j0 + i - 1)
            if q == pa || q == pb || !PathIntegralMonteCarlo.link_present(s, q, j)
                if cached
                    w.pair_trial[q, i, 1] = 0.0
                    w.pair_trial[q, i, 2] = 0.0
                end
                continue
            end
            q′, j′ = PathIntegralMonteCarlo.successor(s, q, j)
            bq, bq′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
            u_a = PathIntegralMonteCarlo.pair_link(s, view(newA, :, i), view(newA, :, i + 1), bq, bq′, j)
            if u_a == -Inf
                local_sum = -Inf
                break
            end
            u_b = PathIntegralMonteCarlo.pair_link(s, view(newB, :, i), view(newB, :, i + 1), bq, bq′, j)
            if u_b == -Inf
                local_sum = -Inf
                break
            end
            if cached
                w.pair_trial[q, i, 1] = u_a
                w.pair_trial[q, i, 2] = u_b
                old_a = s.pairs[q, pa, j]
                old_b = s.pairs[q, pb, j]
            else
                pa′, _ = PathIntegralMonteCarlo.successor(s, pa, j)
                pb′, _ = PathIntegralMonteCarlo.successor(s, pb, j)
                old_a = PathIntegralMonteCarlo.pair_link(s, view(s.r, :, j, pa), view(s.r, :, j′, pa′), bq, bq′, j)
                old_b = PathIntegralMonteCarlo.pair_link(s, view(s.r, :, j, pb), view(s.r, :, j′, pb′), bq, bq′, j)
            end
            local_sum += (u_a - old_a) + (u_b - old_b)
        end
        logratio += wg_sum(wg, local_sum)
    end

    if lane == 1
        accepted = PathIntegralMonteCarlo.metropolis(s.rng, logratio)
        accepted && PathIntegralMonteCarlo.commit_permute!(s, n1, n2, j0, m)
        PathIntegralMonteCarlo.finish_force_proposal!(s, accepted)
        PathIntegralMonteCarlo.record!(move.stats, accepted)
    end
    return nothing
end

# Parallel pair action of `m` proposed links in `window[:, 1:(m+1)]` against near particles,
# writing layer 1 of `pair_trial` when `pair_cached(s)` holds. When `skip_self` is true, link `i`
# sits on `(p, j) = chain_bead(s, p0, j0 + i - 1)` and skips `p`; when false (new worldline),
# link `i` sits on slice `mod1(j0 + i - 1, M)` and skips no existing particle.
function wg_window_pair_action!(
        s, window::AbstractMatrix{Float64}, p0::Int, j0::Int, m::Int, skip_self::Bool,
        wg::WorkgroupScratch{W},
    ) where {W}
    PathIntegralMonteCarlo.interacting(s.interaction) || return 0.0
    lane = wg.lane
    w = s.work
    if lane == 1
        PathIntegralMonteCarlo.mark_near!(s, view(window, :, 1), m, window)
    end
    @synchronize()
    near = w.near
    nnear = w.nnear[]
    cached = PathIntegralMonteCarlo.pair_cached(s)
    open = PathIntegralMonteCarlo.worm_open(s)
    total_items = m * nnear
    local_sum = 0.0
    # bounds: i ∈ 1:m, k ∈ 1:nnear, near[k] ∈ 1:N
    @inbounds for idx in lane:W:total_items
        i = (idx - 1) ÷ nnear + 1
        k = idx - (i - 1) * nnear
        q = near[k]
        p, j = skip_self ? PathIntegralMonteCarlo.chain_bead(s, p0, j0 + i - 1) : (0, mod1(j0 + i - 1, s.M))
        if q == p || (open && !PathIntegralMonteCarlo.link_present(s, q, j))
            cached && (w.pair_trial[q, i, 1] = 0.0)
            continue
        end
        q′, j′ = PathIntegralMonteCarlo.successor(s, q, j)
        u = PathIntegralMonteCarlo.pair_link(s, view(window, :, i), view(window, :, i + 1), view(s.r, :, j, q), view(s.r, :, j′, q′), j)
        if u == -Inf
            local_sum = -Inf
            break
        end
        cached && (w.pair_trial[q, i, 1] = u)
        local_sum += u
    end
    return wg_sum(wg, local_sum)
end

# Parallel cached/uncached pair action of `m` existing links along the chain from `(p0, j0)`.
# Uses `CellList` via `mark_within!` when `pruned(s)` and `!pair_cached(s)`.
function wg_cached_window_action(s, p0::Int, j0::Int, m::Int, wg::WorkgroupScratch{W}) where {W}
    PathIntegralMonteCarlo.interacting(s.interaction) || return 0.0
    lane = wg.lane
    N = PathIntegralMonteCarlo.nparticles(s)
    local_sum = 0.0
    if PathIntegralMonteCarlo.pair_cached(s)
        total_items = m * N
        # bounds: i ∈ 1:m, q ∈ 1:N, chain_bead ∈ 1:N × 1:M
        @inbounds for idx in lane:W:total_items
            i = (idx - 1) ÷ N + 1
            q = idx - (i - 1) * N
            p, j = PathIntegralMonteCarlo.chain_bead(s, p0, j0 + i - 1)
            q == p && continue
            local_sum += s.pairs[q, p, j]
        end
        return wg_sum(wg, local_sum)
    elseif !PathIntegralMonteCarlo.pruned(s)
        total_items = m * N
        # bounds: i ∈ 1:m, q ∈ 1:N, chain_bead ∈ 1:N × 1:M
        @inbounds for idx in lane:W:total_items
            i = (idx - 1) ÷ N + 1
            q = idx - (i - 1) * N
            p, j = PathIntegralMonteCarlo.chain_bead(s, p0, j0 + i - 1)
            (q == p || !PathIntegralMonteCarlo.link_present(s, p, j) || !PathIntegralMonteCarlo.link_present(s, q, j)) && continue
            p′, j′ = PathIntegralMonteCarlo.successor(s, p, j)
            q′, _ = PathIntegralMonteCarlo.successor(s, q, j)
            local_sum += PathIntegralMonteCarlo.pair_link(
                s, view(s.r, :, j, p), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), j,
            )
        end
        return wg_sum(wg, local_sum)
    else
        # A window of 1 ≤ m ≤ M links from (p0, j0) spans at most two particles: p0 on j0..M and
        # s.next[p0] on 1..(j0 + m - 1 - M).
        w = s.work
        m1 = min(m, s.M - j0 + 1)
        if lane == 1
            PathIntegralMonteCarlo.mark_within!(s, view(s.r, :, PathIntegralMonteCarlo.centre_slice(s), p0), s.radius[p0])
        end
        @synchronize()
        near = w.near
        nnear1 = w.nnear[]
        # bounds: i ∈ 1:m1, k ∈ 1:nnear1, near[k] ∈ 1:N
        @inbounds for idx in lane:W:(m1 * nnear1)
            i = (idx - 1) ÷ nnear1 + 1
            k = idx - (i - 1) * nnear1
            q = near[k]
            j = j0 + i - 1
            (q == p0 || !PathIntegralMonteCarlo.link_present(s, p0, j) || !PathIntegralMonteCarlo.link_present(s, q, j)) && continue
            p′, j′ = PathIntegralMonteCarlo.successor(s, p0, j)
            q′, _ = PathIntegralMonteCarlo.successor(s, q, j)
            local_sum += PathIntegralMonteCarlo.pair_link(
                s, view(s.r, :, j, p0), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), j,
            )
        end
        if m1 < m
            @synchronize()
            @inbounds p2 = s.next[p0] # bounds: p0 ∈ 1:N
            if lane == 1
                PathIntegralMonteCarlo.mark_within!(s, view(s.r, :, PathIntegralMonteCarlo.centre_slice(s), p2), s.radius[p2])
            end
            @synchronize()
            nnear2 = w.nnear[]
            m2 = m - m1
            # bounds: i ∈ 1:m2, k ∈ 1:nnear2, near[k] ∈ 1:N
            @inbounds for idx in lane:W:(m2 * nnear2)
                i = (idx - 1) ÷ nnear2 + 1
                k = idx - (i - 1) * nnear2
                q = near[k]
                j = i
                (q == p2 || !PathIntegralMonteCarlo.link_present(s, p2, j) || !PathIntegralMonteCarlo.link_present(s, q, j)) && continue
                p′, j′ = PathIntegralMonteCarlo.successor(s, p2, j)
                q′, _ = PathIntegralMonteCarlo.successor(s, q, j)
                local_sum += PathIntegralMonteCarlo.pair_link(
                    s, view(s.r, :, j, p2), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), j,
                )
            end
        end
        return wg_sum(wg, local_sum)
    end
end

function attempt_wg!(move::OpenClose, s, tune::Bool, wg::WorkgroupScratch{W}) where {W}
    lane = wg.lane
    w = s.work
    op = 0
    p = 0
    j = 0
    m_links = 0
    mbar = 0
    g_worm = 0
    lr = 0.0
    if lane == 1
        rng = s.rng
        worldline = s.ensemble isa PathIntegralMonteCarlo.GrandCanonical ? rand(rng, Bool) : false
        open = PathIntegralMonteCarlo.worm_open(s)
        if open
            if worldline
                # remove_worm! (GrandCanonical only)
                p_w, j_w, g_w, mbar_w = PathIntegralMonteCarlo.worm_state(s)
                if @inbounds s.next[p_w] == p_w # bounds: p_w ∈ 1:N
                    op = 4
                    p = p_w
                    m_links = s.M - g_w
                    j = mod1(j_w + g_w, s.M)
                    mbar = mbar_w
                    g_worm = g_w
                    tail = view(s.r, :, j, p)
                    lr = -PathIntegralMonteCarlo.log_insert_weight(s, move, mbar, PathIntegralMonteCarlo.chemical_potential(s.ensemble), PathIntegralMonteCarlo.nparticles(s), PathIntegralMonteCarlo.tail_density(s.potential, s), tail) +
                        s.τ * PathIntegralMonteCarlo.cached_potential(s, p, j, 1:(m_links + 1)) +
                        PathIntegralMonteCarlo.force_change_removed(s, p, j, 1:s.M)
                end
            else
                # close_worm!
                op = 2
                p_w, j_w, g_w, mbar_w = PathIntegralMonteCarlo.worm_state(s)
                p, j, m_links, mbar, g_worm = p_w, j_w, g_w, mbar_w, g_w
                ends = PathIntegralMonteCarlo.gather_chain!(w.old_a, s, p, j, m_links)
                new = PathIntegralMonteCarlo.propose_bridge!(s, w.bridge_a, view(ends, :, 1), view(ends, :, m_links + 1), m_links)
                logρ = PathIntegralMonteCarlo.free_log_propagator(s, view(new, :, 1), view(new, :, m_links + 1), m_links * s.τ)
                lr = PathIntegralMonteCarlo.log_close_weight(s, move, mbar, m_links, logρ) +
                    PathIntegralMonteCarlo.new_potential!(w.pot_a, s, new, j, 2:m_links) +
                    PathIntegralMonteCarlo.force_change_placed(s, new, p, j, 2:m_links)
            end
        else
            if worldline
                # insert_worm! (GrandCanonical only)
                if PathIntegralMonteCarlo.nparticles(s) < PathIntegralMonteCarlo.capacity(s)
                    op = 3
                    mbar = PathIntegralMonteCarlo.largest_gap(move, s)
                    j = rand(rng, 1:s.M)
                    g_worm = rand(rng, 1:mbar)
                    m_links = s.M - g_worm
                    walk = view(w.bridge_a, :, 1:(m_links + 1))
                    q = PathIntegralMonteCarlo.tail_density(s.potential, s)
                    tail = PathIntegralMonteCarlo.draw_tail!(rng, view(walk, :, 1), q, s.L)
                    PathIntegralMonteCarlo.free_walk!(rng, walk, s.L, s.τ, s.λ)
                    lr = PathIntegralMonteCarlo.log_insert_weight(s, move, mbar, PathIntegralMonteCarlo.chemical_potential(s.ensemble), PathIntegralMonteCarlo.nparticles(s) + 1, q, tail) +
                        PathIntegralMonteCarlo.new_potential!(w.pot_a, s, w.bridge_a, j, 1:(m_links + 1)) +
                        PathIntegralMonteCarlo.force_change_inserted(s, w.bridge_a, j, 1:(m_links + 1))
                end
            else
                # open_worm!
                if PathIntegralMonteCarlo.nparticles(s) >= 1
                    op = 1
                    mbar = PathIntegralMonteCarlo.largest_gap(move, s)
                    p = rand(rng, 1:PathIntegralMonteCarlo.nparticles(s))
                    j = rand(rng, 1:s.M)
                    m_links = rand(rng, 1:mbar)
                    g_worm = m_links
                    old = PathIntegralMonteCarlo.gather_chain!(w.old_a, s, p, j, m_links)
                    logρ = PathIntegralMonteCarlo.free_log_propagator(s, view(old, :, 1), view(old, :, m_links + 1), m_links * s.τ)
                    lr = -PathIntegralMonteCarlo.log_close_weight(s, move, mbar, m_links, logρ) +
                        s.τ * PathIntegralMonteCarlo.cached_potential(s, p, j, 2:m_links) +
                        PathIntegralMonteCarlo.force_change_removed(s, p, j, 2:m_links)
                end
            end
        end
        if op == 0
            PathIntegralMonteCarlo.record!(move.stats, false)
            tune && PathIntegralMonteCarlo.tune!(move, s)
        end
    end
    (op, p, j, m_links, mbar, g_worm), (logratio,) = wg_bcast(wg, (op, p, j, m_links, mbar, g_worm), (lr,))
    op == 0 && return nothing

    if op == 1 || op == 4
        logratio -= wg_cached_window_action(s, p, j, m_links, wg)
    elseif op == 2
        logratio += wg_window_pair_action!(s, w.bridge_a, p, j, m_links, true, wg)
    else
        logratio += wg_window_pair_action!(s, w.bridge_a, 0, j, m_links, false, wg)
    end

    if lane == 1
        accepted = PathIntegralMonteCarlo.metropolis(s.rng, logratio)
        if accepted
            if op == 1
                PathIntegralMonteCarlo.set_worm!(s, p, j, m_links, mbar)
                PathIntegralMonteCarlo.clear_links!(s, p, j, m_links)
            elseif op == 2
                PathIntegralMonteCarlo.write_chain!(s, w.bridge_a, w.pot_a, p, j, m_links)
                PathIntegralMonteCarlo.set_worm!(s, 0, 0, 0)
                PathIntegralMonteCarlo.commit_pairs!(s, p, j, m_links, 1, 0, 0, 1)
            elseif op == 3
                PathIntegralMonteCarlo.commit_insert_worm!(s, j, m_links, g_worm, mbar)
            else
                PathIntegralMonteCarlo.set_worm!(s, 0, 0, 0)
                PathIntegralMonteCarlo.remove_worldline!(s, p)
            end
        end
        PathIntegralMonteCarlo.finish_force_proposal!(s, accepted)
        PathIntegralMonteCarlo.record!(move.stats, accepted)
        tune && PathIntegralMonteCarlo.tune!(move, s)
    end
    return nothing
end

# Lane-1 proposal for partial worm advance/recede (1 ≤ k ≤ K), shared by GrandCanonical and Canonical.
# Returns `(op, p0, j0, lr)` where `op == 0` marks an immediately rejected step (bounds violated),
# `1` = head advance, `2` = head recede, `3` = tail advance, `4` = tail recede.
function wg_propose_partial_worm!(
        s, at_head::Bool, advance::Bool, k::Int, p_w::Int, j_w::Int, g_w::Int, limit_w::Int,
    )
    w = s.work
    rng = s.rng
    return if at_head
        if advance
            k < g_w || return 0, 0, 0, 0.0
            walk = view(w.bridge_a, :, 1:(k + 1))
            for d in 1:s.dim
                @inbounds walk[d, 1] = s.r[d, j_w, p_w] # bounds: d ∈ 1:s.dim
            end
            PathIntegralMonteCarlo.free_walk!(rng, walk, s.L, s.τ, s.λ)
            lr = PathIntegralMonteCarlo.new_potential!(w.pot_a, s, w.bridge_a, j_w, 2:(k + 1)) +
                PathIntegralMonteCarlo.force_change_placed(s, w.bridge_a, p_w, j_w, 2:(k + 1))
            return 1, p_w, j_w, lr
        else
            g_w + k <= limit_w || return 0, 0, 0, 0.0
            p0, j0 = j_w > k ? (p_w, j_w - k) : (PathIntegralMonteCarlo.predecessor(s, p_w), j_w - k + s.M)
            lr = s.τ * PathIntegralMonteCarlo.cached_potential(s, p0, j0, 2:(k + 1)) +
                PathIntegralMonteCarlo.force_change_removed(s, p0, j0, 2:(k + 1))
            return 2, p0, j0, lr
        end
    else
        if advance
            k < g_w || return 0, 0, 0, 0.0
            walk = view(w.old_a, :, 1:(k + 1))
            pt, jt = PathIntegralMonteCarlo.chain_bead(s, p_w, j_w + g_w)
            for d in 1:s.dim
                @inbounds walk[d, 1] = s.r[d, jt, pt] # bounds: d ∈ 1:s.dim
            end
            PathIntegralMonteCarlo.free_walk!(rng, walk, s.L, s.τ, s.λ)
            @inbounds for i in 1:(k + 1), d in 1:s.dim # bounds: i ∈ 1:(k+1) ≤ M, d ∈ 1:s.dim
                w.bridge_a[d, i] = walk[d, k + 2 - i]
            end
            p0, j0 = PathIntegralMonteCarlo.chain_bead(s, p_w, j_w + g_w - k)
            lr = PathIntegralMonteCarlo.new_potential!(w.pot_a, s, w.bridge_a, j0, 1:k) +
                PathIntegralMonteCarlo.force_change_placed(s, w.bridge_a, p0, j0, 1:k)
            return 3, p0, j0, lr
        else
            g_w + k <= limit_w || return 0, 0, 0, 0.0
            p0, j0 = PathIntegralMonteCarlo.chain_bead(s, p_w, j_w + g_w)
            lr = s.τ * PathIntegralMonteCarlo.cached_potential(s, p0, j0, 1:k) +
                PathIntegralMonteCarlo.force_change_removed(s, p0, j0, 1:k)
            return 4, p0, j0, lr
        end
    end
end

function attempt_wg!(move::AdvanceRecede, s, ::Bool, wg::WorkgroupScratch{W}) where {W}
    lane = wg.lane
    w = s.work
    op = 0
    p0 = 0
    j0 = 0
    k_links = 0
    aux1 = 0
    aux2 = 0
    aux3 = 0
    lr = 0.0
    if lane == 1
        rng = s.rng
        p_w, j_w, g_w, limit_w = PathIntegralMonteCarlo.worm_state(s)
        K = min(move.slices, limit_w - 1)
        if s.ensemble isa PathIntegralMonteCarlo.GrandCanonical
            at_head, advance = rand(rng, Bool), rand(rng, Bool)
            k = rand(rng, 1:(K + 1))
            if k <= K
                k_links = k
                op, p0, j0, lr = wg_propose_partial_worm!(s, at_head, advance, k, p_w, j_w, g_w, limit_w)
            else
                # Whole worldline advance or recede (GrandCanonical)
                if advance
                    n = PathIntegralMonteCarlo.nparticles(s)
                    if n < PathIntegralMonteCarlo.capacity(s)
                        op = 5
                        M = s.M
                        k_links = M
                        a, σ = PathIntegralMonteCarlo.worldline_start(s, at_head)
                        walk = view(w.old_a, :, 1:(M + 1))
                        pe, je = at_head ? (a, σ - 1) : PathIntegralMonteCarlo.chain_bead(s, a, σ)
                        for d in 1:s.dim
                            @inbounds walk[d, 1] = s.r[d, je, pe] # bounds: d ∈ 1:s.dim
                        end
                        PathIntegralMonteCarlo.free_walk!(rng, walk, s.L, s.τ, s.λ)
                        @inbounds for i in 1:(M + 1), d in 1:s.dim # bounds: i ∈ 1:(M+1), d ∈ 1:s.dim
                            w.bridge_a[d, i] = walk[d, at_head ? i : M + 2 - i]
                        end
                        new_range, j_raw = at_head ? (2:(M + 1), σ - 1) : (1:M, σ)
                        p0 = 0
                        j0 = mod1(j_raw, M)
                        aux1 = a
                        aux2 = σ
                        aux3 = at_head ? 1 : 0
                        lr = s.β * PathIntegralMonteCarlo.chemical_potential(s.ensemble) + log(n / (n + 1)) +
                            PathIntegralMonteCarlo.new_potential!(w.pot_a, s, w.bridge_a, j_raw, new_range) +
                            PathIntegralMonteCarlo.force_change_inserted(s, w.bridge_a, j_raw, new_range)
                    end
                else
                    if @inbounds s.next[p_w] != p_w # bounds: p_w ∈ 1:N
                        op = 6
                        n = PathIntegralMonteCarlo.nparticles(s)
                        k_links = s.M
                        a, σ = at_head ? (PathIntegralMonteCarlo.predecessor(s, p_w), j_w + 1) : PathIntegralMonteCarlo.worldline_start(s, false)
                        p0, j0 = PathIntegralMonteCarlo.chain_bead(s, a, at_head ? σ - 1 : σ)
                        aux1 = a
                        aux2 = σ
                        aux3 = at_head ? 1 : 0
                        lr = -s.β * PathIntegralMonteCarlo.chemical_potential(s.ensemble) + log(n / (n - 1)) +
                            s.τ * PathIntegralMonteCarlo.cached_potential(s, a, σ, 1:s.M) +
                            PathIntegralMonteCarlo.force_change_removed(s, a, σ, 1:s.M)
                    end
                end
            end
        elseif K >= 1
            # Canonical
            at_head, advance = rand(rng, Bool), rand(rng, Bool)
            k = rand(rng, 1:K)
            k_links = k
            op, p0, j0, lr = wg_propose_partial_worm!(s, at_head, advance, k, p_w, j_w, g_w, limit_w)
        end
        op == 0 && PathIntegralMonteCarlo.record!(move.stats, false)
    end
    (op, p0, j0, k_links, aux1, aux2, aux3), (logratio,) = wg_bcast(wg, (op, p0, j0, k_links, aux1, aux2, aux3), (lr,))
    op == 0 && return nothing

    if op == 1 || op == 3
        logratio += wg_window_pair_action!(s, w.bridge_a, p0, j0, k_links, true, wg)
    elseif op == 5
        logratio += wg_window_pair_action!(s, w.bridge_a, 0, j0, k_links, false, wg)
    else
        logratio -= wg_cached_window_action(s, p0, j0, k_links, wg)
    end

    if lane == 1
        accepted = PathIntegralMonteCarlo.metropolis(s.rng, logratio)
        if accepted
            p_w, j_w, g_w = PathIntegralMonteCarlo.worm_state(s)
            if op == 1
                PathIntegralMonteCarlo.commit_advance_worm!(s, p0, j0, k_links, g_w)
            elseif op == 2
                PathIntegralMonteCarlo.set_worm!(s, p0, j0, g_w + k_links)
                PathIntegralMonteCarlo.clear_links!(s, p0, j0, k_links)
            elseif op == 3
                PathIntegralMonteCarlo.commit_advance_tail!(s, p_w, j_w, p0, j0, k_links, g_w)
            elseif op == 4
                PathIntegralMonteCarlo.set_worm!(s, p_w, j_w, g_w + k_links)
                PathIntegralMonteCarlo.clear_links!(s, p0, j0, k_links)
            elseif op == 5
                PathIntegralMonteCarlo.commit_advance_worldline!(s, aux1, aux2, aux3 == 1)
            else
                PathIntegralMonteCarlo.commit_recede_worldline!(s, aux1, aux2, aux3 == 1)
            end
        end
        PathIntegralMonteCarlo.finish_force_proposal!(s, accepted)
        PathIntegralMonteCarlo.record!(move.stats, accepted)
    end
    return nothing
end

function attempt_wg!(move::Swap, s, ::Bool, wg::WorkgroupScratch{W}) where {W}
    lane = wg.lane
    N = PathIntegralMonteCarlo.nparticles(s)
    if N < 2
        if lane == 1
            PathIntegralMonteCarlo.record!(move.stats, false)
        end
        return nothing
    end
    w = s.work
    m = clamp(move.slices, 1, s.M - 1)
    p, j, g = PathIntegralMonteCarlo.worm_state(s)
    jm = j + m
    t = m * s.τ
    xh = view(s.r, :, j, p)
    R_swap = PathIntegralMonteCarlo.swap_cutoff(s, t)

    if PathIntegralMonteCarlo.swap_uses_cutoff(s, R_swap)
        ncand = 0
        if lane == 1
            ncand = PathIntegralMonteCarlo.collect_swap_candidates!(s, xh, jm, t, R_swap, p, 0, 0)
            ncand == 0 && PathIntegralMonteCarlo.record!(move.stats, false)
        end
        ncand = wg_bcast(wg, ncand)
        ncand == 0 && return nothing

        local_max = -Inf
        # bounds: i ∈ 1:ncand ≤ N on w.logweights
        @inbounds for i in lane:W:ncand
            lw = w.logweights[i]
            local_max = ifelse(lw > local_max, lw, local_max)
        end
        maxw = wg_max(wg, local_max)
        local_tot = 0.0
        # bounds: i ∈ 1:ncand ≤ N on w.logweights
        @inbounds for i in lane:W:ncand
            ew = exp(w.logweights[i] - maxw)
            w.logweights[i] = ew
            local_tot += ew
        end
        total = wg_sum(wg, local_tot)

        d = 0
        ncand′ = 0
        if lane == 1
            u = PathIntegralMonteCarlo.uniform(s.rng) * total
            idx = 0
            acc = 0.0
            # bounds: i ∈ 1:ncand ≤ N on w.logweights
            @inbounds for i in 1:ncand
                acc += w.logweights[i]
                if u <= acc
                    idx = i
                    break
                end
            end
            idx == 0 && (idx = ncand)
            @inbounds d_cand = w.near[idx] # bounds: idx ∈ 1:ncand
            xδ, Eα = view(s.r, :, j, d_cand), PathIntegralMonteCarlo.chain_end(s, d_cand, jm)
            if PathIntegralMonteCarlo.squared_distance(xδ, Eα, s.L) <= R_swap * R_swap
                @inbounds w.logweights[1] = PathIntegralMonteCarlo.free_log_propagator(s, xδ, Eα, t) # bounds: N ≥ 2
                ncand′ = PathIntegralMonteCarlo.collect_swap_candidates!(s, xδ, jm, t, R_swap, d_cand, p, 1)
                d = d_cand
            else
                PathIntegralMonteCarlo.record!(move.stats, false)
            end
        end
        d, ncand′ = wg_bcast_ints(wg, (d, ncand′))
        d == 0 && return nothing
        logΣ = maxw + log(total)

        local_max′ = -Inf
        # bounds: i ∈ 1:ncand′ ≤ N on w.logweights
        @inbounds for i in lane:W:ncand′
            lw = w.logweights[i]
            local_max′ = ifelse(lw > local_max′, lw, local_max′)
        end
        maxw′ = wg_max(wg, local_max′)
        local_tot′ = 0.0
        # bounds: i ∈ 1:ncand′ ≤ N on w.logweights
        @inbounds for i in lane:W:ncand′
            local_tot′ += exp(w.logweights[i] - maxw′)
        end
        total′ = wg_sum(wg, local_tot′)
        logΣ′ = maxw′ + log(total′)
    else
        local_max = -Inf
        # bounds: k ∈ 1:N on w.logweights
        @inbounds for k in lane:W:N
            lw = k == p ? -Inf : PathIntegralMonteCarlo.free_log_propagator(s, xh, PathIntegralMonteCarlo.chain_end(s, k, jm), t)
            w.logweights[k] = lw
            local_max = ifelse(lw > local_max, lw, local_max)
        end
        maxw = wg_max(wg, local_max)
        local_tot = 0.0
        # bounds: k ∈ 1:N on w.logweights
        @inbounds for k in lane:W:N
            ew = exp(w.logweights[k] - maxw)
            w.logweights[k] = ew
            local_tot += ew
        end
        total = wg_sum(wg, local_tot)

        d = 0
        if lane == 1
            u = PathIntegralMonteCarlo.uniform(s.rng) * total
            acc = 0.0
            # bounds: k ∈ 1:N on w.logweights
            @inbounds for k in 1:N
                acc += w.logweights[k]
                if u <= acc && k != p
                    d = k
                    break
                end
            end
            d == 0 && (d = p == N ? N - 1 : N)
        end
        d = wg_bcast(wg, d)
        logΣ = maxw + log(total)

        xδ, Eα = view(s.r, :, j, d), PathIntegralMonteCarlo.chain_end(s, d, jm)
        local_max′ = -Inf
        # bounds: k ∈ 1:N on w.logweights
        @inbounds for k in lane:W:N
            lw = k == d ? -Inf : PathIntegralMonteCarlo.free_log_propagator(s, xδ, k == p ? Eα : PathIntegralMonteCarlo.chain_end(s, k, jm), t)
            w.logweights[k] = lw
            local_max′ = ifelse(lw > local_max′, lw, local_max′)
        end
        maxw′ = wg_max(wg, local_max′)
        local_tot′ = 0.0
        # bounds: k ∈ 1:N on w.logweights
        @inbounds for k in lane:W:N
            local_tot′ += exp(w.logweights[k] - maxw′)
        end
        total′ = wg_sum(wg, local_tot′)
        logΣ′ = maxw′ + log(total′)
    end

    lr = 0.0
    if lane == 1
        old = PathIntegralMonteCarlo.gather_chain!(w.old_a, s, d, j, m)
        new = PathIntegralMonteCarlo.propose_bridge!(s, w.bridge_a, xh, view(old, :, m + 1), m)
        lr = logΣ - logΣ′ + PathIntegralMonteCarlo.interior_potential_change!(w.pot_a, s, new, d, j, m) +
            PathIntegralMonteCarlo.force_change_placed(s, new, d, j, 2:m)
        if PathIntegralMonteCarlo.interacting(s.interaction)
            PathIntegralMonteCarlo.mark_near!(s, view(old, :, 1), m, new, old)
        end
    end
    logratio = wg_bcast(wg, lr)

    if PathIntegralMonteCarlo.interacting(s.interaction)
        new = w.bridge_a
        near = w.near
        nnear = w.nnear[]
        cached = PathIntegralMonteCarlo.pair_cached(s)
        total_items = m * nnear
        local_sum = 0.0
        # bounds: i ∈ 1:m, k ∈ 1:nnear, near[k] ∈ 1:N
        @inbounds for idx in lane:W:total_items
            i = (idx - 1) ÷ nnear + 1
            k = idx - (i - 1) * nnear
            q = near[k]
            qp, jj = PathIntegralMonteCarlo.chain_bead(s, d, j + i - 1)
            if q == qp || !PathIntegralMonteCarlo.link_present(s, q, jj)
                cached && (w.pair_trial[q, i, 1] = 0.0)
                continue
            end
            q′, jj′ = PathIntegralMonteCarlo.successor(s, q, jj)
            b, b′ = view(s.r, :, jj, q), view(s.r, :, jj′, q′)
            u_new = PathIntegralMonteCarlo.pair_link(s, view(new, :, i), view(new, :, i + 1), b, b′, jj)
            if u_new == -Inf
                local_sum = -Inf
                break
            end
            cached && (w.pair_trial[q, i, 1] = u_new)
            u_old = if cached
                s.pairs[q, qp, jj]
            else
                qp′, _ = PathIntegralMonteCarlo.successor(s, qp, jj)
                PathIntegralMonteCarlo.pair_link(s, view(s.r, :, jj, qp), view(s.r, :, jj′, qp′), b, b′, jj)
            end
            local_sum += u_new - u_old
        end
        logratio += wg_sum(wg, local_sum)
    end

    if lane == 1
        accepted = PathIntegralMonteCarlo.metropolis(s.rng, logratio)
        accepted && PathIntegralMonteCarlo.commit_swap!(s, p, d, j, m, g)
        PathIntegralMonteCarlo.finish_force_proposal!(s, accepted)
        PathIntegralMonteCarlo.record!(move.stats, accepted)
    end
    return nothing
end

# Evaluate a batch of `B <= W` Multi-Try Metropolis displacements in parallel across `W` lanes.
# Lanes are partitioned into `B` groups of `g = W ÷ B` lanes; each group evaluates one trial's
# potential and pair-action change (using `CellList` when active) and reduces into `wg.trial_lw[1:B]`.
@inline function wg_shifted_pos(
        r, j::Int, p::Int, from_chosen::Bool,
        c1::Float64, c2::Float64, c3::Float64,
        s1::Float64, s2::Float64, s3::Float64,
        L::Float64, dim::Int,
    )
    # bounds: d ∈ 1:dim ≤ 3, j ∈ 1:M, p ∈ 1:N on System arrays
    @inbounds begin
        b1 = from_chosen ? PathIntegralMonteCarlo.wrap(r[1, j, p] + c1, L) : r[1, j, p]
        x1 = PathIntegralMonteCarlo.wrap(b1 + s1, L)
        x2 = if dim >= 2
            b2 = from_chosen ? PathIntegralMonteCarlo.wrap(r[2, j, p] + c2, L) : r[2, j, p]
            PathIntegralMonteCarlo.wrap(b2 + s2, L)
        else
            0.0
        end
        x3 = if dim >= 3
            b3 = from_chosen ? PathIntegralMonteCarlo.wrap(r[3, j, p] + c3, L) : r[3, j, p]
            PathIntegralMonteCarlo.wrap(b3 + s3, L)
        else
            0.0
        end
    end
    return PathIntegralMonteCarlo.RegVec3(x1, x2, x3, dim)
end

function wg_eval_multitry_batch!(
        s, ncycle::Int, B::Int, from_chosen::Bool, c1::Float64, c2::Float64, c3::Float64,
        δ_chosen::Float64, δ_max::Float64, step::Float64, wg::WorkgroupScratch{W},
    ) where {W}
    lane = wg.lane
    trial_shifts = wg.trial_shifts
    trial_lw = wg.trial_lw
    smem = wg.smem
    w = s.work
    M, L, τ, dim = s.M, s.L, s.τ, s.dim
    g = W ÷ B
    active = lane <= B * g
    t = active ? (lane - 1) ÷ g + 1 : 1
    sub = active ? (lane - 1) - (t - 1) * g + 1 : 1

    # bounds: t ∈ 1:B ≤ W on (3, W) trial_shifts
    @inbounds begin
        s1 = trial_shifts[1, t]
        s2 = dim >= 2 ? trial_shifts[2, t] : 0.0
        s3 = dim >= 3 ? trial_shifts[3, t] : 0.0
    end
    δ_shift = sqrt(s1 * s1 + s2 * s2 + s3 * s3)
    δ_bound_t = from_chosen ? δ_chosen + δ_shift : δ_shift

    local_sum = 0.0
    if active
        total_beads = ncycle * M
        # bounds: c ∈ 1:ncycle ≤ N, j ∈ 1:M, d ∈ 1:dim ≤ 3 on System arrays
        @inbounds for idx in sub:g:total_beads
            c = (idx - 1) ÷ M + 1
            j = idx - (c - 1) * M
            p = w.cycle[c]
            PathIntegralMonteCarlo.bead_present(s, p, j) || continue
            x = wg_shifted_pos(s.r, j, p, from_chosen, c1, c2, c3, s1, s2, s3, L, dim)
            v = PathIntegralMonteCarlo.bead_potential(s, x, j)
            local_sum -= τ * (v - s.pot[j, p])
        end
    end

    if PathIntegralMonteCarlo.interacting(s.interaction)
        cached = PathIntegralMonteCarlo.pair_cached(s)
        use_cells = PathIntegralMonteCarlo.cells_active(s)
        jc = PathIntegralMonteCarlo.centre_slice(s)
        open = PathIntegralMonteCarlo.worm_open(s)
        N = PathIntegralMonteCarlo.nparticles(s)
        δ_bound_max = from_chosen ? δ_chosen + δ_max : δ_max
        for c in 1:ncycle
            @inbounds p = w.cycle[c] # bounds: c ∈ 1:ncycle ≤ N
            if use_cells
                c > 1 && @synchronize()
                if lane == 1
                    PathIntegralMonteCarlo.mark_within!(s, view(s.r, :, jc, p), nextfloat(s.radius[p] + δ_bound_max))
                end
                @synchronize()
                n_cand = w.nnear[]
            else
                n_cand = N
            end
            if active && local_sum != -Inf
                total_items = n_cand * M
                # bounds: k ∈ 1:n_cand, j ∈ 1:M, q ∈ 1:N on System arrays
                @inbounds for idx in sub:g:total_items
                    k = (idx - 1) ÷ M + 1
                    j = idx - (k - 1) * M
                    q = use_cells ? w.near[k] : k
                    (w.incycle[q] || PathIntegralMonteCarlo.apart(s, p, q, δ_bound_t)) && continue
                    present = !open || (PathIntegralMonteCarlo.link_present(s, p, j) && PathIntegralMonteCarlo.link_present(s, q, j))
                    present || continue
                    p′, j′ = PathIntegralMonteCarlo.successor(s, p, j)
                    q′, _ = PathIntegralMonteCarlo.successor(s, q, j)
                    a_new = wg_shifted_pos(s.r, j, p, from_chosen, c1, c2, c3, s1, s2, s3, L, dim)
                    a′_new = wg_shifted_pos(s.r, j′, p′, from_chosen, c1, c2, c3, s1, s2, s3, L, dim)
                    b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                    u = PathIntegralMonteCarlo.pair_link(s, a_new, a′_new, b, b′, j)
                    if u == -Inf
                        local_sum = -Inf
                        break
                    end
                    u_old = cached ? s.pairs[q, p, j] : PathIntegralMonteCarlo.pair_link(s, view(s.r, :, j, p), view(s.r, :, j′, p′), b, b′, j)
                    local_sum += u - u_old
                end
            end
        end
        if ncycle > 1 && active && local_sum != -Inf
            ε = PathIntegralMonteCarlo.shift_rounding(s, from_chosen ? 2 * step : step)
            # bounds: c, e ∈ 1:ncycle ≤ N, j ∈ 1:M on System arrays
            @inbounds for c in 1:(ncycle - 1)
                p = w.cycle[c]
                for e in (c + 1):ncycle
                    q = w.cycle[e]
                    PathIntegralMonteCarlo.apart(s, p, q, ε) && continue
                    for j in sub:g:M
                        present = !open || (PathIntegralMonteCarlo.link_present(s, p, j) && PathIntegralMonteCarlo.link_present(s, q, j))
                        present || continue
                        p′, j′ = PathIntegralMonteCarlo.successor(s, p, j)
                        q′, _ = PathIntegralMonteCarlo.successor(s, q, j)
                        a_new = wg_shifted_pos(s.r, j, p, from_chosen, c1, c2, c3, s1, s2, s3, L, dim)
                        a′_new = wg_shifted_pos(s.r, j′, p′, from_chosen, c1, c2, c3, s1, s2, s3, L, dim)
                        b_new = wg_shifted_pos(s.r, j, q, from_chosen, c1, c2, c3, s1, s2, s3, L, dim)
                        b′_new = wg_shifted_pos(s.r, j′, q′, from_chosen, c1, c2, c3, s1, s2, s3, L, dim)
                        u = PathIntegralMonteCarlo.pair_link(s, a_new, a′_new, b_new, b′_new, j)
                        if u == -Inf
                            local_sum = -Inf
                            break
                        end
                        u_old = cached ? s.pairs[q, p, j] : PathIntegralMonteCarlo.pair_link(
                                s, view(s.r, :, j, p), view(s.r, :, j′, p′),
                                view(s.r, :, j, q), view(s.r, :, j′, q′), j,
                            )
                        local_sum += u - u_old
                    end
                    local_sum == -Inf && break
                end
                local_sum == -Inf && break
            end
        end
    end

    # Reduce each trial's `g` lanes into `trial_lw[1:B]` in one barrier.
    # bounds: lane ∈ 1:W on smem, 1:B on trial_lw
    @inbounds smem[lane] = active ? local_sum : 0.0
    @synchronize()
    if lane <= B
        acc = 0.0
        base = (lane - 1) * g
        # bounds: base + sidx <= B * g <= W on smem, lane ∈ 1:B ≤ W on trial_lw
        @inbounds begin
            for sidx in 1:g
                acc += smem[base + sidx]
            end
            trial_lw[lane] = acc
        end
    end
    @synchronize()
    return nothing
end

function attempt_wg!(move::MultiTryDisplace, s, tune::Bool, wg::WorkgroupScratch{W}) where {W}
    lane = wg.lane
    N = PathIntegralMonteCarlo.nparticles(s)
    if N < 1
        if lane == 1
            PathIntegralMonteCarlo.record!(move.stats, false)
            tune && PathIntegralMonteCarlo.tune!(move, s)
        end
        return nothing
    end
    # Fallback for coupled forces (Takahashi-Imada) or dim > 3: exact serial on lane 1.
    if PathIntegralMonteCarlo.coupled_forces(s) || !(s.action isa PathIntegralMonteCarlo.Primitive) || s.dim > 3
        if lane == 1
            accepted = PathIntegralMonteCarlo.attempt!(move, s)
            PathIntegralMonteCarlo.record!(move.stats, accepted)
            tune && PathIntegralMonteCarlo.tune!(move, s)
        end
        return nothing
    end

    w = s.work
    dim = s.dim
    K = move.trials
    trial_shifts = wg.trial_shifts
    trial_u = wg.trial_u
    trial_lw = wg.trial_lw

    ncycle = 0
    if lane == 1
        p = rand(PathIntegralMonteCarlo.fixed_particle_number(s) ? s.choices : s.rng, 1:N)
        while true
            ncycle += 1
            @inbounds begin # bounds: ncycle ≤ N and p ∈ 1:N
                w.cycle[ncycle] = p
                w.incycle[p] = true
                p = s.next[p]
                p == w.cycle[1] && break
            end
        end
    end
    ncycle = wg_bcast(wg, ncycle)
    step = move.step[]

    # Step 1: forward trials in batches of B = min(K - k0, W)
    log_sum_y = -Inf
    k0 = 0
    while k0 < K
        B = min(K - k0, W)
        δ_max = 0.0
        if lane == 1
            # bounds: t ∈ 1:B ≤ W, d ∈ 1:dim ≤ 3
            @inbounds for t in 1:B
                r2 = 0.0
                for d in 1:dim
                    sd = step * (2 * PathIntegralMonteCarlo.uniform(s.rng) - 1)
                    trial_shifts[d, t] = sd
                    r2 += sd * sd
                end
                trial_u[t] = PathIntegralMonteCarlo.uniform(s.rng)
                r = sqrt(r2)
                δ_max = ifelse(r > δ_max, r, δ_max)
            end
        end
        δ_max = wg_bcast(wg, δ_max)

        wg_eval_multitry_batch!(s, ncycle, B, false, 0.0, 0.0, 0.0, 0.0, δ_max, step, wg)

        if lane == 1
            chosen = view(w.old_a, :, 1)
            # bounds: t ∈ 1:B ≤ W, d ∈ 1:dim ≤ 3
            @inbounds for t in 1:B
                lw = trial_lw[t]
                if lw != -Inf
                    first_finite = log_sum_y == -Inf
                    log_sum_y = PathIntegralMonteCarlo.logaddexp_exact(log_sum_y, lw)
                    if first_finite || trial_u[t] < exp(lw - log_sum_y)
                        for d in 1:dim
                            chosen[d] = trial_shifts[d, t]
                        end
                    end
                end
            end
        end
        k0 += B
        k0 < K && @synchronize()
    end

    log_sum_y = wg_bcast(wg, log_sum_y)
    if log_sum_y == -Inf
        if lane == 1
            @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
                w.incycle[w.cycle[c]] = false
            end
            PathIntegralMonteCarlo.record!(move.stats, false)
            tune && PathIntegralMonteCarlo.tune!(move, s)
        end
        return nothing
    end

    # Broadcast chosen shift to all lanes for backward reference evaluation
    # bounds: w.old_a has dim rows
    @inbounds begin
        c1 = w.old_a[1, 1]
        c2 = dim >= 2 ? w.old_a[2, 1] : 0.0
        c3 = dim >= 3 ? w.old_a[3, 1] : 0.0
    end
    δ_chosen = sqrt(c1 * c1 + c2 * c2 + c3 * c3)

    # Step 2: K - 1 reference points around y_j, plus x_K* = x (lw = 0.0)
    log_sum_x = 0.0
    m0 = 0
    while m0 < K - 1
        B = min(K - 1 - m0, W)
        δ_max = 0.0
        if lane == 1
            # bounds: t ∈ 1:B ≤ W, d ∈ 1:dim ≤ 3
            @inbounds for t in 1:B
                r2 = 0.0
                for d in 1:dim
                    sd = step * (2 * PathIntegralMonteCarlo.uniform(s.rng) - 1)
                    trial_shifts[d, t] = sd
                    r2 += sd * sd
                end
                r = sqrt(r2)
                δ_max = ifelse(r > δ_max, r, δ_max)
            end
        end
        δ_max = wg_bcast(wg, δ_max)

        wg_eval_multitry_batch!(s, ncycle, B, true, c1, c2, c3, δ_chosen, δ_max, step, wg)

        if lane == 1
            @inbounds for t in 1:B # bounds: t ∈ 1:B ≤ W
                log_sum_x = PathIntegralMonteCarlo.logaddexp_exact(log_sum_x, trial_lw[t])
            end
        end
        @synchronize()
        m0 += B
    end

    # Step 3: accept/reject and commit on lane 1
    if lane == 1
        accepted = PathIntegralMonteCarlo.metropolis(s.rng, log_sum_y - log_sum_x)
        if accepted
            PathIntegralMonteCarlo.commit_multitry_displace!(s, ncycle, view(w.old_a, :, 1), step)
        end
        @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
            w.incycle[w.cycle[c]] = false
        end
        PathIntegralMonteCarlo.record!(move.stats, accepted)
        tune && PathIntegralMonteCarlo.tune!(move, s)
    end
    return nothing
end

# Workgroup-per-chain rejection-free EventChainDisplace: all `W` lanes evaluate candidate
# inter-cycle partner collision distances in parallel using independent per-lane Philox4x32
# streams seeded from one block of `s.rng` per event segment, then reduce via `wg_argmin`.
function attempt_wg!(move::EventChainDisplace, s, ::Bool, wg::WorkgroupScratch{W}) where {W}
    lane = wg.lane
    N = PathIntegralMonteCarlo.nparticles(s)
    if PathIntegralMonteCarlo.sector(s) != PathIntegralMonteCarlo.Sector.Z || N < 1
        if lane == 1
            PathIntegralMonteCarlo.record!(move.stats, false)
        end
        return nothing
    end
    w = s.work
    α = 0
    dir_sign = 0
    ncycles = 0
    active_rep = 0
    if lane == 1
        α = PathIntegralMonteCarlo.ec_rand_int(s.rng, s.dim)
        dir_sign = PathIntegralMonteCarlo.uniform(s.rng) < 0.5 ? 1 : -1
        # bounds: p ∈ 1:N ⊆ 1:capacity
        @inbounds for p in 1:N
            w.incycle[p] && continue
            ncycles += 1
            w.cycle[ncycles] = p
            q = p
            while !w.incycle[q]
                w.incycle[q] = true
                q = s.next[q]
            end
        end
        @inbounds for p in 1:N # bounds: p ∈ 1:N ⊆ 1:capacity
            w.incycle[p] = false
        end
        active_rep = @inbounds w.cycle[PathIntegralMonteCarlo.ec_rand_int(s.rng, ncycles)] # bounds: 1 ≤ idx ≤ ncycles ≤ N
    end
    α, dir_sign, ncycles, active_rep = wg_bcast_ints(wg, (α, dir_sign, ncycles, active_rep))
    dir = Float64(dir_sign)

    if ncycles == 1 || !PathIntegralMonteCarlo.interacting(s.interaction)
        if lane == 1
            ncycle = 0
            q = active_rep
            @inbounds while true # bounds: permutation is a bijection on 1:N
                ncycle += 1
                w.cycle[ncycle] = q
                q = s.next[q]
                q == active_rep && break
            end
            PathIntegralMonteCarlo.ec_advance_cycle!(s, ncycle, α, dir * move.chain_length)
            PathIntegralMonteCarlo.record!(move.stats, true)
        end
        return nothing
    end

    U = s.interaction
    ctx = PathIntegralMonteCarlo.ec_context(U)
    is_pruned = PathIntegralMonteCarlo.pruned(s)
    cached = PathIntegralMonteCarlo.pair_cached(s)
    jc = PathIntegralMonteCarlo.centre_slice(s)
    L = s.L
    halfL = 0.5 * L
    invL = inv(L)
    M = s.M
    ℓ_rem = move.chain_length
    ℓ_tol = 1.0e-14 * move.chain_length

    while ℓ_rem > ℓ_tol
        ncycle = 0
        sub_key = UInt64(0)
        sub_stream_base = UInt64(0)
        if lane == 1
            q = active_rep
            @inbounds while true # bounds: permutation is a bijection on 1:N
                ncycle += 1
                w.cycle[ncycle] = q
                w.incycle[q] = true
                q = s.next[q]
                q == active_rep && break
            end
            blk = PathIntegralMonteCarlo.next_block!(s.rng)
            sub_key = PathIntegralMonteCarlo.join64(blk[1], blk[2])
            sub_stream_base = PathIntegralMonteCarlo.join64(blk[3], blk[4])
        end
        ncycle, sub_key, sub_stream_base = wg_bcast(wg, ncycle, sub_key, sub_stream_base)
        sub_stream = sub_stream_base ⊻ UInt64(lane)
        @inbounds wg.lane_ctr[lane] = UInt64(0) # bounds: lane_ctr has W entries when EventChainDisplace is active
        lane_rng = PathIntegralMonteCarlo.PhiloxStream(sub_key, sub_stream, view(wg.lane_ctr, lane))

        local_s_best = min(ℓ_rem, halfL)
        local_winner = 0
        # bounds: c ∈ 1:ncycle ≤ N, q ∈ 1:N ⊆ 1:capacity
        @inbounds for c in 1:ncycle
            p = w.cycle[c]
            for q in lane:W:N
                w.incycle[q] && continue
                is_pruned && PathIntegralMonteCarlo.transverse_apart(s, p, q, α, jc, invL) && continue
                s_ev = PathIntegralMonteCarlo.pair_event_distance(U, s, p, q, α, dir, local_s_best, lane_rng, 1.0, ctx)
                if s_ev < local_s_best
                    local_s_best = s_ev
                    local_winner = q
                end
            end
        end

        s_best, winner = wg_argmin(wg, local_s_best, local_winner)
        delta = dir * s_best
        if delta != 0.0
            if cached
                if lane == 1
                    PathIntegralMonteCarlo.ec_advance_cycle!(s, ncycle, α, delta)
                end
            else
                # Parallelize uncached worldline coordinate updates across lanes for GPU throughput.
                # bounds: c ∈ 1:ncycle ≤ N, j ∈ 1:M, α ∈ 1:dim
                @inbounds for c in 1:ncycle
                    p = w.cycle[c]
                    for j in lane:W:M
                        s.r[α, j, p] = PathIntegralMonteCarlo.wrap(s.r[α, j, p] + delta, L)
                    end
                end
                @synchronize()
                if lane == 1
                    @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
                        PathIntegralMonteCarlo.refresh_bounds!(s, w.cycle[c])
                    end
                end
            end
        end
        if lane == 1
            @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
                w.incycle[w.cycle[c]] = false
            end
        end
        @synchronize()

        ℓ_rem -= s_best
        if winner != 0
            active_rep = winner
        end
    end

    if lane == 1
        PathIntegralMonteCarlo.record!(move.stats, true)
    end
    return nothing
end

@inline function step_wg!(move, s, tune::Bool, wg::WorkgroupScratch{W}) where {W}
    if PathIntegralMonteCarlo.is_applicable(move, PathIntegralMonteCarlo.sector(s))
        attempt_wg!(move, s, tune, wg)
    end
    @synchronize()
    return nothing
end

@inline select_and_step_wg!(::Tuple{}, ::Tuple{}, ::Float64, s, ::Bool, ::WorkgroupScratch) = nothing
@inline function select_and_step_wg!(moves::Tuple, cumulative::Tuple, u::Float64, s, tune::Bool, wg::WorkgroupScratch{W}) where {W}
    if u <= first(cumulative) || length(moves) == 1
        step_wg!(first(moves), s, tune, wg)
    else
        select_and_step_wg!(Base.tail(moves), Base.tail(cumulative), u, s, tune, wg)
    end
    return nothing
end

@inline has_multitry_move(::Tuple{}) = Val(false)
@inline has_multitry_move(moves::Tuple) =
    first(moves) isa MultiTryDisplace ? Val(true) : has_multitry_move(Base.tail(moves))

@inline has_event_chain_move(::Tuple{}) = Val(false)
@inline has_event_chain_move(moves::Tuple) =
    first(moves) isa EventChainDisplace ? Val(true) : has_event_chain_move(Base.tail(moves))

@kernel function move_workgroup_kernel!(b, cumulative, steps::Int, tune::Bool, ::Val{W}, ::Val{MTR}, ::Val{EC}) where {W, MTR, EC}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    imem = @localmem Int (EC ? W : 1,)
    iscratch = @localmem Int (8,)
    fscratch = @localmem Float64 (4,)
    trial_shifts = @localmem Float64 (MTR ? 3 : 1, MTR ? W : 1)
    trial_u = @localmem Float64 (MTR ? W : 1,)
    trial_lw = @localmem Float64 (MTR ? W : 1,)
    lane_ctr = @localmem UInt64 (EC ? W : 1,)
    u64scratch = @localmem UInt64 (EC ? 2 : 1,)
    wg = WorkgroupScratch(Val(W), lane, smem, imem, iscratch, fscratch, trial_shifts, trial_u, trial_lw, lane_ctr, u64scratch)
    s = PathIntegralMonteCarlo.chain(b, c)
    moves = PathIntegralMonteCarlo.chain_moves(b, c)
    for _ in 1:steps
        u = lane == 1 ? PathIntegralMonteCarlo.uniform(s.choices) : 0.0
        u = wg_bcast(wg, u)
        select_and_step_wg!(moves, cumulative, u, s, tune, wg)
    end
end


# Workgroup-per-chain ThermodynamicEnergy observable kernel: splits the O(N M) kinetic/potential
# loop and the O(N^2 M) pair-derivative loop across `W` lanes with balanced pairing.
@kernel function observe_energy_workgroup_kernel!(b, observable, ::Val{W}) where {W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    s = PathIntegralMonteCarlo.chain(b, c)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    active = PathIntegralMonteCarlo.observes(o, PathIntegralMonteCarlo.sector(s))
    N = active ? PathIntegralMonteCarlo.nparticles(s) : 0
    M = s.M
    local_kin = 0.0
    local_pot = 0.0
    local_reach = 0.0
    total_beads = N * M
    # bounds: p ∈ 1:N, j ∈ 1:M under the System shape invariant
    @inbounds for idx in lane:W:total_beads
        p = (idx - 1) ÷ M + 1
        j = idx - (p - 1) * M
        p′, j′ = PathIntegralMonteCarlo.successor(s, p, j)
        rr, far = PathIntegralMonteCarlo.squared_distance_and_reach(view(s.r, :, j′, p′), view(s.r, :, j, p), s.L)
        local_kin += rr
        local_reach = ifelse(far > local_reach, far, local_reach)
        local_pot += PathIntegralMonteCarlo.energy_potential(s.action, s, j, p)
    end
    kinetic = wg_sum(smem, local_kin, lane, Val(W))
    pot = wg_sum(smem, local_pot, lane, Val(W))
    reach = wg_max(smem, local_reach, lane, Val(W))

    local_pair = 0.0
    if active && PathIntegralMonteCarlo.interacting(s.interaction)
        halfN = N >> 1
        # bounds: p1, p2, q ∈ 1:N, j ∈ 1:M under the System shape invariant
        @inbounds for idx in lane:W:halfN
            p1 = idx
            for q in (p1 + 1):N
                PathIntegralMonteCarlo.apart(s, p1, q, 0.0) && continue
                for j in 1:M
                    local_pair += PathIntegralMonteCarlo.link_action_derivative(s, p1, q, j)
                end
            end
            p2 = N - idx
            if p2 > p1
                for q in (p2 + 1):N
                    PathIntegralMonteCarlo.apart(s, p2, q, 0.0) && continue
                    for j in 1:M
                        local_pair += PathIntegralMonteCarlo.link_action_derivative(s, p2, q, j)
                    end
                end
            end
        end
    end
    pair = wg_sum(smem, local_pair, lane, Val(W))

    if lane == 1 && active
        PathIntegralMonteCarlo.images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ)) || (kinetic = PathIntegralMonteCarlo.link_image_sums(s)[1])
        pot += PathIntegralMonteCarlo.force_energy(s)
        E = s.dim * N / (2 * s.τ) - kinetic / (4 * s.λ * s.τ^2 * M) + pot / M - pair / M
        push!(o.acc, E)
    end
end

function launch_wg_observable!(backend, b_state, obs::ThermodynamicEnergy, n::Int, ::Val{W}) where {W}
    observe_energy_workgroup_kernel!(backend, W)(b_state, obs, Val(W); ndrange = n * W)
    return nothing
end

# Workgroup-per-chain CentroidVirialEnergy observable kernel: lane 1 unwraps permutation cycles
# into `o.delta` and computes the cycle kinetic term, then all `W` lanes split the external
# potential/virial and pair-virial loops (CellList-accelerated when `cells_active(s)` holds)
# and reduce via `wg_sum` in `@localmem`.
@kernel function observe_centroid_virial_workgroup_kernel!(b, observable, ::Val{W}) where {W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    g_smem = @localmem Float64 (3, W)
    s = PathIntegralMonteCarlo.chain(b, c)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    active = PathIntegralMonteCarlo.observes(o, PathIntegralMonteCarlo.sector(s))
    N = active ? PathIntegralMonteCarlo.nparticles(s) : 0
    M = s.M
    dim = s.dim
    delta = o.delta

    kinetic = 0.0
    if lane == 1 && N > 0
        kinetic = PathIntegralMonteCarlo.centroid_cycle_kinetic!(o, s)
    end
    @synchronize()

    local_ext = 0.0
    if N > 0 && !(s.potential isa PathIntegralMonteCarlo.NoPotential)
        if s.action isa PathIntegralMonteCarlo.Primitive && dim <= 3
            g_lane = view(g_smem, 1:dim, lane)
            total_beads = N * M
            # bounds: p ∈ 1:N, j ∈ 1:M, d ∈ 1:dim ≤ 3 on System arrays and g_smem
            @inbounds for idx in lane:W:total_beads
                p = (idx - 1) ÷ M + 1
                j = idx - (p - 1) * M
                v = PathIntegralMonteCarlo.potential_and_gradient!(g_lane, s.potential, view(s.r, :, j, p))
                dg = 0.0
                for d in 1:dim
                    dg += delta[d, j, p] * g_lane[d]
                end
                local_ext += v + 0.5 * dg
            end
        elseif lane == 1
            # bounds: p ∈ 1:N, j ∈ 1:M under the System shape invariant
            @inbounds for p in 1:N, j in 1:M
                local_ext += PathIntegralMonteCarlo.centroid_virial_potential(s.action, s, delta, j, p)
            end
        end
    end
    ext_pot = wg_sum(smem, local_ext, lane, Val(W))

    local_pair = 0.0
    if N >= 2 && PathIntegralMonteCarlo.interacting(s.interaction)
        L = s.L
        invL = inv(L)
        if PathIntegralMonteCarlo.cells_active(s)
            jc = PathIntegralMonteCarlo.centre_slice(s)
            near = s.work.near
            for p in 1:(N - 1)
                p > 1 && @synchronize()
                if lane == 1
                    # bounds: p ∈ 1:N, jc ∈ 1:M under the System shape invariant
                    @inbounds PathIntegralMonteCarlo.mark_within!(s, view(s.r, :, jc, p), s.radius[p])
                end
                @synchronize()
                n_cand = s.work.nnear[]
                total_items = n_cand * M
                # bounds: k ∈ 1:n_cand, j ∈ 1:M, near[k] ∈ 1:N
                @inbounds for idx in lane:W:total_items
                    k = (idx - 1) ÷ M + 1
                    j = idx - (k - 1) * M
                    q = near[k]
                    q > p || continue
                    if PathIntegralMonteCarlo.has_pair_action_gradients(s.interaction)
                        local_pair += PathIntegralMonteCarlo.centroid_pair_virial_link(
                            s.interaction, s.r, s.next, delta, p, q, j, M, dim, L, invL, s.τ, s.λ,
                        )
                    else
                        local_pair += PathIntegralMonteCarlo.centroid_pair_virial_bead(
                            s.interaction, s.r, delta, p, q, j, dim, L, invL, s.τ, s.λ,
                        )
                    end
                end
            end
        else
            # bounds: p, q ∈ 1:N, j ∈ 1:M under the System shape invariant
            @inbounds for p in 1:(N - 1)
                n_q = N - p
                total_items = n_q * M
                for idx in lane:W:total_items
                    k = (idx - 1) ÷ M
                    j = idx - k * M
                    q = p + 1 + k
                    PathIntegralMonteCarlo.apart(s, p, q, 0.0) && continue
                    if PathIntegralMonteCarlo.has_pair_action_gradients(s.interaction)
                        local_pair += PathIntegralMonteCarlo.centroid_pair_virial_link(
                            s.interaction, s.r, s.next, delta, p, q, j, M, dim, L, invL, s.τ, s.λ,
                        )
                    else
                        local_pair += PathIntegralMonteCarlo.centroid_pair_virial_bead(
                            s.interaction, s.r, delta, p, q, j, dim, L, invL, s.τ, s.λ,
                        )
                    end
                end
            end
        end
    end
    pair_pot = wg_sum(smem, local_pair, lane, Val(W))

    if lane == 1 && active
        if N == 0
            push!(o.acc, 0.0)
        else
            pot = N * M * PathIntegralMonteCarlo.interaction_self_energy(s.interaction) + ext_pot + pair_pot + PathIntegralMonteCarlo.centroid_force_virial(s, delta)
            push!(o.acc, kinetic + pot / M)
        end
    end
end

function launch_wg_observable!(backend, b_state, obs::CentroidVirialEnergy, n::Int, ::Val{W}) where {W}
    observe_centroid_virial_workgroup_kernel!(backend, W)(b_state, obs, Val(W); ndrange = n * W)
    return nothing
end

# Workgroup-per-chain PairCorrelation g(r) observable kernel: accumulates exact integer bin counts
# per lane in bank-conflict-free `@localmem Int32 (W, B)` tiles (16 KB total, single pass for
# `nbins <= B`, e.g. `B = 128` at `W = 32`), then reduces disjoint bins across lanes with zero
# atomics and zero race conditions. Uses `CellList` when `pair_correlation_uses_cells(o, s)` holds.
# Under `Chin`, odd and even slices carry different `slice_position_weight(s, j)`, so `hist_smem`
# is flushed and weighted per slice `j`.
@kernel function observe_pair_correlation_workgroup_kernel!(b, observable, ::Val{W}, ::Val{B}) where {W, B}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    hist_smem = @localmem Int32 (W, B)
    iscratch = @localmem Int (2,)
    s = PathIntegralMonteCarlo.chain(b, c)
    o = PathIntegralMonteCarlo.chain_observable(observable, b.layout, c)
    active = PathIntegralMonteCarlo.observes(o, PathIntegralMonteCarlo.sector(s))
    N = active ? PathIntegralMonteCarlo.nparticles(s) : 0
    nbins = PathIntegralMonteCarlo.npoints(o.profile)
    Δ = o.rmax / nbins
    rmax2 = nextfloat(o.rmax * o.rmax)
    dim = s.dim
    M = s.M
    L = s.L
    invL = inv(L)
    twoV = 2.0 * L^dim
    use_cells = active && PathIntegralMonteCarlo.pair_correlation_uses_cells(o, s)

    bin_lo = 1
    while bin_lo <= nbins
        bin_hi = min(nbins, bin_lo + B - 1)
        tile_len = bin_hi - bin_lo + 1
        if s.action isa PathIntegralMonteCarlo.Chin
            if N >= 2
                for j in 1:M
                    # bounds: lane ∈ 1:W, b_idx ∈ 1:tile_len ≤ B on hist_smem
                    @inbounds for b_idx in 1:tile_len
                        hist_smem[lane, b_idx] = Int32(0)
                    end
                    if lane == 1
                        PathIntegralMonteCarlo.observed_slice(s, j)
                    end
                    @synchronize()
                    x = s.work.slice
                    # bounds: p, q ∈ 1:N on x, i - bin_lo + 1 ∈ 1:tile_len ≤ B
                    @inbounds for p in 1:(N - 1)
                        for q in (p + lane):W:N
                            rr = PathIntegralMonteCarlo.matrix_pair_squared_distance(x, p, q, L, invL, dim)
                            rr <= rmax2 || continue
                            i = floor(Int, sqrt(rr) / Δ) + 1
                            if bin_lo <= i <= bin_hi
                                hist_smem[lane, i - bin_lo + 1] += Int32(1)
                            end
                        end
                    end
                    @synchronize()
                    wj = PathIntegralMonteCarlo.slice_position_weight(s, j)
                    # bounds: l ∈ 1:W, b_idx ∈ 1:tile_len ≤ B; lanes own disjoint bins i ∈ bin_lo:bin_hi
                    @inbounds for b_idx in lane:W:tile_len
                        cnt = Int32(0)
                        for l in 1:W
                            cnt += hist_smem[l, b_idx]
                        end
                        if cnt != 0
                            i = bin_lo + b_idx - 1
                            PathIntegralMonteCarlo.add_numerator!(
                                o.profile, i,
                                Float64(cnt) * wj * (twoV / PathIntegralMonteCarlo.radial_shell_volume(dim, Δ, i)),
                            )
                        end
                    end
                    @synchronize()
                end
            end
        else
            # bounds: lane ∈ 1:W, b_idx ∈ 1:tile_len ≤ B on hist_smem
            @inbounds for b_idx in 1:tile_len
                hist_smem[lane, b_idx] = Int32(0)
            end

            if N >= 2
                if use_cells
                    cl = s.cells
                    near = s.work.near
                    rmax_pad = o.rmax * (1 + 1.0e-9)
                    max_rad = cl.max_radius[]
                    inv_c_pad = cl.inv_cell * (1 + 1.0e-9)
                    for p in 1:(N - 1)
                        p > 1 && @synchronize()
                        if lane == 1
                            # bounds: p ∈ 1:N on s.radius, iscratch has 2 entries
                            @inbounds begin
                                kp = floor(Int, (rmax_pad + s.radius[p] + max_rad) * inv_c_pad) + 1
                                iscratch[1] = PathIntegralMonteCarlo.collect_pairs_within_cells!(s, p, o.rmax, kp)
                            end
                        end
                        @synchronize()
                        @inbounds n_cand = iscratch[1] # bounds: iscratch has 2 entries
                        total_items = n_cand * M
                        # bounds: k ∈ 1:n_cand, j ∈ 1:M, near[k] ∈ 1:N, i - bin_lo + 1 ∈ 1:tile_len ≤ B
                        @inbounds for idx in lane:W:total_items
                            k = (idx - 1) ÷ M + 1
                            j = idx - (k - 1) * M
                            q = near[k]
                            rr = PathIntegralMonteCarlo.bead_squared_distance(s.r, p, q, j, L, invL, dim)
                            rr <= rmax2 || continue
                            i = floor(Int, sqrt(rr) / Δ) + 1
                            if bin_lo <= i <= bin_hi
                                hist_smem[lane, i - bin_lo + 1] += Int32(1)
                            end
                        end
                    end
                elseif s.action isa PathIntegralMonteCarlo.Primitive
                    # bounds: p, q ∈ 1:N, j ∈ 1:M, i - bin_lo + 1 ∈ 1:tile_len ≤ B
                    @inbounds for p in 1:(N - 1)
                        n_q = N - p
                        total_items = n_q * M
                        for idx in lane:W:total_items
                            k = (idx - 1) ÷ M
                            j = idx - k * M
                            q = p + 1 + k
                            rr = PathIntegralMonteCarlo.bead_squared_distance(s.r, p, q, j, L, invL, dim)
                            rr <= rmax2 || continue
                            i = floor(Int, sqrt(rr) / Δ) + 1
                            if bin_lo <= i <= bin_hi
                                hist_smem[lane, i - bin_lo + 1] += Int32(1)
                            end
                        end
                    end
                else
                    for j in 1:M
                        j > 1 && @synchronize()
                        if lane == 1
                            PathIntegralMonteCarlo.observed_slice(s, j)
                        end
                        @synchronize()
                        x = s.work.slice
                        # bounds: p, q ∈ 1:N on x, i - bin_lo + 1 ∈ 1:tile_len ≤ B
                        @inbounds for p in 1:(N - 1)
                            for q in (p + lane):W:N
                                rr = PathIntegralMonteCarlo.matrix_pair_squared_distance(x, p, q, L, invL, dim)
                                rr <= rmax2 || continue
                                i = floor(Int, sqrt(rr) / Δ) + 1
                                if bin_lo <= i <= bin_hi
                                    hist_smem[lane, i - bin_lo + 1] += Int32(1)
                                end
                            end
                        end
                    end
                end
            end

            @synchronize()
            if active
                # bounds: l ∈ 1:W, b_idx ∈ 1:tile_len ≤ B; lanes own disjoint bins i ∈ bin_lo:bin_hi
                @inbounds for b_idx in lane:W:tile_len
                    cnt = Int32(0)
                    for l in 1:W
                        cnt += hist_smem[l, b_idx]
                    end
                    if cnt != 0
                        i = bin_lo + b_idx - 1
                        PathIntegralMonteCarlo.add_numerator!(o.profile, i, Float64(cnt) * (twoV / PathIntegralMonteCarlo.radial_shell_volume(dim, Δ, i)))
                    end
                end
            end
            @synchronize()
        end
        bin_lo += B
    end

    if lane == 1 && active
        PathIntegralMonteCarlo.add_denominator!(o.profile, 1, Float64(M * N * (N - 1)))
        PathIntegralMonteCarlo.end_sample!(o.profile)
    end
end

function launch_wg_observable!(backend, b_state, obs::PairCorrelation, n::Int, ::Val{W}) where {W}
    observe_pair_correlation_workgroup_kernel!(backend, W)(b_state, obs, Val(W), Val(4096 ÷ W); ndrange = n * W)
    return nothing
end
launch_wg_observable!(backend, b_state, obs, n::Int, ::Val{W}) where {W} = (observe_kernel!(backend)(b_state, obs; ndrange = n); nothing)
