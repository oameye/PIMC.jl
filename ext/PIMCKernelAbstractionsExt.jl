# The executor `KernelEx(backend)` on a device: either one work-item per chain (`lanes_per_chain = 1`),
# running `sweep!` of the core on its chain, or one workgroup of `lanes_per_chain` lanes per chain,
# splitting the inner particle and pair-action loops across lanes and reducing in workgroup local memory.
# Adapt moves the storage of a `Chains` batch to the device and back.
module PIMCKernelAbstractionsExt

using Adapt: Adapt, adapt
using KernelAbstractions: Backend, @index, @kernel, @localmem, @synchronize, synchronize
using PIMC: PIMC, AdvanceRecede, BinningAccumulator, CentroidVirialEnergy, Chains, Compressibility,
    CondensateFraction, ContactPropagator, Density, Displace, GreensFunction, HistogramAccumulator, KernelEx,
    LocalWinding, OneBodyDensityMatrix, OpenClose, OpticalLattice, PairDistance, PairPotentialPropagator,
    ParticleNumber, PermutationCycles, Permute, RatioAccumulator, RegionDensityMatrix, Reshape,
    RotationalSuperfluidFraction, ScaledInteraction, Swap, ThermodynamicEnergy, VirialEnergy, WindingNumber,
    WindingSuperfluidFraction

Adapt.@adapt_structure Chains
Adapt.@adapt_structure PIMC.TemperingState
Adapt.@adapt_structure PIMC.CellList
Adapt.@adapt_structure OpticalLattice
Adapt.@adapt_structure ContactPropagator
Adapt.@adapt_structure PairPotentialPropagator
Adapt.@adapt_structure ScaledInteraction
Adapt.@adapt_structure PIMC.MoveStats
Adapt.@adapt_structure PIMC.SectorLedger
Adapt.@adapt_structure Displace
Adapt.@adapt_structure Reshape
Adapt.@adapt_structure Permute
Adapt.@adapt_structure OpenClose
Adapt.@adapt_structure AdvanceRecede
Adapt.@adapt_structure Swap
Adapt.@adapt_structure BinningAccumulator
Adapt.@adapt_structure RatioAccumulator
Adapt.@adapt_structure HistogramAccumulator
Adapt.@adapt_structure PIMC.EndCandidates
Adapt.@adapt_structure ThermodynamicEnergy
Adapt.@adapt_structure VirialEnergy
Adapt.@adapt_structure CentroidVirialEnergy
Adapt.@adapt_structure Density
Adapt.@adapt_structure PairDistance
Adapt.@adapt_structure PermutationCycles
Adapt.@adapt_structure WindingNumber
Adapt.@adapt_structure WindingSuperfluidFraction
Adapt.@adapt_structure LocalWinding
Adapt.@adapt_structure RotationalSuperfluidFraction
Adapt.@adapt_structure ParticleNumber
Adapt.@adapt_structure Compressibility
Adapt.@adapt_structure CondensateFraction
Adapt.@adapt_structure OneBodyDensityMatrix
Adapt.@adapt_structure PIMC.PreparedOscillator
Adapt.@adapt_structure RegionDensityMatrix

function Adapt.adapt_structure(to, o::GreensFunction{S}) where {S}
    return GreensFunction{S}(
        adapt(to, o.worm), o.τ, o.L, o.volume,
        adapt(to, o.vectors), adapt(to, o.row), adapt(to, o.multiplicity), adapt(to, o.k),
        adapt(to, o.ends), adapt(to, o.head_waves), adapt(to, o.tail_waves), adapt(to, o.terms),
        adapt(to, o.profile),
    )
end

# Steps of one move-kernel launch at most, so that no launch runs for long.
const LAUNCH_STEPS = 20_000

# Move kernel (one work-item per chain): runs `steps` Monte Carlo steps with no observable code
# inlined, compiled once per (potential, interaction, action, moves) regardless of observables.
@kernel function move_kernel!(b, cumulative, steps::Int, tune::Bool)
    c = @index(Global, Linear)
    PIMC.sweep!(PIMC.chain(b, c), PIMC.chain_moves(b, c), cumulative, steps, (), typemax(Int), tune)
end

# ---------------------------------------------------------------------------------------------
# Workgroup-per-chain move kernel: `W` lanes cooperate on chain `c = @index(Group, Linear)`.
# Lane 1 draws from the chain's PhiloxStreams and writes state updates; all `W` lanes split the
# O(N) / O(nnear * M) particle and pair-action loops and reduce via `@localmem` + `@synchronize()`.

@inline function wg_sum(smem, val::Float64, lane::Int, ::Val{W}) where {W}
    # bounds: smem has W entries and lane ∈ 1:W from workgroupsize = W
    @inbounds smem[lane] = val
    @synchronize()
    stride = W >> 1
    while stride >= 1
        if lane <= stride
            @inbounds smem[lane] += smem[lane + stride]
        end
        @synchronize()
        stride >>= 1
    end
    @inbounds res = smem[1]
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
            @inbounds a = smem[lane]
            @inbounds b = smem[lane + stride]
            @inbounds smem[lane] = ifelse(a >= b, a, b)
        end
        @synchronize()
        stride >>= 1
    end
    @inbounds res = smem[1]
    @synchronize()
    return res
end

function attempt_wg!(move::Displace, s, tune::Bool, lane::Int, smem, iscratch, fscratch, ::Val{W}) where {W}
    N = PIMC.nparticles(s)
    if N < 1
        if lane == 1
            PIMC.record!(move.stats, false)
            tune && PIMC.tune!(move, s)
        end
        return nothing
    end
    w = s.work
    M = s.M
    if lane == 1
        ncycle = 0
        p = rand(s.choices, 1:N)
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
            @inbounds w.shift[d] = move.step[] * (2 * PIMC.uniform(s.rng) - 1)
        end
        lr = 0.0
        # bounds: c ∈ 1:ncycle ≤ N, j ∈ 1:M, d ∈ 1:s.dim on System arrays
        @inbounds for c in 1:ncycle, j in 1:M
            pc = w.cycle[c]
            for d in 1:s.dim
                x = PIMC.wrap(s.r[d, j, pc] + w.shift[d], s.L)
                w.point[d] = x
                w.moved_cycle[d, j, c] = x
            end
            v = PIMC.bead_potential(s, w.point)
            w.pot_cycle[j, c] = v
            PIMC.bead_present(s, pc, j) && (lr -= s.τ * (v - s.pot[j, pc]))
        end
        lr += PIMC.force_change_shifted(s, ncycle)
        # bounds: iscratch has 4 entries, fscratch has 3 entries
        @inbounds begin
            iscratch[1] = ncycle
            fscratch[2] = lr
            fscratch[3] = sqrt(PIMC.sum_abs2(w.shift))
        end
    end
    @synchronize()
    # bounds: iscratch has 4 entries, fscratch has 3 entries
    @inbounds begin
        ncycle = iscratch[1]
        logratio = fscratch[2]
        δ = fscratch[3]
    end

    if PIMC.interacting(s.interaction)
        cached = PIMC.pair_cached(s)
        use_cells = PIMC.cells_active(s)
        jc = PIMC.centre_slice(s)
        local_sum = 0.0
        for c in 1:ncycle
            # bounds: c ∈ 1:ncycle ≤ N
            @inbounds p = w.cycle[c]
            c′ = c == ncycle ? 1 : c + 1
            if cached
                if lane == 1
                    if use_cells
                        PIMC.mark_within!(s, view(s.r, :, jc, p), nextfloat(s.radius[p] + δ))
                        n_cand = w.nnear[]
                    else
                        n_cand = N
                    end
                    # bounds: each partner q ∉ cycle is added at most once, so npartners[c] ≤ N - 1
                    @inbounds begin
                        w.npartners[c] = 0
                        for k in 1:n_cand
                            q = use_cells ? w.near[k] : k
                            (w.incycle[q] || PIMC.apart(s, p, q, δ)) && continue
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
                        present = PIMC.link_present(s, p, j) && PIMC.link_present(s, q, j)
                        j′, cj′ = j < M ? (j + 1, c) : (1, c′)
                        q′, _ = PIMC.successor(s, q, j)
                        a, a′ = view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′)
                        b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                        u = PIMC.pair_link(s, a, a′, b, b′)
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
                        PIMC.mark_within!(s, view(s.r, :, jc, p), nextfloat(s.radius[p] + δ))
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
                        (w.incycle[q] || PIMC.apart(s, p, q, δ)) && continue
                        present = PIMC.link_present(s, p, j) && PIMC.link_present(s, q, j)
                        present || continue
                        j′, cj′ = j < M ? (j + 1, c) : (1, c′)
                        q′, _ = PIMC.successor(s, q, j)
                        p′, _ = PIMC.successor(s, p, j)
                        a, a′ = view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′)
                        b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                        u = PIMC.pair_link(s, a, a′, b, b′)
                        if u == -Inf
                            local_sum = -Inf
                            break
                        end
                        u_old = PIMC.pair_link(s, view(s.r, :, j, p), view(s.r, :, j′, p′), b, b′)
                        local_sum += u - u_old
                    end
                end
            end
        end

        if ncycle > 1
            ε = PIMC.shift_rounding(s, move.step[])
            # bounds: c, e ∈ 1:ncycle ≤ N, j ∈ 1:M
            @inbounds for c in 1:(ncycle - 1), e in (c + 1):ncycle
                p, q = w.cycle[c], w.cycle[e]
                PIMC.apart(s, p, q, ε) && continue
                c′, e′ = c + 1, e == ncycle ? 1 : e + 1
                if cached && lane == 1
                    w.npartners[c] += 1
                    w.partners[w.npartners[c], c] = q
                    w.npartners[e] += 1
                    w.partners[w.npartners[e], e] = p
                end
                if local_sum != -Inf
                    for j in lane:W:M
                        present = PIMC.link_present(s, p, j) && PIMC.link_present(s, q, j)
                        !cached && !present && continue
                        j′, cj′, ej′ = j < M ? (j + 1, c, e) : (1, c′, e′)
                        u = PIMC.pair_link(
                            s, view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′),
                            view(w.moved_cycle, :, j, e), view(w.moved_cycle, :, j′, ej′),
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
                            p′, _ = PIMC.successor(s, p, j)
                            q′, _ = PIMC.successor(s, q, j)
                            u_old = PIMC.pair_link(
                                s, view(s.r, :, j, p), view(s.r, :, j′, p′),
                                view(s.r, :, j, q), view(s.r, :, j′, q′),
                            )
                            local_sum += u - u_old
                        end
                    end
                end
            end
        end
        logratio += wg_sum(smem, local_sum, lane, Val(W))
    end

    if lane == 1
        accepted = PIMC.metropolis(s.rng, logratio)
        if accepted
            # bounds: c ∈ 1:ncycle ≤ N
            @inbounds for c in 1:ncycle
                pc = w.cycle[c]
                PIMC.move_worldline!(s, pc, view(w.moved_cycle, :, :, c), view(w.pot_cycle, :, c))
                PIMC.commit_worldline_pairs!(s, pc, c)
            end
        end
        PIMC.finish_force_proposal!(s, accepted)
        # bounds: c ∈ 1:ncycle ≤ N
        @inbounds for c in 1:ncycle
            w.incycle[w.cycle[c]] = false
        end
        PIMC.record!(move.stats, accepted)
        tune && PIMC.tune!(move, s)
    end
    return nothing
end

function attempt_wg!(move::Reshape, s, tune::Bool, lane::Int, smem, iscratch, fscratch, ::Val{W}) where {W}
    N = PIMC.nparticles(s)
    if N < 1
        if lane == 1
            PIMC.record!(move.stats, false)
            tune && PIMC.tune!(move, s)
        end
        return nothing
    end
    w = s.work
    if lane == 1
        m = rand(s.choices, 2:clamp(move.slices[], 2, s.M - 1))
        p0 = rand(s.choices, 1:N)
        j0 = rand(s.choices, 1:s.M)
        ok = PIMC.window_present(s, p0, j0, m) ? 1 : 0
        # bounds: iscratch has 4 entries
        @inbounds begin
            iscratch[1] = m
            iscratch[2] = p0
            iscratch[3] = j0
            iscratch[4] = ok
        end
        if ok == 1
            old, new = w.old_a, w.bridge_a
            PIMC.gather_chain!(old, s, p0, j0, m)
            PIMC.propose_bridge!(s, new, view(old, :, 1), view(old, :, m + 1), m)
            lr = PIMC.interior_potential_change!(w.pot_a, s, new, p0, j0, m) +
                PIMC.force_change_placed(s, new, p0, j0, 2:m)
            @inbounds fscratch[2] = lr # bounds: fscratch has 3 entries
            if PIMC.interacting(s.interaction)
                PIMC.mark_near!(s, view(old, :, 1), m, new, old)
            end
        else
            PIMC.record!(move.stats, false)
            tune && PIMC.tune!(move, s)
        end
    end
    @synchronize()
    # bounds: iscratch has 4 entries
    @inbounds begin
        m = iscratch[1]
        p0 = iscratch[2]
        j0 = iscratch[3]
        ok = iscratch[4]
    end
    ok == 1 || return nothing

    @inbounds logratio = fscratch[2] # bounds: fscratch has 3 entries
    if PIMC.interacting(s.interaction)
        new = w.bridge_a
        near = w.near
        nnear = w.nnear[]
        cached = PIMC.pair_cached(s)
        total_items = m * nnear
        local_sum = 0.0
        # bounds: i ∈ 1:m, k ∈ 1:nnear, near[k] ∈ 1:N
        @inbounds for idx in lane:W:total_items
            i = (idx - 1) ÷ nnear + 1
            k = idx - (i - 1) * nnear
            q = near[k]
            p, j = PIMC.chain_bead(s, p0, j0 + i - 1)
            if q == p || !PIMC.link_present(s, q, j)
                cached && (w.pair_trial[q, i, 1] = 0.0)
                continue
            end
            q′, j′ = PIMC.successor(s, q, j)
            b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
            u_new = PIMC.pair_link(s, view(new, :, i), view(new, :, i + 1), b, b′)
            if u_new == -Inf
                local_sum = -Inf
                break
            end
            cached && (w.pair_trial[q, i, 1] = u_new)
            u_old = if cached
                s.pairs[q, p, j]
            else
                p′, _ = PIMC.successor(s, p, j)
                PIMC.pair_link(s, view(s.r, :, j, p), view(s.r, :, j′, p′), b, b′)
            end
            local_sum += u_new - u_old
        end
        logratio += wg_sum(smem, local_sum, lane, Val(W))
    end

    if lane == 1
        accepted = PIMC.metropolis(s.rng, logratio)
        if accepted
            PIMC.write_chain!(s, w.bridge_a, w.pot_a, p0, j0, m)
            PIMC.commit_pairs!(s, p0, j0, m, 1, 0, 0, 1)
        end
        PIMC.finish_force_proposal!(s, accepted)
        PIMC.record!(move.stats, accepted)
        tune && PIMC.tune!(move, s)
    end
    return nothing
end

function attempt_wg!(move::Permute, s, ::Bool, lane::Int, smem, iscratch, fscratch, ::Val{W}) where {W}
    N = PIMC.nparticles(s)
    if N < 2
        if lane == 1
            PIMC.record!(move.stats, false)
        end
        return nothing
    end
    w = s.work
    m = clamp(move.slices, 2, s.M - 1)
    if lane == 1
        # bounds: iscratch has 4 entries
        @inbounds begin
            iscratch[1] = rand(s.choices, 1:N)
            iscratch[2] = rand(s.choices, 1:s.M)
        end
    end
    @synchronize()
    # bounds: iscratch has 4 entries
    @inbounds begin
        n1 = iscratch[1]
        j0 = iscratch[2]
    end
    jm = j0 + m
    t = m * s.τ
    x1 = view(s.r, :, j0, n1)
    E1 = PIMC.chain_end(s, n1, jm)

    # Parallel forward weights and normalisation
    local_max = -Inf
    # bounds: k ∈ 1:N on w.logweights and s.r
    @inbounds for k in lane:W:N
        lw = PIMC.free_log_propagator(s, x1, PIMC.chain_end(s, k, jm), t) +
            PIMC.free_log_propagator(s, view(s.r, :, j0, k), E1, t)
        w.logweights[k] = lw
        local_max = ifelse(lw > local_max, lw, local_max)
    end
    maxw = wg_max(smem, local_max, lane, Val(W))
    local_tot = 0.0
    # bounds: k ∈ 1:N on w.logweights
    @inbounds for k in lane:W:N
        ew = exp(w.logweights[k] - maxw)
        w.logweights[k] = ew
        local_tot += ew
    end
    total = wg_sum(smem, local_tot, lane, Val(W))

    if lane == 1
        u = PIMC.uniform(s.rng) * total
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
        @inbounds iscratch[3] = n2 # bounds: iscratch has 4 entries
        n2 == n1 && PIMC.record!(move.stats, false)
    end
    @synchronize()
    @inbounds n2 = iscratch[3] # bounds: iscratch has 4 entries
    n2 == n1 && return nothing
    logΣ = maxw + log(total)

    # Parallel backward weights Σ′(n1)
    E2 = PIMC.chain_end(s, n2, jm)
    local_max′ = -Inf
    # bounds: k ∈ 1:N on w.logweights and s.r
    @inbounds for k in lane:W:N
        Ek = k == n1 ? E2 : (k == n2 ? E1 : PIMC.chain_end(s, k, jm))
        lw = PIMC.free_log_propagator(s, x1, Ek, t) +
            PIMC.free_log_propagator(s, view(s.r, :, j0, k), E2, t)
        w.logweights[k] = lw
        local_max′ = ifelse(lw > local_max′, lw, local_max′)
    end
    maxw′ = wg_max(smem, local_max′, lane, Val(W))
    local_tot′ = 0.0
    # bounds: k ∈ 1:N on w.logweights
    @inbounds for k in lane:W:N
        local_tot′ += exp(w.logweights[k] - maxw′)
    end
    total′ = wg_sum(smem, local_tot′, lane, Val(W))
    logΣ′ = maxw′ + log(total′)

    if lane == 1
        oldA = PIMC.gather_chain!(w.old_a, s, n1, j0, m)
        oldB = PIMC.gather_chain!(w.old_b, s, n2, j0, m)
        newA = PIMC.propose_bridge!(s, w.bridge_a, view(oldA, :, 1), view(oldB, :, m + 1), m)
        newB = PIMC.propose_bridge!(s, w.bridge_b, view(oldB, :, 1), view(oldA, :, m + 1), m)
        lr = logΣ - logΣ′ +
            PIMC.interior_potential_change!(w.pot_a, s, newA, n1, j0, m) +
            PIMC.interior_potential_change!(w.pot_b, s, newB, n2, j0, m) +
            PIMC.force_change_placed(s, newA, n1, newB, n2, j0, 2:m)
        if PIMC.interacting(s.interaction)
            PIMC.mark_near!(s, view(oldA, :, 1), m, newA, oldA, newB, oldB)
            cached = PIMC.pair_cached(s)
            # bounds: i ∈ 1:m on bridge_a, bridge_b, pair_mutual
            @inbounds for i in 1:m
                pa, j = PIMC.chain_bead(s, n1, j0 + i - 1)
                pb, _ = PIMC.chain_bead(s, n2, j0 + i - 1)
                u_mut = PIMC.pair_link(s, view(newA, :, i), view(newA, :, i + 1), view(newB, :, i), view(newB, :, i + 1))
                w.pair_mutual[i] = u_mut
                old_mut = cached ? s.pairs[pb, pa, j] : PIMC.link_action(s, pa, pb, j)
                lr += u_mut - old_mut
            end
        end
        @inbounds fscratch[2] = lr # bounds: fscratch has 3 entries
    end
    @synchronize()
    @inbounds logratio = fscratch[2] # bounds: fscratch has 3 entries

    if PIMC.interacting(s.interaction) && logratio != -Inf
        newA, newB = w.bridge_a, w.bridge_b
        near = w.near
        nnear = w.nnear[]
        cached = PIMC.pair_cached(s)
        total_items = m * nnear
        local_sum = 0.0
        # bounds: i ∈ 1:m, k ∈ 1:nnear, near[k] ∈ 1:N
        @inbounds for idx in lane:W:total_items
            i = (idx - 1) ÷ nnear + 1
            k = idx - (i - 1) * nnear
            q = near[k]
            pa, j = PIMC.chain_bead(s, n1, j0 + i - 1)
            pb, _ = PIMC.chain_bead(s, n2, j0 + i - 1)
            if q == pa || q == pb || !PIMC.link_present(s, q, j)
                if cached
                    w.pair_trial[q, i, 1] = 0.0
                    w.pair_trial[q, i, 2] = 0.0
                end
                continue
            end
            q′, j′ = PIMC.successor(s, q, j)
            bq, bq′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
            u_a = PIMC.pair_link(s, view(newA, :, i), view(newA, :, i + 1), bq, bq′)
            if u_a == -Inf
                local_sum = -Inf
                break
            end
            u_b = PIMC.pair_link(s, view(newB, :, i), view(newB, :, i + 1), bq, bq′)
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
                pa′, _ = PIMC.successor(s, pa, j)
                pb′, _ = PIMC.successor(s, pb, j)
                old_a = PIMC.pair_link(s, view(s.r, :, j, pa), view(s.r, :, j′, pa′), bq, bq′)
                old_b = PIMC.pair_link(s, view(s.r, :, j, pb), view(s.r, :, j′, pb′), bq, bq′)
            end
            local_sum += (u_a - old_a) + (u_b - old_b)
        end
        logratio += wg_sum(smem, local_sum, lane, Val(W))
    end

    if lane == 1
        accepted = PIMC.metropolis(s.rng, logratio)
        if accepted
            @inbounds succ1, succ2 = s.next[n1], s.next[n2] # bounds: n1, n2 ∈ 1:N
            PIMC.exchange_tails!(s, n1, n2, jm)
            if jm > s.M
                for j in 1:(jm - s.M - 1)
                    PIMC.exchange_proposal_force_columns!(s, j, succ1, succ2)
                end
            end
            PIMC.write_chain!(s, w.bridge_a, w.pot_a, n1, j0, m)
            PIMC.write_chain!(s, w.bridge_b, w.pot_b, n2, j0, m)
            PIMC.commit_pairs!(s, n1, j0, m, 1, 0, 0, 1)
            PIMC.commit_pairs!(s, n2, j0, m, 2, 0, 0, 1)
            PIMC.commit_mutual_pairs!(s, n1, n2, j0, m)
        end
        PIMC.finish_force_proposal!(s, accepted)
        PIMC.record!(move.stats, accepted)
    end
    return nothing
end

@inline function step_wg!(move, s, tune::Bool, lane::Int, smem, iscratch, fscratch, ::Val{W}) where {W}
    if PIMC.is_applicable(move, PIMC.sector(s))
        attempt_wg!(move, s, tune, lane, smem, iscratch, fscratch, Val(W))
    end
    @synchronize()
    return nothing
end

@inline select_and_step_wg!(::Tuple{}, ::Tuple{}, ::Float64, s, ::Bool, ::Int, smem, iscratch, fscratch, ::Val{W}) where {W} = nothing
@inline function select_and_step_wg!(moves::Tuple, cumulative::Tuple, u::Float64, s, tune::Bool, lane::Int, smem, iscratch, fscratch, ::Val{W}) where {W}
    if u <= first(cumulative) || length(moves) == 1
        step_wg!(first(moves), s, tune, lane, smem, iscratch, fscratch, Val(W))
    else
        select_and_step_wg!(Base.tail(moves), Base.tail(cumulative), u, s, tune, lane, smem, iscratch, fscratch, Val(W))
    end
    return nothing
end

@kernel function move_workgroup_kernel!(b, cumulative, steps::Int, tune::Bool, ::Val{W}) where {W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    iscratch = @localmem Int (4,)
    fscratch = @localmem Float64 (3,)
    s = PIMC.chain(b, c)
    moves = PIMC.chain_moves(b, c)
    for _ in 1:steps
        if lane == 1
            @inbounds fscratch[1] = PIMC.uniform(s.choices) # bounds: fscratch has 3 entries
        end
        @synchronize()
        @inbounds u = fscratch[1] # bounds: fscratch has 3 entries
        select_and_step_wg!(moves, cumulative, u, s, tune, lane, smem, iscratch, fscratch, Val(W))
    end
end

function launch_moves!(backend, b_state, cumulative, k::Int, tune::Bool, n::Int, W::Int)
    if W == 1
        move_kernel!(backend)(b_state, cumulative, k, tune; ndrange = n)
    elseif W == 32
        move_workgroup_kernel!(backend, 32)(b_state, cumulative, k, tune, Val(32); ndrange = n * 32)
    elseif W == 16
        move_workgroup_kernel!(backend, 16)(b_state, cumulative, k, tune, Val(16); ndrange = n * 16)
    elseif W == 64
        move_workgroup_kernel!(backend, 64)(b_state, cumulative, k, tune, Val(64); ndrange = n * 64)
    elseif W == 8
        move_workgroup_kernel!(backend, 8)(b_state, cumulative, k, tune, Val(8); ndrange = n * 8)
    elseif W == 4
        move_workgroup_kernel!(backend, 4)(b_state, cumulative, k, tune, Val(4); ndrange = n * 4)
    elseif W == 2
        move_workgroup_kernel!(backend, 2)(b_state, cumulative, k, tune, Val(2); ndrange = n * 2)
    else
        throw(ArgumentError("unsupported lanes_per_chain = $W; supported values are 1, 2, 4, 8, 16, 32, 64"))
    end
    return nothing
end

# Observe kernel (one work-item per chain): evaluates one observable across all chains, keeping
# register usage low and avoiding monolithic compilation of moves + all observables together.
@kernel function observe_kernel!(b, observable)
    c = @index(Global, Linear)
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    PIMC.observes(o, PIMC.sector(s)) && PIMC.observe!(o, s)
end

# Population annealing kernels: evaluate exact finite-M log-weights and gather resampled
# configurations with cache refresh on the device.
@kernel function pa_weights_kernel!(logw, b, τ_new::Float64)
    c = @index(Global, Linear)
    logw[c] = PIMC.log_weight_ratio(PIMC.chain(b, c), τ_new)
end

@kernel function pa_resample_kernel!(b, r_buf, next_buf, parents)
    c = @index(Global, Linear)
    PIMC.copy_chain_positions!(b, r_buf, next_buf, c, parents[c])
    PIMC.refresh_caches!(PIMC.chain(b, c))
end

launch_observables!(obs!, b_state, ::Tuple{}, ::Int) = nothing
function launch_observables!(obs!, b_state, observables::Tuple, n::Int)
    obs!(b_state, first(observables); ndrange = n)
    return launch_observables!(obs!, b_state, Base.tail(observables), n)
end

# Workgroup-per-chain ThermodynamicEnergy observable kernel: splits the O(N M) kinetic/potential
# loop and the O(N^2 M) pair-derivative loop across `W` lanes with balanced pairing.
@kernel function observe_energy_workgroup_kernel!(b, observable, ::Val{W}) where {W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    active = PIMC.observes(o, PIMC.sector(s))
    N = active ? PIMC.nparticles(s) : 0
    M = s.M
    local_kin = 0.0
    local_pot = 0.0
    local_reach = 0.0
    total_beads = N * M
    # bounds: p ∈ 1:N, j ∈ 1:M under the System shape invariant
    @inbounds for idx in lane:W:total_beads
        p = (idx - 1) ÷ M + 1
        j = idx - (p - 1) * M
        p′, j′ = PIMC.successor(s, p, j)
        rr, far = PIMC.squared_distance_and_reach(view(s.r, :, j′, p′), view(s.r, :, j, p), s.L)
        local_kin += rr
        local_reach = ifelse(far > local_reach, far, local_reach)
        local_pot += PIMC.energy_potential(s.action, s, j, p)
    end
    kinetic = wg_sum(smem, local_kin, lane, Val(W))
    pot = wg_sum(smem, local_pot, lane, Val(W))
    reach = wg_max(smem, local_reach, lane, Val(W))

    local_pair = 0.0
    if active && PIMC.interacting(s.interaction)
        halfN = N >> 1
        # bounds: p1, p2, q ∈ 1:N, j ∈ 1:M under the System shape invariant
        @inbounds for idx in lane:W:halfN
            p1 = idx
            for q in (p1 + 1):N
                PIMC.apart(s, p1, q, 0.0) && continue
                for j in 1:M
                    p′, j′ = PIMC.successor(s, p1, j)
                    q′, _ = PIMC.successor(s, q, j)
                    rr, rr′, dd = PIMC.link_geometry(
                        s.interaction,
                        view(s.r, :, j, p1), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), PIMC.NoShift(), s.L,
                    )
                    local_pair += PIMC.pair_action_derivative(s.interaction, rr, rr′, dd, s.τ, s.λ)
                end
            end
            p2 = N - idx
            if p2 > p1
                for q in (p2 + 1):N
                    PIMC.apart(s, p2, q, 0.0) && continue
                    for j in 1:M
                        p′, j′ = PIMC.successor(s, p2, j)
                        q′, _ = PIMC.successor(s, q, j)
                        rr, rr′, dd = PIMC.link_geometry(
                            s.interaction,
                            view(s.r, :, j, p2), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), PIMC.NoShift(), s.L,
                        )
                        local_pair += PIMC.pair_action_derivative(s.interaction, rr, rr′, dd, s.τ, s.λ)
                    end
                end
            end
        end
    end
    pair = wg_sum(smem, local_pair, lane, Val(W))

    if lane == 1 && active
        PIMC.images_vanish(reach, s.L, 1 / (4 * s.λ * s.τ)) || (kinetic = PIMC.link_image_sums(s)[1])
        pot += PIMC.force_energy(s)
        E = s.dim * N / (2 * s.τ) - kinetic / (4 * s.λ * s.τ^2 * M) + pot / M - pair / M
        push!(o.acc, E)
    end
end

function launch_observable!(backend, b_state, obs::ThermodynamicEnergy, n::Int, W::Int)
    if W == 1
        observe_kernel!(backend)(b_state, obs; ndrange = n)
    elseif W == 32
        observe_energy_workgroup_kernel!(backend, 32)(b_state, obs, Val(32); ndrange = n * 32)
    elseif W == 16
        observe_energy_workgroup_kernel!(backend, 16)(b_state, obs, Val(16); ndrange = n * 16)
    elseif W == 64
        observe_energy_workgroup_kernel!(backend, 64)(b_state, obs, Val(64); ndrange = n * 64)
    elseif W == 8
        observe_energy_workgroup_kernel!(backend, 8)(b_state, obs, Val(8); ndrange = n * 8)
    elseif W == 4
        observe_energy_workgroup_kernel!(backend, 4)(b_state, obs, Val(4); ndrange = n * 4)
    elseif W == 2
        observe_energy_workgroup_kernel!(backend, 2)(b_state, obs, Val(2); ndrange = n * 2)
    else
        observe_kernel!(backend)(b_state, obs; ndrange = n)
    end
    return nothing
end
launch_observable!(backend, b_state, obs, n::Int, ::Int) = (observe_kernel!(backend)(b_state, obs; ndrange = n); nothing)

launch_observables!(backend, b_state, ::Tuple{}, ::Int, ::Int) = nothing
function launch_observables!(backend, b_state, observables::Tuple, n::Int, W::Int)
    launch_observable!(backend, b_state, first(observables), n, W)
    return launch_observables!(backend, b_state, Base.tail(observables), n, W)
end

# The batch goes to the device of the backend and comes back as host arrays.
PIMC.to_device(executor::KernelEx{<:Backend}, b::Chains) = adapt(executor.backend, b)
PIMC.to_host(::KernelEx{<:Backend}, b::Chains) = adapt(Array, b)
PIMC.to_device(executor::KernelEx{<:Backend}, ts::PIMC.TemperingState) = adapt(executor.backend, ts)
PIMC.to_host(::KernelEx{<:Backend}, ts::PIMC.TemperingState) = adapt(Array, ts)

# DEO parallel-tempering swap kernel: one work-item per active disjoint pair (l, k) <-> (l, k + 1).
@kernel function deo_swap_kernel!(b, ts, parity::Int, npairs::Int)
    idx = @index(Global, Linear)
    l = (idx - 1) ÷ npairs + 1
    p = (idx - 1) % npairs + 1
    k = 2 * p - 1 + parity
    PIMC.deo_swap_pair!(b, ts, l, k)
end

# Runs `steps` moves on `backend`. During measurement (`observe = true`), launches move kernels
# between sample points and `observe_kernel!` per observable at each sample point `every, 2*every, ...`,
# producing the same Markov chain and sample points as `sweep!`.
function PIMC.sweep_chains!(executor::KernelEx{<:Backend}, b::Chains, cumulative::Tuple, steps::Int, every::Int, tune::Bool, observe::Bool)
    backend = executor.backend
    n = PIMC.nchains(b)
    W = executor.lanes_per_chain
    b_state = PIMC.without_observables(b)
    if !observe
        done = 0
        while done < steps
            k = min(LAUNCH_STEPS, steps - done)
            launch_moves!(backend, b_state, cumulative, k, tune, n, W)
            done += k
        end
    else
        done = 0
        while done < steps
            next_stop = min(steps, done + every)
            rem = next_stop - done
            while rem > 0
                k = min(LAUNCH_STEPS, rem)
                launch_moves!(backend, b_state, cumulative, k, tune, n, W)
                rem -= k
            end
            done = next_stop
            if done % every == 0
                launch_observables!(backend, b_state, b.observables, n, W)
            end
        end
    end
    synchronize(backend)
    return nothing
end

function PIMC.pa_log_weights!(executor::KernelEx{<:Backend}, logw::Vector{Float64}, b::Chains, τ_new::Float64)
    backend = executor.backend
    n = PIMC.nchains(b)
    logw_dev = similar(b.counters.rng, Float64)
    pa_weights_kernel!(backend)(logw_dev, PIMC.without_observables(b), τ_new; ndrange = n)
    synchronize(backend)
    copyto!(logw, adapt(Array, logw_dev))
    return logw
end

function PIMC.pa_resample_chains!(executor::KernelEx{<:Backend}, b::Chains, r_buf, next_buf, parents::Vector{Int})
    backend = executor.backend
    n = PIMC.nchains(b)
    copyto!(r_buf, b.arrays.r)
    copyto!(next_buf, b.arrays.next)
    parents_dev = adapt(backend, parents)
    pa_resample_kernel!(backend)(PIMC.without_observables(b), r_buf, next_buf, parents_dev; ndrange = n)
    synchronize(backend)
    return nothing
end

# Runs a full GPU-resident tempering run (moves, observations, and DEO swaps) on `backend`
# with zero host-device transfers during the loop and a single synchronization at the end.
function PIMC.tempering_loop!(
        executor::KernelEx{<:Backend}, b::Chains, ts::PIMC.TemperingState, cumulative::Tuple,
        steps::Int, every::Int, swap_every::Int, tune::Bool, observe::Bool, parity::Int,
    )
    backend = executor.backend
    n = PIMC.nchains(b)
    b_state = PIMC.without_observables(b)
    move! = move_kernel!(backend)
    obs! = observe_kernel!(backend)
    swap! = deo_swap_kernel!(backend)
    done = 0
    next_obs = observe ? every : typemax(Int)
    next_swap = swap_every
    while done < steps
        next_stop = min(steps, min(next_obs, next_swap))
        rem = next_stop - done
        while rem > 0
            k = min(LAUNCH_STEPS, rem)
            move!(b_state, cumulative, k, tune; ndrange = n)
            rem -= k
        end
        done = next_stop
        if observe && done == next_obs
            launch_observables!(obs!, b_state, b.observables, n)
            next_obs += every
        end
        if done == next_swap
            npairs = PIMC.deo_pair_count(ts.K, parity)
            if npairs > 0
                swap!(b_state, ts, parity, npairs; ndrange = ts.L * npairs)
            end
            parity = 1 - parity
            next_swap += swap_every
        end
    end
    synchronize(backend)
    return parity
end

end # module
