# The executor `KernelEx(backend)` on a device: either one work-item per chain (`lanes_per_chain = 1`),
# running `sweep!` of the core on its chain, or one workgroup of `lanes_per_chain` lanes per chain,
# splitting the inner particle and pair-action loops across lanes and reducing in workgroup local memory.
# Adapt moves the storage of a `Chains` batch to the device and back.
module PIMCKernelAbstractionsExt

using Adapt: Adapt, adapt
using KernelAbstractions: Backend, @index, @kernel, @localmem, @synchronize, synchronize
using PIMC: PIMC, AdvanceRecede, BinningAccumulator, CentroidVirialEnergy, Chains, CheckerboardEx,
    Compressibility, CondensateFraction, ContactPropagator, Density, DensityITCF, Displace, EventChainDisplace, GreensFunction,
    HistogramAccumulator, KernelEx, LocalWinding, MultiTryDisplace, OneBodyDensityMatrix, OpenClose,
    OpticalLattice, PairCorrelation, PairDistance, PairPotentialPropagator, ParticleNumber, PermutationCycles, Permute,
    PrimitivePairInteraction, RatioAccumulator, RegionDensityMatrix, Reshape, RotationalSuperfluidFraction,
    ScaledInteraction, StandingWaves, StructureFactor, Swap, TabulatedPairPotential, ThermodynamicEnergy, VirialEnergy, WindingNumber,
    WindingSuperfluidFraction

Adapt.@adapt_structure Chains
Adapt.@adapt_structure GrandCanonical
Adapt.@adapt_structure PIMC.CheckerboardState
Adapt.@adapt_structure PIMC.TemperingState
Adapt.@adapt_structure PIMC.CellList
Adapt.@adapt_structure OpticalLattice
Adapt.@adapt_structure StandingWaves
Adapt.@adapt_structure ContactPropagator
Adapt.@adapt_structure PairPotentialPropagator
Adapt.@adapt_structure ScaledInteraction
Adapt.@adapt_structure TabulatedPairPotential
Adapt.@adapt_structure PrimitivePairInteraction
Adapt.@adapt_structure PIMC.EwaldCoulomb
Adapt.@adapt_structure PIMC.EwaldDipolar
Adapt.@adapt_structure PIMC.MoveStats
Adapt.@adapt_structure PIMC.SectorLedger
Adapt.@adapt_structure Displace
Adapt.@adapt_structure MultiTryDisplace
Adapt.@adapt_structure EventChainDisplace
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
Adapt.@adapt_structure PairCorrelation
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

function Adapt.adapt_structure(to, o::DensityITCF{S}) where {S}
    return DensityITCF{S}(
        o.M, o.τ, o.L,
        adapt(to, o.vectors), adapt(to, o.row), adapt(to, o.multiplicity), adapt(to, o.q),
        adapt(to, o.waves), adapt(to, o.rho), adapt(to, o.terms),
        adapt(to, o.profile),
    )
end

function Adapt.adapt_structure(to, o::StructureFactor{S}) where {S}
    return StructureFactor{S}(
        o.L, o.M,
        adapt(to, o.vectors), adapt(to, o.row), adapt(to, o.multiplicity), adapt(to, o.q),
        adapt(to, o.partner), adapt(to, o.modes), adapt(to, o.waves), adapt(to, o.profile),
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

@inline function wg_sum(smem, val::T, lane::Int, ::Val{W}) where {T <: Real, W}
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
    @inbounds res_val = smem[1]
    @inbounds res_idx = imem[1]
    @synchronize()
    return res_val, res_idx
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
        p = rand(PIMC.fixed_particle_number(s) ? s.choices : s.rng, 1:N)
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
            v = PIMC.bead_potential(s, w.point, j)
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
                        u = PIMC.pair_link(s, a, a′, b, b′, j)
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
                        u = PIMC.pair_link(s, a, a′, b, b′, j)
                        if u == -Inf
                            local_sum = -Inf
                            break
                        end
                        u_old = PIMC.pair_link(s, view(s.r, :, j, p), view(s.r, :, j′, p′), b, b′, j)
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
                            p′, _ = PIMC.successor(s, p, j)
                            q′, _ = PIMC.successor(s, q, j)
                            u_old = PIMC.pair_link(
                                s, view(s.r, :, j, p), view(s.r, :, j′, p′),
                                view(s.r, :, j, q), view(s.r, :, j′, q′), j,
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
        choice_rng = PIMC.fixed_particle_number(s) ? s.choices : s.rng
        m = rand(choice_rng, 2:clamp(move.slices[], 2, s.M - 1))
        p0 = rand(choice_rng, 1:N)
        j0 = rand(choice_rng, 1:s.M)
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
            u_new = PIMC.pair_link(s, view(new, :, i), view(new, :, i + 1), b, b′, j)
            if u_new == -Inf
                local_sum = -Inf
                break
            end
            cached && (w.pair_trial[q, i, 1] = u_new)
            u_old = if cached
                s.pairs[q, p, j]
            else
                p′, _ = PIMC.successor(s, p, j)
                PIMC.pair_link(s, view(s.r, :, j, p), view(s.r, :, j′, p′), b, b′, j)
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
                u_mut = PIMC.pair_link(s, view(newA, :, i), view(newA, :, i + 1), view(newB, :, i), view(newB, :, i + 1), j)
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
            u_a = PIMC.pair_link(s, view(newA, :, i), view(newA, :, i + 1), bq, bq′, j)
            if u_a == -Inf
                local_sum = -Inf
                break
            end
            u_b = PIMC.pair_link(s, view(newB, :, i), view(newB, :, i + 1), bq, bq′, j)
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
                old_a = PIMC.pair_link(s, view(s.r, :, j, pa), view(s.r, :, j′, pa′), bq, bq′, j)
                old_b = PIMC.pair_link(s, view(s.r, :, j, pb), view(s.r, :, j′, pb′), bq, bq′, j)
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

# Parallel pair action of `m` proposed links in `window[:, 1:(m+1)]` against near particles,
# writing layer 1 of `pair_trial` when `pair_cached(s)` holds. When `skip_self` is true, link `i`
# sits on `(p, j) = chain_bead(s, p0, j0 + i - 1)` and skips `p`; when false (new worldline),
# link `i` sits on slice `mod1(j0 + i - 1, M)` and skips no existing particle.
function wg_window_pair_action!(
        s, window::AbstractMatrix{Float64}, p0::Int, j0::Int, m::Int, skip_self::Bool,
        lane::Int, smem, ::Val{W},
    ) where {W}
    PIMC.interacting(s.interaction) || return 0.0
    w = s.work
    if lane == 1
        PIMC.mark_near!(s, view(window, :, 1), m, window)
    end
    @synchronize()
    near = w.near
    nnear = w.nnear[]
    cached = PIMC.pair_cached(s)
    open = PIMC.worm_open(s)
    total_items = m * nnear
    local_sum = 0.0
    # bounds: i ∈ 1:m, k ∈ 1:nnear, near[k] ∈ 1:N
    @inbounds for idx in lane:W:total_items
        i = (idx - 1) ÷ nnear + 1
        k = idx - (i - 1) * nnear
        q = near[k]
        p, j = skip_self ? PIMC.chain_bead(s, p0, j0 + i - 1) : (0, mod1(j0 + i - 1, s.M))
        if q == p || (open && !PIMC.link_present(s, q, j))
            cached && (w.pair_trial[q, i, 1] = 0.0)
            continue
        end
        q′, j′ = PIMC.successor(s, q, j)
        u = PIMC.pair_link(s, view(window, :, i), view(window, :, i + 1), view(s.r, :, j, q), view(s.r, :, j′, q′), j)
        if u == -Inf
            local_sum = -Inf
            break
        end
        cached && (w.pair_trial[q, i, 1] = u)
        local_sum += u
    end
    return wg_sum(smem, local_sum, lane, Val(W))
end

# Parallel cached/uncached pair action of `m` existing links along the chain from `(p0, j0)`.
# Uses `CellList` via `mark_within!` when `pruned(s)` and `!pair_cached(s)`.
function wg_cached_window_action(s, p0::Int, j0::Int, m::Int, lane::Int, smem, ::Val{W}) where {W}
    PIMC.interacting(s.interaction) || return 0.0
    N = PIMC.nparticles(s)
    local_sum = 0.0
    if PIMC.pair_cached(s)
        total_items = m * N
        # bounds: i ∈ 1:m, q ∈ 1:N, chain_bead ∈ 1:N × 1:M
        @inbounds for idx in lane:W:total_items
            i = (idx - 1) ÷ N + 1
            q = idx - (i - 1) * N
            p, j = PIMC.chain_bead(s, p0, j0 + i - 1)
            q == p && continue
            local_sum += s.pairs[q, p, j]
        end
        return wg_sum(smem, local_sum, lane, Val(W))
    elseif !PIMC.pruned(s)
        total_items = m * N
        # bounds: i ∈ 1:m, q ∈ 1:N, chain_bead ∈ 1:N × 1:M
        @inbounds for idx in lane:W:total_items
            i = (idx - 1) ÷ N + 1
            q = idx - (i - 1) * N
            p, j = PIMC.chain_bead(s, p0, j0 + i - 1)
            (q == p || !PIMC.link_present(s, p, j) || !PIMC.link_present(s, q, j)) && continue
            p′, j′ = PIMC.successor(s, p, j)
            q′, _ = PIMC.successor(s, q, j)
            local_sum += PIMC.pair_link(
                s, view(s.r, :, j, p), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), j,
            )
        end
        return wg_sum(smem, local_sum, lane, Val(W))
    else
        # A window of 1 ≤ m ≤ M links from (p0, j0) spans at most two particles: p0 on j0..M and
        # s.next[p0] on 1..(j0 + m - 1 - M).
        w = s.work
        m1 = min(m, s.M - j0 + 1)
        if lane == 1
            PIMC.mark_within!(s, view(s.r, :, PIMC.centre_slice(s), p0), s.radius[p0])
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
            (q == p0 || !PIMC.link_present(s, p0, j) || !PIMC.link_present(s, q, j)) && continue
            p′, j′ = PIMC.successor(s, p0, j)
            q′, _ = PIMC.successor(s, q, j)
            local_sum += PIMC.pair_link(
                s, view(s.r, :, j, p0), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), j,
            )
        end
        if m1 < m
            @synchronize()
            @inbounds p2 = s.next[p0] # bounds: p0 ∈ 1:N
            if lane == 1
                PIMC.mark_within!(s, view(s.r, :, PIMC.centre_slice(s), p2), s.radius[p2])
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
                (q == p2 || !PIMC.link_present(s, p2, j) || !PIMC.link_present(s, q, j)) && continue
                p′, j′ = PIMC.successor(s, p2, j)
                q′, _ = PIMC.successor(s, q, j)
                local_sum += PIMC.pair_link(
                    s, view(s.r, :, j, p2), view(s.r, :, j′, p′), view(s.r, :, j, q), view(s.r, :, j′, q′), j,
                )
            end
        end
        return wg_sum(smem, local_sum, lane, Val(W))
    end
end

function attempt_wg!(move::OpenClose, s, tune::Bool, lane::Int, smem, iscratch, fscratch, ::Val{W}) where {W}
    w = s.work
    if lane == 1
        rng = s.rng
        worldline = s.ensemble isa PIMC.GrandCanonical ? rand(rng, Bool) : false
        open = PIMC.worm_open(s)
        op = 0
        p = 0
        j = 0
        m_links = 0
        mbar = 0
        g_worm = 0
        lr = 0.0
        if open
            if worldline
                # remove_worm! (GrandCanonical only)
                p_w, j_w, g_w, mbar_w = PIMC.worm_state(s)
                if @inbounds s.next[p_w] == p_w # bounds: p_w ∈ 1:N
                    op = 4
                    p = p_w
                    m_links = s.M - g_w
                    j = mod1(j_w + g_w, s.M)
                    mbar = mbar_w
                    g_worm = g_w
                    tail = view(s.r, :, j, p)
                    lr = -PIMC.log_insert_weight(s, move, mbar, PIMC.chemical_potential(s.ensemble), PIMC.nparticles(s), PIMC.tail_density(s.potential, s), tail) +
                        s.τ * PIMC.cached_potential(s, p, j, 1:(m_links + 1)) +
                        PIMC.force_change_removed(s, p, j, 1:s.M)
                end
            else
                # close_worm!
                op = 2
                p_w, j_w, g_w, mbar_w = PIMC.worm_state(s)
                p, j, m_links, mbar, g_worm = p_w, j_w, g_w, mbar_w, g_w
                ends = PIMC.gather_chain!(w.old_a, s, p, j, m_links)
                new = PIMC.propose_bridge!(s, w.bridge_a, view(ends, :, 1), view(ends, :, m_links + 1), m_links)
                logρ = PIMC.free_log_propagator(s, view(new, :, 1), view(new, :, m_links + 1), m_links * s.τ)
                lr = PIMC.log_close_weight(s, move, mbar, m_links, logρ) +
                    PIMC.new_potential!(w.pot_a, s, new, j, 2:m_links) +
                    PIMC.force_change_placed(s, new, p, j, 2:m_links)
            end
        else
            if worldline
                # insert_worm! (GrandCanonical only)
                if PIMC.nparticles(s) < PIMC.capacity(s)
                    op = 3
                    mbar = PIMC.largest_gap(move, s)
                    j = rand(rng, 1:s.M)
                    g_worm = rand(rng, 1:mbar)
                    m_links = s.M - g_worm
                    walk = view(w.bridge_a, :, 1:(m_links + 1))
                    q = PIMC.tail_density(s.potential, s)
                    tail = PIMC.draw_tail!(rng, view(walk, :, 1), q, s.L)
                    PIMC.free_walk!(rng, walk, s.L, s.τ, s.λ)
                    lr = PIMC.log_insert_weight(s, move, mbar, PIMC.chemical_potential(s.ensemble), PIMC.nparticles(s) + 1, q, tail) +
                        PIMC.new_potential!(w.pot_a, s, w.bridge_a, j, 1:(m_links + 1)) +
                        PIMC.force_change_inserted(s, w.bridge_a, j, 1:(m_links + 1))
                end
            else
                # open_worm!
                if PIMC.nparticles(s) >= 1
                    op = 1
                    mbar = PIMC.largest_gap(move, s)
                    p = rand(rng, 1:PIMC.nparticles(s))
                    j = rand(rng, 1:s.M)
                    m_links = rand(rng, 1:mbar)
                    g_worm = m_links
                    old = PIMC.gather_chain!(w.old_a, s, p, j, m_links)
                    logρ = PIMC.free_log_propagator(s, view(old, :, 1), view(old, :, m_links + 1), m_links * s.τ)
                    lr = -PIMC.log_close_weight(s, move, mbar, m_links, logρ) +
                        s.τ * PIMC.cached_potential(s, p, j, 2:m_links) +
                        PIMC.force_change_removed(s, p, j, 2:m_links)
                end
            end
        end
        # bounds: iscratch has 8 entries, fscratch has 4 entries
        @inbounds begin
            iscratch[1] = op
            iscratch[2] = p
            iscratch[3] = j
            iscratch[4] = m_links
            iscratch[5] = mbar
            iscratch[6] = g_worm
            fscratch[2] = lr
        end
        if op == 0
            PIMC.record!(move.stats, false)
            tune && PIMC.tune!(move, s)
        end
    end
    @synchronize()
    # bounds: iscratch has 8 entries, fscratch has 4 entries
    @inbounds begin
        op = iscratch[1]
        p = iscratch[2]
        j = iscratch[3]
        m_links = iscratch[4]
        mbar = iscratch[5]
        g_worm = iscratch[6]
        logratio = fscratch[2]
    end
    op == 0 && return nothing

    if op == 1 || op == 4
        logratio -= wg_cached_window_action(s, p, j, m_links, lane, smem, Val(W))
    elseif op == 2
        logratio += wg_window_pair_action!(s, w.bridge_a, p, j, m_links, true, lane, smem, Val(W))
    else
        logratio += wg_window_pair_action!(s, w.bridge_a, 0, j, m_links, false, lane, smem, Val(W))
    end

    if lane == 1
        accepted = PIMC.metropolis(s.rng, logratio)
        if accepted
            if op == 1
                PIMC.set_worm!(s, p, j, m_links, mbar)
                PIMC.clear_links!(s, p, j, m_links)
            elseif op == 2
                PIMC.write_chain!(s, w.bridge_a, w.pot_a, p, j, m_links)
                PIMC.set_worm!(s, 0, 0, 0)
                PIMC.commit_pairs!(s, p, j, m_links, 1, 0, 0, 1)
            elseif op == 3
                PIMC.insert_worldline!(s, w.bridge_a, w.pot_a, j, m_links)
                p_new = PIMC.nparticles(s)
                PIMC.set_worm!(s, p_new, mod1(j + m_links, s.M), g_worm, mbar)
                PIMC.commit_pairs!(s, p_new, j, m_links, 1, 0, 0, 1)
            else
                PIMC.set_worm!(s, 0, 0, 0)
                PIMC.remove_worldline!(s, p)
            end
        end
        PIMC.finish_force_proposal!(s, accepted)
        PIMC.record!(move.stats, accepted)
        tune && PIMC.tune!(move, s)
    end
    return nothing
end

function attempt_wg!(move::AdvanceRecede, s, ::Bool, lane::Int, smem, iscratch, fscratch, ::Val{W}) where {W}
    w = s.work
    if lane == 1
        rng = s.rng
        p_w, j_w, g_w, limit_w = PIMC.worm_state(s)
        K = min(move.slices, limit_w - 1)
        op = 0
        p0 = 0
        j0 = 0
        k_links = 0
        aux1 = 0
        aux2 = 0
        aux3 = 0
        lr = 0.0
        if s.ensemble isa PIMC.GrandCanonical
            at_head, advance = rand(rng, Bool), rand(rng, Bool)
            k = rand(rng, 1:(K + 1))
            if k <= K
                k_links = k
                if at_head
                    if advance
                        if k < g_w
                            op = 1
                            p0, j0 = p_w, j_w
                            walk = view(w.bridge_a, :, 1:(k + 1))
                            for d in 1:s.dim
                                @inbounds walk[d, 1] = s.r[d, j_w, p_w] # bounds: d ∈ 1:s.dim
                            end
                            PIMC.free_walk!(rng, walk, s.L, s.τ, s.λ)
                            lr = PIMC.new_potential!(w.pot_a, s, w.bridge_a, j_w, 2:(k + 1)) +
                                PIMC.force_change_placed(s, w.bridge_a, p_w, j_w, 2:(k + 1))
                        end
                    else
                        if g_w + k <= limit_w
                            op = 2
                            p0, j0 = j_w > k ? (p_w, j_w - k) : (PIMC.predecessor(s, p_w), j_w - k + s.M)
                            lr = s.τ * PIMC.cached_potential(s, p0, j0, 2:(k + 1)) +
                                PIMC.force_change_removed(s, p0, j0, 2:(k + 1))
                        end
                    end
                else
                    if advance
                        if k < g_w
                            op = 3
                            walk = view(w.old_a, :, 1:(k + 1))
                            pt, jt = PIMC.chain_bead(s, p_w, j_w + g_w)
                            for d in 1:s.dim
                                @inbounds walk[d, 1] = s.r[d, jt, pt] # bounds: d ∈ 1:s.dim
                            end
                            PIMC.free_walk!(rng, walk, s.L, s.τ, s.λ)
                            @inbounds for i in 1:(k + 1), d in 1:s.dim # bounds: i ∈ 1:(k+1) ≤ M, d ∈ 1:s.dim
                                w.bridge_a[d, i] = walk[d, k + 2 - i]
                            end
                            p0, j0 = PIMC.chain_bead(s, p_w, j_w + g_w - k)
                            lr = PIMC.new_potential!(w.pot_a, s, w.bridge_a, j0, 1:k) +
                                PIMC.force_change_placed(s, w.bridge_a, p0, j0, 1:k)
                        end
                    else
                        if g_w + k <= limit_w
                            op = 4
                            p0, j0 = PIMC.chain_bead(s, p_w, j_w + g_w)
                            lr = s.τ * PIMC.cached_potential(s, p0, j0, 1:k) +
                                PIMC.force_change_removed(s, p0, j0, 1:k)
                        end
                    end
                end
            else
                # Whole worldline advance or recede (GrandCanonical)
                if advance
                    n = PIMC.nparticles(s)
                    if n < PIMC.capacity(s)
                        op = 5
                        M = s.M
                        k_links = M
                        a, σ = PIMC.worldline_start(s, at_head)
                        walk = view(w.old_a, :, 1:(M + 1))
                        pe, je = at_head ? (a, σ - 1) : PIMC.chain_bead(s, a, σ)
                        for d in 1:s.dim
                            @inbounds walk[d, 1] = s.r[d, je, pe] # bounds: d ∈ 1:s.dim
                        end
                        PIMC.free_walk!(rng, walk, s.L, s.τ, s.λ)
                        @inbounds for i in 1:(M + 1), d in 1:s.dim # bounds: i ∈ 1:(M+1), d ∈ 1:s.dim
                            w.bridge_a[d, i] = walk[d, at_head ? i : M + 2 - i]
                        end
                        new_range, j_raw = at_head ? (2:(M + 1), σ - 1) : (1:M, σ)
                        p0 = 0
                        j0 = mod1(j_raw, M)
                        aux1 = a
                        aux2 = σ
                        aux3 = at_head ? 1 : 0
                        lr = s.β * PIMC.chemical_potential(s.ensemble) + log(n / (n + 1)) +
                            PIMC.new_potential!(w.pot_a, s, w.bridge_a, j_raw, new_range) +
                            PIMC.force_change_inserted(s, w.bridge_a, j_raw, new_range)
                    end
                else
                    if @inbounds s.next[p_w] != p_w # bounds: p_w ∈ 1:N
                        op = 6
                        n = PIMC.nparticles(s)
                        k_links = s.M
                        a, σ = at_head ? (PIMC.predecessor(s, p_w), j_w + 1) : PIMC.worldline_start(s, false)
                        p0, j0 = PIMC.chain_bead(s, a, at_head ? σ - 1 : σ)
                        aux1 = a
                        aux2 = σ
                        aux3 = at_head ? 1 : 0
                        lr = -s.β * PIMC.chemical_potential(s.ensemble) + log(n / (n - 1)) +
                            s.τ * PIMC.cached_potential(s, a, σ, 1:s.M) +
                            PIMC.force_change_removed(s, a, σ, 1:s.M)
                    end
                end
            end
        else
            # Canonical
            if K >= 1
                at_head, advance = rand(rng, Bool), rand(rng, Bool)
                k = rand(rng, 1:K)
                k_links = k
                if at_head
                    if advance
                        if k < g_w
                            op = 1
                            p0, j0 = p_w, j_w
                            walk = view(w.bridge_a, :, 1:(k + 1))
                            for d in 1:s.dim
                                @inbounds walk[d, 1] = s.r[d, j_w, p_w] # bounds: d ∈ 1:s.dim
                            end
                            PIMC.free_walk!(rng, walk, s.L, s.τ, s.λ)
                            lr = PIMC.new_potential!(w.pot_a, s, w.bridge_a, j_w, 2:(k + 1)) +
                                PIMC.force_change_placed(s, w.bridge_a, p_w, j_w, 2:(k + 1))
                        end
                    else
                        if g_w + k <= limit_w
                            op = 2
                            p0, j0 = j_w > k ? (p_w, j_w - k) : (PIMC.predecessor(s, p_w), j_w - k + s.M)
                            lr = s.τ * PIMC.cached_potential(s, p0, j0, 2:(k + 1)) +
                                PIMC.force_change_removed(s, p0, j0, 2:(k + 1))
                        end
                    end
                else
                    if advance
                        if k < g_w
                            op = 3
                            walk = view(w.old_a, :, 1:(k + 1))
                            pt, jt = PIMC.chain_bead(s, p_w, j_w + g_w)
                            for d in 1:s.dim
                                @inbounds walk[d, 1] = s.r[d, jt, pt] # bounds: d ∈ 1:s.dim
                            end
                            PIMC.free_walk!(rng, walk, s.L, s.τ, s.λ)
                            @inbounds for i in 1:(k + 1), d in 1:s.dim # bounds: i ∈ 1:(k+1) ≤ M, d ∈ 1:s.dim
                                w.bridge_a[d, i] = walk[d, k + 2 - i]
                            end
                            p0, j0 = PIMC.chain_bead(s, p_w, j_w + g_w - k)
                            lr = PIMC.new_potential!(w.pot_a, s, w.bridge_a, j0, 1:k) +
                                PIMC.force_change_placed(s, w.bridge_a, p0, j0, 1:k)
                        end
                    else
                        if g_w + k <= limit_w
                            op = 4
                            p0, j0 = PIMC.chain_bead(s, p_w, j_w + g_w)
                            lr = s.τ * PIMC.cached_potential(s, p0, j0, 1:k) +
                                PIMC.force_change_removed(s, p0, j0, 1:k)
                        end
                    end
                end
            end
        end
        # bounds: iscratch has 8 entries, fscratch has 4 entries
        @inbounds begin
            iscratch[1] = op
            iscratch[2] = p0
            iscratch[3] = j0
            iscratch[4] = k_links
            iscratch[5] = aux1
            iscratch[6] = aux2
            iscratch[7] = aux3
            fscratch[2] = lr
        end
        op == 0 && PIMC.record!(move.stats, false)
    end
    @synchronize()
    # bounds: iscratch has 8 entries, fscratch has 4 entries
    @inbounds begin
        op = iscratch[1]
        p0 = iscratch[2]
        j0 = iscratch[3]
        k_links = iscratch[4]
        aux1 = iscratch[5]
        aux2 = iscratch[6]
        aux3 = iscratch[7]
        logratio = fscratch[2]
    end
    op == 0 && return nothing

    if op == 1 || op == 3
        logratio += wg_window_pair_action!(s, w.bridge_a, p0, j0, k_links, true, lane, smem, Val(W))
    elseif op == 5
        logratio += wg_window_pair_action!(s, w.bridge_a, 0, j0, k_links, false, lane, smem, Val(W))
    else
        logratio -= wg_cached_window_action(s, p0, j0, k_links, lane, smem, Val(W))
    end

    if lane == 1
        accepted = PIMC.metropolis(s.rng, logratio)
        if accepted
            p_w, j_w, g_w = PIMC.worm_state(s)
            if op == 1
                PIMC.write_chain!(s, w.bridge_a, w.pot_a, p0, j0, k_links + 1)
                p′, j′ = PIMC.chain_bead(s, p0, j0 + k_links)
                PIMC.set_worm!(s, p′, j′, g_w - k_links)
                PIMC.commit_pairs!(s, p0, j0, k_links, 1, 0, 0, 1)
            elseif op == 2
                PIMC.set_worm!(s, p0, j0, g_w + k_links)
                PIMC.clear_links!(s, p0, j0, k_links)
            elseif op == 3
                PIMC.write_chain!(s, w.bridge_a, w.pot_a, p0, j0, k_links, 1:k_links)
                PIMC.set_worm!(s, p_w, j_w, g_w - k_links)
                PIMC.commit_pairs!(s, p0, j0, k_links, 1, 0, 0, 1)
            elseif op == 4
                PIMC.set_worm!(s, p_w, j_w, g_w + k_links)
                PIMC.clear_links!(s, p0, j0, k_links)
            elseif op == 5
                a, σ, at_head = aux1, aux2, aux3 == 1
                new_range = at_head ? (2:(s.M + 1)) : (1:s.M)
                j_raw = at_head ? σ - 1 : σ
                q = PIMC.splice_worldline!(s, a, σ, view(w.bridge_a, :, new_range), view(w.pot_a, new_range))
                at_head && PIMC.set_worm!(s, q, σ - 1, PIMC.worm_gap(s))
                p0′, j0′ = PIMC.chain_bead(s, a, j_raw)
                PIMC.commit_pairs!(s, p0′, j0′, s.M, 1, a, q, σ)
            else
                a, σ, at_head = aux1, aux2, aux3 == 1
                PIMC.excise_worldline!(s, a, σ)
                at_head && PIMC.clear_links!(s, PIMC.worm_state(s).head, PIMC.worm_state(s).slice, 1)
            end
        end
        PIMC.finish_force_proposal!(s, accepted)
        PIMC.record!(move.stats, accepted)
    end
    return nothing
end

function attempt_wg!(move::Swap, s, ::Bool, lane::Int, smem, iscratch, fscratch, ::Val{W}) where {W}
    N = PIMC.nparticles(s)
    if N < 2
        if lane == 1
            PIMC.record!(move.stats, false)
        end
        return nothing
    end
    w = s.work
    m = clamp(move.slices, 1, s.M - 1)
    p, j, g = PIMC.worm_state(s)
    jm = j + m
    t = m * s.τ
    xh = view(s.r, :, j, p)
    R_swap = PIMC.swap_cutoff(s, t)

    if PIMC.swap_uses_cutoff(s, R_swap)
        if lane == 1
            @inbounds iscratch[1] = PIMC.collect_swap_candidates!(s, xh, jm, t, R_swap, p, 0, 0) # bounds: iscratch has 8 entries
            @inbounds iscratch[1] == 0 && PIMC.record!(move.stats, false)
        end
        @synchronize()
        @inbounds ncand = iscratch[1] # bounds: iscratch has 8 entries
        ncand == 0 && return nothing

        local_max = -Inf
        # bounds: i ∈ 1:ncand ≤ N on w.logweights
        @inbounds for i in lane:W:ncand
            lw = w.logweights[i]
            local_max = ifelse(lw > local_max, lw, local_max)
        end
        maxw = wg_max(smem, local_max, lane, Val(W))
        local_tot = 0.0
        # bounds: i ∈ 1:ncand ≤ N on w.logweights
        @inbounds for i in lane:W:ncand
            ew = exp(w.logweights[i] - maxw)
            w.logweights[i] = ew
            local_tot += ew
        end
        total = wg_sum(smem, local_tot, lane, Val(W))

        if lane == 1
            u = PIMC.uniform(s.rng) * total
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
            @inbounds d = w.near[idx] # bounds: idx ∈ 1:ncand
            xδ, Eα = view(s.r, :, j, d), PIMC.chain_end(s, d, jm)
            if PIMC.squared_distance(xδ, Eα, s.L) <= R_swap * R_swap
                @inbounds w.logweights[1] = PIMC.free_log_propagator(s, xδ, Eα, t) # bounds: N ≥ 2
                ncand′ = PIMC.collect_swap_candidates!(s, xδ, jm, t, R_swap, d, p, 1)
                @inbounds iscratch[2] = d # bounds: iscratch has 8 entries
                @inbounds iscratch[3] = ncand′
            else
                @inbounds iscratch[2] = 0
                PIMC.record!(move.stats, false)
            end
        end
        @synchronize()
        @inbounds d = iscratch[2] # bounds: iscratch has 8 entries
        d == 0 && return nothing
        @inbounds ncand′ = iscratch[3]
        logΣ = maxw + log(total)

        local_max′ = -Inf
        # bounds: i ∈ 1:ncand′ ≤ N on w.logweights
        @inbounds for i in lane:W:ncand′
            lw = w.logweights[i]
            local_max′ = ifelse(lw > local_max′, lw, local_max′)
        end
        maxw′ = wg_max(smem, local_max′, lane, Val(W))
        local_tot′ = 0.0
        # bounds: i ∈ 1:ncand′ ≤ N on w.logweights
        @inbounds for i in lane:W:ncand′
            local_tot′ += exp(w.logweights[i] - maxw′)
        end
        total′ = wg_sum(smem, local_tot′, lane, Val(W))
        logΣ′ = maxw′ + log(total′)
    else
        local_max = -Inf
        # bounds: k ∈ 1:N on w.logweights
        @inbounds for k in lane:W:N
            lw = k == p ? -Inf : PIMC.free_log_propagator(s, xh, PIMC.chain_end(s, k, jm), t)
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
            d = 0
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
            @inbounds iscratch[2] = d # bounds: iscratch has 8 entries
        end
        @synchronize()
        @inbounds d = iscratch[2] # bounds: iscratch has 8 entries
        logΣ = maxw + log(total)

        xδ, Eα = view(s.r, :, j, d), PIMC.chain_end(s, d, jm)
        local_max′ = -Inf
        # bounds: k ∈ 1:N on w.logweights
        @inbounds for k in lane:W:N
            lw = k == d ? -Inf : PIMC.free_log_propagator(s, xδ, k == p ? Eα : PIMC.chain_end(s, k, jm), t)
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
    end

    if lane == 1
        old = PIMC.gather_chain!(w.old_a, s, d, j, m)
        new = PIMC.propose_bridge!(s, w.bridge_a, xh, view(old, :, m + 1), m)
        lr = logΣ - logΣ′ + PIMC.interior_potential_change!(w.pot_a, s, new, d, j, m) +
            PIMC.force_change_placed(s, new, d, j, 2:m)
        @inbounds fscratch[2] = lr # bounds: fscratch has 4 entries
        if PIMC.interacting(s.interaction)
            PIMC.mark_near!(s, view(old, :, 1), m, new, old)
        end
    end
    @synchronize()
    @inbounds logratio = fscratch[2] # bounds: fscratch has 4 entries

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
            qp, jj = PIMC.chain_bead(s, d, j + i - 1)
            if q == qp || !PIMC.link_present(s, q, jj)
                cached && (w.pair_trial[q, i, 1] = 0.0)
                continue
            end
            q′, jj′ = PIMC.successor(s, q, jj)
            b, b′ = view(s.r, :, jj, q), view(s.r, :, jj′, q′)
            u_new = PIMC.pair_link(s, view(new, :, i), view(new, :, i + 1), b, b′, jj)
            if u_new == -Inf
                local_sum = -Inf
                break
            end
            cached && (w.pair_trial[q, i, 1] = u_new)
            u_old = if cached
                s.pairs[q, qp, jj]
            else
                qp′, _ = PIMC.successor(s, qp, jj)
                PIMC.pair_link(s, view(s.r, :, jj, qp), view(s.r, :, jj′, qp′), b, b′, jj)
            end
            local_sum += u_new - u_old
        end
        logratio += wg_sum(smem, local_sum, lane, Val(W))
    end

    if lane == 1
        accepted = PIMC.metropolis(s.rng, logratio)
        if accepted
            PIMC.exchange_tails!(s, p, d, j + 1)
            PIMC.write_chain!(s, w.bridge_a, w.pot_a, p, j, m)
            PIMC.set_worm!(s, d, j, g)
            PIMC.clear_links!(s, d, j, 1)
            PIMC.commit_pairs!(s, p, j, m, 1, p, d, j + 1)
        end
        PIMC.finish_force_proposal!(s, accepted)
        PIMC.record!(move.stats, accepted)
    end
    return nothing
end

# Evaluate a batch of `B <= W` Multi-Try Metropolis displacements in parallel across `W` lanes.
# Lanes are partitioned into `B` groups of `g = W ÷ B` lanes; each group evaluates one trial's
# potential and pair-action change (using `CellList` when active) and reduces into `trial_lw[1:B]`.
function wg_eval_multitry_batch!(
        s, ncycle::Int, B::Int, from_chosen::Bool, c1::Float64, c2::Float64, c3::Float64,
        δ_chosen::Float64, trial_shifts, δ_max::Float64, trial_lw, smem, lane::Int, ::Val{W},
    ) where {W}
    w = s.work
    M, L, τ, dim = s.M, s.L, s.τ, s.dim
    g = W ÷ B
    active = lane <= B * g
    t = active ? (lane - 1) ÷ g + 1 : 1
    sub = active ? (lane - 1) - (t - 1) * g + 1 : 1

    # Load this lane's trial shift into registers (bounds: t ∈ 1:B ≤ W)
    @inbounds s1 = trial_shifts[1, t]
    @inbounds s2 = dim >= 2 ? trial_shifts[2, t] : 0.0
    @inbounds s3 = dim >= 3 ? trial_shifts[3, t] : 0.0
    δ_shift = sqrt(s1 * s1 + s2 * s2 + s3 * s3)
    δ_bound_t = from_chosen ? δ_chosen + δ_shift : δ_shift
    eff_shift = from_chosen ? PIMC.RegVec3(c1 + s1, c2 + s2, c3 + s3, dim) : PIMC.RegVec3(s1, s2, s3, dim)

    local_sum = 0.0
    if active
        total_beads = ncycle * M
        # bounds: c ∈ 1:ncycle ≤ N, j ∈ 1:M, d ∈ 1:dim ≤ 3 on System arrays
        @inbounds for idx in sub:g:total_beads
            c = (idx - 1) ÷ M + 1
            j = idx - (c - 1) * M
            p = w.cycle[c]
            PIMC.bead_present(s, p, j) || continue
            b1 = from_chosen ? PIMC.wrap(s.r[1, j, p] + c1, L) : s.r[1, j, p]
            x1 = PIMC.wrap(b1 + s1, L)
            x2 = if dim >= 2
                b2 = from_chosen ? PIMC.wrap(s.r[2, j, p] + c2, L) : s.r[2, j, p]
                PIMC.wrap(b2 + s2, L)
            else
                0.0
            end
            x3 = if dim >= 3
                b3 = from_chosen ? PIMC.wrap(s.r[3, j, p] + c3, L) : s.r[3, j, p]
                PIMC.wrap(b3 + s3, L)
            else
                0.0
            end
            v = PIMC.bead_potential(s, PIMC.RegVec3(x1, x2, x3, dim), j)
            local_sum -= τ * (v - s.pot[j, p])
        end
    end

    if PIMC.interacting(s.interaction)
        cached = PIMC.pair_cached(s)
        use_cells = PIMC.cells_active(s)
        jc = PIMC.centre_slice(s)
        open = PIMC.worm_open(s)
        N = PIMC.nparticles(s)
        δ_bound_max = from_chosen ? δ_chosen + δ_max : δ_max
        for c in 1:ncycle
            @inbounds p = w.cycle[c] # bounds: c ∈ 1:ncycle ≤ N
            if use_cells
                c > 1 && @synchronize()
                if lane == 1
                    PIMC.mark_within!(s, view(s.r, :, jc, p), nextfloat(s.radius[p] + δ_bound_max))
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
                    (w.incycle[q] || PIMC.apart(s, p, q, δ_bound_t)) && continue
                    present = !open || (PIMC.link_present(s, p, j) && PIMC.link_present(s, q, j))
                    present || continue
                    p′, j′ = PIMC.successor(s, p, j)
                    q′, _ = PIMC.successor(s, q, j)
                    a, a′ = view(s.r, :, j, p), view(s.r, :, j′, p′)
                    b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                    u = PIMC.pair_link(s, a, a′, b, b′, j, eff_shift)
                    if u == -Inf
                        local_sum = -Inf
                        break
                    end
                    u_old = cached ? s.pairs[q, p, j] : PIMC.pair_link(s, a, a′, b, b′, j)
                    local_sum += u - u_old
                end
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
        @inbounds for sidx in 1:g
            acc += smem[base + sidx]
        end
        @inbounds trial_lw[lane] = acc
    end
    @synchronize()
    return nothing
end

function attempt_wg!(
        move::MultiTryDisplace, s, tune::Bool, lane::Int, smem, iscratch, fscratch,
        trial_shifts, trial_u, trial_lw, ::Val{W},
    ) where {W}
    N = PIMC.nparticles(s)
    if N < 1
        if lane == 1
            PIMC.record!(move.stats, false)
            tune && PIMC.tune!(move, s)
        end
        return nothing
    end
    # Fallback for coupled forces (Takahashi-Imada) or dim > 3: exact serial on lane 1.
    if PIMC.coupled_forces(s) || !(s.action isa PIMC.Primitive) || s.dim > 3
        if lane == 1
            accepted = PIMC.attempt!(move, s)
            PIMC.record!(move.stats, accepted)
            tune && PIMC.tune!(move, s)
        end
        return nothing
    end

    w = s.work
    dim = s.dim
    K = move.trials
    if lane == 1
        ncycle = 0
        p = rand(PIMC.fixed_particle_number(s) ? s.choices : s.rng, 1:N)
        while true
            ncycle += 1
            @inbounds begin # bounds: ncycle ≤ N and p ∈ 1:N
                w.cycle[ncycle] = p
                w.incycle[p] = true
                p = s.next[p]
                p == w.cycle[1] && break
            end
        end
        @inbounds iscratch[1] = ncycle # bounds: iscratch has 8 entries
        @inbounds fscratch[2] = -Inf   # log_sum_y
    end
    @synchronize()
    @inbounds ncycle = iscratch[1] # bounds: iscratch has 8 entries
    step = move.step[]

    # Step 1: forward trials in batches of B = min(K - k0, W)
    k0 = 0
    while k0 < K
        B = min(K - k0, W)
        if lane == 1
            δ_max = 0.0
            # bounds: t ∈ 1:B ≤ W, d ∈ 1:dim ≤ 3
            @inbounds for t in 1:B
                r2 = 0.0
                for d in 1:dim
                    sd = step * (2 * PIMC.uniform(s.rng) - 1)
                    trial_shifts[d, t] = sd
                    r2 += sd * sd
                end
                trial_u[t] = PIMC.uniform(s.rng)
                r = sqrt(r2)
                δ_max = ifelse(r > δ_max, r, δ_max)
            end
            @inbounds fscratch[3] = δ_max # bounds: fscratch has 4 entries
        end
        @synchronize()
        @inbounds δ_max = fscratch[3] # bounds: fscratch has 4 entries

        wg_eval_multitry_batch!(s, ncycle, B, false, 0.0, 0.0, 0.0, 0.0, trial_shifts, δ_max, trial_lw, smem, lane, Val(W))

        if lane == 1
            @inbounds log_sum_y = fscratch[2] # bounds: fscratch has 4 entries
            chosen = view(w.old_a, :, 1)
            # bounds: t ∈ 1:B ≤ W, d ∈ 1:dim ≤ 3
            @inbounds for t in 1:B
                lw = trial_lw[t]
                if lw != -Inf
                    first_finite = log_sum_y == -Inf
                    log_sum_y = PIMC.logaddexp_exact(log_sum_y, lw)
                    if first_finite || trial_u[t] < exp(lw - log_sum_y)
                        for d in 1:dim
                            chosen[d] = trial_shifts[d, t]
                        end
                    end
                end
            end
            @inbounds fscratch[2] = log_sum_y
        end
        @synchronize()
        k0 += B
    end

    @inbounds log_sum_y = fscratch[2] # bounds: fscratch has 4 entries
    if log_sum_y == -Inf
        if lane == 1
            @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
                w.incycle[w.cycle[c]] = false
            end
            PIMC.record!(move.stats, false)
            tune && PIMC.tune!(move, s)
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
    if lane == 1
        @inbounds fscratch[4] = 0.0 # log_sum_x; bounds: fscratch has 4 entries
    end
    @synchronize()
    m0 = 0
    while m0 < K - 1
        B = min(K - 1 - m0, W)
        if lane == 1
            δ_max = 0.0
            # bounds: t ∈ 1:B ≤ W, d ∈ 1:dim ≤ 3
            @inbounds for t in 1:B
                r2 = 0.0
                for d in 1:dim
                    sd = step * (2 * PIMC.uniform(s.rng) - 1)
                    trial_shifts[d, t] = sd
                    r2 += sd * sd
                end
                r = sqrt(r2)
                δ_max = ifelse(r > δ_max, r, δ_max)
            end
            @inbounds fscratch[3] = δ_max # bounds: fscratch has 4 entries
        end
        @synchronize()
        @inbounds δ_max = fscratch[3] # bounds: fscratch has 4 entries

        wg_eval_multitry_batch!(s, ncycle, B, true, c1, c2, c3, δ_chosen, trial_shifts, δ_max, trial_lw, smem, lane, Val(W))

        if lane == 1
            @inbounds log_sum_x = fscratch[4] # bounds: fscratch has 4 entries
            @inbounds for t in 1:B # bounds: t ∈ 1:B ≤ W
                log_sum_x = PIMC.logaddexp_exact(log_sum_x, trial_lw[t])
            end
            @inbounds fscratch[4] = log_sum_x
        end
        @synchronize()
        m0 += B
    end

    # Step 3: accept/reject and commit on lane 1
    if lane == 1
        @inbounds log_sum_x = fscratch[4] # bounds: fscratch has 4 entries
        accepted = PIMC.metropolis(s.rng, log_sum_y - log_sum_x)
        if accepted
            PIMC.commit_multitry_displace!(s, ncycle, view(w.old_a, :, 1), step)
        end
        @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
            w.incycle[w.cycle[c]] = false
        end
        PIMC.record!(move.stats, accepted)
        tune && PIMC.tune!(move, s)
    end
    return nothing
end

# Workgroup-per-chain rejection-free EventChainDisplace: all `W` lanes evaluate candidate
# inter-cycle partner collision distances in parallel using independent per-lane Philox4x32
# streams seeded from one block of `s.rng` per event segment, then reduce via `wg_argmin`.
function attempt_wg!(
        move::EventChainDisplace, s, ::Bool, lane::Int, smem, imem, iscratch, lane_ctr, u64scratch, ::Val{W},
    ) where {W}
    N = PIMC.nparticles(s)
    if PIMC.sector(s) != PIMC.Sector.Z || N < 1
        if lane == 1
            PIMC.record!(move.stats, false)
        end
        return nothing
    end
    w = s.work
    if lane == 1
        α = PIMC.ec_rand_int(s.rng, s.dim)
        dir_sign = PIMC.uniform(s.rng) < 0.5 ? 1 : -1
        ncycles = 0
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
        active_rep = @inbounds w.cycle[PIMC.ec_rand_int(s.rng, ncycles)] # bounds: 1 ≤ idx ≤ ncycles ≤ N
        # bounds: iscratch has 8 entries
        @inbounds begin
            iscratch[1] = α
            iscratch[2] = dir_sign
            iscratch[3] = ncycles
            iscratch[4] = active_rep
        end
    end
    @synchronize()
    # bounds: iscratch has 8 entries
    @inbounds begin
        α = iscratch[1]
        dir_sign = iscratch[2]
        ncycles = iscratch[3]
        active_rep = iscratch[4]
    end
    dir = Float64(dir_sign)

    if ncycles == 1 || !PIMC.interacting(s.interaction)
        if lane == 1
            ncycle = 0
            q = active_rep
            @inbounds while true # bounds: permutation is a bijection on 1:N
                ncycle += 1
                w.cycle[ncycle] = q
                q = s.next[q]
                q == active_rep && break
            end
            PIMC.ec_advance_cycle!(s, ncycle, α, dir * move.chain_length)
            PIMC.record!(move.stats, true)
        end
        return nothing
    end

    U = s.interaction
    ctx = PIMC.ec_context(U)
    is_pruned = PIMC.pruned(s)
    cached = PIMC.pair_cached(s)
    jc = PIMC.centre_slice(s)
    L = s.L
    halfL = 0.5 * L
    invL = inv(L)
    M = s.M
    ℓ_rem = move.chain_length
    ℓ_tol = 1.0e-14 * move.chain_length

    while ℓ_rem > ℓ_tol
        if lane == 1
            ncycle = 0
            q = active_rep
            @inbounds while true # bounds: permutation is a bijection on 1:N
                ncycle += 1
                w.cycle[ncycle] = q
                w.incycle[q] = true
                q = s.next[q]
                q == active_rep && break
            end
            blk = PIMC.next_block!(s.rng)
            # bounds: iscratch has 8 entries, u64scratch has 2 entries
            @inbounds begin
                iscratch[5] = ncycle
                u64scratch[1] = PIMC.join64(blk[1], blk[2])
                u64scratch[2] = PIMC.join64(blk[3], blk[4])
            end
        end
        @synchronize()
        # bounds: iscratch has 8 entries, u64scratch has 2 entries, lane_ctr has W entries
        @inbounds begin
            ncycle = iscratch[5]
            sub_key = u64scratch[1]
            sub_stream = u64scratch[2] ⊻ UInt64(lane)
            lane_ctr[lane] = UInt64(0)
        end
        lane_rng = PIMC.PhiloxStream(sub_key, sub_stream, view(lane_ctr, lane))

        local_s_best = min(ℓ_rem, halfL)
        local_winner = 0
        # bounds: c ∈ 1:ncycle ≤ N, q ∈ 1:N ⊆ 1:capacity
        @inbounds for c in 1:ncycle
            p = w.cycle[c]
            for q in lane:W:N
                w.incycle[q] && continue
                is_pruned && PIMC.transverse_apart(s, p, q, α, jc, invL) && continue
                s_ev = PIMC.pair_event_distance(U, s, p, q, α, dir, local_s_best, lane_rng, 1.0, ctx)
                if s_ev < local_s_best
                    local_s_best = s_ev
                    local_winner = q
                end
            end
        end

        s_best, winner = wg_argmin(smem, imem, local_s_best, local_winner, lane, Val(W))
        delta = dir * s_best
        if delta != 0.0
            if cached
                if lane == 1
                    PIMC.ec_advance_cycle!(s, ncycle, α, delta)
                end
            else
                # bounds: c ∈ 1:ncycle ≤ N, j ∈ 1:M, α ∈ 1:dim
                @inbounds for c in 1:ncycle
                    p = w.cycle[c]
                    for j in lane:W:M
                        s.r[α, j, p] = PIMC.wrap(s.r[α, j, p] + delta, L)
                    end
                end
                @synchronize()
                if lane == 1
                    @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
                        PIMC.refresh_bounds!(s, w.cycle[c])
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
        PIMC.record!(move.stats, true)
    end
    return nothing
end

@inline function step_wg!(
        move, s, tune::Bool, lane::Int, smem, imem, iscratch, fscratch,
        trial_shifts, trial_u, trial_lw, lane_ctr, u64scratch, ::Val{W},
    ) where {W}
    if PIMC.is_applicable(move, PIMC.sector(s))
        if move isa MultiTryDisplace
            attempt_wg!(move, s, tune, lane, smem, iscratch, fscratch, trial_shifts, trial_u, trial_lw, Val(W))
        elseif move isa EventChainDisplace
            attempt_wg!(move, s, tune, lane, smem, imem, iscratch, lane_ctr, u64scratch, Val(W))
        else
            attempt_wg!(move, s, tune, lane, smem, iscratch, fscratch, Val(W))
        end
    end
    @synchronize()
    return nothing
end

@inline select_and_step_wg!(::Tuple{}, ::Tuple{}, ::Float64, s, ::Bool, ::Int, smem, imem, iscratch, fscratch, trial_shifts, trial_u, trial_lw, lane_ctr, u64scratch, ::Val{W}) where {W} = nothing
@inline function select_and_step_wg!(moves::Tuple, cumulative::Tuple, u::Float64, s, tune::Bool, lane::Int, smem, imem, iscratch, fscratch, trial_shifts, trial_u, trial_lw, lane_ctr, u64scratch, ::Val{W}) where {W}
    if u <= first(cumulative) || length(moves) == 1
        step_wg!(first(moves), s, tune, lane, smem, imem, iscratch, fscratch, trial_shifts, trial_u, trial_lw, lane_ctr, u64scratch, Val(W))
    else
        select_and_step_wg!(Base.tail(moves), Base.tail(cumulative), u, s, tune, lane, smem, imem, iscratch, fscratch, trial_shifts, trial_u, trial_lw, lane_ctr, u64scratch, Val(W))
    end
    return nothing
end

@kernel function move_workgroup_kernel!(b, cumulative, steps::Int, tune::Bool, ::Val{W}) where {W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    imem = @localmem Int (W,)
    iscratch = @localmem Int (8,)
    fscratch = @localmem Float64 (4,)
    trial_shifts = @localmem Float64 (3, W)
    trial_u = @localmem Float64 (W,)
    trial_lw = @localmem Float64 (W,)
    lane_ctr = @localmem UInt64 (W,)
    u64scratch = @localmem UInt64 (2,)
    s = PIMC.chain(b, c)
    moves = PIMC.chain_moves(b, c)
    for _ in 1:steps
        if lane == 1
            @inbounds fscratch[1] = PIMC.uniform(s.choices) # bounds: fscratch has 4 entries
        end
        @synchronize()
        @inbounds u = fscratch[1] # bounds: fscratch has 4 entries
        select_and_step_wg!(moves, cumulative, u, s, tune, lane, smem, imem, iscratch, fscratch, trial_shifts, trial_u, trial_lw, lane_ctr, u64scratch, Val(W))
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
                    local_pair += PIMC.link_action_derivative(s, p1, q, j)
                end
            end
            p2 = N - idx
            if p2 > p1
                for q in (p2 + 1):N
                    PIMC.apart(s, p2, q, 0.0) && continue
                    for j in 1:M
                        local_pair += PIMC.link_action_derivative(s, p2, q, j)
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

# Workgroup-per-chain CentroidVirialEnergy observable kernel: lane 1 unwraps permutation cycles
# into `o.delta` and computes the cycle kinetic term, then all `W` lanes split the external
# potential/virial and pair-virial loops (CellList-accelerated when `cells_active(s)` holds)
# and reduce via `wg_sum` in `@localmem`.
@kernel function observe_centroid_virial_workgroup_kernel!(b, observable, ::Val{W}) where {W}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    smem = @localmem Float64 (W,)
    g_smem = @localmem Float64 (3, W)
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    active = PIMC.observes(o, PIMC.sector(s))
    N = active ? PIMC.nparticles(s) : 0
    M = s.M
    dim = s.dim
    delta = o.delta

    kinetic = 0.0
    if lane == 1 && N > 0
        kinetic = PIMC.centroid_cycle_kinetic!(o, s)
    end
    @synchronize()

    local_ext = 0.0
    if N > 0 && !(s.potential isa PIMC.NoPotential)
        if s.action isa PIMC.Primitive && dim <= 3
            g_lane = view(g_smem, 1:dim, lane)
            total_beads = N * M
            # bounds: p ∈ 1:N, j ∈ 1:M, d ∈ 1:dim ≤ 3 on System arrays and g_smem
            @inbounds for idx in lane:W:total_beads
                p = (idx - 1) ÷ M + 1
                j = idx - (p - 1) * M
                v = PIMC.potential_and_gradient!(g_lane, s.potential, view(s.r, :, j, p))
                dg = 0.0
                for d in 1:dim
                    dg += delta[d, j, p] * g_lane[d]
                end
                local_ext += v + 0.5 * dg
            end
        elseif lane == 1
            # bounds: p ∈ 1:N, j ∈ 1:M under the System shape invariant
            @inbounds for p in 1:N, j in 1:M
                local_ext += PIMC.centroid_virial_potential(s.action, s, delta, j, p)
            end
        end
    end
    ext_pot = wg_sum(smem, local_ext, lane, Val(W))

    local_pair = 0.0
    if N >= 2 && PIMC.interacting(s.interaction)
        L = s.L
        invL = inv(L)
        if PIMC.cells_active(s)
            jc = PIMC.centre_slice(s)
            near = s.work.near
            for p in 1:(N - 1)
                p > 1 && @synchronize()
                if lane == 1
                    # bounds: p ∈ 1:N, jc ∈ 1:M under the System shape invariant
                    @inbounds PIMC.mark_within!(s, view(s.r, :, jc, p), s.radius[p])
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
                    if PIMC.has_pair_action_gradients(s.interaction)
                        local_pair += PIMC.centroid_pair_virial_link(
                            s.interaction, s.r, s.next, delta, p, q, j, M, dim, L, invL, s.τ, s.λ,
                        )
                    else
                        local_pair += PIMC.centroid_pair_virial_bead(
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
                    PIMC.apart(s, p, q, 0.0) && continue
                    if PIMC.has_pair_action_gradients(s.interaction)
                        local_pair += PIMC.centroid_pair_virial_link(
                            s.interaction, s.r, s.next, delta, p, q, j, M, dim, L, invL, s.τ, s.λ,
                        )
                    else
                        local_pair += PIMC.centroid_pair_virial_bead(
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
            pot = N * M * PIMC.interaction_self_energy(s.interaction) + ext_pot + pair_pot + PIMC.centroid_force_virial(s, delta)
            push!(o.acc, kinetic + pot / M)
        end
    end
end

function launch_observable!(backend, b_state, obs::CentroidVirialEnergy, n::Int, W::Int)
    if W == 1
        observe_kernel!(backend)(b_state, obs; ndrange = n)
    elseif W == 32
        observe_centroid_virial_workgroup_kernel!(backend, 32)(b_state, obs, Val(32); ndrange = n * 32)
    elseif W == 16
        observe_centroid_virial_workgroup_kernel!(backend, 16)(b_state, obs, Val(16); ndrange = n * 16)
    elseif W == 64
        observe_centroid_virial_workgroup_kernel!(backend, 64)(b_state, obs, Val(64); ndrange = n * 64)
    elseif W == 8
        observe_centroid_virial_workgroup_kernel!(backend, 8)(b_state, obs, Val(8); ndrange = n * 8)
    elseif W == 4
        observe_centroid_virial_workgroup_kernel!(backend, 4)(b_state, obs, Val(4); ndrange = n * 4)
    elseif W == 2
        observe_centroid_virial_workgroup_kernel!(backend, 2)(b_state, obs, Val(2); ndrange = n * 2)
    else
        observe_kernel!(backend)(b_state, obs; ndrange = n)
    end
    return nothing
end

# Workgroup-per-chain PairCorrelation g(r) observable kernel: accumulates exact integer bin counts
# per lane in bank-conflict-free `@localmem Int32 (W, B)` tiles (16 KB total, single pass for
# `nbins <= B`, e.g. `B = 128` at `W = 32`), then reduces disjoint bins across lanes with zero
# atomics and zero race conditions. Uses `CellList` when `pair_correlation_uses_cells(o, s)` holds.
@kernel function observe_pair_correlation_workgroup_kernel!(b, observable, ::Val{W}, ::Val{B}) where {W, B}
    c = @index(Group, Linear)
    lane = @index(Local, Linear)
    hist_smem = @localmem Int32 (W, B)
    iscratch = @localmem Int (2,)
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    active = PIMC.observes(o, PIMC.sector(s))
    N = active ? PIMC.nparticles(s) : 0
    nbins = PIMC.npoints(o.profile)
    Δ = o.rmax / nbins
    rmax2 = nextfloat(o.rmax * o.rmax)
    dim = s.dim
    M = s.M
    L = s.L
    invL = inv(L)
    twoV = 2.0 * L^dim
    use_cells = active && PIMC.pair_correlation_uses_cells(o, s)

    bin_lo = 1
    while bin_lo <= nbins
        bin_hi = min(nbins, bin_lo + B - 1)
        tile_len = bin_hi - bin_lo + 1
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
                            iscratch[1] = PIMC.collect_pairs_within_cells!(s, p, o.rmax, kp)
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
                        rr = PIMC.bead_squared_distance(s.r, p, q, j, L, invL, dim)
                        rr <= rmax2 || continue
                        i = floor(Int, sqrt(rr) / Δ) + 1
                        if bin_lo <= i <= bin_hi
                            hist_smem[lane, i - bin_lo + 1] += Int32(1)
                        end
                    end
                end
            elseif s.action isa PIMC.Primitive
                # bounds: p, q ∈ 1:N, j ∈ 1:M, i - bin_lo + 1 ∈ 1:tile_len ≤ B
                @inbounds for p in 1:(N - 1)
                    n_q = N - p
                    total_items = n_q * M
                    for idx in lane:W:total_items
                        k = (idx - 1) ÷ M
                        j = idx - k * M
                        q = p + 1 + k
                        rr = PIMC.bead_squared_distance(s.r, p, q, j, L, invL, dim)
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
                        PIMC.observed_slice(s, j)
                    end
                    @synchronize()
                    x = s.work.slice
                    # bounds: p, q ∈ 1:N on x, i - bin_lo + 1 ∈ 1:tile_len ≤ B
                    @inbounds for p in 1:(N - 1)
                        for q in (p + lane):W:N
                            rr = PIMC.matrix_pair_squared_distance(x, p, q, L, invL, dim)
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
                    PIMC.add_numerator!(o.profile, i, Float64(cnt) * (twoV / PIMC.radial_shell_volume(dim, Δ, i)))
                end
            end
        end
        @synchronize()
        bin_lo += B
    end

    if lane == 1 && active
        PIMC.add_denominator!(o.profile, 1, Float64(M * N * (N - 1)))
        PIMC.end_sample!(o.profile)
    end
end

function launch_observable!(backend, b_state, obs::PairCorrelation, n::Int, W::Int)
    if W == 1
        observe_kernel!(backend)(b_state, obs; ndrange = n)
    elseif W == 32
        observe_pair_correlation_workgroup_kernel!(backend, 32)(b_state, obs, Val(32), Val(128); ndrange = n * 32)
    elseif W == 16
        observe_pair_correlation_workgroup_kernel!(backend, 16)(b_state, obs, Val(16), Val(256); ndrange = n * 16)
    elseif W == 64
        observe_pair_correlation_workgroup_kernel!(backend, 64)(b_state, obs, Val(64), Val(64); ndrange = n * 64)
    elseif W == 8
        observe_pair_correlation_workgroup_kernel!(backend, 8)(b_state, obs, Val(8), Val(512); ndrange = n * 8)
    elseif W == 4
        observe_pair_correlation_workgroup_kernel!(backend, 4)(b_state, obs, Val(4), Val(1024); ndrange = n * 4)
    elseif W == 2
        observe_pair_correlation_workgroup_kernel!(backend, 2)(b_state, obs, Val(2), Val(2048); ndrange = n * 2)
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

# ---------------------------------------------------------------------------------------------
# Checkerboard spatial domain decomposition kernels (CheckerboardEx).

PIMC.to_device(executor::CheckerboardEx{<:Backend}, b::Chains) = adapt(executor.backend, b)
PIMC.to_host(::CheckerboardEx{<:Backend}, b::Chains) = adapt(Array, b)
PIMC.to_device(executor::CheckerboardEx{<:Backend}, cb::PIMC.CheckerboardState) = adapt(executor.backend, cb)
PIMC.to_host(::CheckerboardEx{<:Backend}, cb::PIMC.CheckerboardState) = adapt(Array, cb)

@kernel function cb_draw_shifts_kernel!(shifts, k0::UInt32, k1::UInt32, sweep_idx::Int, pass_tag::Int, L::Float64)
    c = @index(Global, Linear)
    key = (k0, k1)
    c1 = UInt32(pass_tag)
    c2 = UInt32(sweep_idx)
    c3 = UInt32(c) | (UInt32(2) << 28)
    u1, ctr = PIMC.cb_philox_uniform(key, c1, c2, c3, UInt32(0))
    u2, ctr = PIMC.cb_philox_uniform(key, c1, c2, c3, ctr)
    u3, _ = PIMC.cb_philox_uniform(key, c1, c2, c3, ctr)
    # bounds: shifts has size (3, R) and c ∈ 1:R
    @inbounds begin
        shifts[1, c] = u1 * L
        shifts[2, c] = u2 * L
        shifts[3, c] = u3 * L
    end
end

@kernel function cb_assign_slice_cells_kernel!(b, cb, N::Int, M::Int, ::Val{D}) where {D}
    idx = @index(Global, Linear)
    tmp = idx - 1
    p = tmp % N + 1
    tmp ÷= N
    j = tmp % M + 1
    c = tmp ÷ M + 1
    s = PIMC.chain(b, c)
    L = s.L
    halfL = 0.5 * L
    nc = cb.ncells
    inv_cell = nc / L
    # bounds: p ∈ 1:N, j ∈ 1:M, c ∈ 1:R on CheckerboardState and System.r
    @inbounds begin
        cx = PIMC.cb_cell_coord(s.r[1, j, p], cb.shifts[1, c], halfL, L, inv_cell, nc)
        cy = D >= 2 ? PIMC.cb_cell_coord(s.r[2, j, p], cb.shifts[2, c], halfL, L, inv_cell, nc) : 0
        cz = D == 3 ? PIMC.cb_cell_coord(s.r[3, j, p], cb.shifts[3, c], halfL, L, inv_cell, nc) : 0
        cb.cell_of[p, j, c] = Int32(PIMC.cb_linear_cell(cx, cy, cz, nc, Val(D)))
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
        b, cb, g::Int, glen::Int, col::Int, k0::UInt32, k1::UInt32, sweep_idx::Int, tune::Bool, ::Val{D},
    ) where {D}
    idx = @index(Global, Linear)
    ncells_color = cb.ncells_color
    tmp = idx - 1
    cell_in_col = tmp % ncells_color + 1
    tmp ÷= ncells_color
    k_slice = tmp % glen + 1
    c = tmp ÷ glen + 1
    s = PIMC.chain(b, c)
    j = PIMC.cb_slice_in_group(s.M, g, k_slice)
    cx, cy, cz = PIMC.cb_color_cell_coords(cell_in_col, col, cb.ncells, Val(D))
    # bounds: shifts has size (3, R), step has length R, c ∈ 1:R
    @inbounds begin
        ξ1, ξ2, ξ3 = cb.shifts[1, c], cb.shifts[2, c], cb.shifts[3, c]
        st = cb.step[c]
    end
    att, acc = PIMC.cb_update_bead_cell!(
        s, cb.head, cb.next, j, c, cx, cy, cz, cb.ncells, ξ1, ξ2, ξ3,
        cb.r_cut2, (k0, k1), sweep_idx, st, Val(D),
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
    s = PIMC.chain(b, c)
    jc = PIMC.centre_slice(s)
    # bounds: p ∈ 1:N on s.radius and s.r
    @inbounds s.radius[p] = PIMC.max_distance(view(s.r, :, :, p), view(s.r, :, jc, p), s.L)
end

@kernel function cb_max_radius_kernel!(b, cb, N::Int)
    c = @index(Global, Linear)
    s = PIMC.chain(b, c)
    m = 0.0
    # bounds: p ∈ 1:N on s.radius, c ∈ 1:R on cb.max_radius
    @inbounds for p in 1:N
        rp = s.radius[p]
        m = ifelse(rp > m, rp, m)
    end
    @inbounds cb.max_radius[c] = m
end

@kernel function cb_assign_wl_cells_kernel!(b, cb, N::Int, nc_wl::Int, ::Val{D}) where {D}
    idx = @index(Global, Linear)
    tmp = idx - 1
    p = tmp % N + 1
    c = tmp ÷ N + 1
    s = PIMC.chain(b, c)
    L = s.L
    halfL = 0.5 * L
    inv_cell = nc_wl / L
    jc = PIMC.centre_slice(s)
    # bounds: p ∈ 1:N, c ∈ 1:R, jc ∈ 1:M
    @inbounds begin
        cx = PIMC.cb_cell_coord(s.r[1, jc, p], cb.shifts[1, c], halfL, L, inv_cell, nc_wl)
        cy = D >= 2 ? PIMC.cb_cell_coord(s.r[2, jc, p], cb.shifts[2, c], halfL, L, inv_cell, nc_wl) : 0
        cz = D == 3 ? PIMC.cb_cell_coord(s.r[3, jc, p], cb.shifts[3, c], halfL, L, inv_cell, nc_wl) : 0
        cb.wl_cell_of[p, c] = Int32(PIMC.cb_linear_cell(cx, cy, cz, nc_wl, Val(D)))
    end
end

@kernel function cb_link_wl_cells_kernel!(cb, N::Int, ntotal::Int)
    c = @index(Global, Linear)
    # bounds: ntotal <= size(wl_head, 1), p ∈ 1:N, c ∈ 1:R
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

@kernel function cb_wl_color_kernel!(
        b, cb, nc_wl::Int, ncells_wl_col::Int, col::Int,
        k0::UInt32, k1::UInt32, sweep_idx::Int, pass_idx::Int, tune::Bool, ::Val{D},
    ) where {D}
    idx = @index(Global, Linear)
    tmp = idx - 1
    cell_in_col = tmp % ncells_wl_col + 1
    c = tmp ÷ ncells_wl_col + 1
    s = PIMC.chain(b, c)
    cx, cy, cz = PIMC.cb_color_cell_coords(cell_in_col, col, nc_wl, Val(D))
    # bounds: shifts has size (3, R), step has length R, c ∈ 1:R
    @inbounds begin
        ξ1, ξ2, ξ3 = cb.shifts[1, c], cb.shifts[2, c], cb.shifts[3, c]
        st = cb.step[c]
    end
    att, acc = PIMC.cb_update_wl_cell!(
        s, cb.wl_head, cb.wl_next, c, cx, cy, cz, nc_wl, ξ1, ξ2, ξ3,
        cb.r_cut, cb.r_cut2, (k0, k1), sweep_idx, pass_idx, st, Val(D),
    )
    if tune
        # bounds: cell_in_col ∈ 1:ncells_wl_col ≤ ncells_color, c ∈ 1:R; unique per launch
        @inbounds begin
            cb.tune_att[cell_in_col, c] += Int32(att)
            cb.tune_acc[cell_in_col, c] += Int32(acc)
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
            if total_att >= PIMC.CB_TUNE_WINDOW
                cb.step[c] = PIMC.cb_tune_step(cb.step[c], total_att, total_acc, step_min, step_max)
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
    nc = cb.ncells
    k = cell_linear - 1
    cx = k % nc
    cy = D >= 2 ? (k ÷ nc) % nc : 0
    cz = D == 3 ? (k ÷ (nc * nc)) : 0
    PIMC.cb_energy_cell!(
        cb.e_kin, cb.e_pot, cb.e_pair, cb.e_reach,
        PIMC.chain(b, c), cb.head, cb.next, j, c, cx, cy, cz, nc, cb.r_cut2, Val(D),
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
        s = PIMC.chain(b, c)
        o = PIMC.chain_observable(observable, b.layout, c)
        PIMC.images_vanish(reach, s.L, 1.0 / (4.0 * s.λ * s.τ)) || (kin = PIMC.link_image_sums(s)[1])
        E = s.dim * PIMC.nparticles(s) / (2.0 * s.τ) - kin / (4.0 * s.λ * s.τ^2 * M) + pot / M - pair / M
        push!(o.acc, E)
    end
end

@kernel function cb_permute_color_kernel!(
        b, cb, col::Int, pm::Int, k0::UInt32, k1::UInt32, sweep_idx::Int, pass_idx::Int, ::Val{D},
    ) where {D}
    idx = @index(Global, Linear)
    ncells_color = cb.ncells_color
    tmp = idx - 1
    cell_in_col = tmp % ncells_color + 1
    c = tmp ÷ ncells_color + 1
    s = PIMC.chain(b, c)
    cx, cy, cz = PIMC.cb_color_cell_coords(cell_in_col, col, cb.ncells, Val(D))
    # bounds: shifts has size (3, R), c ∈ 1:R
    @inbounds ξ1, ξ2, ξ3 = cb.shifts[1, c], cb.shifts[2, c], cb.shifts[3, c]
    PIMC.cb_update_permute_cell!(
        s, cb.head, cb.next, cb.perm_buf, cb.perm_pot,
        cell_in_col, c, cx, cy, cz, cb.ncells, pm, ξ1, ξ2, ξ3,
        cb.r_cut2, (k0, k1), sweep_idx, pass_idx, Val(D),
    )
end

@kernel function cb_winding_particle_kernel!(b, cb, N::Int, ::Val{D}) where {D}
    idx = @index(Global, Linear)
    tmp = idx - 1
    p = tmp % N + 1
    c = tmp ÷ N + 1
    PIMC.cb_winding_particle!(cb.w_buf, PIMC.chain(b, c), p, c, Val(D))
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
        s = PIMC.chain(b, c)
        o = PIMC.chain_observable(observable, b.layout, c)
        PIMC.cb_finish_winding!(o, s, s1, s2, s3, reach, Val(D))
    end
end

@kernel function cb_cv_unwrap_kernel!(b, cb, observable)
    c = @index(Global, Linear)
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    # bounds: c ∈ 1:R on cb.cv_kin
    @inbounds cb.cv_kin[c] = PIMC.centroid_cycle_kinetic!(o, s)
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
    nc = cb.ncells
    k = cell_linear - 1
    cx = k % nc
    cy = D >= 2 ? (k ÷ nc) % nc : 0
    cz = D == 3 ? (k ÷ (nc * nc)) : 0
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    PIMC.cb_cv_cell!(
        cb.cv_pot, s, o, cb.head, cb.next, j, c, cx, cy, cz, nc, cb.r_cut2,
        view(g_smem, 1:D, lane), Val(D),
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
        s = PIMC.chain(b, c)
        o = PIMC.chain_observable(observable, b.layout, c)
        N = PIMC.nparticles(s)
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
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    N = PIMC.nparticles(s)
    nbins = PIMC.npoints(o.profile)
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
                k = cell_linear - 1
                cx = k % nc
                cy = D >= 2 ? (k ÷ nc) % nc : 0
                cz = D == 3 ? (k ÷ (nc * nc)) : 0
                while p != 0
                    pj = PIMC.cb_load_vec(s.r, j, p, Val(D))
                    for dz in dz_lo:dz_hi
                        nz = D == 3 ? (full_box ? dz : mod(cz + dz, nc)) : 0
                        for dy in dy_lo:dy_hi
                            ny = D >= 2 ? (full_box ? dy : mod(cy + dy, nc)) : 0
                            for dx in dx_lo:dx_hi
                                nx = full_box ? dx : mod(cx + dx, nc)
                                nidx = PIMC.cb_linear_cell(nx, ny, nz, nc, Val(D))
                                q = Int(cb.head[nidx, j, c])
                                while q != 0
                                    if q > p
                                        qj = PIMC.cb_load_vec(s.r, j, q, Val(D))
                                        rr = PIMC.cb_reg_sqdist(pj, qj, L, Val(D))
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
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    N = PIMC.nparticles(s)
    M = s.M
    nbins = PIMC.npoints(o.profile)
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
                PIMC.add_numerator!(o.profile, i, Float64(cnt) * (twoV / PIMC.radial_shell_volume(D, Δ, i)))
            end
        end
    end
    @synchronize()
    if lane == 1
        PIMC.add_denominator!(o.profile, 1, Float64(M * N * (N - 1)))
        PIMC.end_sample!(o.profile)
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
    s = PIMC.chain(b, c)
    o = PIMC.chain_observable(observable, b.layout, c)
    invL = 1.0 / o.L
    # bounds: vectors is D × V, r is D × M × N, rho is V × M
    @inbounds begin
        n1 = o.vectors[1, v]
        n2 = D >= 2 ? o.vectors[2, v] : 0
        n3 = D == 3 ? o.vectors[3, v] : 0
        re_acc = 0.0
        im_acc = 0.0
        for p in lane:W:N
            z = cispi(-2.0 * PIMC.cb_itcf_phase(s.r, j, p, n1, n2, n3, Val(D)) * invL)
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
    o = PIMC.chain_observable(observable, b.layout, c)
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
            PIMC.add_numerator!(o.profile, offset + i, acc / mult[i])
        end
    end
end

@kernel function cb_itcf_finish_kernel!(b, observable, N::Int)
    c = @index(Global, Linear)
    o = PIMC.chain_observable(observable, b.layout, c)
    if N > 0
        PIMC.add_denominator!(o.profile, 1, Float64(o.M * N))
    end
    PIMC.end_sample!(o.profile)
end

@kernel function cb_refresh_system_cells_kernel!(b)
    c = @index(Global, Linear)
    s = PIMC.chain(b, c)
    PIMC.cells_active(s) && PIMC.refresh_bounds_and_cells!(s)
end

cb_launch_observables!(backend, b_state, cb, ::Tuple{}, ::Int, ::Int, ::Int, ::Int, ::Float64, ::Val{D}) where {D} = nothing
function cb_launch_observables!(backend, b_state, cb, observables::Tuple, R::Int, N::Int, M::Int, ntotal::Int, L::Float64, ::Val{D}) where {D}
    obs = first(observables)
    if obs isa ThermodynamicEnergy
        cb_energy_cell_kernel!(backend)(b_state, cb, ntotal, M, Val(D); ndrange = R * M * ntotal)
        cb_energy_reduce_kernel!(backend, 64)(b_state, cb, obs, ntotal, M, Val(64); ndrange = R * 64)
    elseif obs isa WindingSuperfluidFraction{PIMC.GlobalWinding} || obs isa WindingNumber
        cb_winding_particle_kernel!(backend)(b_state, cb, N, Val(D); ndrange = R * N)
        cb_winding_reduce_kernel!(backend, 64)(b_state, cb, obs, N, Val(D), Val(64); ndrange = R * 64)
    elseif obs isa CentroidVirialEnergy
        cb_cv_unwrap_kernel!(backend)(b_state, cb, obs; ndrange = R)
        cb_cv_cell_kernel!(backend, 64)(b_state, cb, obs, ntotal, M, Val(D), Val(64); ndrange = R * M * ntotal)
        cb_cv_reduce_kernel!(backend, 64)(b_state, cb, obs, ntotal, M, Val(64); ndrange = R * 64)
    elseif obs isa PairCorrelation
        gr_tiles = cb.gr_tiles
        k_span, full_box = PIMC.cb_gr_span(obs.rmax, L, cb.ncells)
        cb_gr_tile_kernel!(backend, 64)(
            b_state, cb, obs, ntotal, M, gr_tiles, k_span, full_box, Val(D), Val(64), Val(64);
            ndrange = R * M * gr_tiles * 64,
        )
        cb_gr_reduce_kernel!(backend, 64)(b_state, cb, obs, M * gr_tiles, Val(D), Val(64); ndrange = R * 64)
    elseif obs isa DensityITCF
        V = size(obs.vectors, 2)
        rows = length(obs.multiplicity)
        lags = M ÷ 2 + 1
        if N > 0
            cb_itcf_rho_kernel!(backend, 64)(b_state, obs, N, M, V, Val(D), Val(64); ndrange = R * M * V * 64)
            cb_itcf_corr_kernel!(backend, 64)(b_state, obs, M, V, rows, lags, Val(64); ndrange = R * lags * 64)
        end
        cb_itcf_finish_kernel!(backend)(b_state, obs, N; ndrange = R)
    else
        observe_kernel!(backend)(b_state, obs; ndrange = R)
    end
    return cb_launch_observables!(backend, b_state, cb, Base.tail(observables), R, N, M, ntotal, L, Val(D))
end

function sweep_checkerboard_backend!(
        executor::CheckerboardEx{<:Backend}, b::Chains, cb::PIMC.CheckerboardState,
        steps::Int, every::Int, tune::Bool, observe::Bool, ::Val{D},
    ) where {D}
    backend = executor.backend
    R = PIMC.nchains(b)
    M = b.setup.M
    L = b.setup.L
    N = size(cb.next, 1)
    nc = cb.ncells
    ntotal = nc^D
    ncolors = cb.ncolors
    ncells_color = cb.ncells_color
    k0, k1 = PIMC.split64(b.key)
    ngroups = PIMC.cb_slice_group_count(M)
    b_state = PIMC.without_observables(b)
    need_sys_cells = observe && PIMC.has_cb_fallback_observable(b.observables)
    need_slice_cells_obs = observe && PIMC.needs_cb_slice_cells(b.observables)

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
        draw_shifts!(cb.shifts, k0, k1, sw, 0, L; ndrange = R)
        assign_slice!(b_state, cb, N, M, Val(D); ndrange = R * M * N)
        fill!(cb.head, Int32(0))
        link_slice!(cb, N, M; ndrange = R * M)
        rev = iseven(sw)
        for g in 1:ngroups
            glen = PIMC.cb_slice_group_len(M, g)
            for ci in 0:(ncolors - 1)
                col = rev ? (ncolors - 1 - ci) : ci
                bead_color!(b_state, cb, g, glen, col, k0, k1, sw, tune, Val(D); ndrange = R * glen * ncells_color)
            end
        end
        if tune && M == 1
            tune_step!(cb, ncells_color, step_min, step_max, Val(64); ndrange = R * 64)
        end
        if executor.worldline_sweeps > 0 && M >= 2
            refresh_radii!(b_state, N; ndrange = R * N)
            max_rad!(b_state, cb, N; ndrange = R)
            synchronize(backend)
            max_rad = maximum(adapt(Array, cb.max_radius))
            nc_wl = PIMC.cb_wl_ncells(L, cb.r_cut, max_rad, nc)
            if nc_wl >= 4
                ntotal_wl = nc_wl^D
                ncells_wl_col = ntotal_wl ÷ ncolors
                for wpass in 1:executor.worldline_sweeps
                    draw_shifts!(cb.shifts, k0, k1, sw, wpass, L; ndrange = R)
                    assign_wl!(b_state, cb, N, nc_wl, Val(D); ndrange = R * N)
                    link_wl!(cb, N, ntotal_wl; ndrange = R)
                    for ci in 0:(ncolors - 1)
                        col = rev ? (ncolors - 1 - ci) : ci
                        wl_color!(
                            b_state, cb, nc_wl, ncells_wl_col, col, k0, k1, sw, wpass, tune, Val(D);
                            ndrange = R * ncells_wl_col,
                        )
                    end
                end
                if tune
                    tune_step!(cb, ncells_wl_col, step_min, step_max, Val(64); ndrange = R * 64)
                end
            end
        end
        if executor.permute_sweeps > 0
            pm = cb.permute_m
            for ppass in 1:executor.permute_sweeps
                draw_shifts!(cb.shifts, k0, k1, sw, 1000 + ppass, L; ndrange = R)
                assign_slice!(b_state, cb, N, M, Val(D); ndrange = R * M * N)
                fill!(cb.head, Int32(0))
                link_slice!(cb, N, M; ndrange = R * M)
                for ci in 0:(ncolors - 1)
                    col = rev ? (ncolors - 1 - ci) : ci
                    perm_color!(b_state, cb, col, pm, k0, k1, sw, ppass, Val(D); ndrange = R * ncells_color)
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
            cb_launch_observables!(backend, b_state, cb, b.observables, R, N, M, ntotal, L, Val(D))
        end
    end
    synchronize(backend)
    return nothing
end

function PIMC.sweep_checkerboard!(
        executor::CheckerboardEx{<:Backend}, b::Chains, cb::PIMC.CheckerboardState,
        steps::Int, every::Int, tune::Bool, observe::Bool,
    )
    D = b.setup.dim
    if D == 2
        sweep_checkerboard_backend!(executor, b, cb, steps, every, tune, observe, Val(2))
    elseif D == 3
        sweep_checkerboard_backend!(executor, b, cb, steps, every, tune, observe, Val(3))
    else
        sweep_checkerboard_backend!(executor, b, cb, steps, every, tune, observe, Val(1))
    end
    return nothing
end

end # module
