"""
    AbstractMove

A Metropolis–Hastings update of a [`System`](@ref). Moves are passed to [`thermalise!`](@ref)
and [`measure!`](@ref) as a tuple, so selection is statically dispatched; a move is chosen
with probability proportional to its `weight`. Each move counts its attempts and acceptances. `Displace` and `Reshape` tune their size ([`move_size`](@ref))
towards a target acceptance window, and `OpenClose` its sector weight towards half of the
time in the G sector, during thermalisation; during measurement they are frozen.

The set of moves is closed: `Displace`, `Reshape`, `Permute` and the worm moves
`OpenClose`, `AdvanceRecede` and `Swap` share the system's scratch buffers and their detailed
balance is tested against exact results, so `AbstractMove` is not an extension point: the
functions that propose, accept and tune a move are internal. It is public so that a user can
name it in a signature. A move instance holds mutable counters and its tuned size, so it
belongs to one chain; give every system its own moves ([`canonical_moves`](@ref),
[`worm_moves`](@ref)).
"""
abstract type AbstractMove end

"""
    move_size(m::AbstractMove)

Current size of move `m`: the maximal displacement of [`Displace`](@ref), the maximal
window of [`Reshape`](@ref), the window of [`Permute`](@ref) and [`Swap`](@ref), the
largest gap of [`OpenClose`](@ref) and the largest step of [`AdvanceRecede`](@ref), in links.
A window is used clamped to at most M - 1 links of the system it is applied to, and a step of
`AdvanceRecede` to one link less than the largest gap of the open worm.
"""
function move_size end

"""Leave tuning: a move whose tuned size is not the last one tried sets it here."""
settle!(::AbstractMove) = nothing

"""Resume tuning: undo what `settle!` set, so that tuning continues where it stopped."""
resume!(::AbstractMove) = nothing

"""Throw an `ArgumentError` if the tuning of `move` has not found a usable size."""
check_tuned(::AbstractMove) = nothing

"""
    is_applicable(move::AbstractMove, sector::Sector.T) -> Bool

Whether `move` acts on configurations of `sector`. A move that does not is skipped by the
driver there, which is the identity kernel: [`Permute`](@ref) acts on closed configurations
only, [`AdvanceRecede`](@ref) and [`Swap`](@ref) on an open worm only, and
[`Displace`](@ref), [`Reshape`](@ref) and [`OpenClose`](@ref) in both sectors. It is a query
on the closed set of moves ([`AbstractMove`](@ref PIMC.AbstractMove)), not an extension
point.
"""
function is_applicable end

const TUNE_EVERY = 100

"""
Attempt and acceptance counts of one move, in total and in the current tuning window, held in
an array of four (`ATTEMPTED`, `ACCEPTED`, `WINDOW_ATTEMPTED`, `WINDOW_ACCEPTED`) so that a
chain of a batch holds them as a view; the batch itself holds them with a chain index.
"""
struct MoveStats{V <: AbstractArray{Int}}
    counts::V
end

MoveStats() = MoveStats(zeros(Int, 4))

const ATTEMPTED, ACCEPTED, WINDOW_ATTEMPTED, WINDOW_ACCEPTED = 1, 2, 3, 4

function selection_weight(weight::Real)
    0 < weight < Inf || throw(ArgumentError("weight must be positive and finite, got $weight"))
    return Float64(weight)
end

"""Fraction of accepted attempts since construction."""
function acceptance_rate(m::AbstractMove)
    c = m.stats.counts
    return c[ATTEMPTED] == 0 ? 0.0 : c[ACCEPTED] / c[ATTEMPTED]
end

"""Number of attempts since construction."""
attempts(m::AbstractMove) = m.stats.counts[ATTEMPTED]

function record!(c::MoveStats, accepted::Bool)
    n = c.counts
    # bounds: `MoveStats()` holds four counts, and a batch four per chain (`batched`)
    @inbounds begin
        n[ATTEMPTED] += 1
        n[WINDOW_ATTEMPTED] += 1
        if accepted
            n[ACCEPTED] += 1
            n[WINDOW_ACCEPTED] += 1
        end
    end
    return nothing
end

"""Acceptance rate over the current tuning window; starts the next window."""
function window_rate!(c::MoveStats)
    n = c.counts
    rate = n[WINDOW_ACCEPTED] / n[WINDOW_ATTEMPTED]
    n[WINDOW_ATTEMPTED] = 0
    n[WINDOW_ACCEPTED] = 0
    return rate
end

window_full(c::MoveStats) = @inbounds(c.counts[WINDOW_ATTEMPTED]) >= TUNE_EVERY   # bounds: see record!

@inline metropolis(rng::AbstractRNG, logratio::Float64) = logratio >= 0 || uniform(rng) < exp(logratio)

# ---------------------------------------------------------------------------------------------
# Action pieces. All take bead positions as vectors and the system for L, τ, λ.

"""
ln of the free propagator over several links, ρ₀(x, y; t) on the torus up to normalisation
(see `torus_log_propagator`): the weight of all the paths a bridge from x to y can take.
"""
@inline free_log_propagator(s::System, x::AbstractVector{Float64}, y::AbstractVector{Float64}, t::Float64) =
    torus_log_propagator(x, y, s.L, s.λ, t)

"""Pair action of the link (a → a′) against (b → b′) leaving slice `j`, with a and a′ displaced by `δ`."""
@inline function pair_link(
        s::System, a::AbstractVector{Float64}, a′::AbstractVector{Float64},
        b::AbstractVector{Float64}, b′::AbstractVector{Float64}, j::Int, δ = NoShift(),
    )
    if is_anisotropic(s.interaction)
        L = s.L
        # bounds: anisotropic interactions require dim == 3 (checked by check_bead_terms)
        @inbounds begin
            g = bead_term_vec(
                s.interaction,
                min_image(a[1] + δ[1] - b[1], L),
                min_image(a[2] + δ[2] - b[2], L),
                min_image(a[3] + δ[3] - b[3], L),
            )
            g′ = bead_term_vec(
                s.interaction,
                min_image(a′[1] + δ[1] - b′[1], L),
                min_image(a′[2] + δ[2] - b′[2], L),
                min_image(a′[3] + δ[3] - b′[3], L),
            )
        end
        return slice_bead_pair_action(s, g, g′, j)
    end
    rr, rr′, dd = link_geometry(s.interaction, a, a′, b, b′, δ, s.L)
    return slice_pair_action(s, rr, rr′, dd, j)
end

"""
Tabulate, in layer `slot` of `work.bead_terms`, the bead term (`bead_term`) of every bead of a
window of `m` links against the bead of every particle q of the near list on the slice of
that window bead: entry `[q, i, slot]` for the bead in column i of `window`, which lies on
slice `mod1(j0 + i - 1, M)`. `pair_sum_trial!` combines the entries of the two ends of a link,
so that each bead pair is evaluated once for its two links. Called after `mark_near!`, which
lists every particle for an interaction with bead terms. Does nothing for an interaction
without them.
"""
function bead_terms!(s::System, window::AbstractMatrix{Float64}, j0::Int, m::Int, slot::Int)
    has_bead_terms(s.interaction) || return nothing
    terms, rr_buf = s.work.bead_terms, s.work.pair_rr
    n = s.work.nnear[]
    checkbounds(terms, 1:n, m + 1, slot)
    checkbounds(window, 1:s.dim, m + 1)
    # bounds: the checks above; check_bead_terms requires infinite interaction_range, so
    # mark_near! lists every particle 1:n in order
    if is_anisotropic(s.interaction)
        L = s.L
        # bounds: checkbounds above on terms and window; s.r has shape (3, M, capacity) with n ≤ capacity
        @inbounds for i in 1:(m + 1)
            j = mod1(j0 + i - 1, s.M)
            ax, ay, az = window[1, i], window[2, i], window[3, i]
            for q in 1:n
                dx = min_image(ax - s.r[1, j, q], L)
                dy = min_image(ay - s.r[2, j, q], L)
                dz = min_image(az - s.r[3, j, q], L)
                terms[q, i, slot] = bead_term_vec(s.interaction, dx, dy, dz)
            end
        end
    else
        # bounds: checkbounds above on terms and window; rr_buf has length ≥ capacity ≥ n
        @inbounds for i in 1:(m + 1)
            j = mod1(j0 + i - 1, s.M)
            a = view(window, :, i)
            slice_squared_distances!(rr_buf, a, s.r, j, s.L, n, s.dim)
            for q in 1:n
                terms[q, i, slot] = bead_term(s.interaction, rr_buf[q])
            end
        end
    end
    return nothing
end

"""
Pair action of a proposed link (a on slice j → a′ on slice j+1), which is window link `i`
of trial layer `slot`, against the particles that `mark_near!` listed as near the moved
window, except `skip1` and `skip2`, whose own links on slice j are left out, and except
links that are absent in the G sector (`link_present`). With bead terms, the two ends of the
link are read from the table that the caller filled with `bead_terms!`. Every term of a listed
particle q is also stored in `pair_trial[q, i, slot]`, and a skipped one gets zero there, for
`commit_pairs!` to store once the proposal is accepted; a particle off the list has an exact
zero action and keeps its stale entry, which nothing reads. A term of `-Inf` (a hard-core
overlap, or a link the pair propagator gives zero weight) makes the proposal impossible
whatever the other terms are, so the sum stops there and returns `-Inf`; the trial layer is
then incomplete, which is harmless because a proposal of weight zero is never committed.
"""
function pair_sum_trial!(
        s::System, a::AbstractVector{Float64}, a′::AbstractVector{Float64}, j::Int, skip1::Int, skip2::Int,
        i::Int, slot::Int,
    )
    total = 0.0
    trial, near = s.work.pair_trial, s.work.near
    n = s.work.nnear[]
    open = worm_open(s)
    cached = pair_cached(s)
    checkbounds(s.r, :, j, :)
    cached && checkbounds(trial, :, i, slot)
    checkbounds(near, 1:n)
    has_bead_terms(s.interaction) && checkbounds(s.work.bead_terms, :, i + 1, slot)
    if !has_bead_terms(s.interaction) && j < s.M && s.dim <= 3
        rr_buf, rr′_buf, dd_buf = s.work.pair_rr, s.work.pair_rr_next, s.work.pair_sep[1]
        U = s.interaction
        exact = is_exact_propagator(U)
        if !pruned(s) && !exact
            slice_pair_link_geometry!(rr_buf, rr′_buf, dd_buf, a, a′, s.r, j, s.L, n, s.dim)
            # bounds: slice_pair_link_geometry! checked 1:n and trial was checked above
            @inbounds for q in 1:n
                if q == skip1 || q == skip2 || (open && !link_present(s, q, j))
                    cached && (trial[q, i, slot] = 0.0)
                    continue
                end
                u = slice_pair_action(s, rr_buf[q], rr′_buf[q], dd_buf[q], j)
                u == -Inf && return -Inf
                cached && (trial[q, i, slot] = u)
                total += u
            end
            return total
        elseif n >= 4
            indexed_slice_pair_link_geometry!(rr_buf, rr′_buf, dd_buf, near, a, a′, s.r, j, s.L, n, s.dim, exact)
            R = interaction_range(U)
            R2 = R * R
            j′ = j + 1
            # bounds: indexed_slice_pair_link_geometry! checked 1:n and near holds particles of 1:N
            @inbounds for k in 1:n
                q = near[k]
                if q == skip1 || q == skip2 || (open && !link_present(s, q, j))
                    cached && (trial[q, i, slot] = 0.0)
                    continue
                end
                rr, rr′, dd = rr_buf[k], rr′_buf[k], dd_buf[k]
                if exact && rr <= R2 && rr′ <= R2
                    rr, rr′, dd = joint_link(
                        a, a′, view(s.r, :, j, q), view(s.r, :, j′, q), NoShift(), s.L, R, rr, rr′, dd,
                    )
                end
                u = slice_pair_action(s, rr, rr′, dd, j)
                u == -Inf && return -Inf
                cached && (trial[q, i, slot] = u)
                total += u
            end
            return total
        end
    end
    # bounds: the checks above; the near list holds particles of 1:N (mark_near!), and q′ ∈ 1:N
    @inbounds for k in 1:n
        q = near[k]
        if q == skip1 || q == skip2 || (open && !link_present(s, q, j))
            cached && (trial[q, i, slot] = 0.0)
            continue
        end
        q′, j′ = successor(s, q, j)
        u = if has_bead_terms(s.interaction)
            slice_bead_pair_action(s, s.work.bead_terms[q, i, slot], s.work.bead_terms[q′, i + 1, slot], j)
        else
            pair_link(s, a, a′, view(s.r, :, j, q), view(s.r, :, j′, q′), j)
        end
        u == -Inf && return -Inf
        cached && (trial[q, i, slot] = u)
        total += u
    end
    return total
end

"""
Pair action of the present link leaving bead j of particle p against the particles that
`mark_near!` listed for a window containing it, except `skip`, read from the cache (or
evaluated directly when `!pair_cached(s)`); links that are absent in the G sector are left
out. Every other entry is an exact zero.
"""
function cached_pair_sum(s::System, p::Int, j::Int, skip::Int)
    total = 0.0
    near = s.work.near
    checkbounds(near, 1:s.work.nnear[])
    if pair_cached(s)
        checkbounds(s.pairs, :, p, j)
        @inbounds for k in 1:s.work.nnear[] # bounds: the checks above, and the near list holds particles of 1:N
            q = near[k]
            (q == p || q == skip || !link_present(s, q, j)) && continue
            total += s.pairs[q, p, j]
        end
    else
        checkbounds(s.r, :, j, p)
        link_present(s, p, j) || return 0.0
        p′, j′ = successor(s, p, j)
        a, a′ = view(s.r, :, j, p), view(s.r, :, j′, p′)
        n = s.work.nnear[]
        open = worm_open(s)
        if !has_bead_terms(s.interaction) && j < s.M && s.dim <= 3 && n >= 4
            rr_buf, rr′_buf, dd_buf = s.work.pair_rr, s.work.pair_rr_next, s.work.pair_sep[1]
            U = s.interaction
            exact = is_exact_propagator(U)
            indexed_slice_pair_link_geometry!(rr_buf, rr′_buf, dd_buf, near, a, a′, s.r, j, s.L, n, s.dim, exact)
            R = interaction_range(U)
            R2 = R * R
            @inbounds for k in 1:n # bounds: indexed_slice_pair_link_geometry! checked 1:n; near ⊆ 1:N
                q = near[k]
                (q == p || q == skip || (open && !link_present(s, q, j))) && continue
                rr, rr′, dd = rr_buf[k], rr′_buf[k], dd_buf[k]
                if exact && rr <= R2 && rr′ <= R2
                    rr, rr′, dd = joint_link(
                        a, a′, view(s.r, :, j, q), view(s.r, :, j′, q), NoShift(), s.L, R, rr, rr′, dd,
                    )
                end
                total += slice_pair_action(s, rr, rr′, dd, j)
            end
            return total
        end
        @inbounds for k in 1:n # bounds: the checks above, and the near list holds particles of 1:N
            q = near[k]
            (q == p || q == skip || (open && !link_present(s, q, j))) && continue
            q′, _ = successor(s, q, j)
            total += pair_link(s, a, a′, view(s.r, :, j, q), view(s.r, :, j′, q′), j)
        end
    end
    return total
end

"""
Cached pair action of the `m` present links of the chain starting at particle `p0`, slice
`j0`, against every particle, 1 ≤ m ≤ M so that the links lie on distinct slices. A pair with
an absent link holds zero in the cache, so when `pair_cached(s)` holds the sum reads every
entry of the contiguous column without testing which links are present; otherwise it evaluates
each present link directly over the near particles.
"""
function cached_window_action(s::System, p0::Int, j0::Int, m::Int)
    interacting(s.interaction) || return 0.0
    checkbounds(s.r, :, j0, p0)
    1 <= m <= s.M || throw(ArgumentError("a chain of links needs 1 ≤ m ≤ M of them"))
    total = 0.0
    if pair_cached(s)
        # bounds: the checks above; chain_bead stays in 1:N × 1:M and q ∈ 1:N
        @inbounds for i in 1:m
            p, j = chain_bead(s, p0, j0 + i - 1)
            for q in 1:nparticles(s)
                q == p && continue
                total += s.pairs[q, p, j]
            end
        end
    else
        last_p = 0
        near = s.work.near
        # bounds: the checks above; chain_bead stays in 1:N × 1:M and near holds particles of 1:N
        @inbounds for i in 1:m
            p, j = chain_bead(s, p0, j0 + i - 1)
            link_present(s, p, j) || continue
            if p != last_p
                if pruned(s)
                    mark_within!(s, view(s.r, :, centre_slice(s), p), s.radius[p])
                else
                    mark_all!(s)
                end
                last_p = p
            end
            p′, j′ = successor(s, p, j)
            a, a′ = view(s.r, :, j, p), view(s.r, :, j′, p′)
            n = s.work.nnear[]
            open = worm_open(s)
            if !has_bead_terms(s.interaction) && j < s.M && s.dim <= 3
                rr_buf, rr′_buf, dd_buf = s.work.pair_rr, s.work.pair_rr_next, s.work.pair_sep[1]
                U = s.interaction
                exact = is_exact_propagator(U)
                indexed_slice_pair_link_geometry!(rr_buf, rr′_buf, dd_buf, near, a, a′, s.r, j, s.L, n, s.dim, exact)
                R = interaction_range(U)
                R2 = R * R
                for k in 1:n
                    q = near[k]
                    (q == p || (open && !link_present(s, q, j))) && continue
                    rr, rr′, dd = rr_buf[k], rr′_buf[k], dd_buf[k]
                    if exact && rr <= R2 && rr′ <= R2
                        rr, rr′, dd = joint_link(
                            a, a′, view(s.r, :, j, q), view(s.r, :, j′, q), NoShift(), s.L, R, rr, rr′, dd,
                        )
                    end
                    total += slice_pair_action(s, rr, rr′, dd, j)
                end
            else
                for k in 1:n
                    q = near[k]
                    (q == p || (open && !link_present(s, q, j))) && continue
                    q′, _ = successor(s, q, j)
                    total += pair_link(s, a, a′, view(s.r, :, j, q), view(s.r, :, j′, q′), j)
                end
            end
        end
    end
    return total
end

function gather_chain!(buffer::AbstractMatrix{Float64}, s::System, p0::Int, j0::Int, m::Int)
    check_window(s, buffer, p0, j0, m)
    @inbounds for i in 0:m # bounds: check_window
        p, j = chain_bead(s, p0, j0 + i)
        for d in 1:s.dim
            buffer[d, i + 1] = s.r[d, j, p]
        end
    end
    return buffer
end

"""
Propose a window of m links: columns 1..m+1 of `bridge` become a free-particle bridge from
`start` to `finish` with interior beads sampled by [`levy_bridge!`](@ref).
"""
function propose_bridge!(
        s::System, bridge::AbstractMatrix{Float64}, start::AbstractVector{Float64}, finish::AbstractVector{Float64}, m::Int,
    )
    for d in 1:s.dim
        bridge[d, 1] = start[d]
        bridge[d, m + 1] = finish[d]
    end
    levy_bridge!(s.rng, view(bridge, :, 1:(m + 1)), s.L, s.τ, s.λ)
    # keep the last column bit-identical to the stored bead: the bridge moves it to an image
    # of itself and wraps it back, which need not return the same number. The first column
    # is only wrapped, which leaves a stored bead as it is.
    for d in 1:s.dim
        bridge[d, m + 1] = finish[d]
    end
    return bridge
end

"""
Stable normalisation of the first `n` log weights, one per present particle: replaces each
lw[k], k ∈ 1:n, by its relative weight exp(lw[k] - max) and returns (max, Σₖ exp(lw[k] - max)),
so that ln Σₖ exp(lw[k]) = max + ln(total). The buffer holds one entry per stored worldline,
and those of absent particles are stale.
"""
function normalise_weights!(lw::AbstractVector{Float64}, n::Int)
    maxw = -Inf
    for k in 1:n
        maxw = max(maxw, lw[k])
    end
    total = 0.0
    for k in 1:n
        lw[k] = exp(lw[k] - maxw)
        total += lw[k]
    end
    return maxw, total
end

"""
Change of the potential action -τ Σ V over the interior beads 2..m of the chain starting at
particle `p0`, slice `j0`, when they move to the columns of `new`. The new values are stored
in `pot` for `write_chain!`; the old ones come from the system's cache.
"""
function interior_potential_change!(pot::AbstractVector{Float64}, s::System, new::AbstractMatrix{Float64}, p0::Int, j0::Int, m::Int)
    ΔV = 0.0
    check_window(s, new, p0, j0, m)
    checkbounds(pot, m)
    @inbounds for i in 2:m # bounds: check_window, and pot holds m entries
        p, j = chain_bead(s, p0, j0 + i - 1)
        v = bead_potential(s, view(new, :, i), j)
        pot[i] = v
        ΔV += v - s.pot[j, p]
    end
    return -s.τ * ΔV
end

"""
Potential action -τ Σ V of columns `cols` of `new`, which are beads about to be created at
chain positions j0 + i - 1; the values are stored in `pot` for `write_chain!`.
"""
function new_potential!(pot::AbstractVector{Float64}, s::System, new::AbstractMatrix{Float64}, j0::Int, cols::UnitRange{Int})
    checkbounds(new, 1:s.dim, cols)
    checkbounds(pot, cols)
    V = 0.0
    @inbounds for i in cols # bounds: both checks above
        v = bead_potential(s, view(new, :, i), j0 + i - 1)
        pot[i] = v
        V += v
    end
    return -s.τ * V
end

"""Σ V over the cached potentials of chain positions j0 + i - 1, i ∈ `cols`, of the chain from `p0`."""
function cached_potential(s::System, p0::Int, j0::Int, cols::UnitRange{Int})
    V = 0.0
    for i in cols
        p, j = chain_bead(s, p0, j0 + i - 1)
        V += s.pot[j, p]
    end
    return V
end

@inline weighted_force_delta(s::System, j::Int, Δj::Float64) = s.action isa Chin ? force_weight(s, j) * Δj : Δj
@inline finish_force_delta(s::System, Δ::Float64) = s.action isa Chin ? -Δ : -force_weight(s) * Δ

"""
Change of the force term of the action, -Σ_j `force_weight(s, j)` ΔΣ|F|² over the slices of chain
positions j0 + i - 1, i ∈ `cols`, of the chain from particle `p0`, when the bead there takes
column i of `new` and is present: a bead that moves (Reshape, Swap) or one that is created
(closing or advancing a worm). The window is shorter than M, so every slice is met once.
Zero unless the forces are coupled (`coupled_forces`).
"""
function force_change_placed(s::System, new::AbstractMatrix{Float64}, p0::Int, j0::Int, cols::UnitRange{Int})
    coupled_forces(s) || return 0.0
    checkbounds(new, 1:s.dim, cols)
    Δ = 0.0
    for i in cols
        p, j = chain_bead(s, p0, j0 + i - 1)
        load_forces!(s, j)
        Δ += weighted_force_delta(s, j, move_bead!(s, p, view(new, :, i), true))
        propose_forces!(s, j)
    end
    return finish_force_delta(s, Δ)
end

"""
The same change for two chains, from particles `n1` and `n2`, whose beads on the same slices
take the columns of `newA` and `newB` (Permute).
"""
function force_change_placed(
        s::System, newA::AbstractMatrix{Float64}, n1::Int, newB::AbstractMatrix{Float64}, n2::Int, j0::Int, cols::UnitRange{Int},
    )
    coupled_forces(s) || return 0.0
    checkbounds(newA, 1:s.dim, cols)
    checkbounds(newB, 1:s.dim, cols)
    Δ = 0.0
    for i in cols
        pa, j = chain_bead(s, n1, j0 + i - 1)
        pb, _ = chain_bead(s, n2, j0 + i - 1)
        load_forces!(s, j)
        Δj = move_bead!(s, pa, view(newA, :, i), true)
        Δj += move_bead!(s, pb, view(newB, :, i), true)
        Δ += weighted_force_delta(s, j, Δj)
        propose_forces!(s, j)
    end
    return finish_force_delta(s, Δ)
end

"""
The same change when the beads at chain positions j0 + i - 1, i ∈ `cols`, of the chain from
particle `p0` leave the configuration (opening a worm, receding, removing a worldline).
"""
function force_change_removed(s::System, p0::Int, j0::Int, cols::UnitRange{Int})
    coupled_forces(s) || return 0.0
    Δ = 0.0
    for i in cols
        p, j = chain_bead(s, p0, j0 + i - 1)
        load_forces!(s, j)
        Δ += weighted_force_delta(s, j, move_bead!(s, p, view(s.work.trial, :, p), false))
        propose_forces!(s, j)
    end
    return finish_force_delta(s, Δ)
end

"""
The same change when column i, i ∈ `cols`, of `new` is the bead of a new particle N + 1 on
slice mod1(j0 + i - 1, M) (inserting a worldline, advancing by a whole worldline). Every
slice is met once, as the columns span at most M slices.
"""
function force_change_inserted(s::System, new::AbstractMatrix{Float64}, j0::Int, cols::UnitRange{Int})
    coupled_forces(s) || return 0.0
    checkbounds(new, 1:s.dim, cols)
    p = nparticles(s) + 1   # move_bead! checks that the system has a label for it
    Δ = 0.0
    for i in cols
        j = mod1(j0 + i - 1, s.M)
        load_forces!(s, j)
        Δ += weighted_force_delta(s, j, move_bead!(s, p, view(new, :, i), true))
        propose_forces!(s, j)
    end
    return finish_force_delta(s, Δ)
end

"""
The same change when the first `ncycle` particles of `work.cycle` are displaced, their beads
taking the values `moved_cycle` holds on every slice (Displace). The beads keep whether
they are present.
"""
function force_change_shifted(s::System, ncycle::Int)
    coupled_forces(s) || return 0.0
    w = s.work
    checkbounds(w.cycle, 1:ncycle)
    checkbounds(w.moved_cycle, 1:s.dim, 1:s.M, 1:ncycle)
    Δ = 0.0
    for j in 1:s.M
        load_forces!(s, j)
        Δj = 0.0
        # bounds: the checks above, and the entries of w.cycle are particles of 1:N ⊆ 1:capacity,
        # which w.present holds (capacity entries by the System shape invariant)
        @inbounds for c in 1:ncycle
            p = w.cycle[c]
            Δj += move_bead!(s, p, view(w.moved_cycle, :, j, c), w.present[p])
        end
        Δ += weighted_force_delta(s, j, Δj)
        propose_forces!(s, j)
    end
    return finish_force_delta(s, Δ)
end

# ---------------------------------------------------------------------------------------------

"""
    Displace(step; weight = 1)

Rigid displacement of one permutation cycle by δ uniform in [-step, step]^dim. A particle is
chosen uniformly and its whole cycle moves, so the proposal is symmetric. The kinetic action
is unchanged; the acceptance is exp(-τ ΔΣV + ΔΣ ln ρ_pair) over the cycle's beads, its
links to other particles and the links between two of its members. A common shift keeps
those last separations only up to rounding, which can cross a step of the pair action
(a hard core, the edge of a table), so they are evaluated like the others. Acts in
both sectors: in the G sector the sums run over the present beads and links only, and the
beads of the worm's gap move with their worldline. Tuned towards 40–60 % acceptance, with
step ≤ L/2.
"""
struct Displace{F, S <: MoveStats} <: AbstractMove
    step::F       # a cell holding the current maximal displacement
    weight::Float64
    stats::S
end

function Displace(step::Real; weight::Real = 1.0)
    0 < step < Inf || throw(ArgumentError("step must be positive and finite, got $step"))
    return Displace(Ref(Float64(step)), selection_weight(weight), MoveStats())
end

move_size(m::Displace) = m.step[]
is_applicable(::Displace, ::Sector.T) = true

# Evaluate the pair-action change along links j = 1:(M - 1) of displaced worldline c (particle p)
# against partner worldline b[:, :, cb] (particle q) using precomputed separations, writing
# `pair_trial[q, j, c]` (and `pair_trial[p, j, e]` when `e > 0`, for two members of the same cycle).
@inline function displace_worldline_links_dim!(
        s::System, b::AbstractArray{Float64, 3}, c::Int, cb::Int, p::Int, q::Int, e::Int,
        open::Bool, logratio::Float64, ::Val{D},
    ) where {D}
    w = s.work
    rr_buf = w.pair_rr
    sx, sy, sz = w.pair_sep
    M, L, τ, λ = s.M, s.L, s.τ, s.λ
    U = s.interaction
    @inbounds for j in 1:(M - 1) # bounds: buffers filled over 1:M, p, q ∈ 1:N, c, e ∈ 1:ncycle
        rr, rr′, dd = worldline_link_geometry(U, sx, sy, sz, rr_buf, w.moved_cycle, c, b, cb, j, L, Val(D))
        u = slice_pair_action(s, rr, rr′, dd, j)
        present = !open || (link_present(s, p, j) && link_present(s, q, j))
        w.pair_trial[q, j, c] = present ? u : 0.0
        e > 0 && (w.pair_trial[p, j, e] = present ? u : 0.0)
        present && (logratio += u - s.pairs[q, p, j])
    end
    return logratio
end

function displace_worldline_links!(
        s::System, b::AbstractArray{Float64, 3}, c::Int, cb::Int, p::Int, q::Int, e::Int,
        open::Bool, logratio::Float64,
    )
    w = s.work
    sx, sy, sz = w.pair_sep
    worldline_separations!(sx, sy, sz, w.pair_rr, w.moved_cycle, c, b, cb, s.L, s.M, s.dim)
    s.dim == 3 && return displace_worldline_links_dim!(s, b, c, cb, p, q, e, open, logratio, Val(3))
    s.dim == 2 && return displace_worldline_links_dim!(s, b, c, cb, p, q, e, open, logratio, Val(2))
    return displace_worldline_links_dim!(s, b, c, cb, p, q, e, open, logratio, Val(1))
end

@inline function displace_worldline_links_uncached_dim!(
        s::System, b::AbstractArray{Float64, 3}, c::Int, cb::Int, p::Int, q::Int,
        open::Bool, logratio::Float64, ::Val{D},
    ) where {D}
    w = s.work
    rr_buf = w.pair_rr
    sx, sy, sz = w.pair_sep
    u_new = w.pair_mutual
    M, L, τ, λ = s.M, s.L, s.τ, s.λ
    U = s.interaction
    worldline_separations!(sx, sy, sz, rr_buf, w.moved_cycle, c, b, cb, L, M, D)
    @inbounds for j in 1:(M - 1) # bounds: buffers filled over 1:M, p, q ∈ 1:N, c ∈ 1:ncycle
        present = !open || (link_present(s, p, j) && link_present(s, q, j))
        present || continue
        rr, rr′, dd = worldline_link_geometry(U, sx, sy, sz, rr_buf, w.moved_cycle, c, b, cb, j, L, Val(D))
        u = slice_pair_action(s, rr, rr′, dd, j)
        u == -Inf && return -Inf
        u_new[j] = u
    end
    worldline_separations!(sx, sy, sz, rr_buf, s.r, p, s.r, q, L, M, D)
    @inbounds for j in 1:(M - 1) # bounds: buffers filled over 1:M, p, q ∈ 1:N
        present = !open || (link_present(s, p, j) && link_present(s, q, j))
        present || continue
        rr, rr′, dd = worldline_link_geometry(U, sx, sy, sz, rr_buf, s.r, p, s.r, q, j, L, Val(D))
        u_old = slice_pair_action(s, rr, rr′, dd, j)
        logratio += u_new[j] - u_old
    end
    return logratio
end

function displace_worldline_links_uncached!(
        s::System, b::AbstractArray{Float64, 3}, c::Int, cb::Int, p::Int, q::Int,
        open::Bool, logratio::Float64,
    )
    s.dim == 3 && return displace_worldline_links_uncached_dim!(s, b, c, cb, p, q, open, logratio, Val(3))
    s.dim == 2 && return displace_worldline_links_uncached_dim!(s, b, c, cb, p, q, open, logratio, Val(2))
    return displace_worldline_links_uncached_dim!(s, b, c, cb, p, q, open, logratio, Val(1))
end

function attempt!(move::Displace, s::System)
    nparticles(s) >= 1 || return false   # an empty grand-canonical system has nothing to move
    rng, w = s.rng, s.work
    ncycle = 0
    p = rand(fixed_particle_number(s) ? s.choices : s.rng, 1:nparticles(s))
    while true
        ncycle += 1
        w.cycle[ncycle] = p
        w.incycle[p] = true
        p = s.next[p]
        p == w.cycle[1] && break
    end
    for d in 1:s.dim
        w.shift[d] = move.step[] * (2 * uniform(rng) - 1)
    end

    logratio = 0.0
    # bounds: here and below, the checked loop above wrote ncycle ≤ N particles of 1:N to
    # w.cycle; j ∈ 1:M, q ∈ 1:N and the System shape invariant cover the rest
    @inbounds for c in 1:ncycle, j in 1:s.M
        p = w.cycle[c]
        for d in 1:s.dim
            x = wrap(s.r[d, j, p] + w.shift[d], s.L)
            w.point[d] = x
            w.moved_cycle[d, j, c] = x
        end
        v = bead_potential(s, w.point, j)
        w.pot_cycle[j, c] = v
        # an absent bead keeps its stale potential up to date but has no weight
        bead_present(s, p, j) && (logratio -= s.τ * (v - s.pot[j, p]))
    end
    logratio += force_change_shifted(s, ncycle)
    if interacting(s.interaction)
        cached = pair_cached(s)
        use_cells = cells_active(s)
        jc = centre_slice(s)
        δ = sqrt(sum_abs2(w.shift))
        open = worm_open(s)
        rr_buf = w.pair_rr
        M, dim = s.M, s.dim
        # bounds: see above. Each column c of partners (N × N) receives distinct particles other
        # than its member p: here each q ∉ cycle at most once, below each other member at most
        # once, so npartners[c] ≤ N - 1 and every write lies inside the column.
        @inbounds for c in 1:ncycle
            p = w.cycle[c]
            # the cycle was collected along the permutation, so bead 1 of its successor
            # s.next[p] is bead 1 of the next member
            c′ = c == ncycle ? 1 : c + 1
            cached && (w.npartners[c] = 0)
            if use_cells
                mark_within!(s, view(s.r, :, jc, p), nextfloat(s.radius[p] + δ))
                n_cand = w.nnear[]
            else
                n_cand = nparticles(s)
            end
            for k in 1:n_cand
                q = use_cells ? w.near[k] : k
                # a member of the cycle is shifted too and is evaluated in the loop below; a
                # particle out of range before and after has exact-zero pair actions, and
                # commit_worldline_pairs! leaves its entry as it is
                (w.incycle[q] || apart(s, p, q, δ)) && continue
                if cached
                    w.npartners[c] += 1
                    w.partners[w.npartners[c], c] = q
                    if has_bead_terms(s.interaction)
                        if is_anisotropic(s.interaction)
                            g = bead_term_at(s.interaction, view(w.moved_cycle, :, 1, c), view(s.r, :, 1, q), s.L)
                            for j in 1:(M - 1)
                                g′ = bead_term_at(s.interaction, view(w.moved_cycle, :, j + 1, c), view(s.r, :, j + 1, q), s.L)
                                u = slice_bead_pair_action(s, g, g′, j)
                                g = g′
                                present = !open || (link_present(s, p, j) && link_present(s, q, j))
                                w.pair_trial[q, j, c] = present ? u : 0.0
                                present && (logratio += u - s.pairs[q, p, j])
                            end
                            q′ = s.next[q]
                            g′ = bead_term_at(s.interaction, view(w.moved_cycle, :, 1, c′), view(s.r, :, 1, q′), s.L)
                            u = slice_bead_pair_action(s, g, g′, M)
                            present = !open || (link_present(s, p, M) && link_present(s, q, M))
                            w.pair_trial[q, M, c] = present ? u : 0.0
                            present && (logratio += u - s.pairs[q, p, M])
                        else
                            worldline_squared_distances!(rr_buf, w.moved_cycle, c, s.r, q, s.L, M, dim)
                            g = bead_term(s.interaction, rr_buf[1])
                            for j in 1:(M - 1)
                                g′ = bead_term(s.interaction, rr_buf[j + 1])
                                u = slice_bead_pair_action(s, g, g′, j)
                                g = g′
                                present = !open || (link_present(s, p, j) && link_present(s, q, j))
                                w.pair_trial[q, j, c] = present ? u : 0.0
                                present && (logratio += u - s.pairs[q, p, j])
                            end
                            q′ = s.next[q]
                            g′ = bead_term(s.interaction, squared_distance(view(w.moved_cycle, :, 1, c′), view(s.r, :, 1, q′), s.L))
                            u = slice_bead_pair_action(s, g, g′, M)
                            present = !open || (link_present(s, p, M) && link_present(s, q, M))
                            w.pair_trial[q, M, c] = present ? u : 0.0
                            present && (logratio += u - s.pairs[q, p, M])
                        end
                    elseif dim <= 3
                        logratio = displace_worldline_links!(s, s.r, c, q, p, q, 0, open, logratio)
                        q′ = s.next[q]
                        u = pair_link(
                            s, view(w.moved_cycle, :, M, c), view(w.moved_cycle, :, 1, c′),
                            view(s.r, :, M, q), view(s.r, :, 1, q′), M,
                        )
                        present = !open || (link_present(s, p, M) && link_present(s, q, M))
                        w.pair_trial[q, M, c] = present ? u : 0.0
                        present && (logratio += u - s.pairs[q, p, M])
                    else
                        for j in 1:M
                            j′, cj′ = j < M ? (j + 1, c) : (1, c′)
                            q′, _ = successor(s, q, j)
                            u = pair_link(
                                s, view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′),
                                view(s.r, :, j, q), view(s.r, :, j′, q′), j,
                            )
                            present = !open || (link_present(s, p, j) && link_present(s, q, j))
                            w.pair_trial[q, j, c] = present ? u : 0.0
                            present && (logratio += u - s.pairs[q, p, j])
                        end
                    end
                else
                    if has_bead_terms(s.interaction)
                        if is_anisotropic(s.interaction)
                            g = bead_term_at(s.interaction, view(w.moved_cycle, :, 1, c), view(s.r, :, 1, q), s.L)
                            g_old = bead_term_at(s.interaction, view(s.r, :, 1, p), view(s.r, :, 1, q), s.L)
                            for j in 1:(M - 1)
                                g′ = bead_term_at(s.interaction, view(w.moved_cycle, :, j + 1, c), view(s.r, :, j + 1, q), s.L)
                                u = slice_bead_pair_action(s, g, g′, j)
                                g = g′
                                g_old′ = bead_term_at(s.interaction, view(s.r, :, j + 1, p), view(s.r, :, j + 1, q), s.L)
                                u_old = slice_bead_pair_action(s, g_old, g_old′, j)
                                g_old = g_old′
                                present = !open || (link_present(s, p, j) && link_present(s, q, j))
                                present && (logratio += u - u_old)
                            end
                            p′, q′ = s.next[p], s.next[q]
                            g′ = bead_term_at(s.interaction, view(w.moved_cycle, :, 1, c′), view(s.r, :, 1, q′), s.L)
                            u = slice_bead_pair_action(s, g, g′, M)
                            g_old′ = bead_term_at(s.interaction, view(s.r, :, 1, p′), view(s.r, :, 1, q′), s.L)
                            u_old = slice_bead_pair_action(s, g_old, g_old′, M)
                            present = !open || (link_present(s, p, M) && link_present(s, q, M))
                            present && (logratio += u - u_old)
                        else
                            rr_old = w.pair_sep[1]
                            worldline_squared_distances!(rr_buf, w.moved_cycle, c, s.r, q, s.L, M, dim)
                            worldline_squared_distances!(rr_old, s.r, p, s.r, q, s.L, M, dim)
                            g = bead_term(s.interaction, rr_buf[1])
                            g_old = bead_term(s.interaction, rr_old[1])
                            for j in 1:(M - 1)
                                g′ = bead_term(s.interaction, rr_buf[j + 1])
                                u = slice_bead_pair_action(s, g, g′, j)
                                g = g′
                                g_old′ = bead_term(s.interaction, rr_old[j + 1])
                                u_old = slice_bead_pair_action(s, g_old, g_old′, j)
                                g_old = g_old′
                                present = !open || (link_present(s, p, j) && link_present(s, q, j))
                                present && (logratio += u - u_old)
                            end
                            p′, q′ = s.next[p], s.next[q]
                            g′ = bead_term(s.interaction, squared_distance(view(w.moved_cycle, :, 1, c′), view(s.r, :, 1, q′), s.L))
                            u = slice_bead_pair_action(s, g, g′, M)
                            g_old′ = bead_term(s.interaction, squared_distance(view(s.r, :, 1, p′), view(s.r, :, 1, q′), s.L))
                            u_old = slice_bead_pair_action(s, g_old, g_old′, M)
                            present = !open || (link_present(s, p, M) && link_present(s, q, M))
                            present && (logratio += u - u_old)
                        end
                    elseif dim <= 3
                        logratio = displace_worldline_links_uncached!(s, s.r, c, q, p, q, open, logratio)
                        present = !open || (link_present(s, p, M) && link_present(s, q, M))
                        if present
                            p′, q′ = s.next[p], s.next[q]
                            b, b′ = view(s.r, :, M, q), view(s.r, :, 1, q′)
                            u = pair_link(s, view(w.moved_cycle, :, M, c), view(w.moved_cycle, :, 1, c′), b, b′, M)
                            u_old = pair_link(s, view(s.r, :, M, p), view(s.r, :, 1, p′), b, b′, M)
                            logratio += u - u_old
                        end
                    else
                        for j in 1:M
                            present = !open || (link_present(s, p, j) && link_present(s, q, j))
                            present || continue
                            j′, cj′ = j < M ? (j + 1, c) : (1, c′)
                            q′, _ = successor(s, q, j)
                            a, a′ = view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′)
                            b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                            p′, _ = successor(s, p, j)
                            u = pair_link(s, a, a′, b, b′, j)
                            u_old = pair_link(s, view(s.r, :, j, p), view(s.r, :, j′, p′), b, b′, j)
                            logratio += u - u_old
                        end
                    end
                end
                # weight zero: the remaining links cannot change it
                logratio == -Inf && @goto evaluated
            end
        end
        # Links between members c < e of the cycle, both shifted: the separations equal the old
        # ones up to rounding, Δu_{pq,j} = u(shifted) - u(cached), which is zero except where
        # rounding crosses a step of u. A pair within the range bound can sit at the edge of
        # the range and is evaluated. A pair apart by more than the rounding of the shift
        # (`shift_rounding`) is out of range before and after, with an exact zero in the
        # cache and in the action, and is skipped. Each evaluated term goes to both members'
        # trial layers and both members list each other as partners, so that
        # commit_worldline_pairs! stores exactly what the acceptance used.
        ε = shift_rounding(s, move.step[])
        # bounds: see above; each pair (c, e) is visited once, so the partner counts stay ≤ N - 1
        @inbounds for c in 1:(ncycle - 1), e in (c + 1):ncycle
            p, q = w.cycle[c], w.cycle[e]
            apart(s, p, q, ε) && continue
            c′, e′ = c + 1, e == ncycle ? 1 : e + 1
            if cached
                w.npartners[c] += 1
                w.partners[w.npartners[c], c] = q
                w.npartners[e] += 1
                w.partners[w.npartners[e], e] = p
                if has_bead_terms(s.interaction)
                    if is_anisotropic(s.interaction)
                        g = bead_term_at(s.interaction, view(w.moved_cycle, :, 1, c), view(w.moved_cycle, :, 1, e), s.L)
                        for j in 1:(M - 1)
                            g′ = bead_term_at(s.interaction, view(w.moved_cycle, :, j + 1, c), view(w.moved_cycle, :, j + 1, e), s.L)
                            u = slice_bead_pair_action(s, g, g′, j)
                            g = g′
                            present = !open || (link_present(s, p, j) && link_present(s, q, j))
                            w.pair_trial[q, j, c] = present ? u : 0.0
                            w.pair_trial[p, j, e] = present ? u : 0.0
                            present && (logratio += u - s.pairs[q, p, j])
                        end
                        g′ = bead_term_at(s.interaction, view(w.moved_cycle, :, 1, c′), view(w.moved_cycle, :, 1, e′), s.L)
                        u = slice_bead_pair_action(s, g, g′, M)
                        present = !open || (link_present(s, p, M) && link_present(s, q, M))
                        w.pair_trial[q, M, c] = present ? u : 0.0
                        w.pair_trial[p, M, e] = present ? u : 0.0
                        present && (logratio += u - s.pairs[q, p, M])
                    else
                        worldline_squared_distances!(rr_buf, w.moved_cycle, c, w.moved_cycle, e, s.L, M, dim)
                        g = bead_term(s.interaction, rr_buf[1])
                        for j in 1:(M - 1)
                            g′ = bead_term(s.interaction, rr_buf[j + 1])
                            u = slice_bead_pair_action(s, g, g′, j)
                            g = g′
                            present = !open || (link_present(s, p, j) && link_present(s, q, j))
                            w.pair_trial[q, j, c] = present ? u : 0.0
                            w.pair_trial[p, j, e] = present ? u : 0.0
                            present && (logratio += u - s.pairs[q, p, j])
                        end
                        g′ = bead_term(
                            s.interaction, squared_distance(view(w.moved_cycle, :, 1, c′), view(w.moved_cycle, :, 1, e′), s.L),
                        )
                        u = slice_bead_pair_action(s, g, g′, M)
                        present = !open || (link_present(s, p, M) && link_present(s, q, M))
                        w.pair_trial[q, M, c] = present ? u : 0.0
                        w.pair_trial[p, M, e] = present ? u : 0.0
                        present && (logratio += u - s.pairs[q, p, M])
                    end
                elseif dim <= 3
                    logratio = displace_worldline_links!(s, w.moved_cycle, c, e, p, q, e, open, logratio)
                    u = pair_link(
                        s, view(w.moved_cycle, :, M, c), view(w.moved_cycle, :, 1, c′),
                        view(w.moved_cycle, :, M, e), view(w.moved_cycle, :, 1, e′), M,
                    )
                    present = !open || (link_present(s, p, M) && link_present(s, q, M))
                    w.pair_trial[q, M, c] = present ? u : 0.0
                    w.pair_trial[p, M, e] = present ? u : 0.0
                    present && (logratio += u - s.pairs[q, p, M])
                else
                    for j in 1:M
                        j′, cj′, ej′ = j < M ? (j + 1, c, e) : (1, c′, e′)
                        u = pair_link(
                            s, view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′),
                            view(w.moved_cycle, :, j, e), view(w.moved_cycle, :, j′, ej′), j,
                        )
                        present = !open || (link_present(s, p, j) && link_present(s, q, j))
                        w.pair_trial[q, j, c] = present ? u : 0.0
                        w.pair_trial[p, j, e] = present ? u : 0.0
                        present && (logratio += u - s.pairs[q, p, j])
                    end
                end
            else
                if has_bead_terms(s.interaction)
                    if is_anisotropic(s.interaction)
                        g = bead_term_at(s.interaction, view(w.moved_cycle, :, 1, c), view(w.moved_cycle, :, 1, e), s.L)
                        g_old = bead_term_at(s.interaction, view(s.r, :, 1, p), view(s.r, :, 1, q), s.L)
                        for j in 1:(M - 1)
                            g′ = bead_term_at(s.interaction, view(w.moved_cycle, :, j + 1, c), view(w.moved_cycle, :, j + 1, e), s.L)
                            u = slice_bead_pair_action(s, g, g′, j)
                            g = g′
                            g_old′ = bead_term_at(s.interaction, view(s.r, :, j + 1, p), view(s.r, :, j + 1, q), s.L)
                            u_old = slice_bead_pair_action(s, g_old, g_old′, j)
                            g_old = g_old′
                            present = !open || (link_present(s, p, j) && link_present(s, q, j))
                            present && (logratio += u - u_old)
                        end
                        p′, q′ = s.next[p], s.next[q]
                        g′ = bead_term_at(s.interaction, view(w.moved_cycle, :, 1, c′), view(w.moved_cycle, :, 1, e′), s.L)
                        u = slice_bead_pair_action(s, g, g′, M)
                        g_old′ = bead_term_at(s.interaction, view(s.r, :, 1, p′), view(s.r, :, 1, q′), s.L)
                        u_old = slice_bead_pair_action(s, g_old, g_old′, M)
                        present = !open || (link_present(s, p, M) && link_present(s, q, M))
                        present && (logratio += u - u_old)
                    else
                        rr_old = w.pair_sep[1]
                        worldline_squared_distances!(rr_buf, w.moved_cycle, c, w.moved_cycle, e, s.L, M, dim)
                        worldline_squared_distances!(rr_old, s.r, p, s.r, q, s.L, M, dim)
                        g = bead_term(s.interaction, rr_buf[1])
                        g_old = bead_term(s.interaction, rr_old[1])
                        for j in 1:(M - 1)
                            g′ = bead_term(s.interaction, rr_buf[j + 1])
                            u = slice_bead_pair_action(s, g, g′, j)
                            g = g′
                            g_old′ = bead_term(s.interaction, rr_old[j + 1])
                            u_old = slice_bead_pair_action(s, g_old, g_old′, j)
                            g_old = g_old′
                            present = !open || (link_present(s, p, j) && link_present(s, q, j))
                            present && (logratio += u - u_old)
                        end
                        p′, q′ = s.next[p], s.next[q]
                        g′ = bead_term(
                            s.interaction, squared_distance(view(w.moved_cycle, :, 1, c′), view(w.moved_cycle, :, 1, e′), s.L),
                        )
                        u = slice_bead_pair_action(s, g, g′, M)
                        g_old′ = bead_term(s.interaction, squared_distance(view(s.r, :, 1, p′), view(s.r, :, 1, q′), s.L))
                        u_old = slice_bead_pair_action(s, g_old, g_old′, M)
                        present = !open || (link_present(s, p, M) && link_present(s, q, M))
                        present && (logratio += u - u_old)
                    end
                elseif dim <= 3
                    logratio = displace_worldline_links_uncached!(s, w.moved_cycle, c, e, p, q, open, logratio)
                    present = !open || (link_present(s, p, M) && link_present(s, q, M))
                    if present
                        p′, q′ = s.next[p], s.next[q]
                        u = pair_link(
                            s, view(w.moved_cycle, :, M, c), view(w.moved_cycle, :, 1, c′),
                            view(w.moved_cycle, :, M, e), view(w.moved_cycle, :, 1, e′), M,
                        )
                        u_old = pair_link(
                            s, view(s.r, :, M, p), view(s.r, :, 1, p′),
                            view(s.r, :, M, q), view(s.r, :, 1, q′), M,
                        )
                        logratio += u - u_old
                    end
                else
                    for j in 1:M
                        present = !open || (link_present(s, p, j) && link_present(s, q, j))
                        present || continue
                        j′, cj′, ej′ = j < M ? (j + 1, c, e) : (1, c′, e′)
                        p′, _ = successor(s, p, j)
                        q′, _ = successor(s, q, j)
                        u = pair_link(
                            s, view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′),
                            view(w.moved_cycle, :, j, e), view(w.moved_cycle, :, j′, ej′), j,
                        )
                        u_old = pair_link(
                            s, view(s.r, :, j, p), view(s.r, :, j′, p′),
                            view(s.r, :, j, q), view(s.r, :, j′, q′), j,
                        )
                        logratio += u - u_old
                    end
                end
            end
            logratio == -Inf && @goto evaluated
        end
    end

    @label evaluated
    accepted = metropolis(rng, logratio)
    if accepted
        # bounds: see above. Each column c of partners (N × N) receives distinct particles other
        # than its member p: here each q ∉ cycle at most once, below each other member at most
        # once, so npartners[c] ≤ N - 1 and every write lies inside the column.
        @inbounds for c in 1:ncycle
            p = w.cycle[c]
            move_worldline!(s, p, view(w.moved_cycle, :, :, c), view(w.pot_cycle, :, c))
            commit_worldline_pairs!(s, p, c)
        end
    end
    finish_force_proposal!(s, accepted)
    @inbounds for c in 1:ncycle # bounds: see above
        w.incycle[w.cycle[c]] = false
    end
    return accepted
end

function tune!(move::Displace, s::System)
    window_full(move.stats) || return nothing
    rate = window_rate!(move.stats)
    step = move.step[]
    rate < 0.4 && (step *= 0.9)
    rate > 0.6 && (step *= 1.1)
    move.step[] = clamp(step, 1.0e-3 * (s.L / 2), s.L / 2)
    return nothing
end

# Exact log(exp(a) + exp(b)) without overflow, underflow, or @fastmath, handling -Inf cleanly.
@inline function logaddexp_exact(a::Float64, b::Float64)
    a == -Inf && return b
    b == -Inf && return a
    m = ifelse(a >= b, a, b)
    return m + log(exp(a - m) + exp(b - m))
end

"""
    MultiTryDisplace(step; trials = 8, weight = 1)

Multi-Try Metropolis rigid displacement of one permutation cycle (Liu, Liang and Wong 2000;
Calderhead 2014). A particle is chosen uniformly and its whole cycle moves. From the current
state x:

1. Draw K = `trials` independent displacements δ₁, …, δ_K uniform in [-step, step]^dim, giving
   trial states y_k = wrap(x + δ_k, L) with unnormalised weights w(y_k) = exp(Δ ln π(y_k)).
   Select y = y_j with probability w(y_j) / Σ_{k=1}^K w(y_k) (rejecting if all w(y_k) = 0).
2. Draw K - 1 reference displacements δ₁*, …, δ_{K-1}* uniform in [-step, step]^dim around y,
   giving x_m* = wrap(y + δ_m*, L) for m = 1, …, K - 1, and set x_K* = x (with w(x_K*) = 1).
3. Accept y with probability

       A(x → y) = min(1, (Σ_{k=1}^K w(y_k)) / (Σ_{m=1}^K w(x_m*))),

   evaluated in log-space with exact log-sum-exp.

Because the box proposal T(x, y) is symmetric and every particle in the cycle selects the same
cycle with the same probability, the move satisfies exact detailed balance in both sectors and
both ensembles (docs/derivations.md). On `KernelEx` with `lanes_per_chain > 1`, all lanes in
the workgroup evaluate the K trial and K - 1 reference proposals in parallel. Tuned towards
40–60 % acceptance, with step ≤ L/2.
"""
struct MultiTryDisplace{F, S <: MoveStats} <: AbstractMove
    step::F       # a cell holding the current maximal displacement
    trials::Int   # number of trial proposals K >= 1
    weight::Float64
    stats::S
end

function MultiTryDisplace(step::Real; trials::Integer = 8, weight::Real = 1.0)
    0 < step < Inf || throw(ArgumentError("step must be positive and finite, got $step"))
    trials >= 1 || throw(ArgumentError("trials must be at least 1, got $trials"))
    return MultiTryDisplace(Ref(Float64(step)), Int(trials), selection_weight(weight), MoveStats())
end

move_size(m::MultiTryDisplace) = m.step[]
is_applicable(::MultiTryDisplace, ::Sector.T) = true

# Evaluate Δ ln π(z) = ln π(z) - ln π(x) for the cycle `w.cycle[1:ncycle]` displaced by `shift`
# from x (when `from_chosen == false`) or from y_j = wrap(x + chosen, L) (when `from_chosen == true`).
# Leaves `s` and `s.forces` unmodified; returns -Inf on any hard-core overlap.
function eval_multitry_displace_trial(
        s::System, ncycle::Int, shift::AbstractVector{Float64},
        from_chosen::Bool, chosen::AbstractVector{Float64}, δ_chosen::Float64, step::Float64,
    )
    w = s.work
    M, L, τ, dim = s.M, s.L, s.τ, s.dim
    coupled = coupled_forces(s)
    has_int = interacting(s.interaction)
    store_moved = coupled || has_int
    logratio = 0.0
    # bounds: ncycle ≤ N, j ∈ 1:M, d ∈ 1:dim on System arrays
    @inbounds for c in 1:ncycle, j in 1:M
        p = w.cycle[c]
        for d in 1:dim
            base = from_chosen ? wrap(s.r[d, j, p] + chosen[d], L) : s.r[d, j, p]
            x = wrap(base + shift[d], L)
            w.point[d] = x
            store_moved && (w.moved_cycle[d, j, c] = x)
        end
        v = bead_potential(s, w.point, j)
        bead_present(s, p, j) && (logratio -= τ * (v - s.pot[j, p]))
    end
    if coupled
        logratio += force_change_shifted(s, ncycle)
        finish_force_proposal!(s, false)
    end
    if has_int
        cached = pair_cached(s)
        use_cells = cells_active(s)
        jc = centre_slice(s)
        open = worm_open(s)
        δ_shift = sqrt(sum_abs2(shift))
        δ_bound = from_chosen ? δ_chosen + δ_shift : δ_shift
        # bounds: c ∈ 1:ncycle ≤ N, j ∈ 1:M, q ∈ 1:N on System arrays
        @inbounds for c in 1:ncycle
            p = w.cycle[c]
            c′ = c == ncycle ? 1 : c + 1
            if use_cells
                mark_within!(s, view(s.r, :, jc, p), nextfloat(s.radius[p] + δ_bound))
                n_cand = w.nnear[]
            else
                n_cand = nparticles(s)
            end
            for k in 1:n_cand
                q = use_cells ? w.near[k] : k
                (w.incycle[q] || apart(s, p, q, δ_bound)) && continue
                for j in 1:M
                    present = !open || (link_present(s, p, j) && link_present(s, q, j))
                    present || continue
                    j′, cj′ = j < M ? (j + 1, c) : (1, c′)
                    p′, _ = successor(s, p, j)
                    q′, _ = successor(s, q, j)
                    a, a′ = view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′)
                    b, b′ = view(s.r, :, j, q), view(s.r, :, j′, q′)
                    u = pair_link(s, a, a′, b, b′, j)
                    u == -Inf && return -Inf
                    u_old = cached ? s.pairs[q, p, j] : pair_link(s, view(s.r, :, j, p), view(s.r, :, j′, p′), b, b′, j)
                    logratio += u - u_old
                end
            end
        end
        if ncycle > 1
            ε = shift_rounding(s, from_chosen ? 2 * step : step)
            # bounds: c, e ∈ 1:ncycle ≤ N, j ∈ 1:M on System arrays
            @inbounds for c in 1:(ncycle - 1), e in (c + 1):ncycle
                p, q = w.cycle[c], w.cycle[e]
                apart(s, p, q, ε) && continue
                c′, e′ = c + 1, e == ncycle ? 1 : e + 1
                for j in 1:M
                    present = !open || (link_present(s, p, j) && link_present(s, q, j))
                    present || continue
                    j′, cj′, ej′ = j < M ? (j + 1, c, e) : (1, c′, e′)
                    p′, _ = successor(s, p, j)
                    q′, _ = successor(s, q, j)
                    u = pair_link(
                        s, view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′),
                        view(w.moved_cycle, :, j, e), view(w.moved_cycle, :, j′, ej′), j,
                    )
                    u == -Inf && return -Inf
                    u_old = cached ? s.pairs[q, p, j] : pair_link(
                            s, view(s.r, :, j, p), view(s.r, :, j′, p′),
                            view(s.r, :, j, q), view(s.r, :, j′, q′), j,
                        )
                    logratio += u - u_old
                end
            end
        end
    end
    return logratio
end

# Materialise the accepted cycle displacement `chosen` into `w.moved_cycle`, `w.pot_cycle`,
# force proposals (when coupled), and cached pair trial tables (when `pair_cached(s)`),
# then commit it to `s`.
function commit_multitry_displace!(s::System, ncycle::Int, chosen::AbstractVector{Float64}, step::Float64)
    w = s.work
    M, L, dim = s.M, s.L, s.dim
    # bounds: c ∈ 1:ncycle ≤ N, j ∈ 1:M, d ∈ 1:dim on System arrays
    @inbounds for c in 1:ncycle, j in 1:M
        p = w.cycle[c]
        for d in 1:dim
            x = wrap(s.r[d, j, p] + chosen[d], L)
            w.point[d] = x
            w.moved_cycle[d, j, c] = x
        end
        w.pot_cycle[j, c] = bead_potential(s, w.point, j)
    end
    if coupled_forces(s)
        force_change_shifted(s, ncycle)
    end
    if interacting(s.interaction) && pair_cached(s)
        use_cells = cells_active(s)
        jc = centre_slice(s)
        δ = sqrt(sum_abs2(chosen))
        open = worm_open(s)
        # bounds: c ∈ 1:ncycle ≤ N, j ∈ 1:M, q ∈ 1:N on System arrays
        @inbounds for c in 1:ncycle
            p = w.cycle[c]
            c′ = c == ncycle ? 1 : c + 1
            w.npartners[c] = 0
            if use_cells
                mark_within!(s, view(s.r, :, jc, p), nextfloat(s.radius[p] + δ))
                n_cand = w.nnear[]
            else
                n_cand = nparticles(s)
            end
            for k in 1:n_cand
                q = use_cells ? w.near[k] : k
                (w.incycle[q] || apart(s, p, q, δ)) && continue
                w.npartners[c] += 1
                w.partners[w.npartners[c], c] = q
                for j in 1:M
                    present = !open || (link_present(s, p, j) && link_present(s, q, j))
                    j′, cj′ = j < M ? (j + 1, c) : (1, c′)
                    q′, _ = successor(s, q, j)
                    u = present ? pair_link(
                            s, view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′),
                            view(s.r, :, j, q), view(s.r, :, j′, q′), j,
                        ) : 0.0
                    w.pair_trial[q, j, c] = u
                end
            end
        end
        if ncycle > 1
            ε = shift_rounding(s, step)
            # bounds: c, e ∈ 1:ncycle ≤ N, j ∈ 1:M on System arrays
            @inbounds for c in 1:(ncycle - 1), e in (c + 1):ncycle
                p, q = w.cycle[c], w.cycle[e]
                apart(s, p, q, ε) && continue
                c′, e′ = c + 1, e == ncycle ? 1 : e + 1
                w.npartners[c] += 1
                w.partners[w.npartners[c], c] = q
                w.npartners[e] += 1
                w.partners[w.npartners[e], e] = p
                for j in 1:M
                    present = !open || (link_present(s, p, j) && link_present(s, q, j))
                    j′, cj′, ej′ = j < M ? (j + 1, c, e) : (1, c′, e′)
                    u = present ? pair_link(
                            s, view(w.moved_cycle, :, j, c), view(w.moved_cycle, :, j′, cj′),
                            view(w.moved_cycle, :, j, e), view(w.moved_cycle, :, j′, ej′), j,
                        ) : 0.0
                    w.pair_trial[q, j, c] = u
                    w.pair_trial[p, j, e] = u
                end
            end
        end
    end
    @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
        p = w.cycle[c]
        move_worldline!(s, p, view(w.moved_cycle, :, :, c), view(w.pot_cycle, :, c))
        commit_worldline_pairs!(s, p, c)
    end
    finish_force_proposal!(s, true)
    return nothing
end

function attempt!(move::MultiTryDisplace, s::System)
    nparticles(s) >= 1 || return false
    rng, w = s.rng, s.work
    ncycle = 0
    p = rand(fixed_particle_number(s) ? s.choices : s.rng, 1:nparticles(s))
    while true
        ncycle += 1
        @inbounds begin # bounds: ncycle ≤ N and p ∈ 1:N by the System shape invariant
            w.cycle[ncycle] = p
            w.incycle[p] = true
            p = s.next[p]
            p == w.cycle[1] && break
        end
    end
    step = move.step[]
    K = move.trials
    chosen = view(w.old_a, :, 1)
    log_sum_y = -Inf
    # Step 1: draw K forward trials y_k = wrap(x + δ_k, L) and select y_j with probability w(y_j) / Σ w(y_k)
    # via exact online weighted reservoir sampling.
    for _ in 1:K
        @inbounds for d in 1:s.dim # bounds: d ∈ 1:s.dim on w.shift
            w.shift[d] = step * (2 * uniform(rng) - 1)
        end
        u_sel = uniform(rng)
        lw = eval_multitry_displace_trial(s, ncycle, w.shift, false, chosen, 0.0, step)
        if lw != -Inf
            first_finite = log_sum_y == -Inf
            log_sum_y = logaddexp_exact(log_sum_y, lw)
            if first_finite || u_sel < exp(lw - log_sum_y)
                @inbounds for d in 1:s.dim # bounds: d ∈ 1:s.dim on chosen, w.shift
                    chosen[d] = w.shift[d]
                end
            end
        end
    end
    if log_sum_y == -Inf
        @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
            w.incycle[w.cycle[c]] = false
        end
        return false
    end

    # Step 2: draw K - 1 reference points x_m* = wrap(y_j + δ_m*, L) around y_j, plus x_K* = x (lw = 0).
    δ_chosen = sqrt(sum_abs2(chosen))
    log_sum_x = 0.0
    for _ in 1:(K - 1)
        @inbounds for d in 1:s.dim # bounds: d ∈ 1:s.dim on w.shift
            w.shift[d] = step * (2 * uniform(rng) - 1)
        end
        lw_ref = eval_multitry_displace_trial(s, ncycle, w.shift, true, chosen, δ_chosen, step)
        log_sum_x = logaddexp_exact(log_sum_x, lw_ref)
    end

    # Step 3: accept y_j with probability min(1, Σ w(y_k) / Σ w(x_m*)).
    accepted = metropolis(rng, log_sum_y - log_sum_x)
    if accepted
        commit_multitry_displace!(s, ncycle, chosen, step)
    end
    @inbounds for c in 1:ncycle # bounds: c ∈ 1:ncycle ≤ N
        w.incycle[w.cycle[c]] = false
    end
    return accepted
end

function tune!(move::MultiTryDisplace, s::System)
    window_full(move.stats) || return nothing
    rate = window_rate!(move.stats)
    step = move.step[]
    rate < 0.4 && (step *= 0.9)
    rate > 0.6 && (step *= 1.1)
    move.step[] = clamp(step, 1.0e-3 * (s.L / 2), s.L / 2)
    return nothing
end

"""
    Reshape(slices; weight = 1, target = (0.6, 0.8), scale = 1.0)

Regrows the interior of a window of `m` links, `m` uniform in 2..slices (at most M-1),
starting at a uniformly chosen bead and following the permutation across slice M. The
interior is sampled exactly from the free-particle bridge ([`levy_bridge!`](@ref)), so the
kinetic action cancels against the proposal and the acceptance is
exp(-τ ΔΣV + ΔΣ ln ρ_pair) over the window. Acts in both sectors; a window that meets the
gap of an open worm is left as it is. During [`thermalise!`](@ref) only, `slices` is tuned
towards the acceptance window `target = (low, high)` (default `(0.6, 0.8)`); during
[`measure!`](@ref) it is frozen so detailed balance is exact. With `scale = 1.0` (default)
`slices` adjusts additively by ±1 per tuning window; with `scale > 1.0` (for example
`target = (0.3, 0.5), scale = 1.25`) it scales geometrically (`ceil(slices * scale)` /
`floor(slices / scale)`), converging across large `M` in O(log M) windows.
"""
struct Reshape{C, S <: MoveStats} <: AbstractMove
    slices::C           # a cell holding the current largest window
    weight::Float64
    target_low::Float64
    target_high::Float64
    scale::Float64      # multiplicative tuning factor (>= 1.0); 1.0 gives additive ±1
    stats::S
end

function Reshape(
        slices::Integer;
        weight::Real = 1.0,
        target::Tuple{Real, Real} = (0.6, 0.8),
        scale::Real = 1.0,
    )
    slices >= 2 || throw(ArgumentError("a reshape window needs at least two links, got $slices"))
    lo, hi = Float64(target[1]), Float64(target[2])
    0.0 < lo <= hi < 1.0 ||
        throw(ArgumentError("target acceptance window must satisfy 0 < low <= high < 1, got $target"))
    sc = Float64(scale)
    1.0 <= sc < Inf || throw(ArgumentError("scale must be at least 1 and finite, got $scale"))
    return Reshape(Ref(Int(slices)), selection_weight(weight), lo, hi, sc, MoveStats())
end

move_size(m::Reshape) = m.slices[]
is_applicable(::Reshape, ::Sector.T) = true

"""
Whether the `m` links of the chain from particle `p0`, slice `j0`, are all present. A window
that meets the gap of an open worm is not reshaped; the move leaves the worm as it is, so
the same windows are refused before and after it.
"""
function window_present(s::System, p0::Int, j0::Int, m::Int)
    worm_open(s) || return true
    for i in 1:m
        p, j = chain_bead(s, p0, j0 + i - 1)
        link_present(s, p, j) || return false
    end
    return true
end

function attempt!(move::Reshape, s::System)
    nparticles(s) >= 1 || return false   # an empty grand-canonical system has nothing to reshape
    rng, w = s.rng, s.work
    choice_rng = fixed_particle_number(s) ? s.choices : s.rng
    m = rand(choice_rng, 2:clamp(move.slices[], 2, s.M - 1))
    p0 = rand(choice_rng, 1:nparticles(s))
    j0 = rand(choice_rng, 1:s.M)
    window_present(s, p0, j0, m) || return false
    old, new = w.old_a, w.bridge_a
    gather_chain!(old, s, p0, j0, m)
    propose_bridge!(s, new, view(old, :, 1), view(old, :, m + 1), m)

    logratio = interior_potential_change!(w.pot_a, s, new, p0, j0, m) + force_change_placed(s, new, p0, j0, 2:m)
    if interacting(s.interaction)
        centre = view(old, :, 1)
        mark_near!(s, centre, m, new, old)
        bead_terms!(s, new, j0, m, 1)
        for i in 1:m
            p, j = chain_bead(s, p0, j0 + i - 1)
            logratio += pair_sum_trial!(s, view(new, :, i), view(new, :, i + 1), j, p, 0, i, 1) -
                cached_pair_sum(s, p, j, 0)
            logratio == -Inf && break   # weight zero: the remaining links cannot change it
        end
    end

    accepted = metropolis(rng, logratio)
    if accepted
        write_chain!(s, new, w.pot_a, p0, j0, m)
        commit_pairs!(s, p0, j0, m, 1, 0, 0, 1)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

function tune!(move::Reshape, s::System)
    window_full(move.stats) || return nothing
    rate = window_rate!(move.stats)
    slices = move.slices[]
    if rate < move.target_low
        slices = move.scale > 1.0 ? min(slices - 1, floor(Int, slices / move.scale)) : slices - 1
    elseif rate > move.target_high
        slices = move.scale > 1.0 ? max(slices + 1, ceil(Int, slices * move.scale)) : slices + 1
    end
    move.slices[] = clamp(slices, 2, s.M - 1)
    return nothing
end

"""
    Permute(slices; weight = 1)

Permutation move. Choose particle n₁ and slice j₀ uniformly; with m = slices links
(at most M-1) and Eₖ the bead `m` slices further along particle k's chain, pick n₂ with
probability w(n₁, n₂)/Σ(n₁), where w(n₁, k) = ρ₀(x_{n₁}(j₀), Eₖ; mτ) ρ₀(xₖ(j₀), E_{n₁}; mτ)
and Σ(n₁) = Σₖ w(n₁, k). Both windows are regrown as free bridges onto each other's end
points and the permutation is exchanged. Detailed balance then requires the acceptance
min(1, Σ(n₁)/Σ′(n₁) · exp(-τ ΔΣV + ΔΣ ln ρ_pair)), with Σ′ evaluated in the new configuration.
Choosing n₂ = n₁ is a rejected attempt. Not tuned.
"""
struct Permute{S <: MoveStats} <: AbstractMove
    slices::Int
    weight::Float64
    stats::S
end

function Permute(slices::Integer; weight::Real = 1.0)
    slices >= 2 || throw(ArgumentError("a permutation window needs at least two links, got $slices"))
    return Permute(Int(slices), selection_weight(weight), MoveStats())
end

move_size(m::Permute) = m.slices
is_applicable(::Permute, sector::Sector.T) = sector == Sector.Z

tune!(::Permute, ::System) = nothing

function chain_end(s::System, k::Int, jm::Int)
    p, j = chain_bead(s, k, jm)
    return view(s.r, :, j, p)
end

function attempt!(move::Permute, s::System)
    nparticles(s) >= 2 || return false
    rng, w = s.rng, s.work
    m = clamp(move.slices, 2, s.M - 1)
    choice_rng = fixed_particle_number(s) ? s.choices : s.rng
    n1 = rand(choice_rng, 1:nparticles(s))
    j0 = rand(choice_rng, 1:s.M)
    jm = j0 + m
    t = m * s.τ
    x1, E1 = view(s.r, :, j0, n1), chain_end(s, n1, jm)

    # forward weights and n₂
    for k in 1:nparticles(s)
        w.logweights[k] = free_log_propagator(s, x1, chain_end(s, k, jm), t) +
            free_log_propagator(s, view(s.r, :, j0, k), E1, t)
    end
    maxw, total = normalise_weights!(w.logweights, nparticles(s))
    u = uniform(rng) * total
    n2 = nparticles(s)
    acc = 0.0
    for k in 1:nparticles(s)
        acc += w.logweights[k]
        if u <= acc
            n2 = k
            break
        end
    end
    n2 == n1 && return false
    logΣ = maxw + log(total)

    # Σ′(n₁): in the new configuration chains n₁ and n₂ end at each other's old end points
    E2 = chain_end(s, n2, jm)
    for k in 1:nparticles(s)
        Ek = k == n1 ? E2 : (k == n2 ? E1 : chain_end(s, k, jm))
        w.logweights[k] = free_log_propagator(s, x1, Ek, t) + free_log_propagator(s, view(s.r, :, j0, k), E2, t)
    end
    maxw′, total′ = normalise_weights!(w.logweights, nparticles(s))
    logΣ′ = maxw′ + log(total′)

    oldA, oldB = gather_chain!(w.old_a, s, n1, j0, m), gather_chain!(w.old_b, s, n2, j0, m)
    newA = propose_bridge!(s, w.bridge_a, view(oldA, :, 1), view(oldB, :, m + 1), m)
    newB = propose_bridge!(s, w.bridge_b, view(oldB, :, 1), view(oldA, :, m + 1), m)

    logratio = logΣ - logΣ′ + interior_potential_change!(w.pot_a, s, newA, n1, j0, m) +
        interior_potential_change!(w.pot_b, s, newB, n2, j0, m) +
        force_change_placed(s, newA, n1, newB, n2, j0, 2:m)
    if interacting(s.interaction)
        centre = view(oldA, :, 1)
        mark_near!(s, centre, m, newA, oldA, newB, oldB)
        bead_terms!(s, newA, j0, m, 1)
        bead_terms!(s, newB, j0, m, 2)
        for i in 1:m
            pa, j = chain_bead(s, n1, j0 + i - 1)
            pb, _ = chain_bead(s, n2, j0 + i - 1)
            a, a′ = view(newA, :, i), view(newA, :, i + 1)
            b, b′ = view(newB, :, i), view(newB, :, i + 1)
            w.pair_mutual[i] = pair_link(s, a, a′, b, b′, j)
            old_mutual = pair_cached(s) ? s.pairs[pb, pa, j] : link_action(s, pa, pb, j)
            logratio += pair_sum_trial!(s, a, a′, j, pa, pb, i, 1) + pair_sum_trial!(s, b, b′, j, pa, pb, i, 2) +
                w.pair_mutual[i] -
                cached_pair_sum(s, pa, j, pb) - cached_pair_sum(s, pb, j, pa) - old_mutual
            logratio == -Inf && break   # weight zero: the remaining links cannot change it
        end
    end

    accepted = metropolis(rng, logratio)
    if accepted
        # chains n₁ and n₂ continue along each other's old tails from the end bead onward
        succ1, succ2 = s.next[n1], s.next[n2]
        exchange_tails!(s, n1, n2, jm)
        if jm > s.M
            for j in 1:(jm - s.M - 1)
                exchange_proposal_force_columns!(s, j, succ1, succ2)
            end
        end
        write_chain!(s, newA, w.pot_a, n1, j0, m)
        write_chain!(s, newB, w.pot_b, n2, j0, m)
        # the window lies before slice jm, or past slice M on rows that were not exchanged
        commit_pairs!(s, n1, j0, m, 1, 0, 0, 1)
        commit_pairs!(s, n2, j0, m, 2, 0, 0, 1)
        commit_mutual_pairs!(s, n1, n2, j0, m)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

# ---------------------------------------------------------------------------------------------
# Canonical worm algorithm (docs/derivations.md §12). In the G sector one worldline is open:
# the `gap` links after the head are absent (see `worm_state`). The moves below act there, and
# each pair of complementary updates is one move, so its selection probability cancels.

# The time the chain spent in each sector, weighted so that their ratio estimates r = Z_G/Z_Z
# whatever the weight was: a G attempt at weight w counts 1/w, a Z attempt 1. A cycle is one
# stay in each sector, from the opening of a worm to the next, and the sums over the completed
# cycles give the uncertainty of the estimate (docs/derivations.md §12.4).
struct SectorTally
    g::Float64         # Σ 1/w over the G attempts
    z::Float64         # Z attempts
    attempts::Float64
    cycles::Int
    g_cycles::Float64  # g and z of the completed cycles, and the sums of their squares and products
    z_cycles::Float64
    gg::Float64
    gz::Float64
    zz::Float64
end

SectorTally() = SectorTally(0.0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0)

Base.:+(a::SectorTally, b::SectorTally) = SectorTally(
    a.g + b.g, a.z + b.z, a.attempts + b.attempts, a.cycles + b.cycles, a.g_cycles + b.g_cycles, a.z_cycles + b.z_cycles,
    a.gg + b.gg, a.gz + b.gz, a.zz + b.zz
)

const TALLY_CURRENT, TALLY_PREVIOUS = 1, 2
const CYCLE_G, CYCLE_Z = 1, 2
const LEDGER_WINDOWS, LEDGER_EPOCH_END, LEDGER_WAS_OPEN, LEDGER_BEGUN = 1, 2, 3, 4

# The tuning keeps the tally of the last two epochs, the windows from 2^(j-1) to 2^j and the
# running one: the transient of the first windows, which a stay in a sector that outlasts the
# weight carries into the sums, is forgotten once the tuning has run twice as long.
struct SectorLedger{T <: AbstractArray{SectorTally}, F <: AbstractArray{Float64}, Z <: AbstractArray{Int}}
    tallies::T   # 2 entries: TALLY_CURRENT, TALLY_PREVIOUS
    cycle::F     # 2 entries: CYCLE_G (g_now), CYCLE_Z (z_now)
    state::Z     # 4 entries: LEDGER_WINDOWS, LEDGER_EPOCH_END, LEDGER_WAS_OPEN, LEDGER_BEGUN
end

# Windows of the first epoch.
const SECTOR_EPOCH = 16

SectorLedger() = SectorLedger([SectorTally(), SectorTally()], [0.0, 0.0], [0, SECTOR_EPOCH, 0, 0])

sector_tally(l::SectorLedger) = l.tallies[TALLY_PREVIOUS] + l.tallies[TALLY_CURRENT]

function tally!(l::SectorLedger, open::Bool, w::Float64)
    t = l.tallies[TALLY_CURRENT]
    if open && l.state[LEDGER_WAS_OPEN] == 0
        if l.state[LEDGER_BEGUN] != 0
            g_now, z_now = l.cycle[CYCLE_G], l.cycle[CYCLE_Z]
            t = SectorTally(
                t.g, t.z, t.attempts, t.cycles + 1, t.g_cycles + g_now, t.z_cycles + z_now,
                t.gg + g_now^2, t.gz + g_now * z_now, t.zz + z_now^2
            )
        end
        l.state[LEDGER_BEGUN] = 1
        l.cycle[CYCLE_G] = 0.0
        l.cycle[CYCLE_Z] = 0.0
    end
    l.state[LEDGER_WAS_OPEN] = open ? 1 : 0
    if open
        inv_w = 1 / w
        l.cycle[CYCLE_G] += inv_w
        l.tallies[TALLY_CURRENT] = SectorTally(t.g + inv_w, t.z, t.attempts + 1, t.cycles, t.g_cycles, t.z_cycles, t.gg, t.gz, t.zz)
    else
        l.cycle[CYCLE_Z] += 1
        l.tallies[TALLY_CURRENT] = SectorTally(t.g, t.z + 1, t.attempts + 1, t.cycles, t.g_cycles, t.z_cycles, t.gg, t.gz, t.zz)
    end
    return nothing
end

function next_window!(l::SectorLedger)
    l.state[LEDGER_WINDOWS] += 1
    if l.state[LEDGER_WINDOWS] == l.state[LEDGER_EPOCH_END]
        l.tallies[TALLY_PREVIOUS] = l.tallies[TALLY_CURRENT]
        l.tallies[TALLY_CURRENT] = SectorTally()
        l.state[LEDGER_EPOCH_END] *= 2
    end
    return nothing
end

"""
    OpenClose(slices; sector_weight = 1.0, weight = 1)

Moves between the Z and the G sector. In the Z sector it opens a worm: head at a uniformly
chosen bead (one of N·M), gap g uniform in 1..m̄ with m̄ = slices (at most M-1), removing the
g links and g-1 beads after the head. In the G sector it closes the worm by regrowing the gap
as a free bridge from head to tail. The worm records m̄ when it opens and keeps it for as long
as it stays open: the G sector holds the worms with 1 ≤ g ≤ m̄, [`AdvanceRecede`](@ref) does
not grow a gap beyond it, and closing uses the recorded m̄ in C. The G sector carries the weight
C = w · (4πλm̄τ)^(-d/2) / (N M m̄) relative to the Z sector, with w the sector weight, so
with ρ₀(h, t; gτ) the free propagator of the periodic box between head and tail, summed
over the images of their separation, the acceptances are

    close: min(1, (4πλm̄τ)^(d/2) ρ₀(h, t; gτ) exp(-τ ΣV + Σ ln ρ_pair) / w)
    open:  the inverse ratio, with ΣV and Σ ln ρ_pair over the removed beads and links.

w sets the time spent in the G sector and leaves the Z-sector distribution unchanged, and so
does m̄. During thermalisation w is set to the value that gives the G sector half of the
`OpenClose` attempts. At fixed w the G sector holds a fraction w r/(1 + w r) of them, with r the
ratio of the partition functions of the two sectors, so the move estimates r from the time spent
in each sector, every G attempt counted as 1/w of a Z attempt, and sets w = 1/r̂ after every 100
attempts. The estimate pools all attempts of the thermalisation, which makes the changes of w
shrink as the thermalisation goes on, and a stay in a sector that lasts many windows moves it
only by its share of the attempts. The uncertainty of ln r̂ follows from the cycles, one stay in
each sector, that the thermalisation completed. At the end of every [`thermalise!`](@ref) the
move takes the weight of the completed cycles, and a further `thermalise!` resumes the tuning
where it stopped, so thermalising in several calls is the same chain as one call of the same
length. If fewer than 10 cycles were completed, or their uncertainty of ln r̂ exceeds 0.7, no
weight has been found yet: [`measure!`](@ref) then throws an `ArgumentError` instead of
starting, and its message suggests a first `sector_weight`. That happens when the
thermalisation is short against the time the system needs to go through 10 stays in each
sector. [`sector_weight`](@ref) returns the current value.

In the [`GrandCanonical`](@ref) ensemble the move also inserts and removes whole worldlines:
in the Z sector it opens or inserts, in the G sector it closes or removes, each with
probability 1/2. Insert adds a particle whose worldline is a worm of its own, with gap g
uniform in 1..m̄, its tail x on a uniform slice and its M - g present links a free random walk;
remove takes such a worm, an open worldline that is a particle of its own, out of the system.
The tail is drawn from a density q(x) that the potential type chooses: in a
[`HarmonicTrap`](@ref) the Gaussian of the thermal cloud of one particle, wrapped into the box,
so that a small cloud in a large box does not waste the inserts; for every other potential
uniform in the box, q = L^{-d}. With N the particle number before an insert,

    insert: min(1, w e^{βμ} (4πλm̄τ)^(-d/2) / ((N + 1) q(x)) · exp(-τ ΣV + Σ ln ρ_pair))
    remove: the inverse ratio, with q, ΣV and Σ ln ρ_pair at the tail, beads and links removed,

so the G sector of N stored worldlines carries the weight e^{βμN} C. An insert into a system
at its capacity is refused.

In a confining potential keep m̄ at or below about three quarters of M. A worm that is short
of nearly a whole worldline is held by the potential of its few remaining beads only, so it
spreads far beyond the thermal cloud, where it cannot close.
"""
struct OpenClose{F <: AbstractArray{Float64}, L <: SectorLedger, B, S <: MoveStats} <: AbstractMove
    slices::Int
    weights::F       # 2 entries: OC_WEIGHT (sector_weight), OC_ESTIMATE (weight of last tuning window)
    ledger::L
    tuned::B         # a cell holding whether the weight had settled when thermalisation last ended
    weight::Float64
    stats::S
end

const OC_WEIGHT, OC_ESTIMATE = 1, 2

function OpenClose(slices::Integer; sector_weight::Real = 1.0, weight::Real = 1.0)
    slices >= 1 || throw(ArgumentError("a worm gap needs at least one link, got $slices"))
    0 < sector_weight < Inf || throw(ArgumentError("sector_weight must be positive and finite, got $sector_weight"))
    w = Float64(sector_weight)
    return OpenClose(Int(slices), [w, w], SectorLedger(), Ref(true), selection_weight(weight), MoveStats())
end

move_size(m::OpenClose) = m.slices
is_applicable(::OpenClose, ::Sector.T) = true

"""
    sector_weight(m::OpenClose)

Current weight w of the G sector relative to the Z sector (see [`OpenClose`](@ref)).
"""
sector_weight(m::OpenClose) = m.weights[OC_WEIGHT]

# Tuning pulls the weight into this range, a factor 10^±100.
const SECTOR_RANGE = 1.0e100
# Fraction of the attempts that should find a worm open. The cost of the exchange fraction
# falls from 1/3 to 1/2 without a loss in the energy, and no larger target gains consistently
# in either (docs/derivations.md §12.4).
const G_TARGET = 0.5
# A weight counts as tuned when the thermalisation completed at least this many cycles (a
# stay in each sector) and ln r̂ is uncertain by at most SECTOR_ERROR, a factor of 2, which
# leaves the G fraction within 0.17 of its target (docs/derivations.md §12.4).
const SECTOR_CYCLES = 10
const SECTOR_ERROR = 0.7

# Each sector holds at least this fraction of the attempts as far as the estimate goes.
# Without it a sector that the tuning has not left yet moves the weight by the number of
# attempts, and one stay in a sector then sends the weight down by many orders of magnitude;
# with it by a power of the number of windows. Once both sectors have their share the floor
# does nothing.
const SECTOR_FLOOR = 0.25

# The weight that gives the G sector its target share, G_TARGET/(1 - G_TARGET) · Z_Z/Z_G, from
# the G and Z time of the tally.
function target_weight(t::SectorTally, w::Float64)
    ratio = max(t.z, SECTOR_FLOOR * t.attempts) / max(t.g, SECTOR_FLOOR * t.attempts / w)
    return clamp(G_TARGET / (1 - G_TARGET) * ratio, 1 / SECTOR_RANGE, SECTOR_RANGE)
end

# Uncertainty of ln r̂ from the completed cycles: the regenerative estimate of the variance of
# a ratio of sums, Σ (g_i - r̂ z_i)² / (Σ g_i)².
function log_ratio_error(t::SectorTally)
    t.cycles >= 2 || return Inf
    r = t.g_cycles / t.z_cycles
    return sqrt(max(t.gg - 2r * t.gz + r^2 * t.zz, 0.0)) / t.g_cycles
end

# After every window, the weight of the estimate from the last two epochs.
function tune!(move::OpenClose, s::System)
    l = move.ledger
    tally!(l, worm_open(s), move.weights[OC_WEIGHT])
    window_full(move.stats) || return nothing
    window_rate!(move.stats)
    next_window!(l)
    est = target_weight(sector_tally(l), move.weights[OC_WEIGHT])
    move.weights[OC_ESTIMATE] = est
    move.weights[OC_WEIGHT] = est
    return nothing
end

"""
Whether the thermalisation found the weight: the last two epochs of its tuning hold at least
10 cycles and the uncertainty of ln r̂ is at most 0.7. Otherwise the weight is still on its
way from its first value, or the sector stays were too long for the thermalisation. A move
that was never tuned keeps the weight it was built with and counts as settled.
"""
function settled(move::OpenClose)
    t = sector_tally(move.ledger)
    return move.ledger.state[LEDGER_WINDOWS] == 0 || (t.cycles >= SECTOR_CYCLES && log_ratio_error(t) <= SECTOR_ERROR)
end

"""
Leave tuning: the sector weight becomes that of the completed cycles, which hold no stay
that was still going on. The weight of the last window is kept for `resume!`, and a weight
that has not `settled` stays the current one for `measure!` to refuse.
"""
function settle!(move::OpenClose)
    # recorded here, where the cycles last changed: `measure!` reads it on every call
    move.tuned[] = settled(move)
    if move.tuned[] && move.ledger.state[LEDGER_WINDOWS] > 0
        t = sector_tally(move.ledger)
        move.weights[OC_WEIGHT] = clamp(G_TARGET / (1 - G_TARGET) * t.z_cycles / t.g_cycles, 1 / SECTOR_RANGE, SECTOR_RANGE)
    end
    return nothing
end

"""Resume tuning: the sector weight is again that of the last tuning window."""
function resume!(move::OpenClose)
    move.weights[OC_WEIGHT] = move.weights[OC_ESTIMATE]
    return nothing
end

function check_tuned(move::OpenClose)
    move.tuned[] && return nothing
    t = sector_tally(move.ledger)
    factor = round(exp(log_ratio_error(t)); sigdigits = 2)
    estimate = round(move.weights[OC_ESTIMATE]; sigdigits = 2)
    throw(
        ArgumentError(
            "the sector weight of OpenClose has not settled: its tuning completed $(t.cycles) of the $SECTOR_CYCLES cycles between the sectors that it needs, with the weight uncertain by a factor of $factor. Continue with thermalise!, which resumes the tuning, or build OpenClose with a first sector_weight near $estimate, the estimate so far."
        )
    )
end

"""Largest gap m̄ of the worms that `move` opens in `s`: its `slices`, at most M - 1."""
largest_gap(move::OpenClose, s::System) = clamp(move.slices, 1, s.M - 1)

"""
ln[ρ_T(h, t; gτ)/(C(n) n M m̄)], the close acceptance factor, with logρ the exponent of the
torus propagator over the gap g, (4πλgτ)^(-d/2) its normalisation, and C(n) = w (4πλm̄τ)^(-d/2)/(n M m̄)
the constant of the G-sector weight relative to the Z sector (docs/derivations.md §12) at
the current sector weight w of `move` and the largest gap m̄. The product C(n) n M m̄ does
not depend on n, and the normalisations of the propagator and of C cancel to (m̄/g)^(d/2).
This is the one expression of C: `log_sector_constant` reads it at g = m̄ and ρ = 1.
"""
log_close_weight(s::System, move::OpenClose, mbar::Int, g::Int, logρ::Float64) =
    0.5 * s.dim * log(mbar / g) + logρ - log(move.weights[OC_WEIGHT])

"""
ln C(n) for n stored worldlines, the open one included, from `log_close_weight` at the
largest gap and ρ = 1, where it is -ln[(4πλm̄τ)^(d/2) C(n) n M m̄]. The insert and remove
acceptances and the G-sector estimators use it.
"""
log_sector_constant(move::OpenClose, s::System, mbar::Int, n::Int) =
    -log_close_weight(s, move, mbar, mbar, 0.0) - 0.5 * s.dim * log(4π * s.λ * mbar * s.τ) - log(n * s.M * mbar)

"""
Constant C of the G-sector weight of `s` at the current sector weight of `move` and its
largest gap in `s` (`log_sector_constant`). The G-sector estimators divide by it (§12.7).
"""
sector_constant(move::OpenClose, s::System) = exp(log_sector_constant(move, s, largest_gap(move, s), nparticles(s)))

"""
Pair action of the proposed links of `window` (columns 1..m+1) on the chain from `p0`, slice
`j0`, left in layer 1 of the trial buffer for `commit_pairs!`.
"""
function window_pair_action(s::System, window::AbstractMatrix{Float64}, p0::Int, j0::Int, m::Int)
    interacting(s.interaction) || return 0.0
    centre = view(window, :, 1)
    mark_near!(s, centre, m, window)
    bead_terms!(s, window, j0, m, 1)
    total = 0.0
    for i in 1:m
        p, j = chain_bead(s, p0, j0 + i - 1)
        total += pair_sum_trial!(s, view(window, :, i), view(window, :, i + 1), j, p, 0, i, 1)
        total == -Inf && break   # weight zero: the remaining links cannot change it
    end
    return total
end

attempt!(move::OpenClose, s::System) = attempt!(move, s, s.ensemble)

function attempt!(move::OpenClose, s::System, ::Canonical)
    if worm_open(s)
        return close_worm!(move, s)
    end
    return open_worm!(move, s)
end

# Grand canonical: open or insert in Z, close or remove in G, each with probability 1/2, so
# the selection of either pair cancels (docs/derivations.md §12.8).
function attempt!(move::OpenClose, s::System, ensemble::GrandCanonical)
    worldline = rand(s.rng, Bool)
    if worm_open(s)
        return worldline ? remove_worm!(move, s, ensemble) : close_worm!(move, s)
    end
    return worldline ? insert_worm!(move, s, ensemble) : open_worm!(move, s)
end

function open_worm!(move::OpenClose, s::System)
    nparticles(s) >= 1 || return false   # an empty grand-canonical system has no bead to open at
    mbar = largest_gap(move, s)
    rng, w = s.rng, s.work
    p = rand(rng, 1:nparticles(s))
    j = rand(rng, 1:s.M)
    g = rand(rng, 1:mbar)
    old = gather_chain!(w.old_a, s, p, j, g)
    logρ = free_log_propagator(s, view(old, :, 1), view(old, :, g + 1), g * s.τ)
    # inverse of the close ratio: removed beads and links leave the weight
    logratio = -log_close_weight(s, move, mbar, g, logρ) + s.τ * cached_potential(s, p, j, 2:g) -
        cached_window_action(s, p, j, g) + force_change_removed(s, p, j, 2:g)
    accepted = metropolis(rng, logratio)
    if accepted
        set_worm!(s, p, j, g, mbar)
        clear_links!(s, p, j, g)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

# The open worm owns its largest gap m̄, which also enters C; g ≤ m̄ holds by construction.
function close_worm!(move::OpenClose, s::System)
    p, j, g, mbar = worm_state(s)
    w = s.work
    ends = gather_chain!(w.old_a, s, p, j, g)   # columns 1 and g+1: head and tail
    new = propose_bridge!(s, w.bridge_a, view(ends, :, 1), view(ends, :, g + 1), g)
    logρ = free_log_propagator(s, view(new, :, 1), view(new, :, g + 1), g * s.τ)
    logratio = log_close_weight(s, move, mbar, g, logρ) + new_potential!(w.pot_a, s, new, j, 2:g) +
        window_pair_action(s, new, p, j, g) + force_change_placed(s, new, p, j, 2:g)
    accepted = metropolis(s.rng, logratio)
    if accepted
        write_chain!(s, new, w.pot_a, p, j, g)
        set_worm!(s, 0, 0, 0)
        commit_pairs!(s, p, j, g, 1, 0, 0, 1)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

"""
Density q on the box from which Insert draws the tail of a new worldline. Remove evaluates
the same q at the tail of the worldline it deletes, so q must be exact to sample and to
evaluate (docs/derivations.md §12.8). `tail_density` chooses it from the potential type.
"""
abstract type TailDensity end

"""Uniform in the box, q(x) = L^{-d}: for a potential that says nothing about where the particles are."""
struct UniformTail <: TailDensity end

"""
Gaussian of standard deviation σ in every coordinate about the origin, wrapped into the box:
q(x) = Π_a (2πσ²)^{-1/2} Σ_n e^{-(x_a + nL)²/2σ²}, sampled exactly by wrapping a normal draw.
"""
struct GaussianTail <: TailDensity
    σ::Float64
end

"""
Tail density of Insert in a system with the potential `V`. Uniform unless the potential type
knows its thermal cloud. In the harmonic trap it is the Gaussian of the one-particle cloud
(`cloud_size`), at most a box wide: for k ≤ 0 the cloud is infinite and the wrapped Gaussian
of width L is uniform to a relative 2e^{-2π²} per coordinate, its image sum still exact.
"""
tail_density(::AbstractPotential, ::System) = UniformTail()
tail_density(V::HarmonicTrap, s::System) = GaussianTail(min(cloud_size(V, s.λ, s.β), s.L))

"""Draw a tail position `x` from the density `q` on the box of side `L`."""
function draw_tail!(rng::AbstractRNG, x::AbstractVector{Float64}, ::UniformTail, L::Float64)
    for d in eachindex(x)
        x[d] = wrap(L * (uniform(rng) - 0.5), L)
    end
    return x
end

function draw_tail!(rng::AbstractRNG, x::AbstractVector{Float64}, q::GaussianTail, L::Float64)
    for d in eachindex(x)
        x[d] = wrap(q.σ * normal(rng), L)
    end
    return x
end

"""ln q(x) at a position `x` of the box of side `L`."""
log_tail_density(::UniformTail, x::AbstractVector{Float64}, L::Float64) = -length(x) * log(L)

# The images of each coordinate of the box point x carry the weight of the Gaussian on the
# whole line that wrapping folds onto x; σ ≤ L keeps them within the summed range.
function log_tail_density(q::GaussianTail, x::AbstractVector{Float64}, L::Float64)
    c = 1 / (2 * q.σ^2)
    rr, images = 0.0, 1.0
    for d in eachindex(x)
        rr += x[d]^2
        images *= 1 + image_weight(x[d], L, c)
    end
    return -0.5 * length(x) * log(2π * q.σ^2) - c * rr + log(images)
end

"""
ln[e^{βμ} C(n) M m̄ / q(x)] for a G sector of n stored worldlines whose tail `x` was drawn
from the density `q`: the insert acceptance factor before the potential and pair terms of
the new worldline, and minus the remove one (docs/derivations.md §12.8).
"""
log_insert_weight(s::System, move::OpenClose, mbar::Int, μ::Float64, n::Int, q::TailDensity, x::AbstractVector{Float64}) =
    s.β * μ + log_sector_constant(move, s, mbar, n) + log(s.M * mbar) - log_tail_density(q, x, s.L)

"""
Pair action of the `m` links of a new worldline, columns 1..m+1 of `window` from slice `j0`
on, against the present particles, left in layer 1 of the trial buffer for `commit_pairs!`.
"""
function new_worldline_pair_action(s::System, window::AbstractMatrix{Float64}, j0::Int, m::Int)
    interacting(s.interaction) || return 0.0
    mark_near!(s, view(window, :, 1), m, window)
    bead_terms!(s, window, j0, m, 1)
    total = 0.0
    for i in 1:m
        total += pair_sum_trial!(s, view(window, :, i), view(window, :, i + 1), mod1(j0 + i - 1, s.M), 0, 0, i, 1)
    end
    return total
end

# Insert (Z, N → G, N + 1): a worldline of its own with gap g uniform in 1..m̄, its tail x on
# a uniform slice drawn from the tail density q of the potential, and its M - g links a free
# walk from there. With the walk density cancelling the kinetic weight of the new links,
#     A = min(1, e^{βμ} C(N + 1) M m̄ / q(x) · e^{-τ ΣV_new + Σu_new}),
# which for the uniform q = L^{-d} carries L^d.
function insert_worm!(move::OpenClose, s::System, ensemble::GrandCanonical)
    nparticles(s) < capacity(s) || return false   # the sampled ensemble ends at the capacity
    mbar = largest_gap(move, s)
    rng, w = s.rng, s.work
    jt = rand(rng, 1:s.M)
    g = rand(rng, 1:mbar)
    links = s.M - g
    walk = view(w.bridge_a, :, 1:(links + 1))
    q = tail_density(s.potential, s)
    tail = draw_tail!(rng, view(walk, :, 1), q, s.L)
    free_walk!(rng, walk, s.L, s.τ, s.λ)
    logratio = log_insert_weight(s, move, mbar, chemical_potential(ensemble), nparticles(s) + 1, q, tail) + new_potential!(w.pot_a, s, w.bridge_a, jt, 1:(links + 1)) +
        new_worldline_pair_action(s, w.bridge_a, jt, links) + force_change_inserted(s, w.bridge_a, jt, 1:(links + 1))
    accepted = metropolis(rng, logratio)
    if accepted
        insert_worldline!(s, w.bridge_a, w.pot_a, jt, links)
        p = nparticles(s)
        set_worm!(s, p, mod1(jt + links, s.M), g, mbar)
        commit_pairs!(s, p, jt, links, 1, 0, 0, 1)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

# Remove (G, N + 1 → Z, N), the inverse of insert: an open worldline of its own leaves with
# its M - g present links and M - g + 1 beads, m̄ is the one the worm recorded, and q is
# evaluated at its tail x,
#     A = min(1, q(x) e^{τ ΣV_removed - Σu_removed} / (e^{βμ} C(N + 1) M m̄)).
function remove_worm!(move::OpenClose, s::System, ensemble::GrandCanonical)
    p, j, g, mbar = worm_state(s)
    s.next[p] == p || return false   # the open worldline spans other particles
    links = s.M - g
    jt = mod1(j + g, s.M)
    tail = view(s.r, :, jt, p)
    logratio = -log_insert_weight(s, move, mbar, chemical_potential(ensemble), nparticles(s), tail_density(s.potential, s), tail) +
        s.τ * cached_potential(s, p, jt, 1:(links + 1)) -
        cached_window_action(s, p, jt, links) + force_change_removed(s, p, jt, 1:s.M)
    accepted = metropolis(s.rng, logratio)
    if accepted
        set_worm!(s, 0, 0, 0)
        remove_worldline!(s, p)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

"""
    AdvanceRecede(slices; weight = 1)

Grows or shrinks the worm at its head or at its tail, each end and each direction with
probability 1/2, by k links with k uniform in 1..slices (at most m̄ - 1, with m̄ the largest
gap of the open worm, see [`OpenClose`](@ref)). Advance fills k absent beads next to the end
with a free random walk that starts there, forwards in imaginary time from the head and
backwards from the tail, and needs k < gap; recede removes the k links and beads at the end
and needs gap + k ≤ m̄, so the two are inverse to each other. The kinetic action cancels
against the walk, and the acceptance is min(1, exp(∓τ ΣV ± Σ ln ρ_pair)) over the added
(advance) or removed (recede) beads and links. Acts in the G sector only. Not tuned.

In the [`GrandCanonical`](@ref) ensemble the step is a whole worldline, M links, with
probability 1/(K + 1), and k uniform in 1..K otherwise, with K = min(slices, m̄ - 1). Advance
then grows M links and beads by the free walk past the head or before the tail onto a new
particle, and recede takes the M links before the head or after the tail out of the open
worldline's exchange cycle, with the particle they span; the gap stays. For N particles
before the step,

    advance: min(1, e^{βμ} N/(N + 1) · exp(-τ ΣV + Σ ln ρ_pair))
    recede:  min(1, e^{-βμ} N/(N - 1) · exp(τ ΣV - Σ ln ρ_pair)),

the recede only when the cycle spans two particles or more, and the advance not at the
capacity. Together with Insert and Remove of [`OpenClose`](@ref), which act on a worm that is
a particle of its own, this changes N inside exchange cycles too.
"""
struct AdvanceRecede{S <: MoveStats} <: AbstractMove
    slices::Int
    weight::Float64
    stats::S
end

function AdvanceRecede(slices::Integer; weight::Real = 1.0)
    slices >= 1 || throw(ArgumentError("a worm step needs at least one link, got $slices"))
    return AdvanceRecede(Int(slices), selection_weight(weight), MoveStats())
end

move_size(m::AdvanceRecede) = m.slices
tune!(::AdvanceRecede, ::System) = nothing
is_applicable(::AdvanceRecede, sector::Sector.T) = sector == Sector.G

attempt!(move::AdvanceRecede, s::System) = attempt!(move, s, s.ensemble)

function attempt!(move::AdvanceRecede, s::System, ::Canonical)
    rng = s.rng
    K = min(move.slices, worm_state(s).limit - 1)
    K >= 1 || return false   # a worm of one link can neither grow nor shrink
    at_head, advance = rand(rng, Bool), rand(rng, Bool)
    return step_worm!(s, at_head, advance, rand(rng, 1:K))
end

# Grand canonical: the step is k ∈ 1..K or a whole worldline, each with probability
# 1/(K + 1), which K depends on through m̄ only (docs/derivations.md §12.10).
function attempt!(move::AdvanceRecede, s::System, ensemble::GrandCanonical)
    rng = s.rng
    K = min(move.slices, worm_state(s).limit - 1)
    at_head, advance = rand(rng, Bool), rand(rng, Bool)
    k = rand(rng, 1:(K + 1))
    k <= K && return step_worm!(s, at_head, advance, k)
    return advance ? advance_worldline!(s, ensemble, at_head) : recede_worldline!(s, ensemble, at_head)
end

function step_worm!(s::System, at_head::Bool, advance::Bool, k::Int)
    if at_head
        return advance ? advance_worm!(s, k) : recede_worm!(s, k)
    else
        return advance ? advance_tail!(s, k) : recede_tail!(s, k)
    end
end

"""
Particle `a` and chain position σ ∈ 2..M + 1 of the first of M beads that a whole worldline
adds or removes at the head (`at_head`) or at the tail of the open worm: the bead after the
head, or the tail itself. The bead before it is chain position σ - 1 of `a`.
"""
function worldline_start(s::System, at_head::Bool)
    p, j, g = worm_state(s)
    a, j′ = at_head ? (p, j) : chain_bead(s, p, j + g - 1)
    return a, j′ + 1
end

# Advance by a whole worldline (G, n → G, n + 1): M links and beads grown by a free walk from
# the head, forwards in imaginary time, or from the tail, backwards, so that the head or the
# tail moves by M links onto a new particle and the gap stays. The walk cancels the kinetic
# weight of the new links, and C(n + 1)/C(n) = n/(n + 1):
#     A = min(1, e^{βμ} n/(n + 1) · e^{-τ ΣV_new + Σu_new}),
# with V the bead potential of the action (W under Takahashi-Imada). An advance into a system
# at its capacity is refused.
function advance_worldline!(s::System, ensemble::GrandCanonical, at_head::Bool)
    n = nparticles(s)
    n < capacity(s) || return false   # the sampled ensemble ends at the capacity
    M, w = s.M, s.work
    a, σ = worldline_start(s, at_head)
    # in chain order: the head and the M new beads after it, or the M new beads and the old tail
    walk = view(w.old_a, :, 1:(M + 1))
    pe, je = at_head ? (a, σ - 1) : chain_bead(s, a, σ)
    for d in 1:s.dim
        walk[d, 1] = s.r[d, je, pe]
    end
    free_walk!(s.rng, walk, s.L, s.τ, s.λ)
    for i in 1:(M + 1), d in 1:s.dim
        w.bridge_a[d, i] = walk[d, at_head ? i : M + 2 - i]
    end
    new, j0 = at_head ? (2:(M + 1), σ - 1) : (1:M, σ)
    logratio = s.β * chemical_potential(ensemble) + log(n / (n + 1)) + new_potential!(w.pot_a, s, w.bridge_a, j0, new) +
        new_worldline_pair_action(s, w.bridge_a, mod1(j0, M), M) + force_change_inserted(s, w.bridge_a, j0, new)
    accepted = metropolis(s.rng, logratio)
    if accepted
        q = splice_worldline!(s, a, σ, view(w.bridge_a, :, new), view(w.pot_a, new))
        at_head && set_worm!(s, q, σ - 1, worm_gap(s))
        p0, j0′ = chain_bead(s, a, j0)
        # the old links of `a` from slice σ on are now those of q, which the proposal saw as `a`
        commit_pairs!(s, p0, j0′, M, 1, a, q, σ)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

# Recede by a whole worldline (G, n → G, n - 1), the inverse of the advance: the M links and
# beads before the head, the head included, or from the tail on, the tail included, leave,
# so that the head or the tail moves by M links and the gap stays. Possible only when the
# cycle of the open worldline spans two particles or more, next[head] ≠ head; the open
# worldline of its own leaves through Remove instead (OpenClose).
#     A = min(1, e^{-βμ} n/(n - 1) · e^{τ ΣV_removed - Σu_removed})
function recede_worldline!(s::System, ensemble::GrandCanonical, at_head::Bool)
    p = worm_state(s).head
    s.next[p] == p && return false
    n = nparticles(s)
    if at_head
        # the new head is M links before the old one, on the same slice of the predecessor
        a, σ = predecessor(s, p), worm_state(s).slice + 1
    else
        a, σ = worldline_start(s, false)
    end
    p0, j0 = chain_bead(s, a, at_head ? σ - 1 : σ)   # first removed link
    logratio = -s.β * chemical_potential(ensemble) + log(n / (n - 1)) + s.τ * cached_potential(s, a, σ, 1:s.M) -
        cached_window_action(s, p0, j0, s.M) + force_change_removed(s, a, σ, 1:s.M)
    accepted = metropolis(s.rng, logratio)
    if accepted
        excise_worldline!(s, a, σ)
        at_head && clear_links!(s, worm_state(s).head, worm_state(s).slice, 1)   # the link out of the new head
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

function advance_worm!(s::System, k::Int)
    p, j, g = worm_state(s)
    k < g || return false
    w = s.work
    walk = view(w.bridge_a, :, 1:(k + 1))
    for d in 1:s.dim
        walk[d, 1] = s.r[d, j, p]
    end
    free_walk!(s.rng, walk, s.L, s.τ, s.λ)
    logratio = new_potential!(w.pot_a, s, w.bridge_a, j, 2:(k + 1)) + window_pair_action(s, w.bridge_a, p, j, k) +
        force_change_placed(s, w.bridge_a, p, j, 2:(k + 1))
    accepted = metropolis(s.rng, logratio)
    if accepted
        write_chain!(s, w.bridge_a, w.pot_a, p, j, k + 1)
        p′, j′ = chain_bead(s, p, j + k)
        set_worm!(s, p′, j′, g - k)
        commit_pairs!(s, p, j, k, 1, 0, 0, 1)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

function recede_worm!(s::System, k::Int)
    p, j, g = worm_state(s)
    g + k <= worm_state(s).limit || return false
    # new head: k beads back along the chain, on the predecessor of p past slice 1
    p′, j′ = j > k ? (p, j - k) : (predecessor(s, p), j - k + s.M)
    logratio = s.τ * cached_potential(s, p′, j′, 2:(k + 1)) - cached_window_action(s, p′, j′, k) +
        force_change_removed(s, p′, j′, 2:(k + 1))
    accepted = metropolis(s.rng, logratio)
    if accepted
        set_worm!(s, p′, j′, g + k)
        clear_links!(s, p′, j′, k)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

# The tail grows backwards in imaginary time: the k absent beads before it are filled by a
# free walk that starts at the tail, and the head stays where it is.
function advance_tail!(s::System, k::Int)
    p, j, g = worm_state(s)
    k < g || return false
    w = s.work
    walk = view(w.old_a, :, 1:(k + 1))
    pt, jt = chain_bead(s, p, j + g)
    for d in 1:s.dim
        walk[d, 1] = s.r[d, jt, pt]
    end
    free_walk!(s.rng, walk, s.L, s.τ, s.λ)
    # in chain order: column 1 is the new tail, column k+1 the old one
    for i in 1:(k + 1), d in 1:s.dim
        w.bridge_a[d, i] = walk[d, k + 2 - i]
    end
    p0, j0 = chain_bead(s, p, j + g - k)
    logratio = new_potential!(w.pot_a, s, w.bridge_a, j0, 1:k) + window_pair_action(s, w.bridge_a, p0, j0, k) +
        force_change_placed(s, w.bridge_a, p0, j0, 1:k)
    accepted = metropolis(s.rng, logratio)
    if accepted
        write_chain!(s, w.bridge_a, w.pot_a, p0, j0, k, 1:k)
        set_worm!(s, p, j, g - k)
        commit_pairs!(s, p0, j0, k, 1, 0, 0, 1)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

function recede_tail!(s::System, k::Int)
    p, j, g = worm_state(s)
    g + k <= worm_state(s).limit || return false
    pt, jt = chain_bead(s, p, j + g)   # the tail and the k - 1 beads after it leave
    logratio = s.τ * cached_potential(s, pt, jt, 1:k) - cached_window_action(s, pt, jt, k) +
        force_change_removed(s, pt, jt, 1:k)
    accepted = metropolis(s.rng, logratio)
    if accepted
        set_worm!(s, p, j, g + k)
        clear_links!(s, pt, jt, k)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

"""
    Swap(slices; weight = 1)

Reconnects the worm's head to another worldline. With m = slices links (at most M-1) and
αₖ the bead m links after the bead of particle k on the head's slice, choose k ≠ head with
probability χₖ/Σ, χₖ = ρ₀(head, αₖ; mτ), Σ = Σₖ χₖ. The path from that bead δ to α is
removed and a free bridge from the head to α is grown in its place; δ becomes the head. The
acceptance is min(1, Σ/Σ′ · exp(-τ ΔΣV + ΔΣ ln ρ_pair)), with Σ′ = Σₖ ρ₀(δ, α′ₖ; mτ) over k ≠ δ
in the new configuration. Acts in the G sector only; needs N ≥ 2. Not tuned.
"""
struct Swap{S <: MoveStats} <: AbstractMove
    slices::Int
    weight::Float64
    stats::S
end

function Swap(slices::Integer; weight::Real = 1.0)
    slices >= 1 || throw(ArgumentError("a swap needs at least one link, got $slices"))
    return Swap(Int(slices), selection_weight(weight), MoveStats())
end

move_size(m::Swap) = m.slices
tune!(::Swap, ::System) = nothing
is_applicable(::Swap, sector::Sector.T) = sector == Sector.G

function attempt!(move::Swap, s::System)
    nparticles(s) >= 2 || return false
    rng, w = s.rng, s.work
    m = clamp(move.slices, 1, s.M - 1)
    p, j, g = worm_state(s)
    jm, t = j + m, m * s.τ
    xh = view(s.r, :, j, p)

    R_swap = swap_cutoff(s, t)
    if swap_uses_cutoff(s, R_swap)
        ncand = collect_swap_candidates!(s, xh, jm, t, R_swap, p, 0, 0)
        ncand == 0 && return false
        maxw, total = normalise_weights!(w.logweights, ncand)
        u = uniform(rng) * total
        idx = 0
        acc = 0.0
        @inbounds for i in 1:ncand # bounds: ncand ≤ N ≤ capacity = length(w.logweights)
            acc += w.logweights[i]
            if u <= acc
                idx = i
                break
            end
        end
        idx == 0 && (idx = ncand)   # u beyond the rounded total
        d = @inbounds w.near[idx] # bounds: idx ∈ 1:ncand ⊆ 1:capacity
        logΣ = maxw + log(total)

        xδ, Eα = view(s.r, :, j, d), chain_end(s, d, jm)
        squared_distance(xδ, Eα, s.L) <= R_swap * R_swap || return false

        # Σ′ around the new head δ: p ∈ C_{X′} is verified above and placed at slot 1
        @inbounds w.logweights[1] = free_log_propagator(s, xδ, Eα, t) # bounds: capacity ≥ N ≥ 2
        ncand′ = collect_swap_candidates!(s, xδ, jm, t, R_swap, d, p, 1)
        maxw′, total′ = normalise_weights!(w.logweights, ncand′)
        logΣ′ = maxw′ + log(total′)
    else
        # every particle other than the head's has a present path from slice j to its α (§12)
        for k in 1:nparticles(s)
            w.logweights[k] = k == p ? -Inf : free_log_propagator(s, xh, chain_end(s, k, jm), t)
        end
        maxw, total = normalise_weights!(w.logweights, nparticles(s))
        u = uniform(rng) * total
        d = 0
        acc = 0.0
        for k in 1:nparticles(s)
            acc += w.logweights[k]
            if u <= acc && k != p
                d = k
                break
            end
        end
        d == 0 && (d = p == nparticles(s) ? nparticles(s) - 1 : nparticles(s))   # u beyond the rounded total
        logΣ = maxw + log(total)

        # Σ′ around the new head δ: α′ₖ = αₖ except that the old head now ends at α_d
        xδ, Eα = view(s.r, :, j, d), chain_end(s, d, jm)
        for k in 1:nparticles(s)
            w.logweights[k] = k == d ? -Inf : free_log_propagator(s, xδ, k == p ? Eα : chain_end(s, k, jm), t)
        end
        maxw′, total′ = normalise_weights!(w.logweights, nparticles(s))
        logΣ′ = maxw′ + log(total′)
    end

    old = gather_chain!(w.old_a, s, d, j, m)
    new = propose_bridge!(s, w.bridge_a, xh, view(old, :, m + 1), m)
    logratio = logΣ - logΣ′ + interior_potential_change!(w.pot_a, s, new, d, j, m) +
        force_change_placed(s, new, d, j, 2:m)
    if interacting(s.interaction)
        centre = view(old, :, 1)
        mark_near!(s, centre, m, new, old)
        bead_terms!(s, new, j, m, 1)
        for i in 1:m
            q, jj = chain_bead(s, d, j + i - 1)
            logratio += pair_sum_trial!(s, view(new, :, i), view(new, :, i + 1), jj, q, 0, i, 1) -
                cached_pair_sum(s, q, jj, 0)
            logratio == -Inf && break   # weight zero: the remaining links cannot change it
        end
    end

    accepted = metropolis(rng, logratio)
    if accepted
        # the head's chain takes over d's chain from slice j+1, d takes over the gap and the tail
        exchange_tails!(s, p, d, j + 1)
        write_chain!(s, new, w.pot_a, p, j, m)
        set_worm!(s, d, j, g)
        clear_links!(s, d, j, 1)   # the link out of the new head
        # the proposal saw the head's tail as particle p and the window as particle d
        commit_pairs!(s, p, j, m, 1, p, d, j + 1)
    end
    finish_force_proposal!(s, accepted)
    return accepted
end

# ---------------------------------------------------------------------------------------------
# Default move sets. Thermalisation tunes the sizes, so the starting values only need the
# right order of magnitude: a thermal wavelength and a quarter of the worldline.

default_step(s::System) = clamp(sqrt(2 * s.λ * s.β), 1.0e-3 * (s.L / 2), s.L / 2)
default_window(M::Int) = clamp(M ÷ 4, 2, M - 1)
default_window(s::System) = default_window(s.M)

# Steps in which the default window moves propose every bead of N worldlines of M beads once
# on average: the cost of one sample of an observable that reads the whole configuration,
# which evaluates every bead's terms once as a sweep does.
sweep_steps(N::Int, M::Int) = max(1, N * M ÷ default_window(M))

# Largest worm gap: half the worldline in a confining potential, where a worm short of most of
# its worldline spreads beyond the thermal cloud and cannot close, and the whole worldline but
# one link otherwise, which closes faster on the measured lattices (docs/derivations.md §12.4).
default_gap(s::System) = is_confining(s.potential) ? s.M ÷ 2 : s.M - 1

# Selection weight of a move on a window of beads relative to Displace, which moves all M
# beads of a cycle in one attempt. Against max(1, M/4), max(1, M/2) gains a factor of 1.04 to
# 1.29 in the energy error² at fixed time on the measured lattices, contact gases and
# many-particle traps, except two rows within their errors of one, and loses at most 8 % on
# few-particle systems, where Displace carries the decorrelation; heavier weights lose more
# there (docs/derivations.md §2, ADR 0048).
local_weight(s::System) = max(1.0, s.M / 2)

"""
    canonical_moves(s::System) -> (Displace, Reshape, Permute)

A fresh set of the canonical moves with sizes and weights taken from `s`: a displacement of
one thermal wavelength √(2λβ), windows of a quarter of the worldline, and max(1, M/2)
attempts of each window move per displacement. [`thermalise!`](@ref) tunes the sizes of `Displace` and
`Reshape` from there.

The set is exact but, on a lattice whose wells are deep against the temperature, not ergodic
in practice. It leaves the exact distribution stationary (tested against exact finite-M
results for one particle and three ideal bosons in such a lattice), but it does not carry a
worldline from one well to another: the tuned `Displace` step shrinks to the width of a well,
a `Reshape` window keeps its end beads, and `Permute` exchanges worldlines that already
overlap. The occupation of the wells then changes over far more steps than a run takes. In
the ring lattice `lattice_angles(25)` at depth 10 E_r and β = 5/E_r a single particle did not
leave its site in 4·10⁶ steps, and 31 contact-interacting bosons on 32 sites needed 2.5·10⁷ to
more than 10⁸ steps to remove all defects (doubly occupied sites and atoms between sites). A
chain that has removed them does not create the thermal defects of equilibrium either, so
even its energy is biased: E/N lies 0.004 to 0.008 below the worm value there. For those 31
bosons [`worm_moves`](@ref) relax the occupation with an autocorrelation time of about 10⁵
steps; they do not move a single particle between such wells either (0 to 6 hops in 4·10⁶
steps). See docs/architecture/decisions/0053-canonical-moves-deep-lattice.md.
"""
function canonical_moves(s::System)
    m, weight = default_window(s), local_weight(s)
    return (Displace(default_step(s)), Reshape(m; weight), Permute(m; weight))
end

"""
    worm_moves(s::System) -> (Displace, Reshape, OpenClose, AdvanceRecede, Swap)

A fresh set for the worm algorithm with sizes and weights taken from `s` as in
[`canonical_moves`](@ref): permutations are sampled by [`Swap`](@ref) in the G sector, which
[`OpenClose`](@ref) enters and leaves. The largest gap of the worm is half the worldline in a
[`is_confining`](@ref PIMC.is_confining) potential and M - 1 links otherwise.
"""
function worm_moves(s::System)
    m, weight = default_window(s), local_weight(s)
    return (
        Displace(default_step(s)), Reshape(m; weight), OpenClose(default_gap(s); weight),
        AdvanceRecede(m; weight), Swap(m; weight),
    )
end
