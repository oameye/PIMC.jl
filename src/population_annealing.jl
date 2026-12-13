# Population annealing on a `Replicas` ensemble along a schedule of inverse temperatures at
# fixed bead count M (docs/derivations.md §25, ADR 0090). At each stage β_{k-1} -> β_k
# (τ_k = β_k / M) every replica is reweighted by the exact finite-M Boltzmann weight ratio
# including the free-particle propagator normalisation (4πλτ)^(-dNM/2), resampled by
# systematic resampling, refreshed for τ_k, and equilibrated with frozen move sizes.
# On `KernelEx` the `Chains` batch stays on the device across all stages; only R scalars
# (log-weights and parent indices) cross between device and host per stage.

"""
    AnnealingResult

Result of [`anneal!`](@ref) along an inverse-temperature schedule `β₀, β₁, ..., β_K` at
fixed bead count `M`.

Fields:
- `schedule::Vector{Float64}`: inverse temperatures `[β₀, β₁, ..., β_K]` of length `K + 1`.
- `log_Z_ratio::Float64`: `Σ_{k=1}^K ln Q_k`, estimating `ln(Z_M(β_K) / Z_M(β₀))` at fixed `M`.
- `free_energy_diff::Float64`: `-log_Z_ratio`, estimating the dimensionless free-energy
  difference `Δ(βF) = β_K F_M(β_K) - β₀ F_M(β₀)`.
- `stage_log_Q::Vector{Float64}`: per-stage `ln Q_k` for `k = 1, ..., K`.
- `entropic_family_size::Vector{Float64}`: `ρ_s(k) = R exp(Σ_f (n_f/R) ln(n_f/R))` after
  resampling stage `k`, where `n_f` is the number of replicas descending from initial
  replica `f`. Lies in `[1, R]`; `R / ρ_s` is the entropic effective population size.
- `mean_square_family_size::Vector{Float64}`: `ρ_t(k) = R Σ_f (n_f/R)²` after resampling
  stage `k`. Lies in `[1, R]` with `ρ_s(k) ≤ ρ_t(k)`; `R / ρ_t` is the mean-square
  effective population size.
"""
struct AnnealingResult
    schedule::Vector{Float64}
    log_Z_ratio::Float64
    free_energy_diff::Float64
    stage_log_Q::Vector{Float64}
    entropic_family_size::Vector{Float64}
    mean_square_family_size::Vector{Float64}
end

# A `System` sharing the arrays and generators of `s` at inverse temperature `β` and time step `τ`.
function with_temperature(s::System, β::Float64, τ::Float64)
    return System(
        s.dim, s.M, β, τ, s.L, s.λ, s.potential, s.interaction, s.action, s.ensemble,
        s.r, s.pot, s.radius, s.pairs, s.next, s.prev, s.state, s.seed, s.rng, s.choices, s.probe, s.work, s.force_cache, s.cells,
    )
end

# A `Chains` batch sharing the device arrays and streams of `b` at inverse temperature `β` and time step `τ`.
function with_temperature(b::Chains, β::Float64, τ::Float64)
    s = b.setup
    setup = (; s.dim, s.M, β, τ, s.L, s.λ, s.potential, s.interaction, s.action, s.ensemble)
    return Chains(b.layout, setup, b.arrays, b.work, b.forces, b.cells, b.counters, b.key, b.shared, b.moves, b.observables)
end

# Recompute all configuration caches (`prev`, `pot`, `radius`, `cells`, `pairs`, `force_cache`)
# from `s.r` and `s.next` at the system's current `(s.β, s.τ)`.
function refresh_caches!(s::System)
    n = nparticles(s)
    for p in 1:n
        s.prev[s.next[p]] = p
    end
    for p in (n + 1):capacity(s)
        s.prev[p] = p
    end
    refresh_all_caches!(s)
    if coupled_forces(s)
        fill!(s.force_cache.proposed, false)
    end
    return s
end

# Change in potential (and Takahashi-Imada gradient or total-force) log-weight when changing
# the time step from `s.τ` to `τ_new` at fixed configuration.
function potential_log_weight_ratio(::Primitive, s::System, τ_new::Float64)
    n = nparticles(s)
    vsum = 0.0
    for p in 1:n, j in 1:s.M
        vsum += s.pot[j, p]
    end
    return -(τ_new - s.τ) * vsum
end

function potential_log_weight_ratio(::TakahashiImada, s::System, τ_new::Float64)
    n = nparticles(s)
    τ_old = s.τ
    if coupled_forces(s)
        vsum = 0.0
        for p in 1:n, j in 1:s.M
            vsum += s.pot[j, p]
        end
        fsum = 0.0
        for j in 1:s.M
            fsum += force_sum(s, j)
        end
        return -(τ_new - τ_old) * vsum - ((τ_new^3 - τ_old^3) * s.λ / 12) * fsum
    else
        v_self = interaction_self_energy(s.interaction)
        Δ = 0.0
        c_new = τ_new^2 * s.λ / 12
        for p in 1:n, j in 1:s.M
            v = potential_and_gradient!(s.work.gradient, s.potential, view(s.r, :, j, p))
            w_new = v + v_self + c_new * sum_abs2(s.work.gradient)
            Δ += τ_old * s.pot[j, p] - τ_new * w_new
        end
        return Δ
    end
end

# Exact finite-M importance log-weight ln(W_M(X; τ_new) / W_M(X; s.τ)) for a closed canonical
# configuration, including the free-particle propagator normalisation (4πλτ)^(-dNM/2) and
# torus periodic images. Runs identically on a host `System` and on `chain(b, c)` in a kernel.
function log_weight_ratio(s::System, τ_new::Float64)
    n = nparticles(s)
    M = s.M
    τ_old = s.τ
    # Free-particle propagator normalisation ratio: (4πλ τ_new)^(-dNM/2) / (4πλ τ_old)^(-dNM/2)
    logw = 0.5 * s.dim * n * M * log(τ_old / τ_new)
    for p in 1:n, j in 1:M
        p′, j′ = successor(s, p, j)
        x = view(s.r, :, j, p)
        y = view(s.r, :, j′, p′)
        logw += torus_log_propagator(x, y, s.L, s.λ, τ_new) - torus_log_propagator(x, y, s.L, s.λ, τ_old)
    end
    logw += potential_log_weight_ratio(s.action, s, τ_new)
    if interacting(s.interaction)
        for j in 1:M, p in 1:(n - 1), q in (p + 1):n
            p′, j′ = successor(s, p, j)
            q′, _ = successor(s, q, j)
            u_new, u_old = if is_anisotropic(s.interaction)
                g = bead_term_at(s.interaction, view(s.r, :, j, p), view(s.r, :, j, q), s.L)
                g′ = bead_term_at(s.interaction, view(s.r, :, j′, p′), view(s.r, :, j′, q′), s.L)
                (
                    bead_pair_action(s.interaction, g, g′, τ_new),
                    pair_cached(s) ? s.pairs[q, p, j] : bead_pair_action(s.interaction, g, g′, τ_old),
                )
            else
                rr, rr′, dd = link_geometry(
                    s.interaction,
                    view(s.r, :, j, p), view(s.r, :, j′, p′),
                    view(s.r, :, j, q), view(s.r, :, j′, q′),
                    NoShift(), s.L,
                )
                (
                    pair_action(s.interaction, rr, rr′, dd, τ_new, s.λ),
                    pair_cached(s) ? s.pairs[q, p, j] : pair_action(s.interaction, rr, rr′, dd, τ_old, s.λ),
                )
            end
            u_new == -Inf && return -Inf
            if u_new != u_old
                logw += u_new - u_old
            end
        end
    end
    return logw
end

# Log-sum-exp normalisation, systematic resampling with one uniform draw, and ancestral
# family-size diagnostics. Overwrites `logw` with shifted weights and writes `parents`.
function pa_resample_step!(
        logw::Vector{Float64}, parents::Vector{Int},
        ancestors::Vector{Int}, new_ancestors::Vector{Int}, counts::Vector{Int},
        rng::AbstractRNG,
    )
    R = length(logw)
    m = maximum(logw)
    isfinite(m) || error("all population annealing weights vanished (maximum log-weight is $m)")
    total = 0.0
    for c in 1:R
        w = exp(logw[c] - m)
        logw[c] = w
        total += w
    end
    log_Q = m + log(total / R)
    u = uniform(rng)
    inv_total = 1.0 / total
    cum = logw[1] * inv_total
    c = 1
    for i in 1:R
        threshold = (u + (i - 1)) / R
        while cum < threshold && c < R
            c += 1
            cum += logw[c] * inv_total
        end
        parents[i] = c
    end
    fill!(counts, 0)
    for i in 1:R
        f = ancestors[parents[i]]
        new_ancestors[i] = f
        counts[f] += 1
    end
    copyto!(ancestors, new_ancestors)
    inv_R = 1.0 / R
    sum_sq = 0.0
    neg_entropy = 0.0
    for f in 1:R
        nf = counts[f]
        nf == 0 && continue
        frac = nf * inv_R
        sum_sq += frac * frac
        neg_entropy += frac * log(frac)
    end
    rho_t = R * sum_sq
    rho_s = R * exp(neg_entropy)
    return log_Q, rho_s, rho_t
end

# Copy bead positions and permutation of chain `src_c` from scratch buffers into chain `dst_c` of `b`.
@inline function copy_chain_positions!(b::Chains, r_buf, next_buf, dst_c::Int, src_c::Int)
    layout = b.layout
    dst_r = chain_view(layout, b.arrays.r, dst_c)
    src_r = chain_view(layout, r_buf, src_c)
    dst_next = chain_view(layout, b.arrays.next, dst_c)
    dst_prev = chain_view(layout, b.arrays.prev, dst_c)
    src_next = chain_view(layout, next_buf, src_c)
    dim, M, n = b.setup.dim, b.setup.M, size(dst_r, 3)
    # bounds: dst_r and src_r are dim × M × n; dst_next, dst_prev, src_next have length n
    @inbounds for p in 1:n
        q = src_next[p]
        dst_next[p] = q
        dst_prev[q] = p
        for j in 1:M, d in 1:dim
            dst_r[d, j, p] = src_r[d, j, p]
        end
    end
    return nothing
end

function pa_log_weights!(::KernelEx{HostLoop}, logw::Vector{Float64}, b::Chains, τ_new::Float64)
    Threads.@threads for c in 1:nchains(b)
        logw[c] = log_weight_ratio(chain(b, c), τ_new)
    end
    return logw
end

function pa_resample_chains!(::KernelEx{HostLoop}, b::Chains, r_buf, next_buf, parents::Vector{Int})
    copyto!(r_buf, b.arrays.r)
    copyto!(next_buf, b.arrays.next)
    Threads.@threads for c in 1:nchains(b)
        copy_chain_positions!(b, r_buf, next_buf, c, parents[c])
        refresh_caches!(chain(b, c))
    end
    return nothing
end

function check_anneal(r::Replicas, sched::Vector{Float64}, steps_per_stage::Int, thermalise_initial::Int, executor::AbstractExecutor)
    (executor isa SerialEx || executor isa ThreadedEx || executor isa KernelEx) ||
        throw(ArgumentError("population annealing supports SerialEx, ThreadedEx and KernelEx only, got $(typeof(executor))"))
    length(sched) >= 2 || throw(ArgumentError("schedule must contain at least two inverse temperatures, got $(length(sched))"))
    for β in sched
        0 < β < Inf || throw(ArgumentError("every inverse temperature in schedule must be positive and finite, got $β"))
    end
    steps_per_stage >= 0 || throw(ArgumentError("steps_per_stage must be non-negative, got $steps_per_stage"))
    thermalise_initial >= 0 || throw(ArgumentError("thermalise_initial must be non-negative, got $thermalise_initial"))
    s = first(r.systems)
    s.ensemble isa Canonical || throw(ArgumentError("population annealing supports canonical systems only"))
    s.action isa Chin && throw(ArgumentError("population annealing does not support the Chin action"))
    all(sys -> sector(sys) == Sector.Z, r.systems) || throw(ArgumentError("population annealing requires all replicas to be in Sector.Z"))
    any(m -> m isa OpenClose || m isa AdvanceRecede || m isa Swap, first(r.moves)) &&
        throw(ArgumentError("population annealing requires canonical moves only (worm moves are not supported)"))
    isapprox(sched[1], s.β; rtol = 1.0e-12) ||
        throw(ArgumentError("schedule[1] = $(sched[1]) must match the replicas' current inverse temperature β = $(s.β)"))
    all(sys -> isapprox(sys.β, s.β; rtol = 1.0e-12), r.systems) ||
        throw(ArgumentError("all replicas must share the same inverse temperature"))
    for β in sched
        τ = β / s.M
        (MAX_IMAGES * s.L)^2 >= 4 * IMAGES_VANISH * s.λ * β ||
            throw(ArgumentError("the box side L = $(s.L) is too small for β = $β in schedule: L must be at least $(sqrt(4 * IMAGES_VANISH * s.λ * β) / MAX_IMAGES)"))
        U = prepare_interaction(s.interaction, s.dim, τ, s.λ, s.L)
        check_pair_box(U, s.dim, s.L, τ, s.λ)
    end
    check_thermalise(s, first(r.moves))
    check_measure(s, first(r.moves), ())
    if executor isa KernelEx
        check_batchable(r, ())
    end
    return nothing
end

function anneal_chains!(
        r::Replicas, sched::Vector{Float64}, steps_per_stage::Int, thermalise_initial::Int,
        executor::KernelEx, resample_rng::AbstractRNG,
    )
    R = length(r)
    nstages = length(sched) - 1
    M = first(r.systems).M
    b = to_device(executor, Chains(r, (), executor))
    cumulative = cumulative_weights(b.moves)
    if thermalise_initial > 0
        sweep_chains!(executor, b, cumulative, thermalise_initial, typemax(Int), true, false)
    end
    r_buf = similar(b.arrays.r)
    next_buf = similar(b.arrays.next)
    logw = Vector{Float64}(undef, R)
    parents = Vector{Int}(undef, R)
    ancestors = collect(1:R)
    new_ancestors = Vector{Int}(undef, R)
    counts = zeros(Int, R)
    stage_log_Q = Vector{Float64}(undef, nstages)
    rho_s = Vector{Float64}(undef, nstages)
    rho_t = Vector{Float64}(undef, nstages)
    log_Z_ratio = 0.0
    for k in 1:nstages
        β_new = sched[k + 1]
        τ_new = β_new / M
        pa_log_weights!(executor, logw, b, τ_new)
        log_Q, rs, rt = pa_resample_step!(logw, parents, ancestors, new_ancestors, counts, resample_rng)
        stage_log_Q[k] = log_Q
        rho_s[k] = rs
        rho_t[k] = rt
        log_Z_ratio += log_Q
        b = with_temperature(b, β_new, τ_new)
        pa_resample_chains!(executor, b, r_buf, next_buf, parents)
        if steps_per_stage > 0
            sweep_chains!(executor, b, cumulative, steps_per_stage, typemax(Int), false, false)
        end
    end
    h = to_host(executor, b)
    β_final = last(sched)
    τ_final = β_final / M
    for c in 1:R
        s_new = with_temperature(r.systems[c], β_final, τ_final)
        copy_configuration!(s_new, chain(h, c))
        r.systems[c] = s_new
        foreach(copy_move!, r.moves[c], chain_moves(h, c))
    end
    return AnnealingResult(sched, log_Z_ratio, -log_Z_ratio, stage_log_Q, rho_s, rho_t)
end

function anneal_replicas!(
        r::Replicas, sched::Vector{Float64}, steps_per_stage::Int, thermalise_initial::Int,
        executor::AbstractExecutor, resample_rng::AbstractRNG,
    )
    R = length(r)
    nstages = length(sched) - 1
    M = first(r.systems).M
    if thermalise_initial > 0
        thermalise_replicas!(r, thermalise_initial, executor)
    end
    r_buf = [copy(sys.r) for sys in r.systems]
    next_buf = [copy(sys.next) for sys in r.systems]
    logw = Vector{Float64}(undef, R)
    parents = Vector{Int}(undef, R)
    ancestors = collect(1:R)
    new_ancestors = Vector{Int}(undef, R)
    counts = zeros(Int, R)
    stage_log_Q = Vector{Float64}(undef, nstages)
    rho_s = Vector{Float64}(undef, nstages)
    rho_t = Vector{Float64}(undef, nstages)
    log_Z_ratio = 0.0
    for k in 1:nstages
        β_new = sched[k + 1]
        τ_new = β_new / M
        foreach_replica(c -> (logw[c] = log_weight_ratio(r.systems[c], τ_new)), executor, R)
        log_Q, rs, rt = pa_resample_step!(logw, parents, ancestors, new_ancestors, counts, resample_rng)
        stage_log_Q[k] = log_Q
        rho_s[k] = rs
        rho_t[k] = rt
        log_Z_ratio += log_Q
        for c in 1:R
            copyto!(r_buf[c], r.systems[c].r)
            copyto!(next_buf[c], r.systems[c].next)
        end
        foreach_replica(
            c -> begin
                s_new = with_temperature(r.systems[c], β_new, τ_new)
                copyto!(s_new.r, r_buf[parents[c]])
                copyto!(s_new.next, next_buf[parents[c]])
                refresh_caches!(s_new)
                r.systems[c] = s_new
            end, executor, R,
        )
        if steps_per_stage > 0
            measure_replicas!(r, (), steps_per_stage, typemax(Int), executor)
        end
    end
    return AnnealingResult(sched, log_Z_ratio, -log_Z_ratio, stage_log_Q, rho_s, rho_t)
end

"""
    anneal!(r::Replicas, schedule; steps_per_stage, executor = KernelEx(HostLoop()), thermalise_initial = 0) -> AnnealingResult

Run population annealing on the canonical replicas `r` along the inverse-temperature
`schedule = [β₀, β₁, ..., β_K]` at fixed bead count `M` (`τ_k = β_k / M`).

If `thermalise_initial > 0`, `r` is first thermalised at `β₀` with adaptive move-size tuning.
At each stage `k = 1, ..., K`, every replica is reweighted by the exact finite-`M` Boltzmann
weight ratio `W_M(X; β_k) / W_M(X; β_{k-1})` (including the free-particle propagator
normalisation `(4πλτ)^(-dNM/2)` and periodic images), the population is resampled with
systematic resampling, caches are refreshed for `τ_k`, and `steps_per_stage` equilibration
sweeps are run with frozen move sizes. On completion, `r` is updated in place to the final
inverse temperature `β_K`, ready for [`measure!`](@ref).

Returns an [`AnnealingResult`](@ref) containing `log_Z_ratio`, `free_energy_diff`,
per-stage `stage_log_Q`, and ancestral family-size diagnostics (`entropic_family_size`,
`mean_square_family_size`). Works with [`KernelEx`](@ref) (on `HostLoop()` or any
KernelAbstractions backend), [`SerialEx`](@ref) and [`ThreadedEx`](@ref).

Throws an `ArgumentError` if `schedule` has fewer than two entries, contains non-positive or
non-finite values, does not start at the replicas' current `β`, violates the box or
interaction requirements at any `β_k`, or if `r` is not a canonical Z-sector ensemble.
"""
function anneal!(
        r::Replicas, schedule::AbstractVector{<:Real};
        steps_per_stage::Integer,
        executor::AbstractExecutor = KernelEx(HostLoop()),
        thermalise_initial::Integer = 0,
    )
    sched = Float64[Float64(β) for β in schedule]
    steps = Int(steps_per_stage)
    init_steps = Int(thermalise_initial)
    check_anneal(r, sched, steps, init_steps, executor)
    resample_rng = Xoshiro(rand(first(r.systems).rng, UInt64))
    if executor isa KernelEx
        return anneal_chains!(r, sched, steps, init_steps, executor, resample_rng)
    end
    return anneal_replicas!(r, sched, steps, init_steps, executor, resample_rng)
end
