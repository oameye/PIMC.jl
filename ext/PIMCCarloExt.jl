# Carlo.jl weak-dependency extension (docs/architecture/decisions/0007-carlo-as-extension.md).
# Loaded automatically by Julia when the user loads Carlo (`using Carlo`). Core PIMC stays
# free of Carlo, MPI and HDF5 and remains trimmable.
module PIMCCarloExt

using Carlo: Carlo, AbstractEvaluator, AbstractMC, HDF5, MCContext, evaluate!
using PathIntegralMonteCarlo: PathIntegralMonteCarlo, Canonical, ContactInteraction, GrandCanonical, HardRodInteraction,
    HarmonicInteraction, HarmonicTrap, LiebLinigerInteraction, NoInteraction, NoPotential,
    OpticalLattice, Primitive, Sector, System, TakahashiImada, canonical_moves,
    lattice_angles, nparticles, read_state!, rng_seed, sector, worm_moves, write_state
using Random: Random, Xoshiro

# ---------------------------------------------------------------------------------------------
# Parameter parsing (the one place an untyped Carlo parameter dictionary is read)

function build_potential(params::AbstractDict)
    kind = String(get(params, :potential, "none"))
    if kind == "none"
        return NoPotential()
    elseif kind == "harmonic"
        return HarmonicTrap(Float64(get(params, :k, 1.0)))
    elseif kind == "optical_lattice"
        V0 = Float64(get(params, :V0, -4.0))
        angles = haskey(params, :angles) ? Float64.(params[:angles]) : lattice_angles(Int(get(params, :n_beams, 25)))
        return OpticalLattice(V0, angles)
    end
    throw(ArgumentError("unsupported Carlo potential: $kind"))
end

function build_interaction(params::AbstractDict)
    kind = String(get(params, :interaction, "none"))
    if kind == "none"
        return NoInteraction()
    elseif kind == "harmonic"
        return HarmonicInteraction(Float64(get(params, :κ, 1.0)))
    elseif kind == "contact"
        g = Float64(get(params, :g, 1.0))
        rmax = Float64(get(params, :rmax, 1.0))
        ngrid = Int(get(params, :ngrid, 64))
        return ContactInteraction(g; rmax, ngrid)
    elseif kind == "lieb_liniger"
        return LiebLinigerInteraction(Float64(get(params, :g, 1.0)))
    elseif kind == "hard_rod"
        return HardRodInteraction(Float64(get(params, :a, 0.0)))
    end
    throw(ArgumentError("unsupported Carlo interaction: $kind"))
end

function build_action(params::AbstractDict)
    kind = String(get(params, :action, "primitive"))
    if kind == "primitive"
        return Primitive()
    elseif kind == "takahashi_imada"
        return TakahashiImada()
    end
    throw(ArgumentError("unsupported Carlo action: $kind"))
end

function build_ensemble(params::AbstractDict, N::Int)
    kind = String(get(params, :ensemble, "canonical"))
    if kind == "canonical"
        return Canonical()
    elseif kind == "grand_canonical"
        μ = Float64(get(params, :μ, 0.0))
        cap = Int(get(params, :capacity, max(16, 4 * max(N, 1))))
        return GrandCanonical(μ; capacity = cap)
    end
    throw(ArgumentError("unsupported Carlo ensemble: $kind"))
end

function build_moves(params::AbstractDict, s::System)
    default_kind = s.ensemble isa GrandCanonical ? "worm" : "canonical"
    kind = String(get(params, :moves, default_kind))
    if kind == "canonical"
        return canonical_moves(s)
    elseif kind == "worm"
        return worm_moves(s)
    end
    throw(ArgumentError("unsupported Carlo moves: $kind"))
end

function build_system(params::AbstractDict, seed::Int128)
    haskey(params, :β) || throw(ArgumentError("Carlo parameters must include :β"))
    haskey(params, :L) || throw(ArgumentError("Carlo parameters must include :L"))
    N = Int(get(params, :N, 2))
    β = Float64(params[:β])
    L = Float64(params[:L])
    dim = Int(get(params, :dim, 2))
    λ = Float64(get(params, :λ, 0.5))

    V = build_potential(params)
    U = build_interaction(params)
    action = build_action(params)
    ensemble = build_ensemble(params, N)

    kwargs = Pair{Symbol, Any}[
        :N => N, :β => β, :L => L, :dim => dim, :λ => λ,
        :action => action, :ensemble => ensemble, :seed => seed,
    ]
    haskey(params, :M) && push!(kwargs, :M => Int(params[:M]))
    haskey(params, :τ) && push!(kwargs, :τ => Float64(params[:τ]))
    haskey(params, :initial_extent) && push!(kwargs, :initial_extent => Float64(params[:initial_extent]))
    haskey(params, :cache_pairs) && push!(kwargs, :cache_pairs => Bool(params[:cache_pairs]))
    return System(V, U; kwargs...)
end

# ---------------------------------------------------------------------------------------------
# Concretely typed Monte Carlo runner behind a single function barrier

abstract type AbstractCarloRunner end

struct EmptyRunner <: AbstractCarloRunner end

mutable struct CarloRunner{S <: System, MV <: Tuple, CW <: Tuple} <: AbstractCarloRunner
    system::S
    moves::MV
    cumulative::CW
    winding::Vector{Float64}
    steps_per_sweep::Int
    settled::Bool
end

function build_runner(params::AbstractDict, seed::Int128)
    s = build_system(params, seed)
    moves = build_moves(params, s)
    cumulative = PathIntegralMonteCarlo.check_thermalise(s, moves)
    PathIntegralMonteCarlo.resume_all!(moves)
    steps_per_sweep = Int(get(params, :steps_per_sweep, max(1, nparticles(s) * s.M)))
    steps_per_sweep >= 1 || throw(ArgumentError("steps_per_sweep must be positive, got $steps_per_sweep"))
    return CarloRunner(s, moves, cumulative, zeros(s.dim), steps_per_sweep, false)
end

@inline function sync_to_system!(dst::Xoshiro, src::Xoshiro)
    copy!(dst, src)
    return nothing
end

function sync_to_system!(dst::Xoshiro, src::Random.AbstractRNG)
    Random.seed!(dst, rand(src, UInt64))
    return nothing
end

@inline function sync_from_system!(dst::Xoshiro, src::Xoshiro)
    copy!(dst, src)
    return nothing
end

sync_from_system!(::Random.AbstractRNG, ::Xoshiro) = nothing

function run_sweep!(r::CarloRunner, ctx::MCContext)
    s, moves, cumulative = r.system, r.moves, r.cumulative
    sync_to_system!(s.rng, ctx.rng)
    tune = ctx.sweeps < ctx.thermalization_sweeps
    if !tune && !r.settled
        PathIntegralMonteCarlo.settle_all!(moves)
        r.settled = true
    end
    PathIntegralMonteCarlo.sweep!(s, moves, cumulative, r.steps_per_sweep, (), typemax(Int), tune)
    sync_from_system!(ctx.rng, s.rng)
    return nothing
end

function run_measure!(r::CarloRunner, ctx::MCContext)
    s = r.system
    is_closed = sector(s) == Sector.Z
    Carlo.measure!(ctx, :z_sector, is_closed ? 1.0 : 0.0)
    is_closed || return nothing

    N = nparticles(s)
    Carlo.measure!(ctx, :energy, PathIntegralMonteCarlo.thermodynamic_energy(s))

    exchanged = 0
    # bounds: 1:N <= capacity(s) == length(s.next) under the System shape invariant
    @inbounds for p in 1:N
        s.next[p] != p && (exchanged += 1)
    end
    Carlo.measure!(ctx, :exchanged_particles, Float64(exchanged))
    Carlo.measure!(ctx, :particle_number, Float64(N))
    Carlo.measure!(ctx, :particle_number_sq, Float64(N)^2)
    N > 0 && Carlo.measure!(ctx, :exchange, exchanged / N)

    reach = PathIntegralMonteCarlo.winding_sum!(r.winding, s)
    w2 = PathIntegralMonteCarlo.mean_square_winding(PathIntegralMonteCarlo.GlobalWinding(), r.winding, s, reach)
    Carlo.measure!(ctx, :winding_num, s.L^2 * w2)
    Carlo.measure!(ctx, :winding_den, 2 * s.dim * s.λ * s.β * N)
    return nothing
end

function write_runner_checkpoint(r::CarloRunner, out::HDF5.Group)
    buf = IOBuffer()
    write_state(buf, r.system, r.moves)
    seed_bits = reinterpret(UInt128, rng_seed(r.system))
    out["pimc_state"] = take!(buf)
    out["seed_words"] = UInt64[UInt64(seed_bits & typemax(UInt64)), UInt64(seed_bits >> 64)]
    out["settled"] = r.settled
    return nothing
end

function read_runner_checkpoint!(r::CarloRunner, in::HDF5.Group)
    bytes = read(in["pimc_state"])::Vector{UInt8}
    read_state!(IOBuffer(bytes), r.system, r.moves)
    r.settled = Bool(read(in["settled"]))
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Carlo.AbstractMC implementation

"""
`Carlo.AbstractMC` adapter for `PathIntegralMonteCarlo.System`, returned by [`PathIntegralMonteCarlo.carlo_mc`](@ref).
"""
mutable struct PIMCMC <: AbstractMC
    params::Dict{Symbol, Any}
    runner::AbstractCarloRunner
end

function PIMCMC(params::AbstractDict)
    p = Dict{Symbol, Any}(Symbol(k) => v for (k, v) in params)
    return PIMCMC(p, EmptyRunner())
end

function Carlo.init!(mc::PIMCMC, ctx::MCContext, params::AbstractDict)
    lo = UInt128(rand(ctx.rng, UInt64))
    hi = UInt128(rand(ctx.rng, UInt64)) >> 2
    seed = Int128((hi << 64) | lo)
    runner = build_runner(mc.params, seed)
    sync_from_system!(ctx.rng, runner.system.rng)
    mc.runner = runner
    return nothing
end

function Carlo.sweep!(mc::PIMCMC, ctx::MCContext)
    mc.runner isa EmptyRunner && throw(ArgumentError("PIMCMC has not been initialised; call Carlo.init! or Carlo.read_checkpoint! first"))
    run_sweep!(mc.runner, ctx)
    return nothing
end

function Carlo.measure!(mc::PIMCMC, ctx::MCContext)
    mc.runner isa EmptyRunner && throw(ArgumentError("PIMCMC has not been initialised; call Carlo.init! or Carlo.read_checkpoint! first"))
    run_measure!(mc.runner, ctx)
    return nothing
end

function Carlo.write_checkpoint(mc::PIMCMC, out::HDF5.Group)
    mc.runner isa EmptyRunner && throw(ArgumentError("PIMCMC has not been initialised; cannot write checkpoint"))
    write_runner_checkpoint(mc.runner, out)
    return nothing
end

function Carlo.read_checkpoint!(mc::PIMCMC, in::HDF5.Group)
    words = read(in["seed_words"])::Vector{UInt64}
    seed = reinterpret(Int128, (UInt128(words[2]) << 64) | UInt128(words[1]))
    runner = build_runner(mc.params, seed)
    read_runner_checkpoint!(runner, in)
    mc.runner = runner
    return nothing
end

function Carlo.register_evaluables(::Type{PIMCMC}, eval::AbstractEvaluator, params::AbstractDict)
    evaluate!((num, den) -> num / den, eval, :superfluid_fraction, (:winding_num, :winding_den))
    evaluate!((ex, n) -> ex / n, eval, :exchange_fraction, (:exchanged_particles, :particle_number))
    evaluate!((e, n) -> e / n, eval, :energy_per_particle, (:energy, :particle_number))
    if haskey(params, :β) && haskey(params, :L)
        β = Float64(params[:β])
        L = Float64(params[:L])
        dim = Int(get(params, :dim, 2))
        V = L^dim
        evaluate!((n, n2) -> β * (n2 - n^2) / V, eval, :compressibility, (:particle_number, :particle_number_sq))
    end
    return nothing
end

end
