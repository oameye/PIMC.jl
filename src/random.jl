# The draws of the package. A GPU package replaces `rand(::AbstractRNG)` and
# `randn(::AbstractRNG)` inside a kernel by single-precision versions for every generator, so
# the moves draw their floating-point numbers through these two functions, which no package
# replaces. For a generator of the standard library they are `rand` and `randn`, so a
# `System` of its own draws exactly what it drew before.

"""
    uniform(rng) -> Float64

A uniform deviate in [0, 1) drawn from `rng`. A move draws its floating-point numbers through
this and [`normal`](@ref), never through `rand` and `randn`, which a GPU package replaces
by single-precision versions in a kernel. For a generator of the standard library it is
`rand(rng)`.
"""
@inline uniform(rng::AbstractRNG) = rand(rng)

"""
    normal(rng) -> Float64

A standard normal deviate drawn from `rng`, as [`uniform`](@ref) does for a uniform one; for
a generator of the standard library it is `randn(rng)`.
"""
@inline normal(rng::AbstractRNG) = randn(rng)

# Counter-based random numbers for chains that run side by side, on a CPU or a GPU. The
# generator is a pure function of (key, stream, counter), so a chain needs no state beyond
# one counter, the same stream gives the same integers on every device, and a stored counter
# resumes a chain exactly.

const PHILOX_M0 = 0xD2511F53
const PHILOX_M1 = 0xCD9E8D57
const PHILOX_W0 = 0x9E3779B9
const PHILOX_W1 = 0xBB67AE85

@inline function mulhilo(a::UInt32, b::UInt32)
    p = UInt64(a) * UInt64(b)
    return (p >> 32) % UInt32, p % UInt32
end

@inline function philox_round(c::NTuple{4, UInt32}, k::NTuple{2, UInt32})
    hi0, lo0 = mulhilo(PHILOX_M0, c[1])
    hi1, lo1 = mulhilo(PHILOX_M1, c[3])
    return (hi1 ⊻ c[2] ⊻ k[1], lo1, hi0 ⊻ c[4] ⊻ k[2], lo0)
end

"""
    philox4x32(counter::NTuple{4, UInt32}, key::NTuple{2, UInt32}) -> NTuple{4, UInt32}

The Philox4x32-10 bijection of Salmon et al. (SC11, Random123): ten rounds of two 32-bit
multiplications. Its output for distinct counters under one key is a stream of independent
uniform 128-bit blocks; the known-answer vectors of Random123 are reproduced exactly.
"""
@inline function philox4x32(c::NTuple{4, UInt32}, k::NTuple{2, UInt32})
    c = philox_round(c, k)
    for _ in 2:10
        k = (k[1] + PHILOX_W0, k[2] + PHILOX_W1)
        c = philox_round(c, k)
    end
    return c
end

@inline split64(x::UInt64) = (x % UInt32, (x >> 32) % UInt32)
@inline join64(lo::UInt32, hi::UInt32) = UInt64(lo) | UInt64(hi) << 32

"""
    PhiloxStream(key, stream, counter)

One stream of Philox4x32-10 blocks: block `n` is `philox4x32((n, stream), key)` with the
64-bit block number `n`, the 64-bit stream label and the 64-bit key each split into 32-bit
words. `counter` is a zero-dimensional cell (a `Ref` or a view into an array of counters)
holding the number of blocks drawn; nothing else changes, so the stream is resumed exactly
from its counter. Every draw takes one block:

- `rand(r, UInt64)` the first two words;
- `rand(r)` a uniform Float64 in [0, 1), the top 52 bits of those words placed in the
  mantissa of a number in [1, 2), minus one, which is exact;
- `randn(r)` a standard normal deviate by the 256-layer Marsaglia-Tsang ziggurat: the fast
  path (~98.9 % of draws) takes one block, one table lookup and one multiply with no
  transcendental function; the wedge and tail fallbacks evaluate `exp` or `log` and draw
  additional blocks on rejection.

The integers, uniforms and fast-path normal deviates are bit-identical on every device. A
wedge or tail normal deviate passes through `exp` or `log`, which a GPU evaluates with its
own library: those rare deviates can differ in the last bits across devices.
"""
struct PhiloxStream{C} <: AbstractRNG
    key::UInt64
    stream::UInt64
    counter::C
end

PhiloxStream(key::Integer, stream::Integer, counter) = PhiloxStream(UInt64(key), UInt64(stream), counter)

@inline function next_block!(r::PhiloxStream)
    n = r.counter[]
    r.counter[] = n + 1
    lo, hi = split64(n)
    slo, shi = split64(r.stream)
    return philox4x32((lo, hi, slo, shi), split64(r.key))
end

# The top 52 bits as the mantissa of a number in [1, 2), minus one: exact, and free of the
# integer-to-float conversion that a GPU runs at its double-precision rate.
@inline unit_interval(x::UInt64) = reinterpret(Float64, 0x3ff0000000000000 | (x >> 12)) - 1.0

@inline uniform(r::PhiloxStream) = (b = next_block!(r); unit_interval(join64(b[1], b[2])))

# 256-layer Marsaglia-Tsang ziggurat tables for standard normal deviates in Float64.
# 98.9 % of draws take one Philox block, one table lookup and one multiply with no
# transcendental function, so they are bit-identical across CPU and GPU backends.
const ZIG_R = 3.6541528853610092
const ZIG_V = 0.004928673233974648
const ZIG_SCALE = ldexp(1.0, 55)

function ziggurat_tables()
    x = Vector{Float64}(undef, 256)
    f = Vector{Float64}(undef, 256)
    x[1] = ZIG_R
    f[1] = exp(-0.5 * ZIG_R * ZIG_R)
    for i in 2:255
        y = f[i - 1] + ZIG_V / x[i - 1]
        x[i] = sqrt(-2 * log(y))
        f[i] = y
    end
    x[256] = 0.0
    f[256] = 1.0
    x0 = ZIG_V / f[1]
    k = Vector{UInt64}(undef, 256)
    w = Vector{Float64}(undef, 256)
    k[1] = floor(UInt64, (ZIG_R / x0) * ZIG_SCALE)
    w[1] = x0 / ZIG_SCALE
    for i in 2:256
        k[i] = floor(UInt64, (x[i] / x[i - 1]) * ZIG_SCALE)
        w[i] = x[i - 1] / ZIG_SCALE
    end
    return Tuple(k), Tuple(w), Tuple(f)
end

const ZIG_K, ZIG_W, ZIG_F = ziggurat_tables()

@inline function normal_tail(r::PhiloxStream, sign::Float64)
    while true
        b = next_block!(r)
        x = -log(1.0 - unit_interval(join64(b[1], b[2]))) / ZIG_R
        y = -log(1.0 - unit_interval(join64(b[3], b[4])))
        2 * y >= x * x && return sign * (ZIG_R + x)
    end
    return 0.0
end

@inline function normal(r::PhiloxStream)
    while true
        b = next_block!(r)
        u = join64(b[1], b[2])
        idx = Int(u & 0xff) + 1
        sign = ifelse((u & 0x0100) == 0, 1.0, -1.0)
        mag = u >> 9
        # bounds: idx ∈ 1:256 on 256-element tuples ZIG_K, ZIG_W, ZIG_F
        @inbounds if mag < ZIG_K[idx]
            return sign * (Float64(mag) * ZIG_W[idx])
        end
        idx == 1 && return normal_tail(r, sign)
        @inbounds begin
            x = Float64(mag) * ZIG_W[idx]
            u2 = unit_interval(join64(b[3], b[4]))
            flo, fhi = ZIG_F[idx - 1], ZIG_F[idx]
            flo + u2 * (fhi - flo) < exp(-0.5 * x * x) && return sign * x
        end
    end
    return 0.0
end

Base.rand(r::PhiloxStream, ::Random.SamplerType{UInt64}) = (b = next_block!(r); join64(b[1], b[2]))
Base.rand(r::PhiloxStream, ::Random.SamplerType{Bool}) = (b = next_block!(r); isodd(b[1]))
Base.rand(r::PhiloxStream, ::Random.SamplerType{Float64}) = uniform(r)
Base.rand(r::PhiloxStream, ::Type{Float64}) = uniform(r)
Base.rand(r::PhiloxStream) = uniform(r)
Base.randn(r::PhiloxStream, ::Type{Float64}) = normal(r)
Base.randn(r::PhiloxStream) = normal(r)

# Bitmask rejection on 64-bit draws: exact, division-free, and free of 128-bit integer
# arithmetic (which SPIR-V backends forbid in kernels).
@inline function Base.rand(r::PhiloxStream, range::UnitRange{Int})
    n = UInt64(max(length(range), 0))
    n <= 1 && return first(range)
    mask = (~UInt64(0)) >> leading_zeros(n - 1)
    while true
        x = rand(r, UInt64) & mask
        x < n && return first(range) + Int(x)
    end
    return
end
