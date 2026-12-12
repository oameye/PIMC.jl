# The draws of the package. A GPU package replaces `rand(::AbstractRNG)` and
# `randn(::AbstractRNG)` inside a kernel by single-precision versions for every generator, so
# the moves draw their floating-point numbers through these two functions, which no package
# replaces. For a generator of the standard library they are `rand` and `randn`, so a
# `System` of its own draws exactly what it drew before.

"""A uniform deviate in [0, 1) drawn from `rng`: `rand(rng)` for a generator of the standard library."""
@inline uniform(rng::AbstractRNG) = rand(rng)

"""A standard normal deviate drawn from `rng`: `randn(rng)` for a generator of the standard library."""
@inline normal(rng::AbstractRNG) = randn(rng)
