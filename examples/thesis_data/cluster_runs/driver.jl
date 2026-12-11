# Usage: julia --project=examples driver.jl tag n V0 seed beta M moves thermalisation steps
using Serialization
include(joinpath(@__DIR__, "code", "examples", "ring_lattice_density.jl"))
tag, n, V0, seed, β, M, mv, th, st = ARGS
n, V0, seed, β, M, th, st = parse(Int, n), parse(Float64, V0), parse(Int, seed), parse(Float64, β), parse(Int, M), parse(Int, th), parse(Int, st)
moves = mv == "worm" ? worm_moves : canonical_moves
t = @elapsed r = ring_lattice(n; V₀ = V0, seed, β, M, moves, thermalisation = th, steps = st)
mkpath(joinpath(@__DIR__, "results"))
out = joinpath(@__DIR__, "results", "$(tag)_n$(n)_V$(Int(V0))_b$(Int(β))_M$(M)_$(mv)_s$(seed).jls")
serialize(out, (; tag, n, V0, seed, β, M, moves = mv, thermalisation = th, steps = st, wall = t, r...))
println(out, " ", t, " s, superfluid ", r.superfluid, ", exchange ", r.exchange)
