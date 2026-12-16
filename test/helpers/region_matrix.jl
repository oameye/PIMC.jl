# Replicas of a `RegionDensityMatrix` and their comparison with the exact matrix of ideal
# bosons (`region_matrix_reference` in worm_references.jl), for
# test/observables/region_density_matrix_cells.jl and region_density_matrix_shells.jl. Uses
# references.jl and worm_references.jl, which the including file loads.
using PathIntegralMonteCarlo, Test
using LinearAlgebra: Symmetric, eigvals

"""The upper triangle of the symmetric matrix `A` in column-major order."""
upper(A) = [A[k, l] for l in axes(A, 2) for k in 1:l]

largest_eigenvalue(A) = last(eigvals(Symmetric(A)))

"""
Replica matrix of the chains `build(seed)` measured with `observables(s, moves)`, whose first
entry is a `RegionDensityMatrix`: per row the upper triangle of ρ_kl/⟨N⟩, the Penrose-Onsager
fraction and its jackknife error, then `extra(observables)`.
"""
function region_replicas(build, moves, observables, seeds; extra = o -> Float64[], thermalisation = 20_000, steps = 2_000_000)
    return replicas(seeds) do seed
        s = build(seed)
        mv = moves(s)
        thermalise!(s, mv; steps = thermalisation)
        o = observables(s, mv)
        measure!(s, mv, o; steps, every = 5)
        orbital = natural_orbital(first(o))
        vcat(upper(distribution(first(o)).mean), orbital.fraction, orbital.error, extra(o))
    end
end

"""
Compare the matrix elements and the fraction of the replicas `x` with the exact matrix: every
column within five errors (`vanishes`), the replica mean of the fraction through `agrees`, and
the mean square pull of the in-chain jackknife errors, χ²₂₄/24, between 0.25 and 2.5 (but once
in 10⁴).
"""
function compare_matrix(name, x, exact)
    P = length(upper(exact))
    λ = largest_eigenvalue(exact)
    reference = vcat(upper(exact), λ)
    μ, σ = replica_estimates(x[:, 1:(P + 1)])
    @info "region density matrix, $name" fraction = λ trace = sum(exact[k, k] for k in axes(exact, 1)) largest_pull = largest_deviation(x[:, 1:(P + 1)], reference)
    @test vanishes(x[:, 1:(P + 1)], reference)
    @test agrees((μ[end], σ[end]), λ)
    χ² = sum(abs2, (x[:, P + 1] .- λ) ./ x[:, P + 2]) / size(x, 1)
    @info "Penrose-Onsager fraction, mean square pull of the jackknife errors" χ²
    @test 0.25 < χ² < 2.5
    return nothing
end

seeds(base) = base .+ (1:24)
