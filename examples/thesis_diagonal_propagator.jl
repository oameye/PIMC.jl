# Figure "diagonal_propagator" of arXiv:2406.03959 (Ch. 5): the relative diagonal pair
# propagator ρ_rel(r, r; τ) over its free value at τ = 0.1 (λ = 1/2) for g̃ = 0.16, 1.6 and 16.
# The scattering length is a = exp(-2π/g̃): 1.4·10⁻¹⁷, 0.0197 and 0.675. The zero-range
# `ContactInteraction` is shown where it prepares (g̃ = 0.16 and 1.6); at g̃ = 16 its upper-branch
# propagator is negative for 56 % of the links at this τ and it throws. The hard disk of the same
# scattering length, `PairPotentialInteraction(HardCorePotential(a))`, is shown for g̃ = 1.6
# and 16; at g̃ = 0.16 the core is far below the radial grid of the table and is left out.
# The thesis curve at g̃ = 16 rises above one at small r and has a minimum near r = 0.3, inside
# the core of the disk of the same a. It is a calculation, not a measurement: it runs in seconds.
# Run: julia --project=examples examples/thesis_diagonal_propagator.jl
using PIMC
include("thesis_common.jl")

const τ, λ = 0.1, 0.5
const COUPLINGS = (0.16, 1.6, 16.0)
const RADII = range(0.0, 1.0; length = 401)

"""The ratio ρ_rel(r, r; τ)/ρ_rel,0(r, r; τ) of the prepared interaction `U` at the radii `r`; NaN where `U` has no table."""
function diagonal_ratio(U, r)
    P = PIMC.prepare_interaction(U, 2, τ, λ)
    return [exp(PIMC.pair_action(P, ri^2, ri^2, 0.0, τ, λ)) for ri in r]
end

function main()
    mkpath(DATA)
    open(joinpath(DATA, "diagonal_propagator.csv"), "w") do io
        println(io, "g,a,model,r,ratio")
        for g in COUPLINGS
            a = exp(-2π / g)
            models = (
                ("contact", () -> ContactInteraction(g; rmax = 1.0)),
                ("hard_disk", () -> PairPotentialInteraction(HardCorePotential(a); rmax = a + 7 * sqrt(2 * λ * τ))),
            )
            for (name, build) in models
                (name == "hard_disk" && g < 1.0) && continue
                ratio = try
                    diagonal_ratio(build(), RADII)
                catch e
                    e isa ArgumentError ? nothing : rethrow()
                end
                ratio === nothing && continue
                foreach(i -> println(io, "$g,$(sig(a)),$name,$(RADII[i]),$(sig(ratio[i]))"), eachindex(RADII))
            end
        end
    end
    return nothing
end

main()
