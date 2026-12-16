# Worm moves reach stretched links: closing a worm of one link proposes the link from head to
# tail whatever their distance. On the trapped contact gas the pair action of every link the
# chain visits must stay ≤ 0, as for a repulsive interaction. Before the contact table divided
# out the free Gaussian exactly (docs/derivations.md §10), this chain met links with
# pair action up to +27, where the quadrature error of T was multiplied by exp(dd/4σ).
using PathIntegralMonteCarlo, Test
using PathIntegralMonteCarlo: pair_action, prepare_interaction

min_image(x, L) = x - L * round(x / L)

# Largest pair action, and largest dd/(4σ) inside the table, over the links j → j+1 (j < M)
# of every particle pair.
function scan_links(s, U, L, rmax)
    r = positions(s)
    τ, λ = timestep(s), 0.5
    σ = 2λ * τ
    umax, stretch = -Inf, 0.0
    for p in 1:nparticles(s), q in (p + 1):nparticles(s), j in 1:(nslices(s) - 1)
        a = min_image.(r[:, j, p] .- r[:, j, q], L)
        b = min_image.(r[:, j + 1, p] .- r[:, j + 1, q], L)
        rr, rr′, dd = sum(abs2, a), sum(abs2, b), sum(abs2, a .- b)
        umax = max(umax, pair_action(U, rr, rr′, dd, τ, λ))
        max(rr, rr′) <= rmax^2 && (stretch = max(stretch, dd / (4σ)))
    end
    return umax, stretch
end

@testset "Worm moves on the contact gas: no link has a positive pair action" begin
    N, M, β, L, rmax = 8, 20, 2.0, 16.0, 3.0
    U = prepare_interaction(ContactInteraction(1.0; rmax, ngrid = 32), 2, β / M, 0.5)
    s = System(HarmonicTrap(1.0), U; N, M, β, L, seed = 19, initial_extent = 3.0)
    moves = (Displace(1.0), Reshape(5), OpenClose(5; sector_weight = 0.03), AdvanceRecede(5), Swap(5))
    thermalise!(s, moves; steps = 20_000)
    umax, stretch = -Inf, 0.0
    for _ in 1:20
        measure!(s, moves, (); steps = 15_000)
        u, st = scan_links(s, U, L, rmax)
        umax, stretch = max(umax, u), max(stretch, st)
    end
    @test umax <= 0
    @test stretch > 20      # the chain visits links far beyond the ordinary dd ≈ 4σ
end
