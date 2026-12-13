# Figure "ground_state_density" of arXiv:2406.03959 (Ch. 5): the density of N = 5 ideal bosons
# in the two-dimensional unit trap at T = 0.03 with J = 500 beads, 10⁵ measurements, and a
# Gaussian fit a e^{-b x²} to it (thesis: a = 0.5662 ± 0.0031, b = 1.0043 ± 0.0073 at 95 %,
# against the ground-state values π^{-1/2} and 1). The fitted density is the marginal of the
# normalised density along x. The fit is weighted by the error of each bin and integrates the
# Gaussian over the bin; the error of a and b is that of the covariance of the weighted fit at
# 95 %, and the spread over eight seeds is reported beside it. The exact finite-J values follow
# from the bead-averaged ⟨x²⟩ of the primitive ring, a Gaussian with b = 1/(2⟨x²⟩), a = √(b/π).
# Run: julia --project=examples examples/thesis_ground_state_density.jl [collect]
using PIMC
include("thesis_common.jl")
include("thesis_exact.jl")

const N, M, T = 5, 500, 0.03
const L, NBINS = 12.0, 120
const THERMALISATION = 10^5
const STEPS = 20 * 10^5       # 10⁵ measurements, one every 20 steps
const SEEDS = 1:8
const TASKS = [(; seed) for seed in SEEDS]

"""Weighted least-squares fit of a e^{-b x²} (bin-integrated by Simpson's rule) to `y ± σ` at `x` with bin width `Δ`: `(a, b)` and their covariance."""
function gauss_fit(x, y, σ, Δ)
    model(p, xi) = (p[1] / 6) * (exp(-p[2] * (xi - Δ / 2)^2) + 4exp(-p[2] * xi^2) + exp(-p[2] * (xi + Δ / 2)^2))
    keep = findall(σ .> 0)
    function jacobian(p)
        J = zeros(length(keep), 2)
        for (row, i) in enumerate(keep), c in 1:2
            q = copy(p)
            q[c] += 1.0e-6
            J[row, c] = (model(q, x[i]) - model(p, x[i])) / (1.0e-6 * σ[i])
        end
        return J
    end
    p = [0.56, 1.0]
    for _ in 1:50
        r = [(y[i] - model(p, x[i])) / σ[i] for i in keep]
        J = jacobian(p)
        δ = (J' * J) \ (J' * r)
        p .+= δ
        maximum(abs, δ) < 1.0e-10 && break
    end
    J = jacobian(p)
    return p, inv(J' * J)
end

function run_task(k, (; seed))
    s = System(HarmonicTrap(1.0); N, M, β = 1 / T, L, dim = 2, λ = 0.5, seed = 4000 + seed)
    moves = canonical_moves(s)
    d = Density(s; nbins = NBINS)
    thermalise!(s, moves; steps = THERMALISATION)
    measure!(s, moves, (d,); steps = STEPS, every = 20)
    x, mean, error = distribution(d)
    Δ = step(x)
    marginal = vec(sum(reshape(mean ./ N, NBINS, NBINS); dims = 2)) .* Δ                 # x fastest: sum over y
    marginal_error = sqrt.(vec(sum(reshape((error ./ N) .^ 2, NBINS, NBINS); dims = 2))) .* Δ   # bins taken independent
    p, C = gauss_fit(collect(x), marginal, marginal_error, Δ)
    b_exact = 1 / (2 * ring_x2(M, 1 / (T * M)))
    values = [seed, p[1], 1.96 * sqrt(C[1, 1]), p[2], 1.96 * sqrt(C[2, 2]), sqrt(b_exact / π), b_exact]
    save_row("ground_state_density", k, ["seed", "a", "a_error95", "b", "b_error95", "a_finite_J", "b_finite_J"], map(sig, values))
    mkpath(RUNS)
    writedlm(joinpath(RUNS, "ground_state_density_profile_$k.csv"), hcat(collect(x), marginal, marginal_error), ',')
    return nothing
end

# the profile the figure shows: the marginal and its error, averaged over the seeds
function collect_profile()
    files = filter(f -> occursin(r"^ground_state_density_profile_\d+\.csv$", f), readdir(RUNS))
    P = sum(readdlm(joinpath(RUNS, f), ',') for f in files) ./ length(files)
    P[:, 3] ./= sqrt(length(files))
    mkpath(DATA)
    writedlm(joinpath(DATA, "ground_state_density_profile.csv"), sig.(P; digits = 5), ',')
    return nothing
end

collect_only() || foreach(((k, t),) -> run_task(k, t), my_tasks(TASKS))
if collect_only() || get(ENV, "SGE_TASK_ID", "undefined") == "undefined"
    collect_rows("ground_state_density")
    collect_profile()
end
