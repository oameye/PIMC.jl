# Check a candidate PIMC code's measurements against the versioned exact finite-M reference
# dataset (`v1.tsv`, #14 flagship 1) using the ADR 0036 combined pull test from
# `test/helpers/calibration.jl`.
#
# Usage:
#   julia --project=. benchmark/reference_dataset/check.jl <results.tsv> [v1.tsv] [nσ]
#
# Where `<results.tsv>` is tab-separated with a header row and columns:
#   id  mean  error
# (lines starting with `#` are ignored).
#
# Run `--self-check` to execute a quick built-in PathIntegralMonteCarlo.jl spot check against 6 entries of `v1.tsv`:
#   julia --project=. benchmark/reference_dataset/check.jl --self-check
using PathIntegralMonteCarlo, Test
include(joinpath(@__DIR__, "..", "..", "test", "helpers", "calibration.jl"))

function load_references(path::AbstractString)
    refs = Dict{String, NamedTuple{(:system, :observable, :exact, :precision), Tuple{String, String, Float64, String}}}()
    schema = 0
    header_seen = false
    for line in eachline(path)
        s = strip(line)
        isempty(s) && continue
        if startswith(s, "#")
            m = match(r"schema_version=(\d+)", s)
            m !== nothing && (schema = parse(Int, m.captures[1]))
            continue
        end
        if !header_seen
            header_seen = true
            continue
        end
        cols = split(s, '\t')
        length(cols) >= 16 || error("malformed reference row: $s")
        refs[cols[1]] = (system = cols[2], observable = cols[14], exact = parse(Float64, cols[15]), precision = cols[16])
    end
    schema == 1 || error("unsupported schema_version=$schema in $path (expected 1)")
    return refs
end

function load_results(path::AbstractString)
    rows = NamedTuple{(:id, :mean, :error), Tuple{String, Float64, Float64}}[]
    header_seen = false
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s, "#")) && continue
        if !header_seen && startswith(lowercase(s), "id\t")
            header_seen = true
            continue
        end
        cols = split(s, '\t')
        length(cols) >= 3 || error("malformed result row (expected id, mean, error): $s")
        push!(rows, (id = cols[1], mean = parse(Float64, cols[2]), error = parse(Float64, cols[3])))
    end
    return rows
end

function check_results(refs, results; nσ::Float64 = 4.0)
    isempty(results) && error("no results to check")
    z = Float64[]
    max_abs_z = 0.0
    failed = String[]
    for r in results
        haskey(refs, r.id) || error("unknown reference id: $(r.id)")
        r.error > 0 || error("non-positive error bar for $(r.id): $(r.error)")
        ref = refs[r.id]
        pull = (r.mean - ref.exact) / r.error
        push!(z, pull)
        max_abs_z = max(max_abs_z, abs(pull))
        if abs(pull) >= nσ
            push!(failed, "$(r.id): z = $(round(pull; digits = 3)) (mean=$(r.mean), exact=$(ref.exact), err=$(r.error))")
        end
    end
    lo, hi = variance_interval(length(z))
    pv, pm = pull_variance(z), pull_mean(z)
    ok_single = isempty(failed)
    ok_cal = calibrated(z)
    ok_unbiased = unbiased(z)
    ok_unique = allunique(z)
    println("Checked ", length(z), " reference entries against schema v1:")
    println("  max |z|       = ", round(max_abs_z; digits = 3), " (threshold ", nσ, ") -> ", ok_single ? "PASS" : "FAIL")
    println("  mean pull     = ", round(pm; digits = 3), " -> ", ok_unbiased ? "PASS" : "FAIL")
    println("  pull variance = ", round(pv; digits = 3), " in [", round(lo; digits = 3), ", ", round(hi; digits = 3), "] -> ", ok_cal ? "PASS" : "FAIL")
    println("  unique pulls  = ", ok_unique ? "PASS" : "FAIL")
    for f in failed
        println("  FAILED: ", f)
    end
    return ok_single && ok_cal && ok_unbiased && ok_unique
end

function run_self_check(ref_path::AbstractString)
    refs = load_references(ref_path)
    results = NamedTuple{(:id, :mean, :error), Tuple{String, Float64, Float64}}[]
    cases = [
        ("ideal_trap_1d_N3_M12_energy", () -> System(HarmonicTrap(1.0); N = 3, M = 12, β = 1.5, L = 16.0, dim = 1, seed = 101)),
        ("harmonic_pair_2d_N2_M10_k2.0_energy", () -> System(HarmonicTrap(1.0), HarmonicInteraction(2.0); N = 2, M = 10, β = 1.0, L = 16.0, dim = 2, seed = 102, initial_extent = 2.0)),
        ("free_box_2d_N4_L3.0_energy", () -> System(NoPotential(); N = 4, M = 16, β = 2.0, L = 3.0, dim = 2, seed = 103)),
        ("ti_harmonic_pair_2d_N2_M8_k1.5_energy", () -> System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, dim = 2, action = TakahashiImada(), seed = 104, initial_extent = 2.0)),
        ("chin_harmonic_pair_2d_N2_M8_a0.0_k1.5_energy", () -> System(HarmonicTrap(1.0), HarmonicInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, dim = 2, action = Chin(; α = 0.0), seed = 105, initial_extent = 2.0)),
        ("calogero_trap_2d_N2_M8_g1.5_energy", () -> System(HarmonicTrap(1.0), InverseSquareInteraction(1.5); N = 2, M = 8, β = 1.0, L = 16.0, dim = 2, seed = 106, initial_extent = 2.0)),
    ]
    for (id, build) in cases
        s = build()
        moves = canonical_moves(s)
        E = ThermodynamicEnergy(s)
        thermalise!(s, moves; steps = 50_000)
        measure!(s, moves, (E,); steps = 400_000, every = 10)
        e = estimate(E)
        push!(results, (id = id, mean = e.mean, error = e.error))
    end
    ok = check_results(refs, results)
    ok || exit(1)
    return nothing
end

function main()
    isempty(ARGS) && error("usage: check.jl <results.tsv> [v1.tsv] [nσ] | check.jl --self-check")
    if ARGS[1] == "--self-check"
        ref_path = length(ARGS) >= 2 ? ARGS[2] : joinpath(@__DIR__, "v1.tsv")
        return run_self_check(ref_path)
    end
    res_path = ARGS[1]
    ref_path = length(ARGS) >= 2 ? ARGS[2] : joinpath(@__DIR__, "v1.tsv")
    nσ = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 4.0
    ok = check_results(load_references(ref_path), load_results(res_path); nσ)
    ok || exit(1)
    return nothing
end

main()
