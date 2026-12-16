# Ordinary suite. The gates in quality/ run separately (`make quality`), trim/ holds the calls
# the trim check records (`make trim`), gpu/ holds the exhaustive GPU-kernel tests (`make test-gpu`,
# opt-in via `PIMC_GPU_TESTS=1` or explicit `gpu/...` test args), and helpers/ shared code that the
# test files include themselves.
#
# The workers record the pull of every comparison with an exact value in one directory, and
# the pulls of all files are tested together once the files have passed
# (docs/architecture/decisions/0036-combined-pull-test.md).
using ParallelTestRunner
using PathIntegralMonteCarlo
include(joinpath(@__DIR__, "helpers", "calibration.jl"))

testsuite = find_tests(@__DIR__)
include_gpu = get(ENV, "PIMC_GPU_TESTS", "0") == "1" || any(a -> startswith(a, "gpu"), ARGS)
excluded = include_gpu ? ("helpers/", "quality/", "trim/") : ("helpers/", "quality/", "trim/", "gpu/")
filter!(((name, _),) -> !any(dir -> startswith(name, dir), excluded), testsuite)

pull_records = mktempdir()
runtests(PathIntegralMonteCarlo, ARGS; testsuite, exeflags = ["-O1"], env = ["PIMC_TEST_PULLS" => pull_records])
test_recorded_pulls(pull_records)
