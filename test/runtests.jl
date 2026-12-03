# Ordinary suite. The gates in quality/ run separately (`make quality`), trim/ holds the calls
# the trim check records (`make trim`), and helpers/ shared code that the test files include themselves.
#
# The workers record the pull of every comparison with an exact value in one directory, and
# the pulls of all files are tested together once the files have passed
# (docs/architecture/decisions/0036-combined-pull-test.md).
using ParallelTestRunner
using PIMC
include(joinpath(@__DIR__, "helpers", "calibration.jl"))

testsuite = find_tests(@__DIR__)
filter!(((name, _),) -> !any(dir -> startswith(name, dir), ("helpers/", "quality/", "trim/")), testsuite)

pull_records = mktempdir()
runtests(PIMC, ARGS; testsuite, env = ["PIMC_TEST_PULLS" => pull_records])
test_recorded_pulls(pull_records)
