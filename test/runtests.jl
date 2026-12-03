# Ordinary suite. The gates in quality/ run separately (`make quality`), trim/ holds the calls
# the trim check records (`make trim`), and helpers/ shared code that the test files include themselves.
using ParallelTestRunner
using PIMC

testsuite = find_tests(@__DIR__)
filter!(((name, _),) -> !any(dir -> startswith(name, dir), ("helpers/", "quality/", "trim/")), testsuite)

runtests(PIMC, ARGS; testsuite)
