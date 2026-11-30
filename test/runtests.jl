using ParallelTestRunner
using PIMC

testsuite = find_tests(@__DIR__)
delete!(testsuite, "testutils")

runtests(PIMC, ARGS; testsuite, init_code = :(include($(joinpath(@__DIR__, "testutils.jl")))))
