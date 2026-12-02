# Ordinary suite. Static contracts in quality/ and strict/ run separately (`make quality`,
# `make strict`); helpers/ holds shared code that the test files include themselves.
using ParallelTestRunner
using PIMC
using Test: @testset

testsuite = find_tests(@__DIR__)
filter!(((name, _),) -> !any(dir -> startswith(name, dir), ("helpers/", "quality/", "strict/")), testsuite)

if Base.JLOptions().trace_dispatch != C_NULL
    # TrimTrace records calls with --trace-dispatch, which ParallelTestRunner's worker
    # processes do not inherit. Run the same files serially in this process instead,
    # each in its own module as ParallelTestRunner would.
    @testset "PIMC (in-process, tracing dispatch)" begin
        for name in sort!(collect(keys(testsuite)))
            sandbox = Module(Symbol(name))
            Core.eval(sandbox, :(include(path) = Base.include($sandbox, path)))
            Core.eval(sandbox, testsuite[name])
        end
    end
else
    runtests(PIMC, ARGS; testsuite)
end
