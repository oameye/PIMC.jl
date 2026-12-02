# Gate 3: no runtime dispatch or inference failure on the Monte Carlo path. Every workload
# is analysed through its public entry points: construction, thermalise!, run! and each
# measurement. Reports are allowed only at the call sites listed in exemptions.jl.
using PIMC, JET, Test
using PIMC: measure!
include(joinpath(@__DIR__, "..", "..", "workloads", "workloads.jl"))
include(joinpath(@__DIR__, "exemptions.jl"))

innermost(report) = (basename(string(report.vst[end].file)), string(report.vst[end].linfo.def.name))
exempt(key, entry) = key == (entry[1], entry[2])

const used = falses(length(EXEMPTIONS))

function check(label, f, argtypes)
    for analysis in (JET.report_opt, JET.report_call)
        reports = JET.get_reports(analysis(f, argtypes; target_modules = (PIMC,)))
        unexpected = filter(reports) do r
            i = findfirst(e -> exempt(innermost(r), e), EXEMPTIONS)
            i === nothing || (used[i] = true)
            i === nothing
        end
        isempty(unexpected) || foreach(r -> (println(label, " (", analysis, "):"); show(stdout, r)), unexpected)
        @test isempty(unexpected)
    end
    return nothing
end

@testset "inference: $name" for (name, build) in pairs(WORKLOADS)
    s, moves, measurements = build()
    check("$name build", build, ())
    check("$name thermalise!", thermalise!, typeof.((s, moves, 10)))
    check("$name run!", run!, typeof.((s, moves, 10, measurements)))
    for m in measurements
        check("$name measure! $(typeof(m))", measure!, (typeof(m), typeof(s)))
        hasmethod(estimate, Tuple{typeof(m)}) && check("$name estimate $(typeof(m))", estimate, (typeof(m),))
    end
end

@testset "exemptions are live" begin
    for (entry, u) in zip(EXEMPTIONS, used)
        u || @warn "stale exemption" entry
        @test u
    end
end
