# The ordinary tests, the strict gates, the workloads, the examples and the benchmarks use the
# public API alone: every name they import from PIMC or access as `PIMC.name` is exported or
# declared `public`. (Field reads need types and are held by review.) The static contracts in
# test/quality/ inspect internals by design and are exempt.
using PIMC, Test

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const DIRS = ("test", "workloads", "examples", "benchmark")

client_files() = sort!(
    [
        relpath(joinpath(dir, f), ROOT) for d in DIRS for (dir, _, fs) in walkdir(joinpath(ROOT, d))
            for f in fs if endswith(f, ".jl") && !startswith(relpath(dir, ROOT), joinpath("test", "quality"))
    ]
)

# The imported name of an import item, before any `as` alias.
unaliased(item) = item isa Expr && item.head === :as ? item.args[1] : item

# Names a file takes from PIMC: `using PIMC: a, b as c`, `import PIMC: a`, `import PIMC.a`,
# `PIMC.a`.
function pimc_names!(names::Vector{Symbol}, ex)
    ex isa Expr || return names
    if ex.head in (:using, :import)
        for clause in ex.args
            if clause isa Expr && clause.head === :(:)
                clause.args[1] == Expr(:., :PIMC) || continue
                foreach(i -> push!(names, unaliased(i).args[end]), clause.args[2:end])
            else
                path = unaliased(clause)   # `import PIMC.a`; plain `using PIMC` names nothing
                path isa Expr && length(path.args) >= 2 && path.args[1] === :PIMC && push!(names, path.args[2])
            end
        end
        return names
    elseif ex.head === :. && length(ex.args) == 2 && ex.args[1] === :PIMC && ex.args[2] isa QuoteNode
        push!(names, ex.args[2].value)
        return names
    end
    foreach(a -> pimc_names!(names, a), ex.args)
    return names
end

@testset "clients use the public API" begin
    files = client_files()
    @test length(files) > 20
    for file in files
        names = pimc_names!(Symbol[], Meta.parseall(read(joinpath(ROOT, file), String); filename = file))
        private = sort!(unique([n for n in names if !Base.ispublic(PIMC, n)]))
        @testset "$file" begin
            isempty(private) || println(file, " uses non-public names: ", join(private, ", "))
            @test isempty(private)
        end
    end
end
