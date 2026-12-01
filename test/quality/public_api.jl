# The ordinary tests, the strict gates, the workloads, the examples and the benchmarks use the
# public API alone: every name they import from PIMC or access as `PIMC.name` is exported or
# declared `public`, and no `x.name` names a field of a PIMC struct. The field check is
# syntactic and so conservative: a client that needs a NamedTuple or a foreign field of the
# same name uses another name. The static contracts in test/quality/ inspect internals by
# design and are exempt.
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

# Field names of every struct PIMC defines.
function package_fields()
    fields = Set{Symbol}()
    for n in names(PIMC; all = true)
        isdefined(PIMC, n) || continue
        x = getfield(PIMC, n)
        x isa Type || continue
        u = Base.unwrap_unionall(x)
        u isa DataType && parentmodule(u) === PIMC && isstructtype(u) && union!(fields, fieldnames(u))
    end
    return fields
end

# `x.name` accesses whose name is in `fields`; `PIMC.name` is a qualified name, not a field.
function field_reads!(found::Vector{Symbol}, ex, fields)
    ex isa Expr || return found
    if ex.head === :. && length(ex.args) == 2 && ex.args[2] isa QuoteNode && ex.args[1] !== :PIMC
        ex.args[2].value in fields && push!(found, ex.args[2].value)
    end
    foreach(a -> field_reads!(found, a, fields), ex.args)
    return found
end

@testset "clients use the public API" begin
    files = client_files()
    @test length(files) > 20
    fields = package_fields()
    @test :r in fields && :step in fields && :acc in fields
    for file in files
        ex = Meta.parseall(read(joinpath(ROOT, file), String); filename = file)
        private = sort!(unique([n for n in pimc_names!(Symbol[], ex) if !Base.ispublic(PIMC, n)]))
        reads = sort!(unique(field_reads!(Symbol[], ex, fields)))
        @testset "$file" begin
            isempty(private) || println(file, " uses non-public names: ", join(private, ", "))
            isempty(reads) || println(file, " reads fields of PIMC structs: ", join(reads, ", "))
            @test isempty(private)
            @test isempty(reads)
        end
    end
end
