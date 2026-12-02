# The include order of src/PIMC.jl is the dependency order: a file may use names defined in
# itself or in files included before it, never in files included after it. A name belongs to
# the file that declares it (`function f end`) or, without a declaration, to the first file
# defining a method, type, constant, enum or macro for it; no earlier file may define a
# method for a declared function. Files listed in INDEPENDENT may not use each other's names
# in either direction. The module map in docs/architecture/README.md lists every exported or
# public name under the file that owns it.
using Test
include(joinpath(@__DIR__, "..", "helpers", "source.jl"))

const INDEPENDENT = [("moves.jl", "measurements.jl")]
const MAP = joinpath(@__DIR__, "..", "..", "docs", "architecture", "README.md")

# Names declared by `export` and `public` statements in src/PIMC.jl (source_rules.jl forbids
# them in every other file).
function public_names!(names::Set{Symbol}, ex)
    ex isa Expr || return names
    ex.head in (:export, :public) && return union!(names, ex.args)
    # the module sits inside its docstring's macro call
    ex.head in (:toplevel, :macrocall, :module, :block) && foreach(a -> public_names!(names, a), ex.args)
    return names
end
public_names() = public_names!(Set{Symbol}(), parse_source("PIMC.jl"))

# Rows of the module map table: file => names in its public-surface column.
function module_map()
    rows = Dict{String, Set{Symbol}}()
    for m in eachmatch(r"^\| `([\w.]+\.jl)` \|[^|]*\|([^|]*)\|$"m, read(MAP, String))
        rows[m.captures[1]] = Set(Symbol(x.captures[1]) for x in eachmatch(r"`([^`]+)`", m.captures[2]))
    end
    return rows
end

# The function name of a definition's signature, through `where`, return types and type
# parameters. Methods of other modules' functions (`Base.f`) and callable objects define no name.
function defined_name(sig)
    sig isa Symbol && return sig
    sig isa Expr || return nothing
    sig.head in (:where, :curly) && return defined_name(sig.args[1])
    sig.head === :(::) && length(sig.args) == 2 && return defined_name(sig.args[1])   # f(x)::T
    if sig.head === :call
        callee = sig.args[1]
        callee isa Expr && callee.head === :(::) && return nothing   # (obj::T)(x)
        return defined_name(callee)
    end
    return nothing
end

is_short_method(ex) = ex.head === :(=) && ex.args[1] isa Expr && ex.args[1].head in (:call, :where, :(::)) &&
    defined_name(ex.args[1]) !== nothing

# File-level definitions: (name, declared) pairs, where `declared` marks `function f end`.
function definitions!(defs::Vector{Tuple{Symbol, Bool}}, ex)
    ex isa Expr || return defs
    if ex.head === :macrocall && ex.args[1] === Symbol("@enumx")
        n = ex.args[3]
        push!(defs, (n isa Expr ? n.args[1] : n, false))
    elseif ex.head === :macro
        push!(defs, (Symbol("@", ex.args[1].args[1]), false))
    elseif ex.head === :function && length(ex.args) == 1 && ex.args[1] isa Symbol
        push!(defs, (ex.args[1], true))
    elseif ex.head in (:function, :struct, :abstract)
        sig = ex.head === :struct ? ex.args[2] : ex.args[1]
        sig isa Expr && sig.head === :<: && (sig = sig.args[1])
        n = defined_name(sig)
        n === nothing || push!(defs, (n, false))
    elseif is_short_method(ex)
        push!(defs, (defined_name(ex.args[1]), false))
    elseif ex.head === :const
        push!(defs, (ex.args[1].args[1], false))
    elseif ex.head in (:toplevel, :block, :macrocall, :if, :elseif, :let)
        # top-level forms, docstring wrappers and conditional definitions; bodies of
        # functions and structs hold no file-level definitions
        foreach(a -> definitions!(defs, a), ex.args)
    end
    return defs
end

# Names a binding form introduces locally: `x`, `x::T`, `x = default`, `(a, b)`, `x...`.
function bound!(names::Set{Symbol}, ex)
    if ex isa Symbol
        push!(names, ex)
    elseif ex isa Expr
        if ex.head in (:(::), :kw, :(=), :...) && !isempty(ex.args)
            ex.head === :(::) && length(ex.args) == 1 && return names   # ::T, anonymous
            bound!(names, ex.args[1])
        elseif ex.head in (:tuple, :parameters)
            foreach(a -> bound!(names, a), ex.args)
        end
    end
    return names
end

# Local bindings of a file: arguments of every method, anonymous function and do block,
# loop and assignment targets, and struct field names.
function locals!(names::Set{Symbol}, ex)
    ex isa Expr || return names
    if ex.head in (:function, :(=)) && ex.args[1] isa Expr && defined_name(ex.args[1]) !== nothing
        sig = ex.args[1]
        while sig isa Expr && sig.head in (:where, :(::)) && sig.args[1] isa Expr
            sig = sig.args[1]
        end
        sig isa Expr && sig.head === :call && foreach(a -> bound!(names, a), sig.args[2:end])
    elseif ex.head === :(=)
        bound!(names, ex.args[1])
    elseif ex.head === :->
        bound!(names, ex.args[1])
    elseif ex.head === :struct
        for f in ex.args[3].args
            f isa Expr && f.head === :const && (f = f.args[1])
            f isa LineNumberNode || f isa String || bound!(names, f)
        end
        return names
    end
    foreach(a -> locals!(names, a), ex.args)
    return names
end

function uses!(names::Set{Symbol}, ex)
    if ex isa Symbol
        push!(names, ex)
    elseif ex isa Expr
        if ex.head === :. && length(ex.args) == 2 && ex.args[2] isa QuoteNode
            # `PIMC.f` uses f; `x.field` and `Base.f` use only their left side
            ex.args[1] === :PIMC && push!(names, ex.args[2].value)
            return uses!(names, ex.args[1])
        end
        foreach(a -> uses!(names, a), ex.args)
    end
    return names
end

@testset "source files depend only on earlier files" begin
    files = includes()
    @test length(files) >= 8
    index = Dict(f => i for (i, f) in enumerate(files))
    parsed = [parse_source(f) for f in files]
    defs = [definitions!(Tuple{Symbol, Bool}[], ex) for ex in parsed]

    owner = Dict{Symbol, Int}()
    for (i, d) in enumerate(defs), (n, declared) in d
        declared && (owner[n] = i)
    end
    early = String[]
    for (i, d) in enumerate(defs), (n, _) in d
        k = get!(owner, n, i)
        k > i && push!(early, "$(files[i]) defines a method of $n, declared in the later $(files[k])")
    end
    @test length(owner) > 50
    @testset "no method before its declaration" begin
        foreach(println, early)
        @test isempty(early)
    end

    used = [setdiff(uses!(Set{Symbol}(), ex), locals!(Set{Symbol}(), ex)) for ex in parsed]
    for (i, file) in enumerate(files)
        later = sort!([string(n) for n in used[i] if get(owner, n, 0) > i])
        @testset "$file" begin
            isempty(later) || println(file, " uses names from later files: ", join(later, ", "))
            @test isempty(later)
        end
    end
    @testset "module map lists every public name under its owner" begin
        rows, public = module_map(), public_names()
        @test length(public) > 30
        @test Set(keys(rows)) == Set(files)
        listed = reduce(vcat, [collect(v) for v in values(rows)])
        @test allunique(listed)
        @test Set(listed) == public
        wrong = sort!(
            [
                "$n listed under $f, owned by $(get(files, get(owner, n, 0), "no file"))"
                    for (f, ns) in rows for n in ns if get(owner, n, 0) != index[f]
            ]
        )
        foreach(println, wrong)
        @test isempty(wrong)
    end
    for (a, b) in INDEPENDENT
        i, j = index[a], index[b]
        crossing = sort!([string(n) for (x, y) in ((i, j), (j, i)) for n in used[x] if get(owner, n, 0) == y])
        @testset "$a and $b are independent" begin
            isempty(crossing) || println(a, " and ", b, " share names: ", join(crossing, ", "))
            @test isempty(crossing)
        end
    end
end
