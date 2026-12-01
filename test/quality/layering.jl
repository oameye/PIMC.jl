# The include order of src/PIMC.jl is the dependency order: a file may use names defined in
# itself or in files included before it, never in files included after it. Each name belongs
# to the first file that defines a method, type, constant or enum for it.
using Test

const SRC = joinpath(@__DIR__, "..", "..", "src")

includes() = [m.captures[1] for m in eachmatch(r"^include\(\"(.+)\"\)"m, read(joinpath(SRC, "PIMC.jl"), String))]

parsefile(file) = Meta.parseall(read(joinpath(SRC, file), String); filename = file)

# The function name of a definition's signature, through `where`, return types and qualification.
function defined_name(sig)
    sig isa Symbol && return sig
    sig isa Expr || return nothing
    sig.head in (:where, :(::)) && return defined_name(sig.args[1])
    sig.head === :call && return defined_name(sig.args[1])
    sig.head === :curly && return defined_name(sig.args[1])
    sig.head === :. && sig.args[end] isa QuoteNode && return nothing   # Base.f: extends another module
    return nothing
end

function definitions!(names::Set{Symbol}, ex)
    ex isa Expr || return names
    if ex.head === :macrocall && ex.args[1] === Symbol("@enumx")
        n = ex.args[3]
        push!(names, n isa Expr ? n.args[1] : n)
    elseif ex.head in (:function, :struct, :abstract)
        sig = ex.head === :struct ? ex.args[2] : ex.args[1]
        sig isa Expr && sig.head === :<: && (sig = sig.args[1])
        n = defined_name(sig)
        n === nothing || push!(names, n)
    elseif ex.head === :(=) && ex.args[1] isa Expr && ex.args[1].head in (:call, :where, :(::))
        n = defined_name(ex.args[1])
        n === nothing || push!(names, n)
    elseif ex.head === :const
        push!(names, ex.args[1].args[1])
    elseif ex.head in (:toplevel, :block, :macrocall)
        # top-level forms and docstring wrappers; bodies of functions and structs hold no
        # file-level definitions
        foreach(a -> definitions!(names, a), ex.args)
    end
    return names
end

function uses!(names::Set{Symbol}, ex)
    if ex isa Symbol
        push!(names, ex)
    elseif ex isa Expr
        ex.head === :. && length(ex.args) == 2 && ex.args[2] isa QuoteNode && return uses!(names, ex.args[1])
        foreach(a -> uses!(names, a), ex.args)
    end
    return names
end

@testset "source files depend only on earlier files" begin
    files = includes()
    @test length(files) >= 8
    owner = Dict{Symbol, Int}()
    for (i, file) in enumerate(files), n in definitions!(Set{Symbol}(), parsefile(file))
        get!(owner, n, i)
    end
    @test length(owner) > 50
    for (i, file) in enumerate(files)
        later = sort!([string(n) for n in uses!(Set{Symbol}(), parsefile(file)) if get(owner, n, 0) > i])
        @testset "$file" begin
            isempty(later) || println(file, " uses names from later files: ", join(later, ", "))
            @test isempty(later)
        end
    end
end
