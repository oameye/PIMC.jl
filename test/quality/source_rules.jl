# House rules of AGENTS.md that a syntax walk over src/ can decide:
# no `Union`, `Symbol`, `Nothing` or `missing` (absence and options are types or enums), every random draw
# takes an explicit generator, no printing, no @fastmath, and no mutable global state.
using Test

const SRC = joinpath(@__DIR__, "..", "..", "src")

# Expressions that may be the generator argument of rand/randn.
is_rng(x) = x === :rng || x == :(s.rng) || x == :(RandomDevice())

# A short-form method definition `f(x) = …`, possibly with `where` or a return type.
is_method(lhs) = lhs isa Expr && (lhs.head in (:call, :where) || (lhs.head === :(::) && is_method(lhs.args[1])))
is_doc(ex::Expr) = ex.head === :macrocall && ex.args[1] == GlobalRef(Core, Symbol("@doc"))

function violations(ex, file::String, out::Vector{String}, line::Int = 0, toplevel::Bool = true)
    if ex isa LineNumberNode
        return line
    elseif ex isa Symbol
        ex in (:Union, :Symbol, :Nothing, :Missing, :missing) && push!(out, "$file:$line uses `$ex`")
        return line
    elseif !(ex isa Expr)
        return line
    end
    if ex.head === :macrocall
        name = ex.args[1]
        name in (Symbol("@fastmath"), Symbol("@show"), Symbol("@printf"), Symbol("@info"), Symbol("@debug"), Symbol("@warn")) &&
            push!(out, "$file:$line uses $name")
    elseif ex.head === :call
        f = ex.args[1]
        f in (:print, :println, :display, :printstyled, :show) && push!(out, "$file:$line calls $f")
        if f in (:rand, :randn)
            (length(ex.args) >= 2 && is_rng(ex.args[2])) || push!(out, "$file:$line calls $f without an explicit generator")
        end
    elseif ex.head === :global
        push!(out, "$file:$line declares a global")
    elseif toplevel && ex.head === :(=) && !is_method(ex.args[1])
        push!(out, "$file:$line assigns a non-constant global")
    elseif toplevel && ex.head === :const
        rhs = ex.args[1].args[2]
        rhs isa Expr && rhs.head in (:vect, :call, :ref, :comprehension) &&
            push!(out, "$file:$line binds a constant to a mutable value")
    end
    inner = toplevel && (ex.head in (:toplevel, :module, :block) || is_doc(ex))
    for a in ex.args
        a isa LineNumberNode && (line = a.line)
        violations(a, file, out, line, inner)
    end
    return line
end

@testset "source rules" begin
    files = filter(endswith(".jl"), readdir(SRC))
    @test !isempty(files)
    for file in files
        out = String[]
        violations(Meta.parseall(read(joinpath(SRC, file), String); filename = file), file, out)
        @testset "$file" begin
            isempty(out) || foreach(println, out)
            @test isempty(out)
        end
    end
end
