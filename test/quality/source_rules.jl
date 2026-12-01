# House rules of AGENTS.md that a syntax walk over src/ can decide: no `Union`, `Symbol`,
# `Nothing` or `missing`, and no symbol literals except as field names (absence and options
# are types or enums); every random draw takes an explicit generator and the global one is
# never named; no printing or logging, no @fastmath; global constants are plain literals;
# `export` and `public` appear only in src/PIMC.jl.
using Test
include(joinpath(@__DIR__, "..", "helpers", "source.jl"))

const FORBIDDEN_NAMES = (:Union, :Symbol, :Nothing, :Missing, :missing, :default_rng, :GLOBAL_RNG, :TaskLocalRNG)
const FORBIDDEN_CALLS = (:print, :println, :display, :printstyled, :show)
const FORBIDDEN_MACROS = Symbol.(("@fastmath", "@show", "@printf", "@info", "@debug", "@warn", "@error", "@logmsg", "@time"))
const RANDOM_CALLS = (:rand, :randn, :randexp, :rand!, :randn!, :randexp!, :shuffle, :shuffle!, :randperm, :randsubseq)

# The unqualified name of `name` or `Module.name`.
bare(x) = x isa Expr && x.head === :. && x.args[end] isa QuoteNode ? x.args[end].value : x

# Expressions that may be the generator argument of a random draw.
is_rng(x) = x === :rng || x == :(s.rng) || x == :(RandomDevice())

# A short-form method definition `f(x) = …`, possibly with `where` or a return type.
is_method(lhs) = lhs isa Expr && (lhs.head in (:call, :where) || (lhs.head === :(::) && is_method(lhs.args[1])))
is_doc(ex::Expr) = ex.head === :macrocall && ex.args[1] == GlobalRef(Core, Symbol("@doc"))
is_literal(x) = x isa Number || x isa String

function violations(ex, file::String, out::Vector{String}, line::Int = 0, toplevel::Bool = true)
    report(msg) = push!(out, "$file:$line $msg")
    if ex isa Symbol
        ex in FORBIDDEN_NAMES && report("uses `$ex`")
        return
    elseif ex isa QuoteNode
        ex.value isa Symbol && report("uses the symbol literal :$(ex.value)")
        return
    elseif !(ex isa Expr)
        return
    end
    args = ex.args
    if ex.head === :.
        # field access and qualified names: `x.field`, `Base.name`
        if length(args) == 2 && args[2] isa QuoteNode
            args[2].value in FORBIDDEN_NAMES && report("uses `$(args[2].value)`")
            args = args[1:1]
        end
    elseif ex.head === :macrocall
        bare(args[1]) in FORBIDDEN_MACROS && report("uses $(bare(args[1]))")
        args[1] isa Expr && (args = args[2:end])
    elseif ex.head === :call
        f = bare(args[1])
        f in FORBIDDEN_CALLS && report("calls $f")
        f in RANDOM_CALLS && !(length(args) >= 2 && is_rng(args[2])) && report("calls $f without an explicit generator")
    elseif ex.head === :global
        report("declares a global")
    elseif ex.head in (:export, :public) && file != "PIMC.jl"
        report("declares $(ex.head) names outside src/PIMC.jl")
    elseif toplevel && ex.head === :(=) && !is_method(args[1])
        report("assigns a non-constant global")
    elseif toplevel && ex.head === :const
        is_literal(args[1].args[2]) || report("binds a global constant to a non-literal value")
    end
    inner = toplevel && (ex.head in (:toplevel, :module, :block) || is_doc(ex))
    for a in args
        a isa LineNumberNode ? (line = a.line) : violations(a, file, out, line, inner)
    end
    return
end

@testset "source rules" begin
    files = source_files()
    @test length(files) >= 8
    for file in files
        out = String[]
        violations(parse_source(file), file, out)
        @testset "$file" begin
            isempty(out) || foreach(println, out)
            @test isempty(out)
        end
    end
end
