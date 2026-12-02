# House rules of AGENTS.md that a syntax walk over src/ can decide: no `Union`, `Symbol`,
# `Nothing` or `missing`, and no symbol literals except as field names (absence and options
# are types or enums); every random draw takes an explicit generator and the global one is
# never named; no printing or logging, no @fastmath; global constants are plain literals;
# `export` and `public` appear only in src/PIMC.jl; only src/system.jl writes the
# configuration fields of a System (ADR 0005); every `@inbounds` carries a `# bounds:`
# justification.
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

# The configuration of a System, written only by the mutators in system.jl.
const CONFIGURATION = (:r, :pot, :radius, :next, :worm)
const ASSIGNMENTS = Symbol.(("=", ".=", "+=", "-=", "*=", "/=", ".+=", ".-=", ".*=", "./="))
is_field(x) = x isa Expr && x.head === :. && length(x.args) == 2 && x.args[2] isa QuoteNode && x.args[2].value in CONFIGURATION
# `x.r`, `x.r[...]`, `view(x.r, ...)` or `@view x.r[...]`.
configuration_target(x) = x isa Expr && (
    is_field(x) || (x.head === :ref && configuration_target(x.args[1])) ||
        (x.head === :call && x.args[1] === :view && configuration_target(x.args[2])) ||
        (x.head === :macrocall && bare(x.args[1]) === Symbol("@view") && configuration_target(x.args[end]))
)
elements(x) = x isa Expr && x.head === :tuple ? x.args : (x,)
# `(; r, pot) = s` binds the fields of that name.
destructures_configuration(x) = any(e -> e isa Expr && e.head === :parameters && any(in(CONFIGURATION), e.args), elements(x))
# An assignment to a configuration target (tuple swaps included), a binding that aliases a
# configuration field (`r = s.r`, `(; r) = s`), or a mutating `!` call that receives a
# configuration target.
function writes_configuration(ex::Expr)
    if ex.head in ASSIGNMENTS
        any(configuration_target, elements(ex.args[1])) && return true
        return ex.head === :(=) && (any(is_field, elements(ex.args[2])) || destructures_configuration(ex.args[1]))
    end
    ex.head === :call || return false
    f = bare(ex.args[1])
    return f isa Symbol && endswith(string(f), "!") && any(configuration_target, ex.args[2:end])
end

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
    file != "system.jl" && writes_configuration(ex) && report("writes the configuration of a System outside src/system.jl")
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

# `@inbounds` removes the index check, so an out-of-range index reads or writes the wrong
# memory silently. Each use states why its indices are in range: a `# bounds:` comment on
# the same line or in the comment block directly above. Comments are not in the syntax tree,
# so this reads text.
function unjustified_inbounds!(out::Vector{String}, file::String)
    lines = readlines(joinpath(SRC, file))
    for (i, line) in enumerate(lines)
        occursin("@inbounds", first(split(line, '#'; limit = 2))) || continue
        justified = occursin("# bounds:", line)
        k = i - 1
        while !justified && k >= 1 && startswith(lstrip(lines[k]), '#')
            justified = occursin("# bounds:", lines[k])
            k -= 1
        end
        justified || push!(out, "$file:$i uses @inbounds without a `# bounds:` justification")
    end
    return out
end

@testset "source rules" begin
    files = source_files()
    @test length(files) >= 8
    for file in files
        out = String[]
        violations(parse_source(file), file, out)
        unjustified_inbounds!(out, file)
        @testset "$file" begin
            isempty(out) || foreach(println, out)
            @test isempty(out)
        end
    end
end
