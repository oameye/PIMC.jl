# Numerical kernels are decoupled from setup-only dependencies. QuadGK and SpecialFunctions
# tabulate the contact propagator at construction; no function reachable from the Monte Carlo
# entry points may use them.
#
# Reachability follows calls by name through every method body in src/, which
# over-approximates dispatch. Calls that do not appear by name (indexing, iteration,
# broadcasting, conversion, callable objects) reach methods of Base functions and callable
# structs, so all of those are treated as reachable. Qualified access to a setup-only module
# counts as a use. The house rules forbid `Function` fields, so no call goes through a stored
# function value.
using Test

const SRC = joinpath(@__DIR__, "..", "..", "src")
const SETUP_ONLY = (:QuadGK, :SpecialFunctions)
# The public entry points of a simulation, and the sampler kernels users may call directly.
const ROOTS = (:run!, :thermalise!, :measure!, :pair_action, :pair_action_derivative, :pair_virial, :potential, :virial, :levy_bridge!)
const IMPLICIT = :implicit_calls   # Base methods and callable objects

parsefile(path) = Meta.parseall(read(path, String); filename = path)

# The setup-only modules and every name imported from them.
function setup_names()
    names = Set{Symbol}(SETUP_ONLY)
    for m in eachmatch(r"^(?:using|import) (\w+)(?:: (.+))?$"m, read(joinpath(SRC, "PIMC.jl"), String))
        Symbol(m.captures[1]) in SETUP_ONLY || continue
        m.captures[2] === nothing && continue
        foreach(n -> push!(names, Symbol(strip(n))), split(m.captures[2], ","))
    end
    return names
end

# The graph node a method belongs to: its function name, or IMPLICIT for methods of Base
# functions and callable objects.
function node(sig)
    sig isa Symbol && return sig
    sig isa Expr || return nothing
    sig.head in (:where, :curly) && return node(sig.args[1])
    sig.head === :(::) && return length(sig.args) == 2 && sig.args[1] isa Expr && sig.args[1].head in (:call, :where) ?
        node(sig.args[1]) : IMPLICIT                       # f(x)::T, or the callable object in (obj::T)(x)
    sig.head === :call && return node(sig.args[1])
    sig.head === :. && return IMPLICIT                     # Base.f(...)
    return nothing
end

symbols!(acc, ex) = ex isa Symbol ? push!(acc, ex) : ex isa QuoteNode ? acc :
    ex isa Expr ? (foreach(a -> symbols!(acc, a), ex.args); acc) : acc

is_method_lhs(lhs) = lhs isa Expr && lhs.head in (:call, :where, :(::))

# Node => every symbol used in the bodies of its methods, inner constructors included.
function bodies!(graph::Dict{Symbol, Set{Symbol}}, ex)
    ex isa Expr || return graph
    if ex.head === :function && length(ex.args) == 2 || ex.head === :(=) && is_method_lhs(ex.args[1])
        n = node(ex.args[1])
        n isa Symbol && symbols!(get!(Set{Symbol}, graph, n), ex.args[2])
    elseif ex.head in (:toplevel, :block, :macrocall, :module, :struct, :if, :elseif, :let)
        foreach(a -> bodies!(graph, a), ex.args)
    end
    return graph
end

function reachable(graph, roots)
    seen, queue = Set{Symbol}(), collect(roots)
    while !isempty(queue)
        n = pop!(queue)
        n in seen && continue
        push!(seen, n)
        for m in get(graph, n, Set{Symbol}())
            haskey(graph, m) && push!(queue, m)
        end
    end
    return seen
end

@testset "hot path does not reach setup-only dependencies" begin
    setup = setup_names()
    @test :quadgk in setup && :besselj0 in setup && :SpecialFunctions in setup
    graph = Dict{Symbol, Set{Symbol}}()
    for f in readdir(SRC; join = true)
        endswith(f, ".jl") && bodies!(graph, parsefile(f))
    end
    @test all(r -> haskey(graph, r), ROOTS)
    seen = reachable(graph, (ROOTS..., IMPLICIT))
    @test :sweep! in seen && :attempt! in seen && :tune! in seen && :check_measurement in seen
    reached = sort!([string(n) for n in setup if any(f -> n in graph[f], seen)])
    isempty(reached) || println("setup-only names reachable from the sampler: ", join(reached, ", "))
    @test isempty(reached)
    # the setup functions that use them stay off the sampling path
    @test haskey(graph, :scattering_correction) && !(:scattering_correction in seen) && !(:integrate in seen)
end
