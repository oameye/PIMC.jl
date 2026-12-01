# Numerical kernels are decoupled from setup-only dependencies. QuadGK and SpecialFunctions
# tabulate the contact propagator at construction; no function reachable from the Monte Carlo
# entry points may use them. Reachability follows calls by name through every method in src/,
# which over-approximates dispatch, so a pass is conservative.
using Test

const SRC = joinpath(@__DIR__, "..", "..", "src")
const SETUP_ONLY = (:QuadGK, :SpecialFunctions)
# Every call the sampler makes per step or per measurement starts at one of these.
const ROOTS = (:sweep!, :attempt!, :measure!, :pair_action, :pair_action_derivative, :pair_virial, :potential, :virial, :levy_bridge!)

parsefile(path) = Meta.parseall(read(path, String); filename = path)

# Names imported from the setup-only packages: `using QuadGK: quadgk`.
function setup_names()
    names = Set{Symbol}()
    for m in eachmatch(r"^using (\w+): (.+)$"m, read(joinpath(SRC, "PIMC.jl"), String))
        Symbol(m.captures[1]) in SETUP_ONLY || continue
        foreach(n -> push!(names, Symbol(strip(n))), split(m.captures[2], ","))
    end
    return names
end

callee(sig) = sig isa Symbol ? sig :
    sig isa Expr && sig.head in (:where, :(::), :call, :curly) ? callee(sig.args[1]) :
    sig isa Expr && sig.head === :. && sig.args[end] isa QuoteNode ? sig.args[end].value : nothing

symbols!(acc, ex) = ex isa Symbol ? push!(acc, ex) : ex isa QuoteNode ? acc :
    ex isa Expr ? (foreach(a -> symbols!(acc, a), ex.args); acc) : acc

# Function name => every symbol used in the bodies of its methods.
function bodies!(graph::Dict{Symbol, Set{Symbol}}, ex)
    ex isa Expr || return graph
    if ex.head === :function && length(ex.args) == 2 || ex.head === :(=) && ex.args[1] isa Expr && ex.args[1].head in (:call, :where)
        n = callee(ex.args[1])
        n isa Symbol && symbols!(get!(Set{Symbol}, graph, n), ex.args[2])
    elseif ex.head in (:toplevel, :block, :macrocall, :module)
        foreach(a -> bodies!(graph, a), ex.args)
    end
    return graph
end

@testset "hot path does not reach setup-only dependencies" begin
    setup = setup_names()
    @test :quadgk in setup && :besselj0 in setup
    graph = Dict{Symbol, Set{Symbol}}()
    for f in readdir(SRC; join = true)
        endswith(f, ".jl") && bodies!(graph, parsefile(f))
    end
    @test all(r -> haskey(graph, r), ROOTS)
    seen, queue = Set{Symbol}(), collect(ROOTS)
    while !isempty(queue)
        n = pop!(queue)
        n in seen && continue
        push!(seen, n)
        for m in get(graph, n, Set{Symbol}())
            haskey(graph, m) && push!(queue, m)
        end
    end
    reached = sort!([string(n) for n in setup if any(f -> n in graph[f], seen)])
    isempty(reached) || println("setup-only names reachable from the sampler: ", join(reached, ", "))
    @test isempty(reached)
    # the setup functions that use them are not on the sampling path
    @test !(:scattering_correction in seen) && !(:integrate in seen)
end
