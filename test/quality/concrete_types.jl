# Gate 2: every struct defined in PIMC (and its submodules) has concrete fields: no abstract,
# Function or Union field types, and no abstractly typed elements inside a container.
# A field typed by one of the struct's own type parameters is concrete per instance.
using PIMC, Test

function package_types(mod::Module, found = Set{DataType}())
    for name in names(mod; all = true)
        isdefined(mod, name) || continue
        x = getfield(mod, name)
        if x isa Module && x !== mod && parentmodule(x) === mod
            package_types(x, found)
        elseif x isa Type
            t = Base.unwrap_unionall(x)
            t isa DataType && parentmodule(t) === mod && isstructtype(t) && push!(found, t.name.wrapper |> Base.unwrap_unionall)
        end
    end
    return found
end

# Concrete all the way down: type variables are allowed, as are non-type parameters.
function deeply_concrete(t)
    t isa TypeVar && return true
    t isa Type || return true
    t isa Union && return false
    t isa UnionAll && return false
    isconcretetype(t) || return false
    t <: Function && return false
    return all(deeply_concrete, t.parameters)
end

@testset "concrete fields" begin
    types = package_types(PIMC)
    @test !isempty(types)
    for T in types, (name, ft) in zip(fieldnames(T), fieldtypes(T))
        ok = deeply_concrete(ft)
        ok || @error "non-concrete field" T name ft
        @test ok
    end
end
