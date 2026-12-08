# A pairwise cover of a product of factors: candidates are tuples of indices, one per factor
# of size `sizes[k]`, chosen greedily until every pair of values of two different factors
# occurs in a chosen candidate that `accept` took. `accept(candidate)` returns whether the
# candidate is realisable (a `System` that refuses it throws an `ArgumentError`, which it
# turns into `false`); a refused candidate is skipped and its pairs are left to the others.
# Ties go to the first candidate in product order, so the cover is deterministic.
function pairwise_cover(accept, sizes)
    candidates = vec(collect(Iterators.product(map(n -> 1:n, sizes)...)))
    pairs(c) = ((i, c[i], j, c[j]) for i in 1:(length(c) - 1) for j in (i + 1):length(c))
    covered = Set{NTuple{4, Int}}()
    refused = falses(length(candidates))
    chosen = eltype(candidates)[]
    while true
        gains = [refused[k] ? 0 : count(p -> p ∉ covered, pairs(candidates[k])) for k in eachindex(candidates)]
        best = argmax(gains)
        gains[best] == 0 && return chosen
        if accept(candidates[best])
            push!(chosen, candidates[best])
            union!(covered, pairs(candidates[best]))
        else
            refused[best] = true
        end
    end
    return
end
