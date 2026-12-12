# Adaptive replica allocation over a parameter grid. Each replica runs a fixed step budget
# with a fresh independent seed; the scheduler inspects pooled errors across completed
# replicas and selects which grid point receives the next replica or batch, avoiding the
# selection bias of stopping individual Markov chains on their own error (ADR 0029, ADR 0093).

function check_allocation_inputs(errors::AbstractVector{Float64}, counts::AbstractVector{Int}, min_replicas::Integer)
    Base.require_one_based_indexing(errors, counts)
    n = length(errors)
    n >= 1 || throw(ArgumentError("errors must be non-empty"))
    length(counts) == n || throw(ArgumentError("counts length $(length(counts)) does not match errors length $n"))
    min_replicas >= 1 || throw(ArgumentError("min_replicas must be positive, got $min_replicas"))
    for k in 1:n
        counts[k] >= 0 || throw(ArgumentError("replica count must be non-negative, got $(counts[k]) at index $k"))
        e = errors[k]
        isnan(e) || e >= 0.0 || throw(ArgumentError("error must be non-negative or NaN, got $e at index $k"))
    end
    return n
end

function pilot_or_nonfinite(errors::AbstractVector{Float64}, counts::AbstractVector{Int}, n::Int, min_r::Int)
    best_idx = 0
    best_count = min_r
    for k in 1:n
        c = counts[k]
        if c < best_count
            best_count = c
            best_idx = k
        end
    end
    best_idx != 0 && return best_idx

    best_nf = 0
    best_nf_count = typemax(Int)
    for k in 1:n
        if !isfinite(errors[k]) && counts[k] < best_nf_count
            best_nf_count = counts[k]
            best_nf = k
        end
    end
    return best_nf
end

"""
    next_allocation(errors::AbstractVector{Float64}, counts::AbstractVector{Int}; min_replicas = 2) -> Int
    next_allocation(errors::AbstractVector{Float64}, counts::AbstractVector{Int}, target::Real; min_replicas = 2) -> Int
    next_allocation(errors::AbstractVector{Float64}, counts::AbstractVector{Int}, targets::AbstractVector{Float64}; min_replicas = 2) -> Int

Select the grid point index in `1:length(errors)` that should receive the next independent
replica (or batch of replicas) in an adaptive parameter scan.

Each completed replica must run a fixed step budget with a fresh [`replica_seed`](@ref)
(e.g. via [`Replicas`](@ref) with `offset = counts[k]`), rather than stopping an individual
chain on its own error. Selection proceeds in three stages:

1. If any point has `counts[k] < min_replicas`, return the point with the fewest replicas
   (breaking ties by smallest index).
2. Otherwise, if any point has a non-finite error (`NaN` or `Inf`), return the such point
   with the fewest replicas.
3. Otherwise, without `target`/`targets`, return the point with the largest `errors[k]`.
   With a positive finite `target` or per-point `targets`, return the point with
   `errors[k] > target` maximizing `errors[k] / target`, or `0` if every point already meets
   its target (`errors[k] <= target`).
"""
function next_allocation(errors::AbstractVector{Float64}, counts::AbstractVector{Int}; min_replicas::Integer = 2)
    n = check_allocation_inputs(errors, counts, min_replicas)
    p = pilot_or_nonfinite(errors, counts, n, Int(min_replicas))
    p != 0 && return p

    best_idx = 1
    best_err = errors[1]
    for k in 2:n
        e = errors[k]
        if e > best_err
            best_err = e
            best_idx = k
        end
    end
    return best_idx
end

function next_allocation(errors::AbstractVector{Float64}, counts::AbstractVector{Int}, target::Real; min_replicas::Integer = 2)
    n = check_allocation_inputs(errors, counts, min_replicas)
    t = Float64(target)
    t > 0.0 && isfinite(t) || throw(ArgumentError("target must be positive and finite, got $target"))
    p = pilot_or_nonfinite(errors, counts, n, Int(min_replicas))
    p != 0 && return p

    best_idx = 0
    best_err = t
    for k in 1:n
        e = errors[k]
        if e > best_err
            best_err = e
            best_idx = k
        end
    end
    return best_idx
end

function next_allocation(
        errors::AbstractVector{Float64},
        counts::AbstractVector{Int},
        targets::AbstractVector{Float64};
        min_replicas::Integer = 2,
    )
    n = check_allocation_inputs(errors, counts, min_replicas)
    Base.require_one_based_indexing(targets)
    length(targets) == n || throw(ArgumentError("targets length $(length(targets)) does not match errors length $n"))
    for k in 1:n
        t = targets[k]
        t > 0.0 && isfinite(t) || throw(ArgumentError("every target must be positive and finite, got $t at index $k"))
    end
    p = pilot_or_nonfinite(errors, counts, n, Int(min_replicas))
    p != 0 && return p

    best_idx = 0
    best_ratio = 1.0
    for k in 1:n
        e = errors[k]
        t = targets[k]
        if e > t
            ratio = e / t
            if ratio > best_ratio
                best_ratio = ratio
                best_idx = k
            end
        end
    end
    return best_idx
end
