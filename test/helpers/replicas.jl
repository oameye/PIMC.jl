# Tests of a whole histogram from independent chains. A histogram carries no error of its
# own, and its bins are correlated within a chain and with each other, so the error of every
# bin is taken from the spread over chains with different seeds.
using SpecialFunctions: beta_inc

"""Two-sided tail probability P(|T| > t) of Student's t with `ν` degrees of freedom."""
student_tail(t, ν) = first(beta_inc(ν / 2, 1 / 2, ν / (ν + t^2)))

"""
    smallest_tail(samples) -> (p, count)

`samples` holds one array per independent chain, with entries of zero expectation under the
hypothesis tested. For every entry the mean over the R chains in units of its standard error
follows Student's t with R - 1 degrees of freedom; returns the smallest two-sided tail
probability over the entries and the number of entries tested. Entries that are the same in
every chain carry no information and are left out.
"""
function smallest_tail(samples)
    R = length(samples)
    mean = sum(samples) / R
    error = sqrt.(sum(a -> abs2.(a .- mean), samples) ./ (R * (R - 1)))
    tails = [student_tail(m / e, R - 1) for (m, e) in zip(mean, error) if e > 0]
    return minimum(tails), length(tails)
end

"""
    consistent(samples; p = 6.3e-5) -> Bool

Whether every entry of `samples` (see [`smallest_tail`](@ref)) is compatible with zero. The
entries are correlated in an unknown way, so the bound is Bonferroni's: the test fails with
probability at most `p` when the hypothesis holds, whatever the correlation. The default is
the two-sided tail of four standard deviations, as in `agrees`.
"""
function consistent(samples; p = 6.3e-5)
    smallest, count = smallest_tail(samples)
    return smallest * count > p
end
