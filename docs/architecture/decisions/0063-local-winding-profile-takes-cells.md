# 0063: The local winding profile is asked for with `Cells`

Status: accepted. Amends the construction of ADR 0037.

## Context

ADR 0037 made the local superfluid fraction of the periodic box part of
`WindingSuperfluidFraction`, parametrised by what it accumulates, and selected the type from
the keywords: `WindingSuperfluidFraction(s)` for the global fraction alone,
`WindingSuperfluidFraction(s; nbins)` for the profile as well, by dispatch on the
`NamedTuple` of the keywords, with any other keyword an `ArgumentError`. ADR 0044 later
introduced `Cells(nbins)`, the regular grid of the box that `Density` bins on, as a value that
selects the form of `RegionDensityMatrix(s, moves, Cells(n))`. The profile of ADR 0037 lives on
exactly that grid.

A keyword whose presence changes the type of the result breaks the rule that numbers which
tune a call are keywords: `nbins` here does not tune the call, it chooses the model. It also
needed a hand-written dispatch on keyword tuples and its own error path for unknown keywords.

## Decision

The profile is asked for with a positional grid: `WindingSuperfluidFraction(s, Cells(nbins))`
builds `WindingSuperfluidFraction{LocalWinding}`, and `WindingSuperfluidFraction(s)` the global
form. The constructor takes no keywords; `Cells` validates `nbins` where it enters. The
accumulated quantities, the estimators and their costs are those of ADR 0037, unchanged.

Considered and not adopted:

- **Keep the keyword.** It reads well, but it is the only constructor of the package whose
  keyword picks the type, and it carries the dispatch on `NamedTuple`s that the positional
  value makes unnecessary.
- **A separate type for the grid of the profile.** It would be the grid of `Cells` under a
  second name, two concepts with one meaning.

## Consequences

Breaking change of the public API, with every caller migrated. The same value describes the
grid of every observable that resolves the box into cells, and `Cells` documents both uses.
