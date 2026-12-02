# 0019: The winding number is read from the links

Status: accepted

## Context

Paths in a periodic box can wind around it. The winding number W is needed as an observable and is the input of the superfluid fraction. Positions are stored wrapped into the box, and the sampled weight gives every link its nearest image (docs/derivations.md §1). The moves that bridge several links draw the image of the end point of the bridge with its exact weight and then wrap the new beads, so winding segments are proposed correctly and nothing records which image was drawn.

## Decision

- W is computed from the stored configuration as the sum of the minimum-image link displacements divided by L, one integer per coordinate (`winding_number(s)`, the observable `WindingNumber`).
- No winding state is stored in `System`, and no move maintains one.
- `winding_number` throws in the G sector, where the open worldline does not close. `measure!` samples in the Z sector only, so the observable never meets that case.

Considered and not adopted:

- Unwrapped positions, or an unwrapped displacement stored per link. Either would make W a running sum, and would also allow a target with every image of a single link. But every write to the configuration would then maintain a second representation of the same path, which is state with two owners. The single-link truncation it would remove has the relative weight exp(-L²/4λτ) (derivations §1), which is negligible unless one time step already carries a particle across the box.
- A winding vector per worldline or per cycle, updated by the moves. Each of the five moves that redraw a segment would need the image it drew passed back and added to the right cycle, and `Permute` and `Swap` would have to split and merge the vectors. The O(NM) sum over links costs about as much as the energy estimator and runs only when W is observed.
- A winding number in the G sector, defined on the present links. It is not an integer and has no estimator that uses it here.

## Consequences

- W is correct for any configuration the moves can reach, with no bookkeeping that a new move could forget.
- The definition holds only while a link is shorter than L/2 in every coordinate, the condition under which the moves are exact (derivations §1).
- Reading W costs one pass over the links.
