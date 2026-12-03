# 0019: The winding number is summed over the images of the links

Status: accepted

## Context

Paths in a periodic box can wind around it. The winding number W is needed as an observable and is the input of the superfluid fraction. Positions are stored wrapped into the box, and the weight of every link is the free propagator of the torus, the sum over the periodic images of its end point (ADR 0022). Which image a link took is summed over and is not part of the configuration, so W is not a function of the configuration: given the beads, the image of each link is an independent random integer with the Gaussian weights of the propagator.

## Decision

- `WindingNumber` estimates averages of W by their conditional expectation given the beads. With W⁰ the integer winding of the path that takes the nearest image of every link and n_l the image of link l, W = W⁰ + Σ n_l, so E[W² | X] = (W⁰ + Σ⟨n_l⟩)² + Σ Var(n_l) and P(W | X) is a unit weight at W⁰ convolved with the image distribution of every link (docs/derivations.md §13).
- The image terms are evaluated only when a link of the configuration can have weight in another image in double precision, the rule of the segment weights and of the energy. Otherwise a sample is the integer W⁰ at the cost of one pass over the links.
- No winding state is stored in `System`, and no move maintains one.
- There is no function that returns the winding number of a configuration. The quantity does not exist when links carry image weight, and a function that returned W⁰ would be correct in a large box and silently biased in a small one.

Considered and not adopted:

- The nearest-image winding W⁰ as the estimator. It is exact only when no link has image weight. On a ring with L = 2, β = 1 and M = 4 it reads ⟨W²⟩ = 0.171 for one free particle, where the exact value is 0.215.
- Drawing an image for every link at each sample and using the integer W⁰ + Σ n_l. It is unbiased, but it needs random numbers in an observable, which would tie the chain to the observables measured, and it has a larger variance than the conditional expectation.
- `winding_number(s)` returning W⁰, documented as the nearest-image winding, or throwing when a link has image weight. The first invites the biased use above. The second would throw in every box where the exact-zero rule of the image sum is not met, which includes boxes where W⁰ is right to one part in 10¹⁰.
- Unwrapped positions, or the image stored per link. W would be a function of the state, at the cost of a second representation of the path that every move maintains (ADR 0022).
- A winding vector per worldline or per cycle, updated by the moves. Each move that redraws a segment would pass back the images it drew, and `Permute` and `Swap` would split and merge the vectors.

## Consequences

- ⟨W²⟩ and P(W) are exact at every time step, also when one link crosses the box, and are tested there against the exact distribution of ideal bosons.
- P(W | X) is exact: the convolution is held on W - W⁰ in buffers of 2 N M r + 1 entries, with r the image reach of the box (one unless a time step crosses the box), which no partial sum can leave. A window of wmax plus a margin was not adopted: partial sums of the link images leave it and return, and a margin of 8 lost about 1 % of P(W) on a ring where every link has image weight. The buffers grow with N M. The range carried is trimmed of exact zeros after each link, which changes no sum, so it follows the spread of the distribution in double precision, of order √(N M) windings, and a sample costs of order (N M)^{3/2} operations in a box where every link has image weight (3.7 ms at N M = 1024 in two dimensions, against 18 ms without the trim), and one pass over the links in a box where none has.
- An observable that needs W beyond its second moment or its distribution (a higher moment, a correlation with another quantity) needs its own conditional expectation.
