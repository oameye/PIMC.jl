# 0022: The weight of a link is the torus propagator

Status: accepted

## Context

In a periodic box the free propagator between two points is a sum over the periodic images of their separation. The derivations stated the sampled weight with the nearest image of every single link, and called the moves exact for it as long as no proposed link exceeds L/2, a condition violated with probability erfc(L/(4√(λτ))) per link coordinate. A free particle on a ring with L = 2, β = 1, M = 16 (6·10⁻⁵ per link) then gave an energy that matched neither the nearest-image weight (0.07842) nor the image sum (0.06997).

The moves were not the cause. Every move that creates links draws them from a free walk in unwrapped coordinates and wraps afterwards (`levy_bridge!`, `free_walk!`), and every segment weight in an acceptance ratio is the image sum `torus_log_propagator`. A wrapped link drawn this way has the density of the full image sum, so the chain samples the product of torus propagators exactly, at any time step. The nearest-image statement in the derivations was wrong, and the thermodynamic energy estimator followed it: it used the squared minimum-image length of a link where the weight that is sampled calls for the average over the images. On that ring the estimator read 0.07168 ± 0.00031 where the sampled distribution has 0.06997 and the minimum-image length predicts 0.07175.

## Decision

- The target is π ∝ Π_links ρ_T(link; τ) · exp(-τ ΣV) · Π exp(u), with ρ_T the free propagator of the torus, images of every link included. The image a link took is summed over and is not part of the configuration.
- The moves are unchanged. They are exact for this target without a condition on the box.
- Estimators that depend on the length of a link use its average over the images given the wrapped end points. `ThermodynamicEnergy` does so through `mean_squared_link`, which evaluates other images only when they can change the result in double precision, the rule already used for the segment weights.
- The pair action keeps the nearest image of the pair separation. It is a function of the wrapped configuration and independent of the link images; it needs an interaction range below L/2.

Considered and not adopted:

- Keeping the nearest-image link as the target and making the moves exact for it. Each bridge would need the factor Π ρ_min/ρ_T of its new and old links in the acceptance, an image sum per link in the hot path of every move, to sample an approximation of the physical propagator whose energy is wrong by the amount it leaves out. It would also make free particles depend on M, which removes the exact references the periodic tests rest on.
- Rejecting proposals with a link beyond L/2. This samples a third distribution (links truncated at L/2), again M dependent, and biases against winding in small boxes.
- A lower bound on L/√(λτ) in the `System` constructor. With the estimator corrected the sampling and the energy are exact at any ratio, so there is nothing to guard against for the kinetic part. The condition on the interaction range is separate.
- Storing unwrapped positions or the image of each link. It would make every link length and the winding number functions of the state, at the cost of a second representation of the path that every move maintains. Summing the images in the estimators needs no state.

## Consequences

- Free particles are exact at every M, also when one time step crosses the box, and the tests check this at M = 4 on a ring of L = 2, where 5 % of the link weight is in other images.
- Any quantity that depends on which way a link goes round the box is not a function of the configuration and must be estimated with the images of each link averaged or summed. The winding number is the main case: the sum of minimum-image link displacements is the winding only when no link has weight in another image.
- In a large box the energy estimator is unchanged bit for bit: it tracks the longest link coordinate of the configuration and sums images only when one can contribute.
