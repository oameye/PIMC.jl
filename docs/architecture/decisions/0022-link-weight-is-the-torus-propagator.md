# 0022: The weight of a link is the torus propagator

Status: accepted; the relative link of the pair action is the nearest image of r′ - r since ADR 0034

## Context

In a periodic box the free propagator between two points is a sum over the periodic images of their separation. The derivations stated the sampled weight with the nearest image of every single link, and called the moves exact for it as long as no proposed link exceeds L/2, a condition violated with probability erfc(L/(4√(λτ))) per link coordinate. A free particle on a ring with L = 2, β = 1, M = 16 (6·10⁻⁵ per link) then gave an energy that matched neither the nearest-image weight (0.07842) nor the image sum (0.06997).

The moves were not the cause. Every move that creates links draws them from a free walk in unwrapped coordinates and wraps afterwards (`levy_bridge!`, `free_walk!`), and every segment weight in an acceptance ratio is the image sum `torus_log_propagator`. A wrapped link drawn this way has the density of the full image sum, so the chain samples the product of torus propagators exactly, at any time step. The nearest-image statement in the derivations was wrong, and the thermodynamic energy estimator followed it: it used the squared minimum-image length of a link where the weight that is sampled calls for the average over the images. On that ring the estimator read 0.07168 ± 0.00031 where the sampled distribution has 0.06997 and the minimum-image length predicts 0.07175.

## Decision

- The target is π ∝ Π_links ρ_T(link; τ) · exp(-τ ΣV) · Π exp(u), with ρ_T the free propagator of the torus, images of every link included. The image a link took is summed over and is not part of the configuration.
- The moves are unchanged. They are exact for this target without a condition on the box.
- Estimators that depend on the length of a link use its average over the images given the wrapped end points, through `link_image_moments`, which evaluates other images only when they can change the result in double precision, the rule already used for the segment weights. `ThermodynamicEnergy` uses the mean squared length. `VirialEnergy` subtracts the excess of the squared length over the virial of the link, ⟨nL(Δ + nL)⟩, which the images n ≠ 0 add to the one and not to the other. Quantities of a single slice (potential, density, `PairDistance`) are functions of the wrapped positions and need no image average.
- The pair action keeps the nearest image of the pair separation on each slice, so it is a function of the wrapped configuration and the chain samples it exactly. For a primitive pair potential (`HarmonicInteraction`) this is the primitive action of the periodic potential, consistent with image-summed links at any time step. For a pair-product factor (`ContactInteraction`) it takes the relative link to end at the nearest image of r′; the factor consistent with image-summed links weighs the scattering correction with the probability P₀ of that image, so π is off by (1 - P₀)(e^u - 1), bounded by the image weights of the two links and the weight of a link longer than L/2 - R. That is an error of the pair-product approximation, negligible when L/2 - R spans several link lengths √(2λτ), the condition for using the contact interaction in a box.

Considered and not adopted:

- Keeping the nearest-image link as the target and making the moves exact for it. Each bridge would need the factor Π ρ_min/ρ_T of its new and old links in the acceptance, an image sum per link in the hot path of every move, to sample an approximation of the physical propagator whose energy is wrong by the amount it leaves out. It would also make free particles depend on M, which removes the exact references the periodic tests rest on.
- Rejecting proposals with a link beyond L/2. This samples a third distribution (links truncated at L/2), again M dependent, and biases against winding in small boxes.
- A lower bound on L/√(λτ) that keeps links short of the box. With the estimator corrected the sampling and the energy are exact as long as the image sums converge, so the constructor only refuses a box so small that they do not: the sums stop at 64 box lengths, and `System` requires (64 L)² ≥ 160 λτ, that is L ≥ 0.14 √(2λτ). Below it one free particle at L = 0.02, τ = 0.25 reads an energy of 0.149 against an exact value below 10⁻⁸. The condition on the interaction range is separate. Since ADR 0038 the bound covers the longest segment the moves weigh, (64 L)² ≥ 160 λβ.
- Storing unwrapped positions or the image of each link. It would make every link length and the winding number functions of the state, at the cost of a second representation of the path that every move maintains. Summing the images in the estimators needs no state.
- The image-consistent pair-product factor 1 + P₀(e^u - 1) for the contact interaction. It needs an image sum over the four end points of every pair link in the hot path, for an error that is negligible wherever the contact interaction is used as intended.

## Consequences

- Free particles are exact at every M, also when one time step crosses the box, and the tests check this at M = 4 on a ring of L = 2, where a link reaches half way round the ring with probability 0.05. Two particles with `HarmonicInteraction` on that ring, and particles in a stiff trap on a ring of L = 3.4 whose links of thermal length 1.41 carry weight in other images, match the transfer matrix of π in energy, virial energy, pair distance and exchange.
- Any quantity that depends on which way a link goes round the box is not a function of the configuration and must be estimated with the images of each link averaged or summed. The winding number is the main case: the sum of minimum-image link displacements is the winding only when no link has weight in another image.
- In a large box the energy estimator is unchanged bit for bit: it tracks the longest link coordinate of the configuration and sums images only when one can contribute.
