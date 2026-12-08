# 0070: Cache scalar pair-gradient coefficients for the Takahashi-Imada force

Status: accepted; refines ADR 0068

## Context

ADR 0068 caches the total force on each bead. Moving one bead updates the force on each
neighbor in O(N), but the proposal still evaluates the pair-gradient coefficient at both the
old and new separations. The old coefficient depends only on the current positions and can be
cached alongside the force.

## Decision

For coupled forces, `ForceCache` stores the scalar coefficient `pair_gradient(U, rr)` for every
pair on every slice. This is `U′(r)/r`; the displacement vector is formed from the bead
positions when the force is updated. The cache is populated by the canonical slice
recomputation and checked exactly by `check_invariants`.

A moved bead computes each new coefficient once and stages its pair-gradient row in the
proposal cache. Other bead changes on the same slice read staged coefficients when present,
otherwise the committed cache. Acceptance commits only staged rows; rejection leaves the
committed cache unchanged. Pair rows and columns follow particle labels through the same
mutators as the force cache. The staging work is O(N) per moved bead rather than a copy of the
whole N × N slice.

## Not adopted

- **A vector gradient cache** (`dim × N × N × M`): an isotropic pair force is the scalar
  coefficient times the minimum-image separation, so storing the vector repeats information.
- **In-place cache updates:** rejection must leave the live configuration and its caches
  unchanged.

## Consequences

- A moved bead evaluates one new pair-gradient coefficient per present neighbor instead of
  evaluating both old and new coefficients. The exact action and proposal probabilities are
  unchanged.
- The coupled-force system stores two `capacity × capacity × M` coefficient arrays, one
  recomputation scratch matrix, and one staged-row mask. Systems without coupled forces store
  empty buffers.
- `check_invariants` compares the cached coefficients with a recomputation for every
  non-stale slice. Existing exact finite-M move tests continue to validate stationarity.
