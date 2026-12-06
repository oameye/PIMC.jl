# 0062: Closed abstract types are public and closed; the interaction contract is that of the prepared value

Status: accepted; amends ADR 0027 (`is_applicable`) and ADR 0054 (`AbstractMomenta`)

## Context

AGENTS.md asks that every exported or public name states its contract. Three contracts did
not match the code (#145, item G).

- `AbstractInteraction` and `pair_action` said every subtype implements the pair action. The
  specifications `ContactInteraction`, `InverseSquareInteraction` and
  `PairPotentialInteraction` implement none: `prepare_interaction` turns them into a
  propagator for the system's dimension, τ and λ, and `System` reads the whole interface on
  that value. The three still declared `is_exact_propagator`, which no code read on them.
- `AbstractMove` said the set of moves is closed and not an extension point, while the public
  `is_applicable` said a new move type declares its sectors with it (ADR 0027). The functions
  that propose, accept and tune a move (`attempt!`, `tune!`, `record!`, `settle!`) are
  internal, so no user can write a move.
- Of the four closed abstract types, `AbstractAction` and `AbstractMove` were public and
  `AbstractEnsemble` and `AbstractMomenta` internal (ADR 0054), with no rule between them.

## Decision

- **An interaction is a specification or a prepared value.** A specification implements
  `prepare_interaction` only and takes every other default. The prepared value implements
  `pair_action`, `pair_action_derivative` and the optional traits, and returns itself from
  `prepare_interaction` for the system it was prepared for. The spec overrides of
  `is_exact_propagator` are deleted; the trait is read on the prepared value, as `System`
  already did. The interface test checks that preparing a prepared value is the identity.
- **Moves are closed.** `is_applicable` stays public as a query on where a move acts, which a
  user reads to choose moves for a sector, as the tests do; its docstring no longer calls it
  a hook for a new move.
- **Every closed abstract type is public and says it is closed.** ADR 0016 makes the abstract
  types public and not exported. `AbstractEnsemble` and `AbstractMomenta` join `AbstractAction`
  and `AbstractMove`: each is the declared type of an argument of an exported function
  (`System`, `GreensFunction`, `acceptance_rate`), so a user may name it in a signature. Each
  docstring states that its set is closed.

## Not adopted

- **Opening the move interface.** Making `attempt!`, `tune!` and the move statistics public
  would let a user write a move, but every move shares the system's scratch buffers and is
  tested for detailed balance against exact finite-M results; a user move would bypass both.
  No requirement asks for one.
- **Closed types internal.** Making `AbstractAction` and `AbstractMove` internal would match
  the old status of `AbstractEnsemble`, but the tests, which use the public API only, enumerate
  their subtypes (`test/system/invariants.jl`), and a user annotating a function over moves
  would reach for a non-public name.
- **Keeping the trait on the specifications.** A query on the specification answers before
  validation and for no dimension, while the prepared value is what the action and the box
  check read. Two declarations of one fact can disagree; one cannot.
