# 0015: Tools considered and not used

Status: accepted

## Context

Several analysers overlap with the gates in use. Each extra gate costs CI time and a pinned dependency.

## Decision

A gate exists only where a maintained package performs the check and no other gate covers the property. Not used:

- DispatchDoctor: the `inference` gate covers runtime dispatch at a fraction of the CI time.
- TrimCheck and the StrictMode trim proof: they failed on Julia 1.13 when evaluated; TrimTrace and JuliaC cover trimming.
- JET `@report_trim` as a gate: it missed real trim failures. It remains useful as a local check.
- TypeContracts: the move set is closed, so there is no open interface to contract.
- JETLS check: no Julia 1.13 support when evaluated.
- StaticCompiler.jl: replaced by JuliaC.
- Hand-written source walks (house rules, include order, public API of tests, dependency reach): no package performs them, so they are review rules.

## Consequences

The house rules of AGENTS.md without a gate hold by review. Revisit an entry when the tool or the Julia version changes.
