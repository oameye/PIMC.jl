# 0010: Golden records: exact chain, tolerant energy

Status: accepted

## Context

Re-associating a floating-point sum changes the energy estimate by tens of ULP without changing a single random draw or position.

## Decision

Each workload records its chain (positions and attempt counts) exactly and its energy to 1000 ULP.

## Consequences

Pure refactors must keep chains bit-identical. Changes that reorder random draws re-record both and say so in the commit.
