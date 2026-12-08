# 0068: No package precompile workload

Status: accepted

## Context

An explicit workload reduced the first run of all workloads from 13.1 s to 2.3 s. It added
17 to 25 s to precompilation, about 20 MB to the image, and 30 ms to `using PIMC`. It did
not reduce CI time while coverage was enabled (#145).

The measured first-run improvement does not repay the added precompile and load cost for the
current package and CI setup. A precompile workload would also need to track a representative
set of workloads as the package changes.

## Decision

Do not add a package precompile workload.

## Not adopted

- **Precompile all workloads.** It reduces the first run by 10.8 s but adds 17 to 25 s of
  precompilation, about 20 MB to the image and 30 ms to package loading. It provides no CI
  improvement under coverage.
- **Precompile a smaller subset.** It would need separate evidence and a second maintained
  list; the existing measurements do not show that it improves CI or a common user path.

## Consequences

- The first run of all workloads remains slower than it would be with the full precompile
  workload.
- The package avoids its measured precompile, image-size and load-time costs. Reconsider only
  if a measured user or CI workload changes those trade-offs.
