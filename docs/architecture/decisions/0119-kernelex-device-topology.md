# 0119. One `KernelEx` type with a device topology

Date: 2026-12-18
Status: Accepted
Related: #144, #302, ADR 0103 (replaces its `MultiKernelEx`)

## Context

`KernelEx(backend; ...)` built a `KernelEx`, and `KernelEx(backend, activate, devices; ...)`
built a separate `MultiKernelEx` that repeated the backend, layout, `shared_choices` and
`lanes_per_chain` fields and added `activate` and `devices`. The user types one constructor name,
but the package carried two types for one executor. Every method that applies to both had to be
written twice (`foreach_replica`, `missing_extension`, the boundary checks), and each check of
whether an executor is a kernel executor needed two `isa` branches. A path that runs only on one
device, such as `TemperingBatch` or the batched `anneal!`, had no single type to dispatch on
when it wanted to refuse the sharded form, so the refusals were spread out as `isa` checks.

## Decision

1. **One struct, with the device topology as its last type parameter.**
   `KernelEx{B, L <: ChainLayout, T <: DeviceTopology}` has the fields `backend`, `layout`,
   `shared_choices`, `lanes_per_chain` and `topology`. `topology` is `SingleDevice()` or
   `MultiDevice(activate, devices)`. The two public constructors keep their signatures. The
   number of devices and the devices themselves stay runtime data; only whether the batch is
   sharded is a type, because it selects a different driver.
2. **Internal aliases for dispatch.** `SingleDeviceKernelEx{B, L}` and
   `MultiDeviceKernelEx{B, L, F, D}` name the two topologies. Methods that apply to either
   topology take `::KernelEx`. Methods for one topology take the alias, so dispatch picks
   the driver and no method matches a wildcard topology by position. The aliases are not
   exported or `public`, because users construct through `KernelEx` alone.
3. **Single-device paths refuse the sharded form in one place.** `to_device` and `to_host` on
   a `MultiDeviceKernelEx` throw `unsupported_executor`, as do `TemperingBatch` and the batched
   `anneal!` when given one. `unsupported_executor` (this executor cannot run that path) is a
   separate error from `missing_extension` (the backend needs Adapt and KernelAbstractions
   loaded), so the message names the actual cause.

## Alternatives not adopted

- **Keep `MultiKernelEx`.** Two types for one executor duplicate fields and methods, and each
  new shared method has to be added to both. This fails the one-canonical-implementation and
  locality-of-change rules.
- **A `devices` vector on `KernelEx`, empty for one device.** This encodes absence as data,
  needs a placeholder `activate` function on the single-device path, and moves the choice of
  driver from dispatch to a runtime branch inside the loop setup. The coding rules forbid
  modelling absence with sentinel data.
- **A wrapper `Sharded(KernelEx(...))`.** A wrapper that only forwards the inner executor's
  fields fails the deletion test: removing it would simplify the callers rather than burden
  them. It would also give the user a second construction pattern for one executor.
