# Changes

## 1.0.3 — 2026-12-03

- Target smallest-magnitude eigenvalues with zero-shift inverse iteration and a larger Krylov subspace in Arpack measurements.
- Honor `which` in exact measurements and reorder eigenvector columns with their selected eigenvalues for both solvers.
- Validate requested counts, convergence counts, finite eigenpairs, and residuals in the original matrix problem; retain errors on Arpack nonconvergence.
- Use exact diagonalization for requests too large for Arpack and for singular zero-shift factorizations, preserving requested counts and zero modes.
- Stop dense eigensolves above `max_dense_dimension=4096` before conversion, including automatic fallbacks; explain the memory/time risk and the explicit `allow_large_dense=true` override through keyword, parameter-object, and dictionary configuration.
- Construct the sparse Dirac matrix only once per gauge-field measurement.
- Add analytic-spectrum, selection, zero-mode, near-full-spectrum, and Wilson/normal-operator regressions for CPU, GPU, MPI, and GPU+MPI validation.
- Accept `cSW` in `EigenvalueMeasurement` and forward it to the Wilson-clover operator. Preserve the default `1.5612`.
- Restore `EigenvalueParameters` construction for Wilson and Wilson-clover measurements, including dictionary-based configuration.
- Initialize Wilson/Clover fermion fields with the requested `BoundaryCondition`, matching the Dirac operator.
- Add clover-coefficient and boundary-condition regressions shared by CPU, GPU, MPI, and GPU+MPI validation.

## Previous release highlights

- **1.0.2:** Wilson/Clover pion and meson boundary propagation, including zero-phase hopping walls on CPU, GPU, MPI, and GPU+MPI through JACC.
- **1.0.1:** Four-dimensional topological and action density APIs with JACC
  CPU/GPU and MPI support.

### Breaking changes in v1.0

Compared with QCDMeasurements v0.3, v1.0 has the following compatibility
changes:

- At the v1.0 release, the supported dependency stack became Gaugefields
  1.0.3 or later within major version 1, LatticeDiracOperators 1.x, and
  LatticeMatrices 1.1.2 or later within major version 1. Environments pinned to Gaugefields 0.7,
  LatticeDiracOperators 0.6, or an earlier LatticeMatrices release must update
  those packages together.
- Measurement configuration dictionaries are now validated strictly. Missing
  `methodname` entries, unknown option names, invalid value conversions, and
  unsupported fermion/measurement combinations raise `ArgumentError` instead
  of allowing an incomplete or silently ignored configuration.

The underscore-style measurement names and `prepare_measurement_from_dict`
remain compatibility aliases, so existing callers can migrate gradually.
Gaugefields' `LegacyBackend()` has not been removed; the [README](README.md)
examples use the Gaugefields v1 default LatticeMatrices/JACC backend.

## 1.0.2 — 2026-11-09

- Require Gaugefields 1.1.12, LatticeDiracOperators 1.1.5, and LatticeMatrices
  1.2.11 or later compatible 1.x releases. Update CI and MPI/GPU test
  environments to use the supported registered dependency versions.
- Support Wilson/Clover pion and meson correlators with zero boundary phases
  through the coordinated LatticeMatrices/LatticeDiracOperators updates.
  Add independent dense Dirac-matrix reference solves for temporal walls and
  intersecting spatial/temporal walls, preserving periodic/antiperiodic tests.

- Pass the requested boundary conditions through Wilson and WilsonClover
  fermion-field initialization for pion and meson correlators. With the
  corresponding LatticeDiracOperators boundary-condition fix, periodic and
  antiperiodic propagators use matching field and operator phases instead of
  failing at solve time. The default temporal antiperiodic boundary is unchanged.
- Add free-field pion and pseudoscalar meson regressions against an independent
  Fourier-space propagator for temporal and spatial boundary choices.

## 1.0.1 — 2026-10-21

### Density APIs

- Add `QCDMeasurements.topological_charge_density` and
  `topological_charge_density!` for plaquette, clover, Alexandrou, and
  Bilson–Thompson definitions, including the cross terms in the improved
  field-strength definition.
- Add `action_density` and `action_density!` for plaquette and clover
  definitions. Their volume averages match the gradient-flow energy
  observables; unit links give zero. The historical `EnergyDensityMeasurement`
  convention remains unchanged.
- Return `Array{Float64,4}` in `(X,Y,Z,T)` order. Topological-density sums
  match the existing scalar charges up to floating-point reduction roundoff.
- Add `GaugeDensityWorkspace` to reuse loop paths, temporary fields, and
  scalar storage without retaining or modifying the input configuration.

### CPU, GPU, and MPI execution

- Use JACC for local contractions on CPU and GPU, and Gaugefields and
  LatticeMatrices for loop construction, halo exchange, and MPI collection.
  Distributed GPU fields are supported. MPI calls are collective and return
  the complete global host array on every rank.
- Support legacy CPU and MPI fields, including conversion between legacy
  rank ordering and the Cartesian ordering used for scalar-field collection.
- Preserve the selected GPU when allocating density result storage. Validate
  workspace field type, dimensions, halo width, communicator, and process
  decomposition.
- Make JACC a direct dependency and add an optional MPI extension for legacy
  distributed fields. Serial use does not require loading MPI.
- Skip zero Levi-Civita terms before global traces in scalar topological
  measurements, reducing the ordered plane-pair contractions from 144 to 24.

### Numerical regression and validation

- Freeze scalar observables and all 360 sites of each density from unmodified
  commit `5576729f81c07955df01bee1f13d1ae12017f2e1` on deterministic noncubic
  SU(2)/SU(3) configurations. Include input SHA-256 digests and a generator
  that checks the baseline source and thread count.
- Verify both allocating and reusable APIs, input immutability, workspace
  reuse on unit links, multiple MPI decompositions, and legacy rank ordering.
- The independent before/after comparison passed 48/48 checks. Existing
  scalar observables were bitwise unchanged under the same four-thread CPU
  setup. Maximum pointwise absolute differences from the old implementation
  were `2.78e-17` for topological density and `8.89e-16` for action density.
- Full suites passed: CPU 575/575, GPU 136/136, and two-rank MPI 641/641 per
  rank. Density regressions passed on four CPU ranks (221/221 per rank),
  two GPU/MPI ranks (441/441 per rank), and four GPU/MPI ranks (221/221 per
  rank). Two ranks on separate H100 and Blackwell GPUs also passed 441/441
  per rank using host-staged MPI communication.
- Record dependency versions and reproduction instructions in
  [the validation record](test/README.md#density-api-validation-2026-10-21).
