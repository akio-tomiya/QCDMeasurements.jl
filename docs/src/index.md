```@meta
CurrentModule = QCDMeasurements
```

# QCDMeasurements

Documentation for [QCDMeasurements](https://github.com/cometscome/QCDMeasurements.jl).

## Wilson-clover eigenvalue parameters

Set `cSW` directly in `EigenvalueMeasurement(U; fermiontype="WilsonClover",
κ=0.12, cSW=1.0)`. Its default is `1.5612`. When constructing an
`EigenvalueParameters` object, set `fermion_parameters` to
`QCDMeasurements.Wilson_parameters(hop=0.12, Clover_coefficient=1.0)`.
Dictionary configuration accepts `"cSW"` with
`"Dirac_operator" => "WilsonClover"`. All three routes construct the same
operator. `BoundaryCondition` is used for both the field and the operator.

Wilson-clover uses the LatticeMatrices backend. Explicit eigenvalue
measurements on v1 fields require LatticeDiracOperators 1.1.9 or later for
sparse-matrix construction. CPU, GPU, MPI, and GPU+MPI use the same parameter
path; distributed calls must be made collectively on all ranks.

```@index
```

```@autodocs
Modules = [QCDMeasurements]
```
