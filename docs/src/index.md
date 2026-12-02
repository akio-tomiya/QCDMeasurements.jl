```@meta
CurrentModule = QCDMeasurements
```

# QCDMeasurements

Documentation for [QCDMeasurements](https://github.com/cometscome/QCDMeasurements.jl).

## Eigenvalue selection

`EigenvalueMeasurement(U; nev=10, which=:SM, solver="Arpack", ...)` returns
`(values, vectors)` through `get_value(measure(m, U))`. Column `i` of `vectors`
corresponds to `values[i]`. Both `"Arpack"` and `"exact"` honor the same choices:

| `which` | Selection and return order |
|:---|:---|
| `:SM` | Smallest magnitude first |
| `:LM` | Largest magnitude first |
| `:SR` | Smallest real part first |
| `:LR` | Largest real part first |
| `:SI` | Smallest imaginary part first |
| `:LI` | Largest imaginary part first |

For `:SM`, Arpack uses inverse iteration with `sigma=0` and `which=:LM`
internally: large eigenvalues of the inverse correspond to small eigenvalues
of the original matrix. The Krylov subspace has `min(n, max(20, 4nev))` vectors.
Other selections use ordinary iteration. `measure(m, U; maxiter=3000)` controls
Arpack's iteration limit. Nonconvergence remains an error; incomplete results
are not returned as a successful measurement.

`nev` must lie between 1 and the matrix dimension `n`. Requests for `n-1` or
`n` values use exact diagonalization rather than Arpack's count reduction.
If zero-shift factorization is singular, a warning is emitted and exact
diagonalization retains the zero modes. These fallback paths require a dense
matrix and a full eigendecomposition, so memory and runtime can increase.
Returned eigenpairs must be finite and satisfy
`norm(A*v - lambda*v) <= 1e-8 * max(opnorm(A, Inf) + abs(lambda), eps(Float64)) * norm(v)`.
This residual check does not prove that an iterative solve found every
eigenvalue in the requested spectral region. At a degenerate selection
boundary, more than one valid choice of eigenvectors may exist.

With `isDdagD=true`, the selection and checks apply to `D' * D`.
Explicit matrices, Arpack solves and exact diagonalization run on the host;
GPU and MPI fields are transferred through the collective LDO matrix builder.
All ranks must call the measurement together and receive the global result.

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
