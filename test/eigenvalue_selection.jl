module EigenvalueSelectionTests
using Test, LinearAlgebra, SparseArrays, QCDMeasurements
const QM = QCDMeasurements

@testset "Eigenvalue selection and paired vectors" begin
    # Distinct magnitudes, real parts and imaginary parts expose selection errors.
    spectrum = ComplexF64[0.1+0.3im, -0.2+0.1im, 0.4-0.2im, -0.6-0.5im,
        1.0+0.7im, -1.1+1.2im, 1.3-1.4im, -1.5-1.6im,
        1.7+1.8im, -1.9+2.0im, 2.1-2.2im, -2.3-2.4im]
    S = Matrix{ComplexF64}(I, 12, 12)
    for i in 1:11
        S[i,i+1] = 0.2+0.1im
    end
    A = S * Diagonal(spectrum) / S
    for solver in ("exact", "Arpack"), (which, key, reverse) in
        ((:SM, abs, false), (:LM, abs, true), (:SR, real, false),
         (:LR, real, true), (:SI, imag, false), (:LI, imag, true))
        values, vectors = QM._measurement_eigenpairs(A; nev=3, which, solver)
        expected = sort(spectrum; by=key, rev=reverse)[1:3]
        @test values ≈ expected atol=1e-10 rtol=0
        @test size(vectors) == (12,3)
        for i in 1:3
            @test norm(A*vectors[:,i]-values[i]*vectors[:,i])/norm(vectors[:,i]) < 1e-10
        end
    end
    for nev in (11,12), solver in ("exact", "Arpack")
        values, vectors = QM._measurement_eigenpairs(A; nev, which=:SM, solver)
        @test length(values) == nev
        @test values ≈ sort(spectrum; by=abs)[1:nev] atol=1e-12
        @test A*vectors ≈ vectors*Diagonal(values) atol=1e-12
    end
    for n in (1,2)
        values, vectors = QM._measurement_eigenpairs(
            Matrix(Diagonal(ComplexF64.(1:n))); nev=n, which=:LM, solver="Arpack")
        @test values ≈ collect(n:-1:1)
        @test size(vectors) == (n,n)
    end
    singular = Matrix(Diagonal(ComplexF64.(0:11)))
    result = @test_logs (:warn, r"Zero-shift factorization is singular") begin
        QM._measurement_eigenpairs(singular; nev=3, which=:SM, solver="Arpack")
    end
    @test result[1] == ComplexF64[0,1,2]
    @test singular*result[2] == result[2]*Diagonal(result[1])
    for bad in (0,13)
        @test_throws ArgumentError QM._measurement_eigenpairs(A; nev=bad, which=:SM, solver="exact")
    end
    @test_throws ArgumentError QM._measurement_eigenpairs(A; nev=3, which=:invalid, solver="exact")
    @test_throws ArgumentError QM._measurement_eigenpairs(A; nev=3, which=:SM, solver="invalid")
    @test_throws ArgumentError QM._measurement_eigenpairs(A; nev=3, which=:SM, solver="Arpack", maxiter=0)
    @test_throws QM.Arpack.XYAUPD_Exception QM._measurement_eigenpairs(
        Diagonal(ComplexF64.(1:100)); nev=2, which=:LM, solver="Arpack", maxiter=1)
end

# Detect conversion attempts without allocating a dense matrix at the limit.
struct DenseConversionProbe <: AbstractMatrix{ComplexF64}
    n::Int
end
Base.size(A::DenseConversionProbe) = (A.n, A.n)
Base.Matrix(::DenseConversionProbe) = error("dense conversion reached")

@testset "Dense eigensolver size guard" begin
    large = spzeros(ComplexF64, 4097, 4097)
    for (solver, nev, reason) in (("exact", 2, "solver=\"exact\""),
        ("Arpack", 4096, "near-full or full spectrum"))
        err = try
            QM._measurement_eigenpairs(large; nev, which=:SM, solver)
        catch e
            e
        end
        @test err isa ArgumentError
        message = sprint(showerror, err)
        for text in (reason, "4097", "max_dense_dimension=4096", "GiB per MPI rank",
            "allow_large_dense=true", "conversion to a dense matrix")
            @test occursin(text, message)
        end
    end
    # The boundary is inclusive, and opt-in bypasses only the size guard.
    @test_throws "dense conversion reached" QM._measurement_eigenpairs(
        DenseConversionProbe(4096); nev=2, which=:SM, solver="exact")
    @test_throws "dense conversion reached" QM._measurement_eigenpairs(
        DenseConversionProbe(4097); nev=2, which=:SM, solver="exact", allow_large_dense=true)
    @test_throws ArgumentError QM._measurement_eigenpairs(
        DenseConversionProbe(typemax(Int)); nev=2, which=:SM, solver="exact")

    A = Matrix(Diagonal(ComplexF64.(1:12)))
    for (solver, nev) in (("exact", 3), ("Arpack", 11), ("Arpack", 12))
        @test_throws ArgumentError QM._measurement_eigenpairs(A; nev, which=:SM,
            solver, max_dense_dimension=8)
        values, vectors = QM._measurement_eigenpairs(A; nev, which=:SM,
            solver, max_dense_dimension=8, allow_large_dense=true)
        @test values ≈ collect(1:nev)
        @test A*vectors ≈ vectors*Diagonal(values)
    end
    for singular in (Matrix(Diagonal(ComplexF64.(0:11))), spdiagm(0 => ComplexF64.(0:11)))
        @test_throws "zero-shift factorization is singular" QM._measurement_eigenpairs(
            singular; nev=3, which=:SM, solver="Arpack", max_dense_dimension=8)
        values, vectors = @test_logs (:warn, r"Zero-shift factorization is singular") begin
            QM._measurement_eigenpairs(singular; nev=3, which=:SM, solver="Arpack",
                max_dense_dimension=8, allow_large_dense=true)
        end
        @test values == ComplexF64[0,1,2]
        @test singular*vectors == vectors*Diagonal(values)
    end
    # A small dense limit must not reject a sparse iterative request.
    values, vectors = QM._measurement_eigenpairs(A; nev=3, which=:SM,
        solver="Arpack", max_dense_dimension=1)
    @test values ≈ ComplexF64[1,2,3]
    @test A*vectors ≈ vectors*Diagonal(values)
    for limit in (0, -1, 1.5, true)
        @test_throws ArgumentError QM._measurement_eigenpairs(A; nev=3, which=:SM,
            solver="exact", max_dense_dimension=limit, allow_large_dense=true)
    end
end
end
