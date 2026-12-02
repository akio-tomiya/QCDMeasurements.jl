module EigenvalueSelectionTests
using Test, LinearAlgebra, QCDMeasurements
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
end
