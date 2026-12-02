module EigenvalueMeasurementTests
using Test, LinearAlgebra, Gaugefields, LatticeDiracOperators, QCDMeasurements

# The legacy fixture also exercises supported registered LDO versions. The v1
# route is enabled by backend validation with LDO's bulk sparse-matrix support.
function run(; v1=false, process_grid=(1,1,1,1))
    snapshots = Dict{String,Vector{ComplexF64}}()
    dims = (2,2,2,4)
    legacy = Initialize_Gaugefields(3,0,dims...; condition="hot", randomnumber="Reproducible")
    U = if v1
        gauge_configuration(dims; colors=3, start=:cold, process_grid, verbose=0)
    else
        legacy
    end
    if v1
        mktempdir() do dir
            path = joinpath(dir,"links.jld2")
            save_configuration(path,legacy)
            load_configuration!(U,path)
        end
    end
    reference = EigenvalueMeasurement(legacy; κ=0.12, verbose_level=0)
    dense = Matrix(construct_sparsematrix(reference.D(legacy)))
    snapshots["matrix"] = vec(dense)
    @testset "Eigenvalue measurement selection" begin
        @test_throws ArgumentError EigenvalueMeasurement(U; nev=0)
        @test_throws ArgumentError EigenvalueMeasurement(U; which=:bad)
        @test_throws ArgumentError EigenvalueMeasurement(U; solver="bad")
        for normal in (false,true)
            A = normal ? dense'*dense : dense
            exact = eigvals(A)
            for (solver, which) in (("exact",:SM), ("exact",:LM), ("exact",:SR),
                ("exact",:LR), ("exact",:SI), ("exact",:LI), ("Arpack",:SM), ("Arpack",:LM))
                # Imaginary parts of Hermitian eigenvalues are roundoff only.
                normal && which in (:SI,:LI) && continue
                m = EigenvalueMeasurement(U; κ=0.12, nev=10, which, solver,
                    isDdagD=normal, verbose_level=0)
                values, vectors = get_value(measure(m,U))
                component = which in (:SM,:LM) ? abs : which in (:SR,:LR) ? real : imag
                reverse = which in (:LM,:LR,:LI)
                expected = sort(exact; by=component, rev=reverse)[1:10]
                @test length(values) == 10
                @test size(vectors) == (size(A,1),10)
                # Compare the selection metric at ties, and verify each returned
                # value/vector separately against the original problem.
                @test component.(values) ≈ component.(expected) atol=1e-9 rtol=0
                matched = Int[]
                key = "$normal/$solver/$which"
                for (i,value) in enumerate(values)
                    index = argmin(abs.(exact .- value))
                    push!(matched,index)
                    @test abs(exact[index]-value) < 1e-9
                    vector = vectors[:,i]
                    @test norm(A*vector-value*vector)/norm(vector) < 1e-9
                    vector ./= norm(vector)
                    vector .*= conj(vector[argmax(abs.(vector))])/abs(vector[argmax(abs.(vector))])
                    snapshots["$key/vector$index"] = vector
                    snapshots["$key/value$index"] = [value]
                end
                @test length(unique(matched)) == 10
            end
        end
        m = EigenvalueMeasurement(U; κ=0.12, nev=10, which=:SM, verbose_level=0)
        values, vectors = get_value(measure(m,m.D(U)))
        expected = sort(eigvals(dense); by=abs)[1:10]
        @test abs.(values) ≈ abs.(expected) atol=1e-9 rtol=0
        @test dense*vectors ≈ vectors*Diagonal(values) atol=1e-9
        normal = EigenvalueMeasurement(U; κ=0.12, isDdagD=true, verbose_level=0)
        @test_throws ErrorException measure(normal,normal.D(U))
    end
    return snapshots
end
end
