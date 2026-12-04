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
    @testset "Dense guard through public configuration paths" begin
        n = size(dense, 1)
        exact = eigvals(dense)
        expected_imaginary = sort(imag.(exact))[1:3]
        for limit in (0, -1, 1.5, true)
            @test_throws ArgumentError EigenvalueMeasurement(U; max_dense_dimension=limit)
        end
        @test EigenvalueParameters().max_dense_dimension == 4096
        @test !EigenvalueParameters().allow_large_dense
        for allow in (false, true)
            # Imaginary parts can tie within roundoff, including at the cutoff.
            # Check the selection metric and each eigenpair independently.
            kw = EigenvalueMeasurement(U; κ=0.12, solver="exact", nev=3, which=:SI,
                max_dense_dimension=n-1, allow_large_dense=allow, verbose_level=0)
            params = EigenvalueParameters(solver="exact", nev=3, which=:SI,
                fermion_parameters=QCDMeasurements.Wilson_parameters(hop=0.12),
                max_dense_dimension=n-1, allow_large_dense=allow,
                verbose_level=0, printvalues=false)
            configured = EigenvalueMeasurement(U, params, nothing)
            dictionary = prepare_measurement(U, Dict(
                "methodname" => "Eigenvalue", "hop" => 0.12, "solver" => "exact",
                "nev" => 3, "which" => :SI, "max_dense_dimension" => n-1, "allow_large_dense" => allow,
                "verbose_level" => 0, "printvalues" => false))
            for (route, m) in enumerate((kw, configured, dictionary))
                @test m.allow_large_dense == allow
                @test m.max_dense_dimension == n-1
                if allow
                    values, vectors = get_value(measure(m, U))
                    @test length(values) == 3
                    @test size(vectors) == (n, 3)
                    @test imag.(values) ≈ expected_imaginary atol=1e-9 rtol=0
                    @test dense*vectors ≈ vectors*Diagonal(values) atol=1e-9
                    snapshots["dense-opt-in/$route/values"] = values
                    matched = Int[]
                    for i in 1:3
                        index = argmin(abs.(exact .- values[i]))
                        push!(matched, index)
                        @test abs(exact[index] - values[i]) < 1e-9
                        v = vectors[:, i]
                        @test norm(dense*v - values[i]*v)/norm(v) < 1e-9
                        v ./= norm(v)
                        v .*= conj(v[argmax(abs.(v))])/abs(v[argmax(abs.(v))])
                        snapshots["dense-opt-in/$route/vector$i"] = v
                    end
                    @test length(unique(matched)) == 3
                else
                    @test_throws "allow_large_dense=true" measure(m, U)
                    @test_throws "allow_large_dense=true" measure(m, m.D(U))
                    # This input has a size but no LDO sparse builder: the
                    # size error must occur before attempting construction.
                    @test_throws "allow_large_dense=true" measure(m, Diagonal(zeros(n)))
                end
            end
        end
        for normal in (false, true)
            m = EigenvalueMeasurement(U; κ=0.12, nev=n-1, isDdagD=normal,
                max_dense_dimension=n-1, verbose_level=0)
            @test_throws "near-full or full spectrum" measure(m, U)
        end
    end
    return snapshots
end
end
