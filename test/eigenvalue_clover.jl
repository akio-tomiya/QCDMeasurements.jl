module EigenvalueCloverTests
using Test, LinearAlgebra, Gaugefields, LatticeDiracOperators, QCDMeasurements

# Bulk field operations make the coefficient tests independent of explicit
# sparse-matrix support in the installed LatticeDiracOperators version.
function dense_operator(D, field)
    input, output = similar(field), similar(field)
    n = length(field)
    basis = zeros(ComplexF64, n)
    matrix = zeros(ComplexF64, n, n)
    for j in 1:n
        basis[j] = 1
        substitute_fermion!(input, basis)
        basis[j] = 0
        mul!(output, D, input)
        matrix[:, j] = convert_to_normalvector(output)
    end
    return matrix
end

function run(; process_grid=(1, 1, 1, 1))
    snapshots = Dict{String,Matrix{ComplexF64}}()
    lattice = (2, 2, 2, 4)
    kappa = 0.12
    # Use the same legacy fixture in every backend, including the same
    # precision conversion, instead of backend-specific random generation.
    legacy = Initialize_Gaugefields(3, 0, lattice...;
        condition="hot", randomnumber="Reproducible")
    mktempdir() do dir
        path = joinpath(dir, "links.jld2")
        save_configuration(path, legacy)
        @testset "Eigenvalue clover coefficient and boundaries" begin
            @test supported_fermions(EigenvalueMeasurement) == (:Wilson, :WilsonClover)
            for T in (ComplexF64, ComplexF32), bc in ([1, 1, 1, -1], [1, 1, 1, 1])
                U = gauge_configuration(lattice; colors=3, start=:cold,
                    eltype=T, process_grid, verbose=0)
                load_configuration!(U, path)
                field = Initialize_pseudofermion_fields(U[1], "Wilson";
                    nowing=true, boundarycondition=bc)
                output = similar(field)
                values = T[sin(i) + im*cos(2i) for i in 1:length(field)]
                substitute_fermion!(field, values)
                tol = T === ComplexF64 ? 2e-13 : 2e-6
                matrices = Dict{Float64,Matrix{ComplexF64}}()
                for cSW in (0.0, 1.0, 1.5, 1.5612)
                    @testset "$T $bc cSW=$cSW" begin
                        kw = EigenvalueMeasurement(U; fermiontype="WilsonClover",
                            κ=kappa, cSW, BoundaryCondition=bc, verbose_level=0)
                        fp = QCDMeasurements.Wilson_parameters(
                            hop=kappa, Clover_coefficient=cSW)
                        params = EigenvalueParameters(fermiontype="WilsonClover",
                            fermion_parameters=fp, BoundaryCondition=bc,
                            verbose_level=0, printvalues=false)
                        configured = EigenvalueMeasurement(U, params, nothing)
                        dictionary = prepare_measurement(U, Dict(
                            "methodname" => "Eigenvalue", "Dirac_operator" => "WilsonClover",
                            "hop" => kappa, "cSW" => cSW, "BoundaryCondition" => bc,
                            "verbose_level" => 0, "printvalues" => false))
                        direct_params = Dict{String,Any}("Dirac_operator" => "WilsonClover",
                            "κ" => kappa, "r" => 1.0, "cSW" => cSW,
                            "boundarycondition" => bc, "verbose_level" => 0)
                        direct = Dirac_operator(U, field, direct_params)
                        expected = dense_operator(direct, field)
                        actual = dense_operator(kw.D(U), field)
                        @test maximum(abs, actual - expected) < tol
                        @test sort(abs.(eigvals(actual))) ≈
                            sort(abs.(eigvals(expected))) atol=20tol rtol=0
                        for measurement in (kw, configured, dictionary)
                            @test measurement.D.D.cSW == cSW
                            @test measurement.D.boundarycondition == bc
                            mul!(output, measurement.D(U), field)
                            @test maximum(abs, convert_to_normalvector(output) - expected*values) < 10tol
                        end
                        matrices[cSW] = actual
                        snapshots["$T/$bc/$cSW"] = actual
                    end
                end
                # A nontrivial gauge field must respond to cSW; cold links
                # would hide a missing coefficient by having zero clover term.
                @test maximum(abs, matrices[1.0] - matrices[0.0]) > 1e-3
                @test maximum(abs, matrices[1.5] -
                    (matrices[0.0] + 1.5*(matrices[1.0]-matrices[0.0]))) < 10tol
                default = EigenvalueMeasurement(U; fermiontype="WilsonClover",
                    κ=kappa, BoundaryCondition=bc, verbose_level=0)
                @test default.D.D.cSW == 1.5612
                mul!(output, default.D(U), field)
                @test maximum(abs, convert_to_normalvector(output) - matrices[1.5612]*values) < 10tol
                # Plain Wilson accepts the shared parameter tuple but does
                # not acquire a clover term from its coefficient field.
                fp = QCDMeasurements.Wilson_parameters(hop=kappa, Clover_coefficient=1.5)
                params = EigenvalueParameters(fermiontype="Wilson", fermion_parameters=fp,
                    BoundaryCondition=bc, verbose_level=0, printvalues=false)
                wilson = EigenvalueMeasurement(U, params, nothing)
                mul!(output, wilson.D(U), field)
                @test maximum(abs, convert_to_normalvector(output) - matrices[0.0]*values) < 10tol
            end
            fp = QCDMeasurements.Wilson_parameters(hop=kappa, Clover_coefficient=1.5)
            params = EigenvalueParameters(fermiontype="Wilson", fermion_parameters=fp,
                verbose_level=0, printvalues=false)
            old = EigenvalueMeasurement(legacy, params, nothing)
            old_kw = EigenvalueMeasurement(legacy; fermiontype="Wilson", κ=kappa, verbose_level=0)
            @test construct_sparsematrix(old.D(legacy)) == construct_sparsematrix(old_kw.D(legacy))
        end
    end
    return snapshots
end
end
