mutable struct Eigenvalue_measurement{Dim,TG,TD} <: AbstractMeasurement
    filename::Union{Nothing,String}
    _temporary_gaugefields::Temporalfields{TG}
    Dim::Int8
    #factor::Float64
    verbose_print::Union{Verbose_print,Nothing}
    printvalues::Bool
    D::TD
    nev::Int64
    which::Symbol
    isDdagD::Bool
    solver::String


    function Eigenvalue_measurement(
        U::Vector{T};
        filename=nothing,
        verbose_level=2,
        printvalues=false,
        fermiontype="Wilson",
        nev=10,
        which=:SM,
        mass=0.1,
        Nf=2,
        κ=1,
        r=1,
        cSW=1.5612,
        L5=2,
        M=-1,
        eps_CG=1e-14,
        MaxCGstep=3000,
        BoundaryCondition=nothing,
        isDdagD=false,
        solver="Arpack"
    ) where {T}
        _validate_eigenvalue_options(nev, which, solver)
        myrank = get_myrank(U)
        #=
        if U[1].mpi == false
            myrank = 0
        else
            myrank = U[1].myrank
        end
        =#
        if printvalues
            verbose_print = Verbose_print(verbose_level, myid=myrank, filename=filename)
        else
            verbose_print = nothing
        end
        Dim = length(U)
        if BoundaryCondition == nothing
            if Dim == 4
                boundarycondition = BoundaryCondition_4D_default
            elseif Dim == 2
                boundarycondition = BoundaryCondition_2D_default
            end
        else
            boundarycondition = BoundaryCondition
        end


        params, parameters_action, x, factor = make_fermionparameter_dict(U,
            fermiontype, mass,
            Nf,
            κ,
            r,
            L5,
            M,
            cSW=cSW,
            boundarycondition=boundarycondition,
        )

        params["eps_CG"] = eps_CG
        params["verbose_level"] = verbose_level
        params["MaxCGstep"] = MaxCGstep
        params["boundarycondition"] = boundarycondition

        D = Dirac_operator(U, x, params)
        TD = typeof(D)
        #println(params["boundarycondition"])
        #error("boundary")



        numg = 2
        _temporary_gaugefields = Temporalfields(U[1], num=numg)
        #_temporary_gaugefields = Vector{T}(undef, numg)
        #_temporary_gaugefields[1] = similar(U[1])
        #for i = 2:numg
        #    _temporary_gaugefields[i] = similar(U[1])
        #end

        return new{Dim,T,TD}(filename, _temporary_gaugefields,
            Dim, verbose_print, printvalues,
            D,
            nev, which, isDdagD, solver)

    end
end

#=
const eigenvalue_keys = ["verbose_level","printvalue","fermiontype","mass",
        "Nf",
        "κ",
        "r",
        "L5",
        "M",
]
=#

function Eigenvalue_measurement(
    U::Vector{T},
    params::Eigenvalue_parameters,
    filename="Eigenvalues.txt",
) where {T}

    params_tuple = fermionparameter_params(params)
    method = Eigenvalue_measurement(
        U;
        filename=filename,
        nev=params.nev,
        which=params.which,
        isDdagD=params.isDdagD,
        BoundaryCondition=params.BoundaryCondition,
        solver=params.solver,
        params_tuple...
    )
    return method

end


function measure(m::M, U::Vector{T}; additional_string="", maxiter=3000) where {M<:Eigenvalue_measurement,T<:AbstractGaugefields}
    Du = m.D(U)
    output = measure(m, Du; additional_string, maxiter, directflag=false)
    return output
end


function measure(m::M, Du; additional_string="", maxiter=3000, directflag=true) where {M<:Eigenvalue_measurement}
    #temps = get_temporary_gaugefields(m)
    #poly = calculate_Polyakov_loop(U, temps[1], temps[2])
    #println_verbose_level2(m.verbose_print,"constructing sparse matrix...")
    #Du = m.D(U)
    if m.isDdagD && directflag
        error("Input is a Dirac operator. then isDdagD should be false.")
    end
    Ds = construct_sparsematrix(Du)
    if m.isDdagD
        Ds = Ds' * Ds
    end
    vals, vectors = _measurement_eigenpairs(Ds; nev=m.nev, which=m.which,
        solver=m.solver, maxiter)
    measurestring = ""

    if m.printvalues
        #println_verbose_level2(U[1],"-----------------")
        for i = 1:length(vals)
            measurestring *= "$additional_string $i $(real(vals[i])) \t $(imag(vals[i])) \n"
        end
        measurestring *= "#eigenvectors\n"
        n1, n2 = size(vectors)
        for i = 1:n2
            for j = 1:n1
                v = vectors[j, i]
                measurestring *= "$additional_string $j $i $(real(v)) \t $(imag(v)) \n"
            end
        end
        #measurestring = "$additional_string $(real(poly)) $(imag(poly)) # poly"
        println_verbose_level2(m.verbose_print, measurestring)
        #println_verbose_level2(U[1],"-----------------")
    end
    output = Measurement_output((vals, vectors), measurestring)

    return output
end

function _validate_eigenvalue_options(nev, which, solver)
    nev isa Integer && nev > 0 || throw(ArgumentError("nev must be a positive integer"))
    which in (:SM, :LM, :SR, :LR, :SI, :LI) || throw(ArgumentError(
        "which must be :SM, :LM, :SR, :LR, :SI, or :LI"))
    solver in ("Arpack", "exact") || throw(ArgumentError("unsupported eigenvalue solver: $solver"))
    return nothing
end

# Apply the same selection to eigenvalues and columns of eigenvectors. Secondary
# keys only resolve exact ties; a degenerate cutoff need not have a unique basis.
function _eigenvalue_order(values, which)
    component = which in (:SM, :LM) ? abs : which in (:SR, :LR) ? real : imag
    return sortperm(values; by=z -> (component(z), real(z), imag(z)),
        rev=which in (:LM, :LR, :LI))
end

function _measurement_eigenpairs(A; nev, which, solver, maxiter=3000)
    _validate_eigenvalue_options(nev, which, solver)
    n = LinearAlgebra.checksquare(A)
    nev <= n || throw(ArgumentError("nev=$nev exceeds the matrix dimension $n"))
    maxiter > 0 || throw(ArgumentError("maxiter must be positive"))
    # ARPACK cannot return the whole spectrum (or n-1 values of a complex
    # matrix). Use the exact path instead of silently reducing the request.
    if solver == "exact" || nev >= n-1
        values, vectors = eigen(Matrix(A))
    else
        result = try
            if which == :SM
                # Largest |1/lambda| targets smallest |lambda| of the ORIGINAL
                # matrix. Asking for :SM after inversion would reverse this.
                eigs(A; nev, which=:LM, sigma=zero(eltype(A)),
                    ncv=min(n, max(20, 4nev)), maxiter)
            else
                eigs(A; nev, which, ncv=min(n, max(20, 4nev)), maxiter)
            end
        catch err
            if which == :SM && (err isa SingularException || err isa ZeroPivotException)
                # A zero eigenvalue makes the zero-shift factorization singular.
                # Exact diagonalization preserves zero modes without displacing
                # the target or silently dropping them.
                @warn "Zero-shift factorization is singular; using exact diagonalization to retain zero modes."
                nothing
            else
                rethrow()
            end
        end
        if isnothing(result)
            values, vectors = eigen(Matrix(A))
        else
            values, vectors, nconv = result[1:3]
            nconv >= nev && length(values) >= nev || error(
                "Arpack converged only $nconv eigenvalues; requested $nev")
        end
    end
    order = _eigenvalue_order(values, which)[1:nev]
    values, vectors = values[order], vectors[:, order]
    all(isfinite, values) && all(isfinite, vectors) || error("Non-finite eigenpairs returned by $solver")
    # A small Ritz residual alone cannot certify spectral completeness, but it
    # must hold for every returned pair in the original (uninverted) problem.
    scale = opnorm(A, Inf)
    for (i, value) in enumerate(values)
        v = view(vectors, :, i)
        residual = norm(A*v - value*v)
        bound = 1e-8 * max(scale + abs(value), eps(Float64)) * norm(v)
        isfinite(residual) && norm(v) > 0 && residual <= bound || error(
            "$solver eigenpair $i failed the true-residual check: $residual > $bound")
    end
    return values, vectors
end
