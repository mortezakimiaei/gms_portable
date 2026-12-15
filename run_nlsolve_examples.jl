#!/usr/bin/env julia
#
# Solve selected scalarized GAMS MCP instances with NLsolve.jl.
#
# Build the native library from the package root:
#
#   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
#   cmake --build build -j2
#
# Install NLsolve once:
#
#   julia -e 'using Pkg; Pkg.add("NLsolve")'
#
# Run the three default examples:
#
#   julia run_nlsolve_examples.jl
#
# Or pass other scalarized GAMS files relative to the package root:
#
#   julia run_nlsolve_examples.jl MCPLIB/cycle1.gms MCPLIB/munson42.gms
#
# The mapping and Jacobian are evaluated by GMSPortable.jl and its
# native C++ shared library.

using LinearAlgebra
using Printf
using SparseArrays
import NLsolve

include(joinpath(@__DIR__, "GMSPortable.jl"))
using .GMSPortable

const MCP_TOL = 1.0e-8
const MAX_ITERATIONS = 1000

const DEFAULT_PROBLEMS = [
    "gms_standalone_mex/billups1_example.gms",
    "MCPLIB/cycle1.gms",
    "MCPLIB/munson42.gms",
]

# The GAMS starting level of billups1_example is zero. For the smooth
# Fischer--Burmeister reformulation, that point is a poor starting point
# for this nonmonotone scalar example. Use x0 = 1.5 for this demonstration.
# All other examples use the starting levels stored in their GAMS files.
const START_OVERRIDES = Dict(
    "billups1_example.gms" => [1.5],
    "billups1.gms" => [1.5],
    "billups2.gms" => [1.5],
    "billups3.gms" => [1.5],
)

function resolve_problem_path(file::AbstractString)
    return isabspath(file) ? file : normpath(joinpath(@__DIR__, file))
end

function latex_problem_name(file::AbstractString)
    name = splitext(basename(file))[1]
    return replace(name, "_" => raw"\_")
end

function initial_point(path::AbstractString, p::MCP)
    x0 = copy(p.x0)
    override = get(START_OVERRIDES, basename(path), nothing)
    if override !== nothing
        length(override) == p.n ||
            error("Initial-point override has the wrong dimension for $path")
        copyto!(x0, override)
    end
    return x0
end

function solve_mcp(file::AbstractString;
                   ftol::Float64 = MCP_TOL,
                   iterations::Int = MAX_ITERATIONS)

    path = resolve_problem_path(file)
    isfile(path) || error("GAMS problem file not found: $path")

    p = MCP(path)
    try
        x0 = initial_point(path, p)
        lb = copy(p.lb)
        ub = copy(p.ub)
        n = p.n

        length(x0) == n && length(lb) == n && length(ub) == n ||
            error("Inconsistent problem dimensions for $path")

        # Initialize NLsolve with the native mapping and sparse Jacobian.
        F0 = residual(p, x0)
        J0 = jacobian_sparse(p, x0)

        function f!(F, x)
            copyto!(F, residual(p, x))
            return nothing
        end

        function j!(J, x)
            # jacobian_sparse returns a CSC matrix. copyto! replaces its
            # numerical sparsity pattern as well as its stored values.
            copyto!(J, jacobian_sparse(p, x))
            return nothing
        end

        df = NLsolve.OnceDifferentiable(f!, j!, x0, F0, J0)

        result = NLsolve.mcpsolve(
            df, lb, ub, x0;
            reformulation = :smooth,
            method = :trust_region,
            ftol = ftol,
            xtol = 0.0,
            iterations = iterations,
        )

        x = copy(result.zero)
        Fx = residual(p, x)

        finite = all(isfinite, x) && all(isfinite, Fx)
        rho = finite ?
            norm(x - clamp.(x .- Fx, lb, ub), Inf) : Inf

        return (
            problem = latex_problem_name(path),
            n = n,
            iterations = result.iterations,
            converged = NLsolve.converged(result),
            rho = rho,
            accepted = finite && rho <= ftol,
            x0 = x0,
            solution = x,
        )
    finally
        close!(p)
    end
end

function main(files)
    results = NamedTuple[]
    failures = 0

    println("NLsolve.jl MCP integration")
    println("Problem\t\tn\tIterations\tConverged\tMCP residual\tResidual check")

    for file in files
        try
            row = solve_mcp(file)
            push!(results, row)

            rho_text = isfinite(row.rho) ? @sprintf("%.6e", row.rho) : "Inf"
            println(
                "$(row.problem)\t$(row.n)\t$(row.iterations)\t" *
                "$(row.converged)\t$(rho_text)\t$(row.accepted)"
            )
            println("  initial point = ", row.x0)
            println("  solution      = ", row.solution)
        catch err
            failures += 1
            println(stderr, "ERROR for $(file): ", sprint(showerror, err))
        end
    end

    println()
    println("% LaTeX rows for Table~\\ref{tab:nlsolve-example}:")
    for row in results
        converged_text = row.converged ? "yes" : "no"
        rho_text = isfinite(row.rho) ? @sprintf("%.3e", row.rho) : raw"\infty"
        println(
            "\\code{$(row.problem)} & $(row.n) & $(row.iterations) & " *
            "$(converged_text) & $(rho_text) \\\\"
        )
    end

    if isempty(results)
        println(stderr, "No solver results were produced.")
        return 1
    end

    all_accepted = all(row -> row.accepted, results)
    return failures == 0 && all_accepted ? 0 : 1
end

files = isempty(ARGS) ? DEFAULT_PROBLEMS : ARGS
exit(main(files))
