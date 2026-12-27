# SPDX-License-Identifier: GPL-2.0-or-later
using Test, XFoil
include("cases.jl")
include("fortran.jl")

@testset "XFoil" begin
    @testset "stored Fortran polars" begin
        stored = Dict{String,Vector{Vector{Float64}}}()
        for line in eachline(joinpath(@__DIR__, "data", "polars.txt"))
            startswith(line, '#') && continue
            f = split(line)
            push!(get!(stored, f[1], []), parse.(Float64, f[2:end]))
        end
        for (name, foil, kw, sweep) in POLAR_CASES
            @testset "$name" begin
                julia, fortran = julia_polar(foil, kw, sweep), stored[name]
                # The Fortran sweep ends after four failures in a row. More points may converge here, but not fewer.
                @test length(julia) >= length(fortran)
                @test all(((j, f),) -> j[8] >= f[8], zip(julia, fortran))
                for (j, f) in zip(julia, fortran)
                    j[8] == f[8] == 1 || continue
                    @test j[1] ≈ f[1] atol = 1e-3
                    @test j[2] ≈ f[2] atol = 1e-4
                    @test j[3] ≈ f[3] atol = 1e-5
                    @test j[4] ≈ f[4] atol = 1e-5
                    @test j[5] ≈ f[5] atol = 1e-4
                    @test j[6] ≈ f[6] atol = 1e-3 nans = true
                    @test j[7] ≈ f[7] atol = 1e-3 nans = true
                end
            end
        end
    end

    @testset "interface" begin
        sol = Solver(naca_airfoil(2412); reynolds = 1e6)
        r = solve_alpha!(sol, 4)
        @test r.converged
        @test r.cl ≈ 0.71459 atol = 1e-4
        @test solve_cl!(restart!(sol), 0.7).cl ≈ 0.7 atol = 1e-6
        @test length(pressures(sol).cp) == length(pressures(sol).x) == 160
        @test solve_alpha!(set_reynolds!(sol, 0), 4).cl ≈ 0.73757 atol = 1e-4
        @test_throws ArgumentError set_mach!(sol, 1.2)
        @test_throws ArgumentError naca_airfoil(23112)
        @test occursin("CL", sprint(show, r))
        single = solve_alpha!(Solver(naca_airfoil(2412; T = Float32); reynolds = 1e6), 4)
        @test single.cl isa Float32
        @test single.converged
        @test single.cl ≈ r.cl atol = 2e-3
    end

    @testset "edge cases" begin
        include("edge_cases.jl")
    end

    @testset "output" begin
        include("output.jl")
    end

    include("design.jl")
    include("plots.jl")

    # Needs reference/build (see reference/README.md)
    if FortranRef.available()
        include("routines.jl")
        lib = FortranRef.load("dp")
        @testset "each routine against the Fortran" begin
            for f in ROUTINE_TESTS
                f(lib)
            end
        end
        include("random.jl")
        @testset "random cases against the Fortran" begin
            n = compare_random(lib, 1:60)
            @info "random cases" n
            @test n.converged > 100
            @test n.number_differs == 0
            @test n.recovered == n.nan      # a NaN does not spread to the next point
            @test isfinite(n.worst_later)
            @test n.flag_differs <= 2       # rounding decides a few borderline points
        end
        @testset "public results against the Fortran" begin
            test_public(lib)
        end
        include("design_fortran.jl")
        test_design(lib)
        @testset "files against the Fortran" begin
            test_files(lib)
        end
    else
        @info "Fortran library not built: skipping the routine-by-routine comparison"
    end
end
