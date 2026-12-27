# SPDX-License-Identifier: GPL-2.0-or-later
# Does the code work? Whether its numbers are right is the question of the separate suite in `validation`. The figures are tested in `test/plots`.
using Test, JLXFoil

@testset "JLXFoil" begin
    @testset "numerics" begin
        include("numerics.jl")
    end
    @testset "solver" begin
        include("solver.jl")
    end
    @testset "edge cases" begin
        include("edge_cases.jl")
    end
    @testset "output" begin
        include("output.jl")
    end
    include("design.jl")
end
