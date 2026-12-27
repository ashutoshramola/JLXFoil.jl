# SPDX-License-Identifier: GPL-2.0-or-later
# Windows only. Repeats the routine tests with the port using the same math library as the Fortran.
# usage: julia test/strict.jl [spline panel design ... | random FIRST LAST]
module XFoil
for f in ("fortran_math", "types", "spline", "linsolve", "closures", "geometry", "contour", "flap", "shape", "panel", "blsys", "marching", "newton", "operating_point", "api")
    include(joinpath(@__DIR__, "..", "src", f * ".jl"))
    f == "fortran_math" && include("samemath.jl")
end
end
include("fortran.jl")
include("routines.jl")
include("random.jl")
include("design_fortran.jl")
lib = FortranRef.load("dp")
@testset "same math library" begin
    for f in (ROUTINE_TESTS..., test_design)
        isempty(ARGS) || String(nameof(f))[6:end] in ARGS || continue
        f(lib)
    end
    if isempty(ARGS) || ARGS[1] == "random"
        n = compare_random(lib, length(ARGS) == 3 ? (parse(Int, ARGS[2]):parse(Int, ARGS[3])) : 1:80)
        println(n)
        @test n.flag_differs == n.number_differs == 0
        @test n.worst < 1e-8
        @test n.recovered == n.nan && isfinite(n.worst_later)
    end
end
