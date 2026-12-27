# SPDX-License-Identifier: GPL-2.0-or-later
# Windows only. Repeats the routine tests with the port using the same math library as the Fortran.
# usage: julia test/strict.jl [spline panel ...]
module XFoil
include("samemath.jl")
for f in ("types", "spline", "linsolve", "closures", "geometry", "panel", "blsys", "marching", "newton", "operating_point", "api")
    include(joinpath(@__DIR__, "..", "src", f * ".jl"))
end
end
include("fortran.jl")
include("routines.jl")
lib = FortranRef.load("dp")
@testset "same math library" begin
    for f in ROUTINE_TESTS
        isempty(ARGS) || String(nameof(f))[6:end] in ARGS || continue
        f(lib)
    end
end
