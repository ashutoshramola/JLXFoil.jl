# SPDX-License-Identifier: GPL-2.0-or-later
# Stores polars of the original Fortran in validation/data/polars.txt, so that they can be compared without a Fortran compiler.
# usage: julia --project=. reference/golden.jl      (needs reference/build)
using XFoil, Logging, Printf
include("../validation/fortran_library.jl")
include("../validation/cases.jl")
include("../validation/fortran.jl")
lib = FortranRef.load("dp")
lib[:VACCEL] = 0.0      # solve the equations exactly
open(STORED, "w") do io
    println(io, "# XFOIL 6.97 (RobotLocomotion/xfoil d11a154), double precision, iterated beyond its own tolerance. Written by reference/golden.jl")
    println(io, "# case ", join(QUANTITIES, " "), " converged")
    for (name, foil, kw, sweep) in POLAR_CASES, p in fortran_polar(lib, foil, kw, sweep; extra = 3)
        println(io, name, " ", join((@sprintf("%.10g", p[q]) for q in (QUANTITIES..., :converged)), " "))
    end
end
