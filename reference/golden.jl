# SPDX-License-Identifier: GPL-2.0-or-later
# Stores the original Fortran's polars in test/data/polars.txt, so the tests can run without a compiler.
using XFoil, Printf
include("../test/fortran.jl")
include("../test/cases.jl")
include("../test/polars.jl")
lib = FortranRef.load("dp")
open(joinpath(@__DIR__, "..", "test", "data", "polars.txt"), "w") do io
    println(io, "# XFOIL 6.97 (RobotLocomotion/xfoil d11a154), double precision, flang -O2. Written by reference/golden.jl")
    println(io, "# case alpha cl cd cd_friction cm xtr_top xtr_bottom converged")
    for (name, foil, kw, sweep) in POLAR_CASES, r in fortran_polar(lib, foil, kw, sweep)
        println(io, name, " ", join((@sprintf("%.12g", v) for v in r), " "))
    end
end
