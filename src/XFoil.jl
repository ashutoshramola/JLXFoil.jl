# SPDX-License-Identifier: GPL-2.0-or-later
"""
XFoil: a native Julia port of Mark Drela's XFOIL 6.97, for subsonic airfoil analysis.
"""
module XFoil

include("fortran_math.jl")
include("types.jl")
include("spline.jl")
include("linsolve.jl")
include("closures.jl")
include("geometry.jl")
include("panel.jl")
include("blsys.jl")
include("marching.jl")
include("newton.jl")
include("operating_point.jl")
include("api.jl")

export Airfoil, Settings, Solver, Result
export naca_airfoil, read_airfoil, unit_chord
export solve_alpha!, solve_cl!, iterate!, polar!, cl_polar!, restart!, set_reynolds!, set_mach!, surface

# Run one small sweep while the package is being precompiled, so that the compiled code is stored and the
# first result in a new session takes a fraction of a second instead of several.
if ccall(:jl_generating_output, Cint, ()) == 1
    let sol = Solver(naca_airfoil(2412); reynolds = 1e6)
        polar!(sol, (0.0, 1.0))
        cl_polar!(sol, (0.4, 0.5))
        show(devnull, solve_alpha!(sol, 2))
        solve_cl!(restart!(sol), 0.4)
        iterate!(sol)
        surface(sol)
    end
end

end # module
