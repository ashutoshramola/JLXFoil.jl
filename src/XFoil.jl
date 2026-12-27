# SPDX-License-Identifier: GPL-2.0-or-later
"""
XFoil: a native Julia port of Mark Drela's XFOIL 6.97, for subsonic airfoil analysis.
"""
module XFoil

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
export naca_airfoil, read_airfoil
export solve_alpha!, solve_cl!, polar!, cl_polar!, restart!, set_reynolds!, set_mach!, surface

end # module
