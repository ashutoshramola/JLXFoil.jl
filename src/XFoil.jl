# SPDX-License-Identifier: GPL-2.0-or-later
"""
XFoil: a native Julia port of Mark Drela's XFOIL 6.97, for subsonic airfoil analysis.
"""
module XFoil

using PrettyTables: @crayon_str, TextHighlighter, TextTableFormat, pretty_table, text_table_borders__unicode_rounded
using Printf: Printf, @sprintf
import Tables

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
include("output.jl")
include("display.jl")

export Airfoil, Settings, Solver, Result
export naca_airfoil, read_airfoil, unit_chord
export solve_alpha!, solve_cl!, iterate!, polar!, cl_polar!, restart!, set_reynolds!, set_mach!
export surface, boundary_layer, save_airfoil, save_polar, save_boundary_layer, save_pressures

# Run one small sweep while the package is being precompiled, so that the compiled code is stored and the
# first result in a new session takes a fraction of a second instead of several.
if ccall(:jl_generating_output, Cint, ()) == 1
    let sol = Solver(naca_airfoil(2412); reynolds = 1e6)
        points = polar!(sol, (0.0, 1.0))
        cl_polar!(sol, (0.4, 0.5))
        point = solve_alpha!(sol, 2)
        print(devnull, point)
        for x in (point, points, sol, sol.settings, sol.airfoil, surface(sol), boundary_layer(sol))
            show(IOContext(devnull, :limit => true), MIME("text/plain"), x)
        end
        solve_cl!(restart!(sol), 0.4)
        iterate!(sol)
    end
end

end # module
