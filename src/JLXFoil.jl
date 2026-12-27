# SPDX-License-Identifier: GPL-2.0-or-later
"""
JLXFoil: subsonic airfoil analysis in Julia, with the methods of Mark Drela's XFOIL 6.97.
"""
module JLXFoil

using ForwardDiff: Dual, Partials, partials, value
using LinearAlgebra: LU, Bidiagonal, Tridiagonal, diag, dot, issuccess, ldiv!, lu, lu!
using PrettyTables: @crayon_str, TextHighlighter, TextTableFormat, pretty_table, text_table_borders__unicode_rounded
using Printf: Printf, @sprintf
using StaticArrays: StaticArrays, FieldVector, SMatrix, SOneTo, SVector, Size, StaticMatrix, StaticVector, similar_type
import Tables

include("numerics.jl")
include("settings.jl")
include("airfoil.jl")
include("contour.jl")
include("flap.jl")
include("shape.jl")
include("panels.jl")
include("potential.jl")
include("closures.jl")
include("conditions.jl")
include("intervals.jl")
include("layer.jl")
include("forces.jl")
include("coupling.jl")
include("solver.jl")
include("output.jl")
include("display.jl")

export Airfoil, Settings, Solver, Result
export naca_airfoil, read_airfoil, unit_chord
export deflect_flap, set_te_gap, nose_radius, scale_nose_radius
export thickness_camber, set_thickness_camber, scale_thickness_camber, move_thickness_camber
export solve_alpha!, solve_cl!, iterate!, polar!, cl_polar!, restart!, set_reynolds!, set_mach!
export explore
export pressures, boundary_layer, save_airfoil, save_polar, save_boundary_layer, save_pressures

# Run one small sweep while the package is being precompiled, so that the compiled code is stored and the
# first result in a new session takes a fraction of a second instead of several.
if ccall(:jl_generating_output, Cint, ()) == 1
    let sol = Solver(naca_airfoil(2412); reynolds = 1e6)
        points = polar!(sol, (0.0, 1.0))
        cl_polar!(sol, (0.4, 0.5))
        point = solve_alpha!(sol, 2)
        print(devnull, point)
        for x in (point, points, sol, sol.settings, sol.airfoil, pressures(sol), boundary_layer(sol))
            show(IOContext(devnull, :limit => true), MIME("text/plain"), x)
        end
        for change in (deflect_flap(sol.airfoil, 5; x = 0.8), set_te_gap(sol.airfoil, 0.01), scale_nose_radius(sol.airfoil, 1.1),
                       set_thickness_camber(sol.airfoil; thickness = 0.1), move_thickness_camber(sol.airfoil; x_thickness = 0.35))
            nose_radius(change)
        end
        solve_cl!(restart!(sol), 0.4)
        iterate!(sol)
    end
end

end # module
