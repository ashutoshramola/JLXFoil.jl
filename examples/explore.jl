# SPDX-License-Identifier: GPL-2.0-or-later
# A window with sliders: the pressures and the boundary layer follow the angle, the Reynolds and Mach numbers and a flap.
#
#     julia --project=examples examples/explore.jl [NACA number or coordinate file]

using JLXFoil, GLMakie

name = isempty(ARGS) ? "2412" : ARGS[1]
foil = isfile(name) ? read_airfoil(name) : naca_airfoil(parse(Int, name))
wait(display(explore(foil)))
