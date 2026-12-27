# SPDX-License-Identifier: GPL-2.0-or-later
# A tour of JLXFoil.jl: solve points and sweeps, change an airfoil, and plot all of it.
#
#     julia --project=examples -e "using Pkg; Pkg.instantiate()"      once
#     julia --project=examples examples/tour.jl [folder]              writes the pictures to `folder`, or to `plots`

using JLXFoil, CairoMakie

folder = isempty(ARGS) ? "plots" : ARGS[1]
mkpath(folder)
picture(name, figure) = save(joinpath(folder, name), figure)

# ---- One point ----

foil = naca_airfoil(2412)
sol = Solver(foil; reynolds = 1e6)
display(solve_alpha!(sol, 4))

picture("pressures.png", plot(sol))
picture("boundary_layer.png", plot(boundary_layer(sol)))

# ---- Sweeps, alone or together ----

plain = polar!(restart!(sol), -4:18)
display(plain)

flapped = deflect_flap(foil, 10; x = 0.75)
with_flap = polar!(Solver(flapped; reynolds = 1e6), -4:14)
picture("polars.png", plot("NACA 2412" => plain, "flap 10° down" => with_flap))

sweep(reynolds) = polar!(Solver(foil; reynolds), 0:15)
picture("reynolds.png", plot("Re 2e5" => sweep(2e5), "Re 1e6" => sweep(1e6), "Re 5e6" => sweep(5e6)))

# ---- Shapes ----

thin = set_thickness_camber(foil; thickness = 0.08)
picture("shapes.png", plot("NACA 2412" => foil, "flap 10° down" => flapped, "8 % thick" => thin))

# ---- Your own plots: results are ordinary vectors ----

reliable = filter(p -> p.converged, plain)
ratio = [p.cl / p.cd for p in reliable]
best = argmax(ratio)

figure = Figure(size = (650, 420))
title = "NACA 2412, Re 1e6: best CL / CD is $(round(Int, ratio[best])) at $(reliable[best].alpha)°"
axis = Axis(figure[1, 1]; xlabel = "angle of attack (°)", ylabel = "CL / CD", title)
lines!(axis, [p.alpha for p in reliable], ratio; linewidth = 2)
scatter!(axis, reliable[best].alpha, ratio[best]; markersize = 12)
picture("glide_ratio.png", figure)
