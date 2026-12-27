# SPDX-License-Identifier: GPL-2.0-or-later
# A tour of XFoil.jl: solve points and sweeps, change an airfoil, and plot all of it.
#
#     julia --project=examples -e "using Pkg; Pkg.instantiate()"      once
#     julia --project=examples examples/tour.jl [folder]              writes the pictures to `folder`, or to `plots`

using XFoil, Plots

folder = isempty(ARGS) ? "plots" : ARGS[1]
mkpath(folder)
save(name) = savefig(joinpath(folder, name))

# ---- One point ----

foil = naca_airfoil(2412)
sol = Solver(foil; reynolds = 1e6)
display(solve_alpha!(sol, 4))

plot(sol)
save("pressures.png")

plot(boundary_layer(sol))
save("boundary_layer.png")

# ---- Sweeps: `plot!` adds another one to the same figure ----

plain = polar!(restart!(sol), -4:18)
display(plain)

flapped = deflect_flap(foil, 10; x = 0.75)
with_flap = polar!(Solver(flapped; reynolds = 1e6), -4:14)

plot(plain; label = "NACA 2412")
plot!(with_flap; label = "flap 10° down")
save("polars.png")

# ---- Reynolds numbers ----

sweep(reynolds) = polar!(Solver(foil; reynolds), 0:15)
plot(sweep(2e5); label = "Re 2e5")
plot!(sweep(1e6); label = "Re 1e6")
plot!(sweep(5e6); label = "Re 5e6")
save("reynolds.png")

# ---- Shapes ----

thin = set_thickness_camber(foil; thickness = 0.08)
plot(foil; label = "NACA 2412", title = "Changing an airfoil", fillalpha = 0, size = (850, 300), legend = :topright)
plot!(flapped; label = "flap 10° down", fillalpha = 0, linecolor = "#D55E00")
plot!(thin; label = "8 % thick", fillalpha = 0, linecolor = "#009E73")
save("shapes.png")

# ---- Your own plots: results are ordinary vectors ----

reliable = filter(p -> p.converged, plain)
best = argmax(p -> p.cl / p.cd, reliable)
plot([p.alpha for p in reliable], [p.cl / p.cd for p in reliable]; label = "", linewidth = 2, framestyle = :box,
     xguide = "angle of attack (°)", yguide = "CL / CD", title = "NACA 2412, Re 1 000 000")
scatter!([best.alpha], [best.cl / best.cd]; label = "best: $(round(Int, best.cl / best.cd)) at $(best.alpha)°")
save("glide_ratio.png")
