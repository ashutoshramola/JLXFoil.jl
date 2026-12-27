<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-text-dark.svg">
    <img src="docs/src/assets/logo-text.svg" alt="JLXFoil.jl" width="440">
  </picture>
</h1>

[![Tests](https://github.com/ashutoshramola/JLXFoil.jl/actions/workflows/test.yml/badge.svg)](https://github.com/ashutoshramola/JLXFoil.jl/actions/workflows/test.yml)
[![macOS](https://github.com/ashutoshramola/JLXFoil.jl/actions/workflows/macos.yml/badge.svg)](https://github.com/ashutoshramola/JLXFoil.jl/actions/workflows/macos.yml)

XFOIL in Julia: the methods of Mark Drela's program for analysing subsonic airfoils, written anew. It computes lift, drag,
pitching moment, transition and pressure distributions for viscous or inviscid flow. No Fortran is needed.

Needs Julia 1.13 or newer. Tested on Windows, Linux and macOS. To install it:

```julia
using Pkg
Pkg.add(url = "https://github.com/ashutoshramola/JLXFoil.jl")
```

Then:

```julia
using JLXFoil

foil = naca_airfoil(2412)                      # or read_airfoil("e387.dat")
sol = Solver(foil; reynolds = 1e6)

solve_alpha!(sol, 4)                           # one angle of attack, in degrees
solve_cl!(sol, 0.8)                            # the angle that gives CL = 0.8

p = pressures(sol)                             # p.x, p.y, p.cp, p.cp_inviscid along the airfoil
b = boundary_layer(sol)                        # b.top, b.bottom and b.wake: thicknesses, H, Cf, ...

save_airfoil("naca2412.dat", foil)             # files in XFOIL's formats
save_boundary_layer("naca2412.bl", sol)
save_pressures("naca2412.cp", sol)

points = polar!(restart!(sol), 0:2:18)         # a sweep
save_polar("naca2412.pol", sol, points)        # only the points that converged
```

Results are shown as tables. This is the sweep:

```
10 points, Re 1e+06, Mach 0
  alpha      CL       CD  CD pressure       Cm  xtr top  xtr bottom
────────────────────────────────────────────────────────────────────
  0.000  0.2371  0.00564      0.00122  -0.0520    0.652       0.680
  2.000  0.4496  0.00578      0.00166  -0.0481    0.526       0.967
  4.000  0.7146  0.00693      0.00230  -0.0573    0.398       1.000
  6.000  0.9019  0.00905      0.00360  -0.0505    0.212       1.000
  8.000  1.0875  0.01234      0.00611  -0.0445    0.066       1.000
 10.000  1.2674  0.01567      0.00937  -0.0381    0.032       1.000
 12.000  1.4090  0.02001      0.01394  -0.0265    0.022       1.000
 14.000  1.4922  0.02821      0.02256  -0.0127    0.017       1.000
 16.000  1.5304  0.04404      0.03904  -0.0071    0.015       1.000
 18.000  1.4703  0.07757      0.07343  -0.0147    0.014       1.000
```

`points` is an ordinary vector: `[p.cl for p in points]` or `filter(p -> p.converged, points)` work as usual. `pressures`
and the parts of `boundary_layer` can be passed to `DataFrame`, `CSV.write` and similar. An existing file is only
overwritten with `force = true`.

### Changing an airfoil

These functions return a new airfoil and leave the old one as it was. Lengths are in the units of the coordinates.

```julia
flapped = deflect_flap(foil, 10; x = 0.75)            # 10 degrees down, hinge at 75 % chord, mid-thickness
blunt   = set_te_gap(foil, 0.005; blend = 0.3)        # trailing edge gap, faded out over about 30 % chord
round   = scale_nose_radius(foil, 1.5)                # about 1.5 times the leading edge radius
thin    = set_thickness_camber(foil; thickness = 0.10)
flat    = scale_thickness_camber(foil; camber = 0.5)  # half the camber
aft     = move_thickness_camber(foil; x_thickness = 0.4)
thickness_camber(foil)                                # largest thickness and camber, and where they are
nose_radius(foil)

solve_alpha!(Solver(flapped; reynolds = 1e6), 4)
```

### Plots

Load [Makie](https://docs.makie.org) as well, as CairoMakie for pictures or as GLMakie for windows:

```julia
using CairoMakie

plot(sol)                                             # pressures and the airfoil
plot(boundary_layer(sol))                             # shape parameter, friction, thicknesses, edge velocity
plot(points)                                          # the polar
plot("plain" => points, "10° flap" => polar!(Solver(flapped; reynolds = 1e6), 0:2:12))
plot("plain" => foil, "10° flap" => flapped)
save("polar.png", plot(points))
```

![Pressures on a NACA 2412 at 4°](docs/images/pressures.png)
![Polars with and without flap](docs/images/polars.png)

In a figure of your own, `plot(figure[1, 2], sol)` puts everything in one place, and `lines!(axis, foil)` or `lines!(axis, pressures(sol))`
adds single curves to an axis.

`explore` opens a window with sliders for the angle of attack, the Reynolds and Mach numbers and a flap. The pressures and the boundary layer follow at once,
the polar as soon as you let go:

```julia
using GLMakie

explore(foil)
```

![The window of explore](docs/images/explore.png)

[examples/tour.jl](examples/tour.jl) draws the pictures step by step, [examples/explore.jl](examples/explore.jl) opens the window:

```
julia --project=examples -e "using Pkg; Pkg.instantiate()"
julia --project=examples examples/tour.jl
julia --project=examples examples/explore.jl 4415
```

### Good to know

Options go to `Solver` as keywords, for example `mach = 0.3`, `ncrit = 5`, `xtrip = (0.1, 0.1)` or
`npanel = 200`. `?JLXFoil.Settings` lists them all. Leave out `reynolds` for inviscid flow.

A point that does not converge has `converged == false`, and its numbers are not a solution. The solver has then tried everything it knows: the
boundary layer of the point before, a start from scratch, smaller steps, and the solutions at neighbouring angles (or lifts, if the lift is given). Sometimes `iterate!` still helps.

With `re_type` 2 or 3 the Reynolds number follows the lift, with `mach_type` 2 the Mach number. Then only points with a positive lift converge.

Some flows have several solutions, mostly near stall and at low Reynolds numbers. Which one you get can depend on the point before.

Coefficients assume a chord of 1. For coordinates in other units, use `Solver(unit_chord(foil); ...)`.

Solvers are independent of each other, so many airfoils can be analysed at once:

```julia
foils = [naca_airfoil(2400 + t) for t in 8:20]
polars = Vector{Any}(undef, length(foils))
Threads.@threads for i in eachindex(foils)     # start Julia with `-t auto`
    polars[i] = polar!(Solver(foils[i]; reynolds = 1e6), 0:10)
end
```

## Are the results right?

[docs/VALIDATION.md](docs/VALIDATION.md) answers this in detail. It is written by a program that compares with three kinds of references:

| Reference | Result |
|---|---|
| Exact potential flow, Kármán–Trefftz airfoils | lift within 0.2 % with 160 panels, error halves with twice as many |
| Exact laminar layers, Falkner–Skan | friction and thickness within 2 % |
| Wind tunnel, NACA 0012, Re 6e6 (NASA) | drag within 3 % on average up to 12°, lift 7 % higher than measured |
| Wind tunnel, Eppler 387, Re 6e4 to 3e5 (UIUC) | drag within 4 to 9 % on average |
| Original XFOIL 6.97, 13 polars | CL within 1e-7, CD within 1e-8; every point that converges there converges here |
| Original XFOIL 6.97, 1683 random points | CL within 1e-6, CD within 2e-7 where both converge to the same solution |

The differences to the measurements are those of the method: XFOIL has them too. Of the random points, which include very difficult ones, 1211 converge in both
programs, 240 only here, 7 only in XFOIL and 225 in neither. XFOIL arrives at the same result in 212 of the 240 if it comes from a neighbouring angle.
Two of the flows have several solutions, and the programs arrive at different ones. `validation/run.jl fortran cases=1:561` repeats this. The report covers the first 60 cases.

XFOIL is normally built in single precision, which changes CL by up to 0.0009 and CD by up to 0.00005 on these polars. The comparison uses a double precision
build. `Float32` works here too: `naca_airfoil(2412; T = Float32)`.

## Speed

Measured on Windows with Julia 1.13 against flang 23 `-O2`, double precision, one thread, on the 13 polars (`benchmark/speed.jl`):

| | |
|---|---|
| Viscous polars | 11 of 12 take 0.4 to 0.9 times the Fortran's time, about 5 to 15 ms per point; one, where a point needs a second attempt, 1.3 times |
| Inviscid polar | 1.1 times the Fortran's time, 0.5 ms per point |
| 8 threads, 16 threads | 3.9 and 5.5 times faster than one |
| New session | loading 0.6 s, first result 0.3 s, first table 0.6 s |

The matrices are small, so Julia's linear algebra is fastest with one thread: `using LinearAlgebra; BLAS.set_num_threads(1)`. This matters most if you use
Julia's threads for several airfoils.

## Not included

The interactive menus, inverse design, flap hinge moments, moving single points of an airfoil, and reading polar files.
[docs/PARITY.md](docs/PARITY.md) goes through XFOIL's commands.

## Working on it

[docs/DESIGN.md](docs/DESIGN.md) explains the ideas behind the code, where to find what, and how XFOIL's routines correspond to it.
[docs/logo.jl](docs/logo.jl) draws the logo, with streamlines computed by the package.
`] test` checks that the code works, and `test/plots` the figures. `julia --project=. validation/run.jl` checks that the numbers are right.
`julia --project=quality quality/run.jl` checks the package and its code with Aqua and JET.

## In honour of XFOIL

Mark Drela wrote XFOIL 1.0 in 1986, to combine the speed and accuracy of panel methods with a boundary layer that is solved together with the
outer flow, in a program that is easy to use. Harold Youngren gave it its plotting package and many improvements. The manual announced "THE last
update" in 2001, and people all over the world still design airfoils with it.

The method is theirs: the panels, the equations of the boundary layer and the wake, their solution together with the outer flow, and the prediction
of transition. This package writes it anew, for everyone who knows Julia but not Fortran, to read, to check and to build on. The name says so: Julia
and XFOIL. The authors opened the door themselves, in the manual of version 6.9:

> Feel free to muck with the code as you like, provided everything is done under the GPL agreement.

They have nothing to do with this project, and it is not a release of XFOIL. Please report mistakes here and do not trouble them. If you publish
results, please cite their work:

- M. Drela, *XFOIL: An Analysis and Design System for Low Reynolds Number Airfoils*, in T. J. Mueller (ed.), Low Reynolds Number Aerodynamics,
  Lecture Notes in Engineering 54, Springer, 1989.
- M. Drela and M. B. Giles, *Viscous-Inviscid Analysis of Transonic and Low Reynolds Number Airfoils*, AIAA Journal 25(10), 1347–1355, 1987.
- M. Drela, *Integral Boundary Layer Formulation for Blunt Trailing Edges*, AIAA-89-2166, 1989.

The original source is at [web.mit.edu/drela/Public/web/xfoil](https://web.mit.edu/drela/Public/web/xfoil/). To call the Fortran from Julia, there is
[Xfoil.jl](https://github.com/byuflowlab/Xfoil.jl).

## Licence

GPL-2.0-or-later, like XFOIL.
