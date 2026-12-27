# XFoil.jl

XFOIL, Mark Drela's program for analysing subsonic airfoils, rewritten in Julia. It computes lift, drag,
pitching moment, transition and pressure distributions for viscous or inviscid flow. No Fortran is needed.

```julia
using XFoil

foil = naca_airfoil(2412)                      # or read_airfoil("e387.dat")
sol = Solver(foil; reynolds = 1e6)

solve_alpha!(sol, 4)                           # one angle of attack, in degrees
solve_cl!(sol, 0.8)                            # the angle that gives CL = 0.8

p = pressures(sol)                               # p.x, p.y, p.cp, p.cp_inviscid along the airfoil
b = boundary_layer(sol)                        # b.top, b.bottom and b.wake: thicknesses, H, Cf, ...

save_airfoil("naca2412.dat", foil)             # files in XFOIL's formats
save_boundary_layer("naca2412.bl", sol)
save_pressures("naca2412.cp", sol)

points = polar!(restart!(sol), 0:2:18)         # a sweep
save_polar("naca2412.pol", sol, points)        # only the points that converged
```

Results are shown as tables. This is the sweep:

```
10 points, Re 1e+06, Mach 0, 1 not converged
  alpha      CL       CD  CD pressure       Cm  xtr top  xtr bottom  converged
───────────────────────────────────────────────────────────────────────────────
  0.000  0.2371  0.00564      0.00122  -0.0520    0.652       0.679        yes
  2.000  0.4496  0.00578      0.00166  -0.0481    0.526       0.967        yes
  4.000  0.7146  0.00693      0.00230  -0.0573    0.398       1.000        yes
  6.000  0.9019  0.00905      0.00360  -0.0505    0.212       1.000        yes
  8.000  1.0875  0.01234      0.00611  -0.0445    0.066       1.000        yes
 10.000  1.2674  0.01567      0.00937  -0.0381    0.032       1.000        yes
 12.000  1.4090  0.02001      0.01394  -0.0265    0.022       1.000        yes
 14.000  1.4922  0.02821      0.02256  -0.0127    0.017       1.000        yes
 16.000  1.5304  0.04404      0.03904  -0.0071    0.015       1.000        yes
 18.000  1.4704  0.07758      0.07344  -0.0147    0.014       1.000         NO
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

Load [Plots.jl](https://docs.juliaplots.org) as well to plot results, airfoils and sweeps:

```julia
using Plots

plot(sol)                                             # pressures and the airfoil
plot(boundary_layer(sol))                             # shape parameter, friction, thicknesses, edge velocity
plot(points; label = "NACA 2412")                     # the polar
plot!(polar!(Solver(flapped; reynolds = 1e6), 0:2:12); label = "10° flap")
plot(foil)
```

### Good to know

Options go to `Solver` as keywords, for example `mach = 0.3`, `ncrit = 5`, `xtrip = (0.1, 0.1)` or
`npanel = 200`. `?XFoil.Settings` lists them all. Leave out `reynolds` for inviscid flow.

A point that does not converge has `converged == false`. Its numbers are not a solution. As in XFOIL, a
smaller step in angle or `restart!` often helps, and `iterate!` continues from where it stopped. The point after a
failed one can fail because of it, so call `restart!` first. `polar!` does not do that by itself.

Coefficients assume a chord of 1. For coordinates in other units, use `Solver(unit_chord(foil); ...)`.

Solvers are independent of each other, so many airfoils can be analysed at once:

```julia
foils = [naca_airfoil(2400 + t) for t in 8:20]
polars = Vector{Any}(undef, length(foils))
Threads.@threads for i in eachindex(foils)     # start Julia with `-t auto`
    polars[i] = polar!(Solver(foils[i]; reynolds = 1e6), 0:10)
end
```

## How close is it to the original?

The port follows XFOIL 6.97 ([RobotLocomotion/xfoil](https://github.com/RobotLocomotion/xfoil), `d11a154`)
routine by routine. The tests call the original Fortran, compiled in double precision, and compare.

| Comparison | Result |
|---|---|
| 13 sweeps, 109 points | the same 99 points converge; CL within 1.4e-10, CD within 1.1e-11 |
| 1755 random points, until a point in the sequence fails | 5 borderline points converge in only one of the two; converged values within 5e-6 |
| the same, after a failure | 21 more points converge in only one of the two; of 210 that converge in both, 208 agree within 2e-5 |
| 1785 random points, both using the same math library | 94 % are identical to the last bit; one point, after an earlier failure, converges in only one of the two; converged values within 4e-6 |

The sweeps cover NACA and E387 airfoils, Mach 0 to 0.6, free and forced transition, fixed angle and fixed lift.
The random cases also change settings between points.

After a failed point, both programs continue from whatever it left behind, so a difference in the last digit can
decide what happens next. The two points that disagree are a deeply stalled NACA 0605, for which the equations
have several solutions: CL is 0.72 in one program and 0.62 in the other. Use `restart!` after a failure if this
matters.

XFOIL is normally built in single precision. On the same 13 sweeps, that build differs from this port by up
to 0.0009 in CL and 0.00005 in CD, and 3 points converge in only one of them. `Float32` works here too
(`naca_airfoil(2412; T = Float32)`), but near stall and at low Reynolds number it can differ more.

Known mistakes in the Fortran are kept, so results stay comparable, and marked `XFOIL quirk` in the code.
`fix_dilw = true` corrects one of them, a sign error in a wake derivative.

Where the port deliberately differs, XFOIL's behaviour would mislead: settings and shapes without meaning are
refused, a failed point is never reported as converged because of an earlier success, a Mach number that does not
fit the lift counts as a failure, and a point that ends in NaN does not spoil the next one. There are warnings
where the compressibility correction is invalid.

## Speed

Measured on Windows with Julia 1.13 against flang 23 `-O2`, double precision, one thread.

| | |
|---|---|
| Whole sweeps | 0.87 to 1.01 times the Fortran's time, about 10 ms per viscous point |
| Solving the Newton system | 0.80 times |
| Building the Newton system | 1.07 times |
| Panel matrix, source influence | 0.96 and 1.01 times |
| 8 threads, 16 threads | 4.5 and 6.1 times faster than one |
| New session | loading 0.2 s, first result 0.04 s, first table 0.15 s |

The Fortran built with `-O3 -march=native` was slower than with `-O2`: the port takes 0.75 to 0.96 times as long as
that. The Fortran also formats progress messages during sweeps, which are discarded. Time grows with the square of the
number of panels. See `benchmark/`.

## Not included

The interactive menus, inverse design, flap hinge moments, moving single points of an airfoil, and reading polar files.
[docs/PARITY.md](docs/PARITY.md) goes through XFOIL's commands.

## Working on it

`docs/PORTING.md` maps every Julia function and field to its Fortran name. Run `] instantiate` once
to get the packages it uses. `] test` needs no Fortran, but if the reference library is built
(`reference/README.md`), it also compares each routine, 60 random cases and the files with the Fortran. `julia test/strict.jl` repeats this with the Fortran's own math functions, where nearly
every comparison is exact, and `julia test/strict.jl random 1000 1100` runs other random cases.

## Licence

GPL-2.0-or-later, like XFOIL. XFOIL is by Mark Drela and Harold Youngren.
