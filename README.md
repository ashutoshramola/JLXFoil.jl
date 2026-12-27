# XFoil.jl

XFOIL, Mark Drela's program for analysing subsonic airfoils, rewritten in Julia. It computes lift, drag,
pitching moment, transition and pressure distributions for viscous or inviscid flow. No Fortran is needed.

```julia
using XFoil

foil = naca_airfoil(2412)                      # or read_airfoil("e387.dat")
sol = Solver(foil; reynolds = 1e6)

solve_alpha!(sol, 4)                           # one angle of attack, in degrees
solve_cl!(sol, 0.8)                            # the angle that gives CL = 0.8
points = polar!(restart!(sol), -4:1:14)        # a sweep

cp = surface(sol)                              # x, y and Cp along the airfoil
```

```
alpha 4.0°  CL 0.7146  CD 0.00693  Cm -0.0573  xtr 0.398/1.0
```

Options go to `Solver` as keywords, for example `mach = 0.3`, `ncrit = 5`, `xtrip = (0.1, 0.1)` or
`npanel = 200`. `?XFoil.Settings` lists them all. Leave out `reynolds` for inviscid flow.

A point that does not converge has `converged == false`. Its numbers are not a solution. As in XFOIL, a
smaller step in angle or `restart!` often helps, and `iterate!` continues from where it stopped.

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
| First result in a new session | 0.04 s after loading; the whole script takes 0.3 s |

The Fortran built with `-O3 -march=native` was slower than with `-O2`: the port takes 0.75 to 0.96 times as long as
that. The Fortran also formats progress messages during sweeps, which are discarded. Time grows with the square of the
number of panels. See `benchmark/`.

## Not included

Plotting, the interactive menus, inverse design, geometry editing, flaps, and writing files.
[docs/PARITY.md](docs/PARITY.md) goes through every XFOIL command.

## Working on it

`docs/PORTING.md` maps every Julia function and field to its Fortran name. `] test` needs only Julia; it also
compares each routine and 60 random cases with the Fortran if the reference library is built
(`reference/README.md`). `julia test/strict.jl` repeats this with the Fortran's own math functions, where nearly
every comparison is exact, and `julia test/strict.jl random 1000 1100` runs other random cases.

## Licence

GPL-2.0-or-later, like XFOIL. XFOIL is by Mark Drela and Harold Youngren.
