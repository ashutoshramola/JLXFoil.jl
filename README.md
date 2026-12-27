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
smaller step in angle or `restart!` often helps.

## How close is it to the original?

The port follows XFOIL 6.97 ([RobotLocomotion/xfoil](https://github.com/RobotLocomotion/xfoil), `d11a154`)
routine by routine, and the tests call the original Fortran, compiled in double precision, to compare.

- With the same math library, the panel method, boundary layer and Newton routines give bit-for-bit the same
  results in the tests, apart from one difference in the last bit. Panel placement agrees to 2e-13.
- In nine test sweeps (85 points, 77 of them converged; NACA and E387 airfoils, Mach 0 to 0.5, free and forced transition, fixed
  angle and fixed lift) CL and CD agree to about 1e-10, and the same points fail to converge.

XFOIL is normally built in single precision, so it can differ from both by about 0.001 in CL.

Known mistakes in the Fortran are kept, so results stay comparable, and marked `XFOIL quirk` in the code.
`fix_dilw = true` corrects one of them, a sign error in a wake derivative.

## Speed

Whole sweeps take 3 to 11 % less time than the Fortran (flang 23 `-O2`, double precision, one thread, Windows,
Julia 1.13), about 10 ms per viscous point. The Fortran also formats progress messages, which are discarded.
Routines that print nothing range from 18 % faster to 7 % slower. See `benchmark/`.

## Not included

Plotting, the interactive menus, inverse design (`MDES`, `QDES`), geometry editing (`GDES`), flap hinge
moments, and reading or writing polar files.

## Working on it

`docs/PORTING.md` maps every Julia function and field to its Fortran name. `] test` needs only Julia; to also
compare each routine with the Fortran, build the reference library first (`reference/README.md`).

## Licence

GPL-2.0-or-later, like XFOIL. XFOIL is by Mark Drela and Harold Youngren.
