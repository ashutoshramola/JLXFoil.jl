# What XFOIL can do, and what JLXFoil.jl can do

The commands of XFOIL 6.97's menus, grouped by purpose. Commands that only move between menus or change how
something is drawn (undo, zoom, window size, axis limits, hardcopy, names) are left out.

**In short:** the analysis is complete: every kind of operating point XFOIL offers is here, except `CLI`. The common shape changes (flap, trailing edge gap, nose radius, thickness, camber) and plots are there too. Hinge moments,
velocities off the surface, inverse design and editing single points are not included.

## Analysis (OPER menu): included

| XFOIL | Here |
|---|---|
| `ALFA`, `CL` | `solve_alpha!`, `solve_cl!` |
| `ASEQ`, `CSEQ` | `polar!`, `cl_polar!` |
| `!` (keep iterating) | `iterate!` |
| `INIT` | `restart!` |
| `VISC`, `RE`, `MACH` | `reynolds`, `mach`, or `set_reynolds!`, `set_mach!` |
| `TYPE` | `re_type`, `mach_type` |
| `ITER` | `max_iterations`, or `iterations` in each call |
| `VPAR`: `N`, `XTR`, `INIT` | `ncrit`, `xtrip`, `restart!` |
| `VPAR`: `VACC` | not needed: the equations are solved exactly |
| `DAMP` (second amplification model) | `amplification_model = 1` |
| `CPX`, `CPMN`, `CPWR` (pressures) | `pressures(sol)`, `save_pressures`; for `CPMN`, `minimum(pressures(sol).cp)` covers the airfoil but not the wake |
| `BL`, `VPLO`, `UE`, `DUMP` (thicknesses, H, Cf, N, edge velocity) | `boundary_layer(sol)`, `save_boundary_layer` |
| `PACC`, `PWRT` (polar files) | `save_polar`, after the sweep instead of during it |
| `SAVE`, `PSAV` (coordinate files) | `save_airfoil`; without a name line if the name is empty |
| `NACA`, `LOAD` | `naca_airfoil`, `read_airfoil` |
| `NORM`, `GDES` `UNIT` | `unit_chord` (by the true chord, also if the airfoil is inclined) |
| `PANE`, `PPAR` | `npanel`, `bunching`, `te_density`, `refine_density`, `refine_top`, `refine_bottom` |
| `XYCM` | `xref`, `yref` |
| `REVE` (point order) | not needed: points in either order are accepted |

## Analysis: computed, but not offered in a convenient form

| XFOIL | What exists |
|---|---|
| `VPLO`: shear stress coefficient | the square root of it is `shear` in `sol.point.layer.states`, by node |
| `CPV` (pressure vectors) | `pressures(sol)` |
| `PCOP` (use the points as panels) | `JLXFoil.Panels(points)` with complex points, not connected to `Solver` |
| `VPAR`: `LAG`, `GB`, `CTR`, `CFAC`, `REST` (model constants) | numbers in the formulas in `src/closures.jl` and `src/intervals.jl`, no setting |

## Analysis: missing

| XFOIL | Purpose |
|---|---|
| `PGET`, `PSUM`, `PLIS`, `PSOR`, `PREM`, `PDEL` | read and manage polar files |
| `CLI` | give the inviscid instead of the viscous lift |
| `FMOM`, `FNEW`, `HINC` | flap hinge moment |
| `VELS` | velocity at a point off the surface |
| `RGET`, `RDEL`, `CREF`, `FREF` | reference data for comparison |
| Sonic Cp shown on plots | where the flow becomes supersonic |
| `WDEF`, `RDEF` | save and read settings |

## Changing the shape (GDES menu): included

| XFOIL | Here |
|---|---|
| `FLAP` | `deflect_flap` |
| `TGAP` | `set_te_gap` |
| `LERA` | `scale_nose_radius`, `nose_radius` |
| `TFAC`, `TSET` | `scale_thickness_camber`, `set_thickness_camber` |
| `HIGH` | `move_thickness_camber` |
| thickness and camber printed by `TFAC`, `TSET`, `HIGH` | `thickness_camber` |

These give XFOIL's results for ordinary airfoils and changes, except where XFOIL's own result is wrong:

- Thickness and camber are measured from the chord line, so an inclined or moved airfoil has the same values. XFOIL measures them in x and y.
- `FLAP` can fold a surface the wrong way (NACA 2412, hinge at 0.9, 20° up), which makes the outline cross itself, and it can
  mistake a hinge just outside the airfoil for one inside. Here the ends are put in order, and a flap that cannot work is refused.
- `TGAP` misses the requested gap if the trailing edge was closed or is slanted.
- `HIGH` leaves waves at the nose: moving the camber peak of a NACA 4412 from 0.40 to 0.45 changes its nose radius from 0.014 to
  0.0002. Here each point takes the camber and thickness the airfoil had at the corresponding place, and the radius stays 0.014.
  Behind 5 % chord both agree within 0.00004.

## Geometry and design: missing

| XFOIL | Purpose |
|---|---|
| `ISAV`, `MSAV`, `USAV`, `DELI` | write coordinates in other formats |
| `GDES`: `CAMB` | edit the camber line, or add camber from a load distribution |
| `GDES`: `SCAL`, `LINS`, `TRAN`, `ADEG`, `ARAD`, `DERO` | scale, move or rotate: build a new `Airfoil(name, x, y)` from changed coordinates |
| `GDES`: `ADDP`, `MOVP`, `DELP`, `CORN`, `CADD`, `MODI`, `SYMM`; `HALF` | add, move or remove points, or redraw the contour |
| `GDES`: `CLIS`, `CANG`, `DIST` | list curvatures and corner angles, measure distances |
| `INTE`, `INTX` | blend two airfoils |
| `BEND`, `BENP` | structural section properties |
| `MDES` | full inverse design by conformal mapping |
| `QDES` | mixed inverse design by panel method |

## Plotting: with Makie

`plot` works on an airfoil, a solver, `pressures(sol)`, `boundary_layer(sol)` and the points of a sweep. `explore` opens a window
with sliders, in which the pressures, the boundary layer and the polar follow the angle, the Reynolds and Mach numbers and a flap. Not there: pressure
vectors (`CPV`), the sonic pressure line, and reference data on the same plot.

## Here, but not in XFOIL

- Many airfoils at once on several threads, and use from a program without files or menus.
- Any number of panels (XFOIL stops at 354), and double precision by default.
- The Lednicer file format, multi-element files without a prompt, and checks on the input.
- The wake length (`wake_length`), which XFOIL sets in its source code.
- A point that ends in NaN is reported and forgotten. XFOIL carries the NaN into the points that follow.
- A difficult point is tried again without the old boundary layer, with smaller steps and from neighbouring angles, and more points converge.
- `hvrat`, the Sutherland constant XFOIL never sets.

## Suggested order for the gaps

1. Flap hinge moments (`FMOM`) and reading polar files (`PGET`): small.
2. Inverse design: `MDES` and `QDES` are separate solvers and a project of their own.
