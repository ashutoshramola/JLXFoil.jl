# What XFOIL can do, and what this port can do

The commands of XFOIL 6.97's menus, grouped by purpose. Commands that only move between menus or change how
something is drawn (undo, zoom, window size, axis limits, hardcopy, names) are left out.

**In short:** the analysis itself is complete: every point XFOIL can solve can be solved here, except `CLI`. Hinge
moments, velocities off the surface, design, geometry editing, saving files and plotting are not ported.

## Analysis (OPER menu): ported

| XFOIL | Here |
|---|---|
| `ALFA`, `CL` | `solve_alpha!`, `solve_cl!` |
| `ASEQ`, `CSEQ` | `polar!`, `cl_polar!` |
| `!` (keep iterating) | `iterate!` |
| `INIT` | `restart!` |
| `VISC`, `RE`, `MACH` | `reynolds`, `mach`, or `set_reynolds!`, `set_mach!` |
| `TYPE` | `re_type`, `mach_type` |
| `ITER` | `max_iterations`, or `iterations` in each call |
| `VPAR`: `N`, `XTR`, `VACC`, `INIT` | `ncrit`, `xtrip`, `vaccel`, `restart!` |
| `DAMP` (second amplification model) | `amplification_model = 1` |
| `CPX`, `CPWR`, `CPMN` (pressures) | `surface(sol)` returns the numbers |
| `NACA`, `LOAD` | `naca_airfoil`, `read_airfoil` |
| `NORM`, `GDES` `UNIT` | `unit_chord` (by the true chord, also if the airfoil is inclined) |
| `PANE`, `PPAR` | `npanel`, `bunching`, `te_density`, `refine_density`, `refine_top`, `refine_bottom` |
| `XYCM` | `xref`, `yref` |
| `REVE` (point order) | not needed: points in either order are accepted |

## Analysis: computed, but not offered in a convenient form

| XFOIL | What exists |
|---|---|
| `DUMP`, `BL`, `VPLO` (displacement and momentum thickness, H, Cf, ...) | the arrays in `sol.bl`, by station rather than by x |
| `UE` (edge velocity) | `sol.bl.ue` |
| `CPV` (pressure vectors) | `surface(sol)` |
| `PCOP` (use the points as panels) | `XFoil.panels_from_points`, not exported |
| `VPAR`: `LAG`, `GB`, `CTR`, `CFAC`, `REST` (model constants) | `XFoil.BLConstants`, no setting |
| Sonic Cp shown on plots | `sol.op.cp_sonic` |

## Analysis: missing

| XFOIL | Purpose |
|---|---|
| `PACC`, `PWRT`, `PGET`, `PSUM`, `PLIS`, `PSOR`, `PREM`, `PDEL` | save, read and manage polar files |
| `CLI` | give the inviscid instead of the viscous lift |
| `FMOM`, `FNEW`, `HINC` | flap hinge moment |
| `VELS` | velocity at a point off the surface |
| `RGET`, `RDEL`, `CREF`, `FREF` | reference data for comparison |
| `WDEF`, `RDEF` | save and read settings |

## Geometry and design: missing

| XFOIL | Purpose |
|---|---|
| `SAVE`, `PSAV`, `ISAV`, `MSAV`, `USAV`, `DELI` | write coordinate files |
| `GDES`: `FLAP`, `TGAP`, `LERA`, `TFAC`, `TSET`, `HIGH`, `CAMB`, `SCAL`, `LINS`, `TRAN`, `ADEG`, `ARAD`, `DERO` | deflect a flap; change gap, nose radius, thickness, camber, scale, position, angle |
| `GDES`: `ADDP`, `MOVP`, `DELP`, `CORN`, `CADD`, `MODI`, `SYMM`; `HALF` | add, move or remove points, or redraw the contour |
| `GDES`: `CLIS`, `CANG`, `DIST` | list curvatures and corner angles, measure distances |
| `INTE`, `INTX` | blend two airfoils |
| `BEND`, `BENP` | structural section properties |
| `MDES` | full inverse design by conformal mapping |
| `QDES` | mixed inverse design by panel method |

## Plotting: missing

`surface(sol)` and the vector returned by `polar!` hold the numbers, for use with any Julia plotting package.

## Here, but not in XFOIL

- Many airfoils at once on several threads, and use from a program without files or menus.
- Any number of panels (XFOIL stops at 354), and double precision by default.
- The Lednicer file format, multi-element files without a prompt, and checks on the input.
- The wake length (`wake_length`), which XFOIL sets in its source code.
- A point that ends in NaN is reported and forgotten. XFOIL carries the NaN into the points that follow.
- `fix_dilw`, which corrects a wrong derivative, and `hvrat`, the Sutherland constant XFOIL never sets.

## Suggested order for the gaps

1. Boundary layer results along x, and polar and coordinate files: mostly bookkeeping, and often asked for.
2. Flap, trailing edge gap, thickness and camber changes: self-contained geometry routines.
3. Plot recipes as an optional extension.
4. Inverse design: `MDES` and `QDES` are separate solvers and a project of their own.
