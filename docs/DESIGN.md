# How the code is built

JLXFoil.jl uses the methods of XFOIL 6.97: the same panels, boundary layer equations, transition model and formulas for forces, so its results can
be compared with XFOIL's. The code itself is not a translation. This page explains its ideas and where to find what, also for readers who know
the Fortran.

## Ideas

- **A formula is written once.** XFOIL codes every derivative by hand, which is most of its boundary layer code. Here `linearize(f, x)` returns
  the value of `f` and its exact derivatives by automatic differentiation. To change the model, change the formula.
- **Kinds of flow are types.** `Laminar`, `Turbulent` and `WakeFlow` choose the formulas by dispatch: `friction(Laminar(), ...)`. In the same way, what
  lies upstream of a station decides about its equations: `Nose`, `Continues`, `Transitions` or `Merges`.
- **Points and velocities are complex numbers**, so rotating, projecting and measuring angles are single operations.
- **A `Spline` is a function**: `curve(s)`, `derivative(curve, s)`.
- **Values belong to nodes.** Every node of the airfoil and the wake has one `LayerState`. There are no separate numberings for panels, stations and
  equations.
- **Any precision.** `@anyprecision` gives the decimals in a formula the precision of its arguments, so all code works in `Float32` and `Float64`.
- **No global state.** Everything is in the `Solver`, so solvers can run on several threads at once.
- **A flow that does not exist gives `NaN`, not an error.** The point is then reported as not converged.

## From an airfoil to a result

| Step | File | Main names |
|---|---|---|
| Tools: derivatives, Newton's method, splines | `numerics.jl` | `linearize`, `newton`, `solve_small`, `Spline` |
| Options | `settings.jl` | `Settings` |
| Coordinates | `airfoil.jl` | `Airfoil`, `naca_airfoil`, `read_airfoil` |
| Outline with leading and trailing edge; shape changes | `contour.jl`, `shape.jl`, `flap.jl` | `Contour`, `deflect_flap` |
| Panels, close together where the outline is curved | `panels.jl` | `Panels` |
| Flow without friction, and how sources change it | `potential.jl` | `PotentialFlow`, `influence`, `Wake` |
| Formulas for boundary layers | `closures.jl` | `friction`, `dissipation`, `growth_rate` |
| Mach and Reynolds number | `conditions.jl` | `Conditions` |
| The three equations between two stations, transition | `intervals.jl` | `station`, `residuals`, `equations` |
| The layer on all nodes, solved station by station | `layer.jl` | `Layer`, `march!` |
| Layer and outer flow together, by Newton's method | `coupling.jl` | `NewtonSystem`, `newton_step!` |
| Lift, drag, moment | `forces.jl` | `lift`, `profile_drag`, `friction_drag` |
| Points and sweeps | `solver.jl` | `Solver`, `solve_alpha!`, `polar!` |
| Tables, files | `output.jl`, `display.jl` | `boundary_layer`, `save_polar` |

A viscous point goes like this. The flow without friction gives the speeds for a first march along the layer. Then each iteration marches once
to find the transition, builds the linear equations for all stations, and takes one Newton step. In these equations the unknowns of a station
are eliminated first, so that only the mass defect (speed times displacement thickness) at every node is left: one dense system with as
many equations as nodes.

## For readers of the Fortran

| XFOIL | Here |
|---|---|
| SPLINE, SEVAL, DEVAL, CURV | `Spline`, `derivative`, `curvature` |
| PANGEN, NCALC, APCALC | `Panels`, `attraction`, `node_places` |
| PSILIN, PSWLIN, GGCALC, QDCALC | `influence`, `PotentialFlow` |
| XYWAKE, QWCALC | `Wake` |
| HKIN, CFL, CFT, DIL, DILW, DIT, HSL, HST, HCT, DAMPL, DAMPL2 | the functions in `closures.jl` |
| BLKIN, BLVAR | `station` |
| BLDIF | `residuals`, `development` |
| TRCHEK, TRDIF | `amplify`, `equations(::Transitions, ...)` |
| TESYS | `Merges`, `merged` |
| MRCHUE, MRCHDU | `march!` with `GivenSpeed`, `NearPresent` |
| SETBL, BLSOLV, UPDATE | `station_equations`, `newton_step!`, `apply!` |
| STFIND, STMOVE | `Stagnation`, `move_stagnation!` |
| MRCL, COMSET | `mach_at`, `reynolds_at`, `Conditions` |
| CPCALC, CLCALC, CDCALC | `pressure`, `lift`, `profile_drag` |
| SPECAL, SPECCL, VISCAL | `solve_inviscid`, `solve_viscous!` |

What was changed on purpose:

- The Newton equations are solved exactly. XFOIL leaves out small terms (`VACC`) to save time, and a few of its derivatives are slightly wrong, for example
  in the dissipation of the wake. This changes the way to the solution, not the solution.
- A point that does not converge is tried again: without the old boundary layer, then with half steps, then from the solutions of neighbouring angles
  (`persist!`). XFOIL leaves this to the user.
- If the wake grows without limit at its end, the point counts as not converged (`wake_fades`). This solves the equations, but the drag has no meaning.
- At a given lift the wake follows the angle. XFOIL keeps the wake of the flow without friction, so that its answer differs slightly from the one at the
  same angle.
- If the Mach or Reynolds number depends on the lift, a point only counts as converged if they fit together. XFOIL goes on with a limit value if there
  is too little lift.
- A given lift only counts as reached if the solution has it.
- Improvements of the shape tools are listed in [PARITY.md](PARITY.md).

## Tests, validation and quality

Three separate questions:

- **Does the code work?** `test/` needs nothing but Julia and runs with `] test`. The figures have their own tests in `test/plots/`, because
  Makie needs about 200 packages, and the rest of the package 27. The file says how to run them.
- **Are the numbers right?** `julia --project=. validation/run.jl` compares with exact solutions, measurements and the original Fortran, and writes
  [VALIDATION.md](VALIDATION.md). The library for the Fortran is described in `reference/README.md`; without it, stored polars are used.
- **Is it well made?** `julia --project=quality quality/run.jl` runs [Aqua](https://github.com/JuliaTesting/Aqua.jl) on the package and
  [JET](https://github.com/aviatesk/JET.jl) on every public function. JET finds calls that would fail and values whose type the compiler
  cannot tell. It has its own environment, because JET depends closely on the version of Julia. A new public function must be added to its
  list. The extension for Makie is not covered.

After a change of the numerics, run the tests and the validation. A difference to the Fortran is not a fault by itself, but it must have a reason.

Every file starts with `# SPDX-License-Identifier: GPL-2.0-or-later`.
