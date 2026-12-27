# Porting guide

How the Fortran in `source/xfoil/src` (XFOIL 6.97) maps to Julia. Data structures and the Fortran
variable behind every field are in `src/types.jl`.

## Rules

1. **Same arithmetic.** Keep the Fortran's order of operations, grouping, branches, loop order,
   iteration limits, thresholds and constants. Tests compare against the Fortran to about 1e-13.
   `A*B/C` stays `a*b/c`. Do not simplify, "improve" or merge formulas.
2. **Port what runs.** Skip commented-out code, plotting, prompts and `WRITE` statements. Where the
   Fortran warns about failed convergence, use `@debug`.
3. **Keep XFOIL's bugs**, with a `# XFOIL quirk:` comment. Never fix one silently.
4. **Literals:** every non-integer constant is written `T(0.29)`, where `T` is the element type, so
   that code works in `Float32` and `Float64`. Exactly representable ones (`0.5`, `2.0`) may be
   written as `T(0.5)` or as integers (`2 * x`), but never as bare `0.5` or `2.0`.
   Compute pi as `T(pi)`. `X**2` is `x^2`; `X**0.5` is `x^T(0.5)`; `SQRT` is `sqrt`.
5. **Fortran semantics to watch:** `SIGN(a,b)` is `copysign(abs(a), b)`; `INT`/assignment to integer
   truncates (`trunc(Int, x)`); integer division is `÷`; `ATAN2(y,x)` is `atan(y, x)`;
   `MAX`/`MIN` are `max`/`min`, which `src/fortran_math.jl` redefines to treat NaN as compiled Fortran does,
   like `sqrt`, `log` and `^` of negative numbers. Keep the argument order. A condition that guards a `GO TO`
   is inverted as `!(a <= b)`, not `a > b`, because NaN takes a different path; a `DO` variable keeps its value (last + 1) after the loop ends.
   Implicit typing: names starting with I-N are integers unless declared.
6. **Replace `GO TO`** with loops, `break`, `continue`, `if` and early `return`. `@goto` only if
   nothing else is clear.
7. **No globals, no allocation in inner loops.** State lives in the structs. Do not add or rename
   struct fields. Mutating functions end in `!` and take the mutated thing first.
8. **Type stable.** Use `where {T}` and `zero(T)`/`one(T)`. No `Any`, no untyped containers.
   Use `@inbounds` only on hot loops whose bounds are obvious. Never use `@fastmath` or `muladd`/`fma`.
9. **Local names** follow the Fortran in lower case (`hk2_t2`, `upw_ms`), so both can be read side by
   side. Comments explain the physics or the reason, for someone who does not know Fortran.
10. **Docstrings:** one to four lines saying what the function does, ending with the Fortran routine
    and file, like ``Fortran: `BLKIN` (xblsys.f)``.
11. Each file starts with `# SPDX-License-Identifier: GPL-2.0-or-later`. Files contain only function
    definitions (no `module`, no `using`, no `include`): `src/XFoil.jl` includes them all into one module.
12. Vectors passed to spline functions may be views. The number of points is `length(s)`, so callers
    pass `view(p.x, 1:p.n)` when the array also holds wake nodes.

In the tables, `sol` is a `Solver{T}`, `iv` an `Interval{T}`, `p` a `Panels{T}`.
Tuples list return values in order.

## src/spline.jl (spline.f)

| Julia | Fortran |
|---|---|
| `spline!(xs, x, s)` | SPLINE |
| `spline_derivs!(xs, x, s, xs1, xs2)` where 999 / -999 keep their special meaning | SPLIND |
| `spline_averaged!(xs, x, s)` | SPLINA |
| `tridiagonal_solve!(a, b, c, d)` | TRISOL |
| `spline_eval(ss, x, xs, s)` | SEVAL |
| `spline_deriv(ss, x, xs, s)` | DEVAL |
| `spline_deriv2(ss, x, xs, s)` | D2VAL |
| `spline_curvature(ss, x, xs, y, ys, s)` | CURV |
| `spline_curvature_deriv(ss, x, xs, y, ys, s)` | CURVS |
| `spline_invert(si, xi, x, xs, s)` returns the new `si` | SINVRT |
| `arc_length!(s, x, y)` | SCALC |
| `segmented_spline!(xs, x, s)` | SEGSPL |
| `segmented_spline_derivs!(xs, x, s, xs1, xs2)` | SEGSPLD |

The work arrays A, B, C may be allocated once per call.

## src/linsolve.jl (xsolve.f)

| Julia | Fortran |
|---|---|
| `gauss_solve!(z, r)`; `z` is n x n, `r` a vector of length n; solution in `r` | GAUSS with NRHS = 1 |
| `lu_factor!(a, pivot)`; whole square matrix, `pivot` gets INDX | LUDCMP |
| `lu_solve!(a, pivot, b)`; solution in `b`, which may be a view | BAKSUB |
| `solve_newton_system!(sol)`; uses `sol.newton`, `sol.bl`, `sol.panels.s`, `sol.settings.vaccel` | BLSOLV |

`march_mixed!` calls `gauss_solve!` with a 4 x 5 work matrix, so `n` is `length(r)`, not `size(z, 2)`.

## src/closures.jl (xblsys.f)

Pure functions of numbers. Returned derivatives are in the order of the Fortran arguments.

| Julia | returns | Fortran |
|---|---|---|
| `kinematic_shape(h, msq)` | hk, hk_h, hk_msq | HKIN |
| `laminar_dissipation(hk, rt)` | di, di_hk, di_rt | DIL |
| `wake_laminar_dissipation(hk, rt, corrected::Bool=false)` | di, di_hk, di_rt | DILW |
| `laminar_energy_shape(hk, rt, msq)` | hs, hs_hk, hs_rt, hs_msq | HSL |
| `laminar_friction(hk, rt, msq)` | cf, cf_hk, cf_rt, cf_msq | CFL |
| `turbulent_dissipation(hs, us, cf, st)` | di, di_hs, di_us, di_cf, di_st | DIT |
| `turbulent_energy_shape(hk, rt, msq)` | hs, hs_hk, hs_rt, hs_msq | HST |
| `turbulent_friction(hk, rt, msq, cffac)` | cf, cf_hk, cf_rt, cf_msq | CFT |
| `density_shape(hk, msq)` | hc, hc_hk, hc_msq | HCT |
| `amplification_rate(hk, th, rt)` | ax, ax_hk, ax_th, ax_rt | DAMPL |
| `amplification_rate2(hk, th, rt)` | ax, ax_hk, ax_th, ax_rt | DAMPL2 |
| `average_amplification(hk1, t1, rt1, a1, hk2, t2, rt2, a2, acrit, idampv)` | ax, ax_hk1, ax_t1, ax_rt1, ax_a1, ax_hk2, ax_t2, ax_rt2, ax_a2 | AXSET |

DILW quirk: the first term of `RCD_HK` should be `+1.10`, not `-1.10`. `corrected=true` uses the right sign.

## src/geometry.jl (naca.f, aread.f, xgeom.f, xutils.f, xfoil.f, xpanel.f, xgdes.f)

| Julia | Fortran |
|---|---|
| `naca_airfoil(designation::Integer; T=Float64, nside=120)::Airfoil{T}`; throws `ArgumentError` if not supported | NACA (first half), NACA4, NACA5 |
| `read_airfoil(path; T=Float64)::Airfoil{T}`; plain and labeled files with one element, any order, reversed to counterclockwise like LOAD | AREAD, LOAD |
| `leading_edge(x, xs, y, ys, s)` returns `s_le` | LEFIND |
| `expanding_spacing!(s, ds1, smax)`; `NN = length(s)` | SETEXP |
| `continuous_atan(y, x, thold)` | ATANC |
| `normal_vectors!(nx, ny, x, y, s)` | NCALC |
| `panel_angles!(p)` | APCALC |
| `te_geometry!(p)`; only ANTE, ASTE, DSTE, SHARP | TECALC (first half) |
| `make_panels(airfoil, settings)::Panels{T}` | PANGEN |
| `panels_from_points(airfoil)::Panels{T}` | ABCOPY |

`make_panels` builds plain vectors first, because corners can add nodes, then creates `Panels{T}(n)`.

## Shape changes: src/contour.jl, src/shape.jl, src/flap.jl (xgdes.f, xgeom.f, xtcam.f, sort.f)

These files are written for Julia instead of translated, so the rules on names and term order above do not apply. Points
are complex numbers and a `Spline` is called like a function. `Contour` is XFOIL's buffer airfoil. The tests require the same points
as the Fortran within 1e-9, except for the improvements listed in PARITY.md.

| Julia | Fortran |
|---|---|
| `opposite` | SOPPS |
| `deflect_flap`; `break_points`, `surfaces_at`, `merge_short_segments!` | FLAP; SSS, GETXYF, SCHECK |
| `set_te_gap` | TGAP |
| `scale_nose_radius`, `nose_radius` | LERAD, LERSCL |
| `thickness_camber`, `scale_thickness_camber`, `set_thickness_camber`, `move_thickness_camber` | TCBUF, TCSCAL and THKCAM, TCSET, HIPNT |
| `camber_and_thickness`, `peak`, `leftmost`, `in_order` | GETCAM, GETMAX, XLFIND, SORTOL |

## src/panel.jl (xpanel.f)

| Julia | Fortran |
|---|---|
| `streamfunction!(sol, i, xi, yi, nxi, nyi, siglin::Bool)` returns `(psi, psi_ni)`; fills `dzdg, dqdg, dzdm, dqdm, qtan1, qtan2`, `sigte`, `gamte` | PSILIN with GEOLIN = false |
| `wake_streamfunction!(sol, i, xi, yi, nxi, nyi)` fills `dzdm, dqdm` at `n+1:n+nw`; returns `(psi, psi_ni)` | PSWLIN |
| `solve_unit_vorticity!(sol)` | GGCALC |
| `wake_unit_velocity!(sol)` | QWCALC |
| `source_influence!(sol)` | QDCALC |
| `trace_wake!(sol)` | XYWAKE |
| `find_stagnation!(sol)` | STFIND |
| `map_stations!(sol)` | IBLPAN |
| `station_arc_lengths!(sol)`; also fills `wake_gap` | XICALC |
| `inviscid_edge_velocity!(sol)` | UICALC |
| `panel_velocity!(sol)` | QVFUE |
| `inviscid_velocity!(sol)` | QISET |
| `gamma_from_velocity!(sol)` | GAMQV |
| `move_stagnation!(sol)` | STMOVE |
| `edge_velocity_from_mass!(sol)` | UESET |

Leave out `GEOLIN` and image (`LIMAGE`) code and the `QF`/`Z_` terms. The source strength `SIG` is
always zero in the analysis code, so `PSI` and `PSI_NI` get no `SIG` terms; the `DZDM`/`DQDM`
sensitivities are still needed. `sol.panels.nw` is always `n ÷ 8 + 2`.

## src/blsys.jl (xblsys.f)

| Julia | Fortran |
|---|---|
| `set_primary!(iv, xsi, ami, cti, thi, dsi, dswaki, uei)` | BLPRV |
| `kinematics!(iv)` | BLKIN |
| `secondary_variables!(iv, ityp)` | BLVAR |
| `midpoint_friction!(iv, ityp)` | BLMID |
| `check_transition!(iv)` | TRCHEK, TRCHEK2 |
| `transition_equations!(iv)` | TRDIF |
| `interval_equations!(iv, ityp)` | BLDIF |
| `assemble_interval!(iv)` | BLSYS |
| `trailing_edge_equations!(iv, cte, tte, dte)` | TESYS |

`X1` is `iv.s1.x`, `HK2_T2` is `iv.s2.hk_t`, `CFM_U1` is `iv.cfm_u1`, `XT_A1` is `iv.xt_a1`.
Pass `iv.fix_dilw` to `wake_laminar_dissipation` and `iv.con.cffac` to `turbulent_friction`.

## src/marching.jl (xbl.f)

| Julia | Fortran |
|---|---|
| `limit_dstar(dstr, thet, msq, hklim)` returns the new `dstr` | DSLIM |
| `number_equations!(sol)` | IBLSYS |
| `set_trip!(sol, is)`; sets `sol.interval.xiforc` | XIFSET |
| `march_direct!(sol)` | MRCHUE |
| `march_mixed!(sol)` | MRCHDU |

## src/newton.jl (xbl.f)

| Julia | Fortran |
|---|---|
| `build_newton_system!(sol)` | SETBL |
| `update_solution!(sol)` | UPDATE |

`build_newton_system!` also copies `sol.settings.hvrat` and `sol.settings.fix_dilw` into `sol.interval`
before using them. The Fortran never sets HVRAT, so it is zero there.

## src/operating_point.jl (xfoil.f, xoper.f)

| Julia | Fortran |
|---|---|
| `set_mach_reynolds!(sol, cls)` sets `op.mach`, `op.re`; returns `(m_cls, r_cls)` | MRCL |
| `set_compressibility!(sol)` | COMSET |
| `pressure_coefficient!(cp, q, qinf, mach)`; length from `cp` | CPCALC |
| `integrate_forces!(sol)`; from `inviscid.gamma`; sets cl, cm, cd_pressure, cl_alpha, cl_msq | CLCALC |
| `integrate_drag!(sol)` | CDCALC |
| `te_strengths!(sol)`; calls `te_geometry!`, then SIGTE, GAMTE and their alpha derivatives | TECALC |
| `solve_alpha_inviscid!(sol)` for `op.alpha` | SPECAL |
| `solve_cl_inviscid!(sol)` for `op.cl_spec` | SPECCL |
| `solve_viscous!(sol, iterations)`; sets `valid.converged`, `op.iterations` | VISCAL |

The driver logic around these (OPER's ALFA, CL, ASEQ and CSEQ commands) lives in `src/api.jl`.

## src/output.jl (xfoil.f, xoper.f, iopol.f)

| Julia | Fortran |
|---|---|
| `boundary_layer(sol)`, by station | the values BLDUMP writes, by panel node |
| `save_boundary_layer`, `save_pressures` | BLDUMP, CPDUMP |
| `save_airfoil`, `save_polar` | SAVE, POLWRIT |

`fixed` and `general` reproduce Fortran's `Fw.d` and `G15.7`. The tests compare whole files, line by line.
`src/display.jl` has no Fortran counterpart: it prints results in the terminal with PrettyTables.
