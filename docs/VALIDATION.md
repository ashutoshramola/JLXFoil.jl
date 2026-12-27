# Validation

Written by `validation/run.jl` with Julia 1.13.5. Do not edit.

## Exact solutions

No airfoil program is involved here: the reference values follow from formulas.

### Potential flow: Kármán–Trefftz airfoils at 4°

The error in lift halves with twice as many panels.

| airfoil | panels | CL | exact | error | rms error of Cp |
|---:|---:|---:|---:|---:|---:|
| cambered, 10° trailing edge | 80 | 0.99224 | 0.99625 | 4e-03 | 5e-03 |
| cambered, 10° trailing edge | 160 | 0.99448 | 0.99625 | 2e-03 | 1e-03 |
| cambered, 10° trailing edge | 320 | 0.99543 | 0.99625 | 8e-04 | 5e-04 |
| symmetric, 15° trailing edge | 80 | 0.49745 | 0.49801 | 6e-04 | 4e-03 |
| symmetric, 15° trailing edge | 160 | 0.49773 | 0.49801 | 3e-04 | 9e-04 |
| symmetric, 15° trailing edge | 320 | 0.49787 | 0.49801 | 1e-04 | 3e-04 |

### Laminar boundary layers: Falkner–Skan flows u = x^m

XFOIL's formulas are fits to these flows, so a small difference remains.

| flow | m | θ√Re/x | exact | H | exact | cf√Re | exact |
|---:|---:|---:|---:|---:|---:|---:|---:|
| slowing down | -0.05 | 0.7548 | 0.7515 | 2.7615 | 2.8182 | 0.4331 | 0.427 |
| flat plate (Blasius) | 0.0 | 0.666 | 0.6641 | 2.5681 | 2.5911 | 0.666 | 0.6641 |
| wedge of 90° | 0.33 | 0.4282 | 0.429 | 2.304 | 2.2969 | 1.5141 | 1.5149 |
| stagnation point (Hiemenz) | 1.0 | 0.2912 | 0.2923 | 2.2295 | 2.2162 | 2.4636 | 2.4652 |

### Turbulent flat plate

Friction against the formula of Kármán and Schoenherr, which describes measurements.

| Re_θ | cf | formula | difference | H |
|---:|---:|---:|---:|---:|
| 1000 | 0.00393 | 0.00425 | -7.6 % | 1.45 |
| 3000 | 0.00314 | 0.00334 | -5.8 % | 1.393 |
| 10000 | 0.00252 | 0.00263 | -4.2 % | 1.344 |
| 30000 | 0.00211 | 0.00217 | -2.9 % | 1.309 |

### Number of panels: NACA 2412, Re = 1e6, 4°

| panels | CL | CD |
|---:|---:|---:|
| 80 | 0.716 | 0.006876 |
| 120 | 0.7151 | 0.006898 |
| 160 | 0.7146 | 0.006933 |
| 240 | 0.7147 | 0.006944 |
| 320 | 0.7149 | 0.006948 |

## Measurements

These differences say how good the method is, not only how good the program is: XFOIL has the same ones.
The sources are named in the files in `validation/data`.

### NACA 0012, transition fixed at 5 % chord, Re = 6e6, Mach 0.15 (Ladson, NASA TM 4074)

| α | CL measured | CL | CD measured | CD | difference |
|---:|---:|---:|---:|---:|---:|
| -4.04 | -0.442 | -0.469 | 0.00871 | 0.00826 | -5.1 % |
| -2.14 | -0.238 | -0.249 | 0.008 | 0.00802 | +0.2 % |
| -0.05 | -0.013 | -0.006 | 0.00809 | 0.00792 | -2.1 % |
| 2.05 | 0.212 | 0.238 | 0.00816 | 0.00801 | -1.9 % |
| 4.04 | 0.432 | 0.469 | 0.00823 | 0.00826 | +0.4 % |
| 6.09 | 0.655 | 0.704 | 0.00885 | 0.00888 | +0.4 % |
| 8.3 | 0.887 | 0.951 | 0.0105 | 0.01022 | -2.6 % |
| 10.12 | 1.071 | 1.149 | 0.01201 | 0.01169 | -2.7 % |
| 11.13 | 1.168 | 1.256 | 0.01239 | 0.01265 | +2.1 % |
| 12.12 | 1.26 | 1.357 | 0.01332 | 0.01383 | +3.8 % |
| 13.08 | 1.346 | 1.451 | 0.01503 | 0.01514 | +0.7 % |
| 14.22 | 1.436 | 1.555 | 0.01625 | 0.01703 | +4.8 % |
| 15.26 | 1.513 | 1.638 | 0.019 | 0.01788 | -5.9 % |
| 16.3 | 1.574 | 1.69 | 0.02218 | 0.0209 | -5.8 % |

The table shows one of three kinds of grit. Over all three, up to 12°, the drag differs by 3.2 % (root mean square), and
the lift is 7.0 % larger than measured.

### NACA 0012, pressure on the upper surface, Re = 2.88e6 (Gregory and O'Reilly, ARC R&M 3726)

| α | CL | lowest Cp measured | computed at the same places | rms difference behind 2 % chord |
|---:|---:|---:|---:|---:|
| 0 | 0.0 | -0.42 | -0.41 | 0.017 |
| 10 | 1.116 | -5.24 | -5.73 | 0.034 |
| 15 | 1.549 | -10.18 | -10.84 | 0.098 |

The measured values were digitised from a photocopy, and close to the nose the pressure changes too quickly for that.

### Eppler 387 with laminar separation bubbles (UIUC Low-Speed Airfoil Tests, volume 1)

Angles from -3° to 7°. Points that do not converge are left out.

| Re | points | rms difference of CL | mean CD measured | mean CD | rms difference of CD |
|---:|---:|---:|---:|---:|---:|
| 61000 | 7 of 7 | 0.051 | 0.0315 | 0.0326 | 8.9 % |
| 101000 | 7 of 7 | 0.077 | 0.0192 | 0.0182 | 6.9 % |
| 151600 | 7 of 7 | 0.103 | 0.0146 | 0.0136 | 7.2 % |
| 202300 | 7 of 7 | 0.091 | 0.0123 | 0.0118 | 4.7 % |
| 303000 | 7 of 7 | 0.089 | 0.0103 | 0.01 | 4.7 % |

## The original Fortran

Both programs solve the same discrete equations. Here both are iterated beyond XFOIL's own tolerance, so that only real
differences remain. The library is XFOIL 6.97, compiled in double precision.

### Polars

Largest differences over all points that converge in both programs.

| polar | converged | here | α | CL | CD | CD pressure | Cm | x top | x bottom |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| naca2412_re1e6 | 19 of 19 | 19 | 2e-15 | 4e-08 | 3e-09 | 1e-09 | 1e-08 | 3e-07 | 1e-06 |
| naca0012_re1e6 | 13 of 13 | 13 | 2e-15 | 5e-08 | 3e-09 | 4e-09 | 2e-08 | 9e-08 | 7e-07 |
| naca0012_m05 | 6 of 7 | 7 | 9e-16 | 6e-08 | 9e-10 | 3e-10 | 1e-08 | 1e-07 | 2e-07 |
| naca4415_re3e6 | 11 of 12 | 12 | 2e-15 | 6e-08 | 3e-09 | 2e-09 | 1e-08 | 3e-07 | 3e-07 |
| naca2412_tripped | 7 of 7 | 7 | 9e-16 | 4e-10 | 5e-12 | 4e-13 | 4e-12 | 7e-11 | 3e-17 |
| naca23012_cl | 1 of 5 | 5 | 7e-08 | 3e-17 | 3e-12 | 7e-12 | 2e-09 | 4e-09 | 2e-09 |
| naca2412_fixed_lift | 4 of 4 | 4 | 9e-16 | 9e-08 | 2e-09 | 9e-10 | 3e-08 | 2e-07 | 1e-06 |
| e387_re2e5 | 11 of 13 | 13 | 9e-16 | 2e-09 | 2e-10 | 1e-10 | 5e-10 | 8e-09 | 2e-10 |
| naca2412_cl_type2 | 6 of 6 | 6 | 4e-07 | 1e-16 | 2e-09 | 2e-10 | 1e-08 | 3e-07 | 7e-07 |
| trip_at_nose | 6 of 7 | 7 | 9e-16 | 5e-08 | 1e-10 | 1e-10 | 1e-08 | 2e-20 | 1e-08 |
| naca3506_high_re | 4 of 4 | 4 | 1e-08 | 1e-16 | 4e-11 | 2e-11 | 3e-10 | 8e-09 | 6e-09 |
| naca3405_low_re | 7 of 7 | 7 | 9e-16 | 1e-08 | 8e-10 | 2e-09 | 7e-09 | 2e-07 | 4e-11 |
| naca2412_inviscid | 5 of 5 | 5 | 2e-15 | 2e-10 | 0 | 4e-12 | 5e-12 | 0 | 0 |

### Random airfoils and conditions

Cases 1 to 60, 180 points: Reynolds numbers from 5e4 to 5e7, Mach numbers up to 0.6, transition, panels, given angle or
given lift. 132 points converge in both programs, 22 only here, 0 only in the Fortran, 26 in neither.

In 21 of the 22 points that converge only here, the Fortran arrives at the same result if it comes from a neighbouring angle.

| difference | α | CL | CD | CD pressure | Cm | x top | x bottom |
|---:|---:|---:|---:|---:|---:|---:|---:|
| median | 0 | 8e-11 | 7e-11 | 2e-11 | 2e-10 | 6e-10 | 3e-10 |
| 90 % | 1e-08 | 3e-08 | 2e-09 | 9e-10 | 7e-09 | 7e-08 | 2e-07 |
| 99 % | 2e-07 | 3e-07 | 9e-09 | 9e-09 | 1e-07 | 1e-06 | 6e-07 |
| largest | 1e-06 | 4e-07 | 1e-08 | 1e-08 | 2e-07 | 1e-06 | 2e-06 |

### Shape tools

Largest distance between the points of the two shapes. `TGAP` and `HIPNT` differ because the Fortran is inexact there, see
[PARITY.md](PARITY.md).

| command | shapes | largest difference |
|---:|---:|---:|
| FLAP | 943 | 5e-14 |
| HIPNT | 33 | 3e-05 |
| LERAD | 108 | 6e-10 |
| TCSCAL | 108 | 2e-09 |
| TCSET | 17 | 9e-10 |
| TGAP | 108 | 1e-04 |

### Files

The files for polars, coordinates, pressures and boundary layers have XFOIL's format: 2100 lines have the same columns, and numbers that
agree up to rounding. XFOIL reads the polars and coordinates back.
