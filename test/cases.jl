# SPDX-License-Identifier: GPL-2.0-or-later
# Whole-polar test cases, shared by the live Fortran comparison and the stored reference data.
# name, airfoil (NACA number or file in source/xfoil/runs), settings, sweep
const POLAR_CASES = [
    ("naca2412_re1e6", 2412, (; reynolds = 1e6), (:alpha, -4.0:1.0:14.0)),
    ("naca0012_re1e6", 12, (; reynolds = 1e6), (:alpha, 0.0:1.0:12.0)),
    ("naca0012_m05", 12, (; reynolds = 3e6, mach = 0.5), (:alpha, 0.0:1.0:6.0)),
    ("naca4415_re3e6", 4415, (; reynolds = 3e6), (:alpha, -6.0:2.0:16.0)),
    ("naca2412_tripped", 2412, (; reynolds = 1e6, xtrip = (0.1, 0.1)), (:alpha, -2.0:2.0:10.0)),
    ("naca23012_cl", 23012, (; reynolds = 2e6), (:cl, 0.0:0.2:1.2)),
    ("naca2412_fixed_lift", 2412, (; reynolds = 1e6, re_type = 2), (:alpha, 2.0:2.0:8.0)),
    ("e387_re2e5", "e387.dat", (; reynolds = 2e5), (:alpha, -2.0:1.0:10.0)),
("naca2412_cl_type2", 2412, (; reynolds = 1e6, mach = 0.2, re_type = 2, mach_type = 2), (:cl, 0.3:0.1:0.8)),
# the next three pass through NaN while iterating, and recover
("trip_at_nose", 2412, (; reynolds = 1e6, xtrip = (0.0, 0.0)), (:alpha, 0.0:1.0:6.0)),
("naca3506_high_re", 3506, (; reynolds = 1.6e7, mach = 0.596, ncrit = 1.0, re_type = 3, npanel = 100), (:cl, 0.16:0.1:0.46)),
("naca3405_low_re", 3405, (; reynolds = 1.27e5, mach = 0.593, ncrit = 4.0, amplification_model = 1, npanel = 131), (:alpha, 0.0:1.5:9.0)),
("naca2412_inviscid", 2412, (; mach = 0.3), (:alpha, -4.0:4.0:12.0)),
]

"Runs a case with the port. Same columns as `fortran_polar`."
function julia_polar(foil, kw, (kind, values); path = joinpath(@__DIR__, "data"))
    airfoil = foil isa Integer ? XFoil.naca_airfoil(foil) : XFoil.read_airfoil(joinpath(path, foil))
    sol = XFoil.Solver(airfoil; kw...)
    rs = kind === :alpha ? XFoil.polar!(sol, values) : XFoil.cl_polar!(sol, values)
    return [[r.alpha, r.cl, r.cd, r.cd - r.cd_pressure * (r.cd > 0), r.cm, r.xtr_top, r.xtr_bottom, r.converged] for r in rs]
end
