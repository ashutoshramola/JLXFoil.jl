# SPDX-License-Identifier: GPL-2.0-or-later
# Times whole polars: the port against the original Fortran, both double precision and single threaded.
# usage: julia --project=. benchmark/speed.jl [dp | dp_native] [case ...]      (needs reference/build)
using XFoil, Printf
include("../test/fortran.jl")
include("../test/cases.jl")
include("../test/polars.jl")

best(f, seconds = 1.5) = (f(); t = Inf; stop = time() + seconds; while time() < stop; t = min(t, @elapsed f()); end; t)

build = isempty(ARGS) ? "dp" : ARGS[1]
lib = FortranRef.load(build)
@printf("Fortran build: %s\n%-22s %6s %12s %12s %8s\n", build, "case", "points", "Fortran ms", "Julia ms", "ratio")
for (name, foil, kw, sweep) in POLAR_CASES
    length(ARGS) < 2 || name in ARGS[2:end] || continue
    n = length(julia_polar(foil, kw, sweep))
    tf = best(() -> fortran_polar(lib, foil, kw, sweep))
    tj = best(() -> julia_polar(foil, kw, sweep))
    @printf("%-22s %6d %12.1f %12.1f %8.2f\n", name, n, 1e3tf, 1e3tj, tj / tf)
end
