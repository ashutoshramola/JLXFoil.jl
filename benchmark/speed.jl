# SPDX-License-Identifier: GPL-2.0-or-later
# Times whole polars against the original Fortran, both in double precision and with one thread.
# usage: julia --project=. benchmark/speed.jl [dp | dp_native] [case ...]      (needs reference/build)
using JLXFoil, LinearAlgebra, Logging, Printf
include("../validation/fortran_library.jl")
include("../validation/cases.jl")
include("../validation/fortran.jl")

BLAS.set_num_threads(1)
best(f, seconds = 1.5) = (f(); t = Inf; stop = time() + seconds; while time() < stop; t = min(t, @elapsed f()); end; t)

build = isempty(ARGS) ? "dp" : ARGS[1]
lib = FortranRef.load(build)
@printf("Fortran build: %s\n%-22s %6s %12s %12s %8s\n", build, "case", "points", "Fortran ms", "Julia ms", "ratio")
with_logger(NullLogger()) do
    for (name, foil, kw, sweep) in POLAR_CASES
        length(ARGS) < 2 || name in ARGS[2:end] || continue
        # the same number of points for both: the Fortran gives up earlier
        kind, values = sweep
        sweep = kind, values[1:length(fortran_polar(lib, foil, kw, sweep))]
        tf = best(() -> fortran_polar(lib, foil, kw, sweep; exact = false))
        tj = best(() -> julia_polar(foil, kw, sweep))
        @printf("%-22s %6d %12.1f %12.1f %8.2f\n", name, length(sweep[2]), 1e3tf, 1e3tj, tj / tf)
    end
end
