# SPDX-License-Identifier: GPL-2.0-or-later
# How whole sweeps scale: with the number of panels, and with threads. Fortran XFOIL keeps everything in
# COMMON blocks, so one process can only do one airfoil at a time. Here every Solver is independent.
# usage: julia -t auto --project=. benchmark/parallel.jl
using JLXFoil, LinearAlgebra, Printf
BLAS.set_num_threads(1)
sweep(foil; kw...) = polar!(Solver(foil; reynolds = 1e6, kw...), 0:0.5:8)
best(f, n = 3) = (f(); minimum(@elapsed(f()) for _ in 1:n))

println("panels   ms per 17-point sweep")
for npanel in (100, 160, 240, 320)
    @printf("%6d %10.1f\n", npanel, 1e3best(() -> sweep(naca_airfoil(2412); npanel)))
end

threads = Threads.nthreads()
foils = [naca_airfoil(1000m + 400 + t) for t in 8:23 for m in 0:7][1:4threads]     # four sweeps per thread
parallel() = Threads.@threads :dynamic for f in foils; sweep(f); end
serial = @elapsed foreach(sweep, foils[1:min(end, 24)])
serial /= min(length(foils), 24)
t = best(parallel, 2) / length(foils)
@printf("\n1 thread:   %7.1f ms per sweep\n%d threads: %7.1f ms per sweep, %.1f times faster, %.0f points per second\n", 1e3serial, threads, 1e3t, serial / t, 17 / t)

expected = [r.cl for r in sweep(foils[1])]
same = fill(false, 2threads)
Threads.@threads for i in eachindex(same); same[i] = [r.cl for r in sweep(foils[1])] == expected; end
println("same numbers from every thread: ", all(same))
