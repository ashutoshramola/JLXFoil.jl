# SPDX-License-Identifier: GPL-2.0-or-later
# The original Fortran as the reference. Both programs solve the same discrete equations, so when both are iterated until nothing
# changes any more, the results must be the same up to the inexactness that the Fortran has by design.
using .FortranRef: call, push_settings!

"What is compared at every point."
const QUANTITIES = (:alpha, :cl, :cd, :cd_pressure, :cm, :xtr_top, :xtr_bottom)

function fortran_setup!(l, foil, settings)
    call(l, :INIT)
    push_settings!(l, settings)
    if foil isa Integer
        call(l, :NACA, foil)
    else
        FortranRef.loadfile(l, joinpath(FortranRef.ROOT, "source", "xfoil", "runs", foil))
        call(l, :PANGEN, false)
    end
    return l
end
airfoil(foil) = foil isa Integer ? naca_airfoil(foil) : read_airfoil(joinpath(FortranRef.ROOT, "test", "data", foil))

function fortran_result(l, viscous, converged)
    layer = viscous ? (cd = l[:CD], cd_pressure = l[:CD] - l[:CDF], xtr_top = l[:XOCTR][1], xtr_bottom = l[:XOCTR][2]) : (cd = 0.0, cd_pressure = l[:CDP], xtr_top = NaN, xtr_bottom = NaN)
    return (; alpha = rad2deg(l[:ALFA]), cl = l[:CL], cm = l[:CM], layer..., converged)
end

"""
One point with the Fortran, as XFOIL's commands `ALFA` and `CL` do it. With `extra` the converged solution is iterated further, so
that the tolerance of the iteration does not hide differences, and with a wake that fits the angle.
"""
function fortran_point!(l, kind, value, viscous; iterations = 25, extra = 0)
    l[:LALFA] = kind === :alpha
    if kind === :alpha
        l[:ALFA] = deg2rad(value)
        call(l, :SPECAL)
    else
        l[:CLSPEC] = value
        l[:ALFA] = 0.0
        call(l, :SPECCL)
    end
    abs(l[:ALFA] - l[:AWAKE]) > 1e-5 && (l[:LWAKE] = 0)
    abs(l[:ALFA] - l[:AVISC]) > 1e-5 && (l[:LVCONV] = 0)
    abs(l[:MINF] - l[:MVISC]) > 1e-5 && (l[:LVCONV] = 0)
    viscous || return fortran_result(l, false, true)
    call(l, :VISCAL, iterations)
    converged = l[:LVCONV] != 0
    for _ in 1:(converged ? extra : 0)
        # The Fortran keeps the wake of the first, inviscid solution. With a given lift that is a wake for another angle.
        # A new wake follows the inviscid flow, so the vortex strengths of that flow have to be put back first.
        if abs(l[:ALFA] - l[:AWAKE]) > 1e-5
            n, α = Int(l[:N]), l[:ALFA]
            l[:GAM][1:n] = cos(α) .* l[:GAMU][1:n, 1] .+ sin(α) .* l[:GAMU][1:n, 2]
            l[:LWAKE] = 0
        end
        call(l, :VISCAL, iterations)
    end
    return fortran_result(l, true, converged && l[:LVCONV] != 0)
end

"The same with XFoil.jl."
function julia_point!(sol, kind, value; iterations = 25, extra = 0)
    r = kind === :alpha ? solve_alpha!(sol, value; iterations) : solve_cl!(sol, value; iterations)
    r.converged && sol.settings.viscous && foreach(_ -> (r = iterate!(sol; iterations)), 1:extra)
    return r
end

"Differences between two results in all quantities, `nothing` if one did not converge."
function difference(f, j)
    f.converged && j.converged || return nothing
    return NamedTuple{QUANTITIES}(map(q -> isequal(f[q], getproperty(j, q)) ? 0.0 : abs(f[q] - getproperty(j, q)), QUANTITIES))
end

# ---- Whole polars ----

"""
A polar with the Fortran, point after point like XFOIL's commands `ASEQ` and `CSEQ`, which stop after four failures in a row.
"""
function fortran_polar(l, foil, kw, (kind, values); extra = 0)
    settings = Settings{Float64}(; kw...)
    fortran_setup!(l, foil, settings)
    points, failures = [], 0
    for v in values
        push!(points, fortran_point!(l, kind, v, settings.viscous; extra))
        failures = last(points).converged ? 0 : failures + 1
        failures == 4 && break
    end
    return points
end

"The same with XFoil.jl."
function julia_polar(foil, kw, (kind, values); extra = 0)
    sol = Solver(airfoil(foil); kw...)
    extra == 0 && return kind === :alpha ? polar!(sol, values) : cl_polar!(sol, values)
    return map(v -> julia_point!(sol, kind, v; extra), values)
end

const STORED = joinpath(@__DIR__, "data", "polars.txt")

"The Fortran polars in `data/polars.txt`, for computers without the Fortran library."
function stored_polars()
    polars = Dict{String,Vector{Any}}()
    for line in eachline(STORED)
        startswith(line, '#') && continue
        name, numbers... = split(line)
        values = parse.(Float64, numbers)
        push!(get!(polars, name, []), (; NamedTuple{QUANTITIES}(Tuple(values[1:end-1]))..., converged = values[end] == 1))
    end
    return polars
end

# ---- Random cases ----

"""
Some flows have several solutions, and where an iteration ends depends on where it began. So if the two programs disagree, start both
from neighbouring angles, and see whether one of them arrives at the other's result, too.
"""
function found_by_both(l, (; foil, settings, fortran, julia), limits)
    settings, angle = Settings{Float64}(; settings...), julia.alpha
    agree(a, b) = (d = difference(a, b)) !== nothing && all(q -> d[q] <= limits[q], QUANTITIES)
    # a given lift is a flow at an angle
    fortran_setup!(l, foil, settings)
    return any((-0.1, 0.1, -0.5, 0.5, -1.0, 1.0)) do away
        sol = Solver(naca_airfoil(foil), settings)
        julia_point!(sol, :alpha, fortran.alpha + away)
        agree(fortran, julia_point!(sol, :alpha, fortran.alpha; extra = 8)) && return true
        fortran_setup!(l, foil, settings)
        fortran_point!(l, :alpha, angle + away, true)
        return agree(fortran_point!(l, :alpha, angle, true; extra = 8), julia)
    end
end

"""
Run random cases with both programs. Returns the converged pairs with their differences, and how many points converged in
both programs, in the Fortran only, in Julia only and in neither.
"""
function compare_random(l, cases; extra = 3)
    pairs, counts = [], Dict(:both => 0, :fortran => 0, :julia => 0, :none => 0)
    for c in cases
        foil, kw, points = random_case(c)
        settings = Settings{Float64}(; kw...)
        fortran_setup!(l, foil, settings)
        sol = Solver(naca_airfoil(foil), settings)
        for (kind, value) in points
            f = fortran_point!(l, kind, value, true; extra)
            if !all(isfinite, (f.cl, f.cd))         # the Fortran does not recover from this
                fortran_setup!(l, foil, settings)
                f = merge(f, (; converged = false))
            end
            j = Logging.with_logger(() -> julia_point!(sol, kind, value; extra), Logging.NullLogger())
            counts[f.converged ? (j.converged ? :both : :fortran) : (j.converged ? :julia : :none)] += 1
            d = difference(f, j)
            d === nothing || push!(pairs, (; case = c, foil, kind, value, settings = kw, difference = d, fortran = f, julia = j))
        end
    end
    return pairs, counts
end
