# SPDX-License-Identifier: GPL-2.0-or-later
# What users call. Replaces the ALFA, CL, ASEQ, CSEQ and INIT commands of XFOIL's OPER menu (xoper.f).

"""
    Result

One operating point. `alpha` is in degrees. `converged` is always `true` for inviscid points.
`xtr_top` and `xtr_bottom` are transition x/c (viscous only, otherwise `NaN`).
"""
struct Result{T<:Real}
    alpha::T
    cl::T
    cd::T
    cd_pressure::T
    cm::T
    xtr_top::T
    xtr_bottom::T
    mach::T
    reynolds::T
    converged::Bool
    iterations::Int
end

function Base.show(io::IO, r::Result)
    f(x, d) = string(round(x; digits = d))
    print(io, "alpha ", f(r.alpha, 3), "°  CL ", f(r.cl, 4), "  CD ", f(r.cd, 5), "  Cm ", f(r.cm, 4))
    isnan(r.xtr_top) || print(io, "  xtr ", f(r.xtr_top, 3), "/", f(r.xtr_bottom, 3))
    r.converged || print(io, "  NOT CONVERGED")
end

Solver(airfoil::Airfoil{T}, settings::Settings{T}) where {T} =
    Solver(airfoil, settings, make_panels(airfoil, settings))

function Solver(airfoil::Airfoil{T}; reynolds::Real = 0, viscous::Bool = reynolds > 0, kwargs...) where {T}
    return Solver(airfoil, Settings{T}(; reynolds, viscous, kwargs...))
end

"""
    restart!(sol)

Forget the boundary layer, so the next point starts from scratch. Useful after a point fails to
converge or before a large change of angle. XFOIL's `INIT` command.
"""
function restart!(sol::Solver)
    sol.valid.bl = false
    sol.valid.ipan = false
    sol.valid.converged = false
    return sol
end

function invalidate_moved_point!(sol::Solver{T}) where {T}
    op, tol = sol.op, T(1.0e-5)
    abs(op.alpha - op.alpha_wake) > tol && (sol.valid.wake = false)
    abs(op.alpha - op.alpha_visc) > tol && (sol.valid.converged = false)
    abs(op.mach - op.mach_visc) > tol && (sol.valid.converged = false)
    return sol
end

function result(sol::Solver{T}) where {T}
    op, bl, visc = sol.op, sol.bl, sol.settings.viscous
    nan = T(NaN)
    return Result{T}(op.alpha / (T(pi) / 180), op.cl, visc ? op.cd : zero(T), op.cd_pressure, op.cm,
                     visc ? bl.xtr[1] : nan, visc ? bl.xtr[2] : nan, op.mach, visc ? op.re : zero(T),
                     !visc || sol.valid.converged, visc ? op.iterations : 0)
end

"""
    solve_alpha!(sol, alpha; iterations) -> Result

Analyse the airfoil at `alpha` degrees. Starts from the previous point's boundary layer, as XFOIL
does. Calling it again after a failure continues iterating.
"""
function solve_alpha!(sol::Solver{T}, alpha::Real; iterations::Integer = sol.settings.max_iterations) where {T}
    return solve_alpha_radians!(sol, T(alpha) * (T(pi) / 180), iterations)
end

function solve_alpha_radians!(sol::Solver, alpha, iterations)
    sol.op.alpha = alpha
    sol.op.fixed_alpha = true
    solve_alpha_inviscid!(sol)
    invalidate_moved_point!(sol)
    sol.settings.viscous && solve_viscous!(sol, iterations)
    return result(sol)
end

"""
    solve_cl!(sol, cl; iterations) -> Result

Find the angle of attack that gives lift coefficient `cl`.
"""
function solve_cl!(sol::Solver{T}, cl::Real; iterations::Integer = sol.settings.max_iterations) where {T}
    sol.op.cl_spec = T(cl)
    sol.op.fixed_alpha = false
    sol.op.alpha = zero(T)
    solve_cl_inviscid!(sol)
    invalidate_moved_point!(sol)
    sol.settings.viscous && solve_viscous!(sol, iterations)
    return result(sol)
end

"""
    polar!(sol, alphas; iterations, max_failures = 4) -> Vector{Result}

Analyse a sequence of angles (degrees), each starting from the one before, like XFOIL's `ASEQ`.
Points that do not converge are kept and marked. Stops after `max_failures` failures in a row.
"""
function polar!(sol::Solver{T}, alphas; iterations::Integer = sol.settings.max_iterations + 5,
                max_failures::Integer = 4) where {T}
    results = Result{T}[]
    failures = 0
    for alpha in alphas
        # ASEQ invalidates stale results before the inviscid solution instead of after it
        sol.op.alpha = T(alpha) * (T(pi) / 180)
        sol.op.fixed_alpha = true
        invalidate_moved_point!(sol)
        solve_alpha_inviscid!(sol)
        sol.settings.viscous && solve_viscous!(sol, iterations)
        push!(results, result(sol))
        failures = results[end].converged ? 0 : failures + 1
        failures >= max_failures && break
    end
    return results
end

"""
    set_reynolds!(sol, reynolds)

Change the Reynolds number (0 means inviscid). The boundary layer is kept as the starting guess.
"""
function set_reynolds!(sol::Solver{T}, reynolds::Real) where {T}
    sol.settings.reynolds = T(reynolds)
    sol.settings.viscous = reynolds > 0
    sol.valid.converged = false
    return sol
end

"See [`set_reynolds!`](@ref)."
function set_mach!(sol::Solver{T}, mach::Real) where {T}
    0 <= mach < 1 || throw(ArgumentError("Mach number must be at least 0 and below 1"))
    sol.settings.mach = T(mach)
    sol.valid.converged = false
    return sol
end

"""
    surface(sol) -> (; x, y, cp, cp_inviscid)

Panel nodes and pressure coefficients on the airfoil for the last point solved.
"""
function surface(sol::Solver)
    r, inv = 1:sol.panels.n, sol.inviscid
    cp = sol.settings.viscous ? inv.cp_visc[r] : inv.cp_inv[r]
    return (; x = sol.panels.x[r], y = sol.panels.y[r], cp, cp_inviscid = inv.cp_inv[r])
end

"""
    cl_polar!(sol, cls; iterations, max_failures = 4) -> Vector{Result}

Like [`polar!`](@ref), for a sequence of lift coefficients. XFOIL's `CSEQ`.
"""
function cl_polar!(sol::Solver{T}, cls; iterations::Integer = sol.settings.max_iterations + 5,
                   max_failures::Integer = 4) where {T}
    results = Result{T}[]
    failures = 0
    for cl in cls
        sol.op.cl_spec = T(cl)
        sol.op.fixed_alpha = false
        solve_cl_inviscid!(sol)
        invalidate_moved_point!(sol)
        solve_alpha_inviscid!(sol)
        sol.settings.viscous && solve_viscous!(sol, iterations)
        push!(results, result(sol))
        failures = results[end].converged ? 0 : failures + 1
        failures >= max_failures && break
    end
    return results
end
