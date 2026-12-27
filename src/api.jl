# SPDX-License-Identifier: GPL-2.0-or-later
# What users call. Replaces the ALFA, CL, ASEQ, CSEQ and INIT commands of XFOIL's OPER menu (xoper.f).

"""
    Result

One operating point. `alpha` is in degrees. If `converged` is false, the numbers are not a solution.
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

Solver(airfoil::Airfoil{T}, settings::Settings{T}) where {T} = build_solver(airfoil, settings)

function Solver(airfoil::Airfoil{T}; kwargs...) where {T}
    return Solver(airfoil, Settings{T}(; kwargs...))
end

function build_solver(airfoil, settings)
    check_settings(settings)
    panels = make_panels(airfoil, settings)
    if abs(panels.chord - 1) > 0.01
        @warn "The airfoil's chord is $(round(panels.chord; sigdigits = 4)), not 1, and the coefficients scale with it. See `unit_chord`."
    end
    return Solver(airfoil, settings, panels)
end

const PANELING = (:npanel, :bunching, :te_density, :refine_density, :refine_top, :refine_bottom)
const FLOW = (:viscous, :reynolds, :mach, :re_type, :mach_type, :ncrit, :xtrip, :amplification_model, :gamma_gas, :hvrat, :fix_dilw)

"Throws an `ArgumentError` for settings that have no meaning."
function check_settings(s::Settings)
    need(ok, name, what) = ok || throw(ArgumentError("$name must be $what, got $(getfield(s, name))"))
    need(isfinite(s.reynolds) && s.reynolds >= 0, :reynolds, "0 (inviscid) or more")
    s.viscous && need(s.reynolds > 0, :reynolds, "more than 0 for viscous flow")
    need(0 <= s.mach < 1, :mach, "at least 0 and below 1")
    need(s.re_type in 1:3, :re_type, "1, 2 or 3")
    need(s.mach_type in 1:3, :mach_type, "1, 2 or 3")
    need(isfinite(s.ncrit) && s.ncrit >= 0, :ncrit, "0 or more")
    need(all(x -> x >= 0, s.xtrip), :xtrip, "x/c values of 0 or more (1 means no trip)")
    need(s.amplification_model in 0:1, :amplification_model, "0 or 1")
    need(isfinite(s.wake_length) && s.wake_length > 0, :wake_length, "more than 0")
    need(isfinite(s.bunching) && s.bunching >= 0, :bunching, "0 or more")
    need(isfinite(s.te_density) && s.te_density >= 0, :te_density, "0 or more")
    need(isfinite(s.refine_density) && s.refine_density > 0, :refine_density, "more than 0")
    need(all(isfinite, (s.refine_top..., s.refine_bottom...)), :refine_top, "finite, like refine_bottom")
    need(isfinite(s.xref) && isfinite(s.yref), :xref, "finite, like yref")
    need(s.max_iterations >= 1, :max_iterations, "at least 1")
    need(s.vaccel >= 0, :vaccel, "0 or more")
    need(isfinite(s.gamma_gas) && s.gamma_gas > 1, :gamma_gas, "more than 1")
    need(isfinite(s.hvrat) && s.hvrat >= 0, :hvrat, "0 or more")
    need(s.qinf == 1, :qinf, "1, because speeds are relative to the freestream")
    return s
end

"True if one of the settings `names` was changed since the last point."
changed(sol::Solver, names) = any(f -> getfield(sol.settings, f) != getfield(sol.applied, f), names)

"Checks the settings and discards whatever a change since the last point has made out of date."
function apply_settings!(sol::Solver)
    new, valid = sol.settings, sol.valid
    check_settings(new)
    if changed(sol, PANELING)
        fresh = Solver(sol.airfoil, new, make_panels(sol.airfoil, new))
        for f in (:panels, :inviscid, :bl, :newton, :valid)
            setfield!(sol, f, getfield(fresh, f))
        end
    end
    if changed(sol, (:wake_length,))
        valid.wake = valid.ipan = false
    end
    changed(sol, FLOW) && (sol.valid.converged = false)
    sol.applied = copy(new)
    return sol
end

"""
    restart!(sol)

Forget the boundary layer, so the next point starts from scratch. Useful after a point fails to
converge or before a large change of angle. Like XFOIL's `INIT`, which is a switch: here a second call
changes nothing.
"""
function restart!(sol::Solver)
    sol.valid.bl = false
    sol.valid.ipan = false
    sol.valid.converged = false
    return sol
end

function invalidate_moved_point!(sol::Solver{T}) where {T}
    op, tol = sol.op, T(1.0e-5)
    # written with `<=` so that a NaN counts as moved
    abs(op.alpha - op.alpha_wake) <= tol || (sol.valid.wake = false)
    abs(op.alpha - op.alpha_visc) <= tol || (sol.valid.converged = false)
    abs(op.mach - op.mach_visc) <= tol || (sol.valid.converged = false)
    return sol
end

need_iterations(n) = n >= 1 || throw(ArgumentError("iterations must be at least 1, got $n"))
need_finite(x, name) = isfinite(x) || throw(ArgumentError("$name must be a finite number, got $x"))

"Runs the viscous solution if there is one, and collects the results. `ok`: the inviscid solution converged."
function finish!(sol::Solver{T}, ok::Bool, iterations) where {T}
    op, bl, valid, visc = sol.op, sol.bl, sol.valid, sol.settings.viscous
    ok = visc ? solve_viscous!(sol, iterations) : ok && mach_fits_lift(sol)
    valid.solved, valid.solved_viscous = true, visc
    nan = T(NaN)
    cd = visc ? op.cd : zero(T)
    finite = isfinite(op.cl) && isfinite(op.cm) && isfinite(cd)
    if !finite
        # XFOIL would carry the NaN into every later point
        restart!(sol)
        valid.wake = false
    elseif !compressible_ok(sol, sol.inviscid.gamma)
        @warn "The local flow is too fast for the compressibility correction, so pressures and forces are not reliable." alpha = rad2deg(op.alpha) mach = op.mach maxlog = 5
    elseif visc && !compressible_ok(sol, sol.inviscid.q)
        @warn "The inviscid flow is too fast for the compressibility correction, so `cp_inviscid` is not reliable. The viscous results are not affected." alpha = rad2deg(op.alpha) mach = op.mach maxlog = 5
    end
    valid.solved_converged = ok && finite
    return Result{T}(op.alpha / (T(pi) / 180), op.cl, cd, op.cd_pressure, op.cm, visc ? bl.xtr[1] : nan, visc ? bl.xtr[2] : nan,
                     op.mach, visc ? op.re : zero(T), valid.solved_converged, visc ? op.iterations : 0)
end

"False where XFOIL prints \"Local speed too large. Compressibility corrections invalid.\""
function compressible_ok(sol::Solver{T}, speed) where {T}
    mach = sol.op.mach
    beta = sqrt(one(T) - mach^2)
    bfac = mach^2 / (one(T) + beta) / 2
    return all(i -> beta + bfac * (one(T) - speed[i]^2) > 0, 1:sol.panels.n)
end

"""
False if the final Mach number is not the one that belongs to the final lift. With `mach_type = 2`, the last
Newton step can be small although the two do not fit. XFOIL does not notice.
"""
function mach_fits_lift(sol::Solver{T}) where {T}
    op = sol.op
    mach, re = op.mach, op.re
    set_mach_reynolds!(sol, op.cl)
    fits = abs(op.mach - mach) <= T(1.0e-4)
    op.mach, op.re = mach, re
    return fits
end

"""
    solve_alpha!(sol, alpha; iterations) -> Result

Analyse the airfoil at `alpha` degrees. Starts from the previous point's boundary layer, as XFOIL
does. To continue a point that has not converged, use [`iterate!`](@ref).
"""
function solve_alpha!(sol::Solver{T}, alpha::Real; iterations::Integer = sol.settings.max_iterations) where {T}
    need_finite(alpha, "alpha")
    need_iterations(iterations)
    apply_settings!(sol)
    sol.op.alpha = T(alpha) * (T(pi) / 180)
    sol.op.fixed_alpha = true
    ok = solve_alpha_inviscid!(sol)
    invalidate_moved_point!(sol)
    return finish!(sol, ok, iterations)
end

"""
    solve_cl!(sol, cl; iterations) -> Result

Find the angle of attack that gives lift coefficient `cl`.
"""
function solve_cl!(sol::Solver{T}, cl::Real; iterations::Integer = sol.settings.max_iterations) where {T}
    need_finite(cl, "cl")
    need_iterations(iterations)
    apply_settings!(sol)
    sol.op.cl_spec = T(cl)
    sol.op.fixed_alpha = false
    sol.op.alpha = zero(T)
    ok = solve_cl_inviscid!(sol)
    invalidate_moved_point!(sol)
    return finish!(sol, ok, iterations)
end

"""
    iterate!(sol; iterations) -> Result

Continue the last viscous point from where it stopped. XFOIL's `!` command. Not possible after a change of
paneling.
"""
function iterate!(sol::Solver{T}; iterations::Integer = sol.settings.max_iterations) where {T}
    need_iterations(iterations)
    sol.valid.solved && sol.valid.solved_viscous && sol.settings.viscous ||
        throw(ArgumentError("iterate! continues a viscous point, so solve one first"))
    changed(sol, PANELING) && throw(ArgumentError("the paneling was changed, so the last point cannot be continued: solve it again"))
    apply_settings!(sol)
    if !isfinite(sol.op.cl)     # nothing to continue from
        return sol.op.fixed_alpha ? solve_alpha!(sol, rad2deg(sol.op.alpha); iterations) : solve_cl!(sol, sol.op.cl_spec; iterations)
    end
    return finish!(sol, true, iterations)
end

"""
    polar!(sol, alphas; iterations, max_failures = 4) -> Vector{Result}

Analyse a sequence of angles (degrees), each starting from the one before, like XFOIL's `ASEQ`.
Points that do not converge are kept and marked. Stops after `max_failures` failures in a row.
"""
function polar!(sol::Solver{T}, alphas; iterations::Integer = sol.settings.max_iterations + 5,
                max_failures::Integer = 4) where {T}
    return sweep!(sol, alphas, "alpha", iterations, max_failures) do alpha
        # ASEQ invalidates stale results before the inviscid solution instead of after it
        sol.op.alpha = T(alpha) * (T(pi) / 180)
        sol.op.fixed_alpha = true
        invalidate_moved_point!(sol)
        solve_alpha_inviscid!(sol)
    end
end

"""
    cl_polar!(sol, cls; iterations, max_failures = 4) -> Vector{Result}

Like [`polar!`](@ref), for a sequence of lift coefficients. XFOIL's `CSEQ`.
"""
function cl_polar!(sol::Solver{T}, cls; iterations::Integer = sol.settings.max_iterations + 5,
                   max_failures::Integer = 4) where {T}
    return sweep!(sol, cls, "cl", iterations, max_failures) do cl
        sol.op.cl_spec = T(cl)
        sol.op.fixed_alpha = false
        isfinite(sol.op.alpha) || (sol.op.alpha = zero(T))      # left by a failed point
        ok = solve_cl_inviscid!(sol)
        invalidate_moved_point!(sol)
        solve_alpha_inviscid!(sol) && ok
    end
end

function sweep!(start!, sol::Solver{T}, values, name, iterations, max_failures) where {T}
    need_iterations(iterations)
    max_failures >= 1 || throw(ArgumentError("max_failures must be at least 1, got $max_failures"))
    # Lists are checked completely before the first point. Other iterators may allow only one pass.
    values isa Union{AbstractArray,Tuple} && foreach(v -> need_finite(v, name), values)
    results = Result{T}[]
    failures = 0
    for v in values
        need_finite(v, name)
        apply_settings!(sol)
        push!(results, finish!(sol, start!(v), iterations))
        failures = results[end].converged ? 0 : failures + 1
        failures >= max_failures && break
    end
    return results
end

"""
    set_reynolds!(sol, reynolds)

Change the Reynolds number (0 means inviscid) from the next point on. The boundary layer is kept as
the starting guess.
"""
function set_reynolds!(sol::Solver, reynolds::Real)
    isfinite(reynolds) && reynolds >= 0 || throw(ArgumentError("reynolds must be 0 (inviscid) or more, got $reynolds"))
    sol.settings.reynolds = reynolds
    sol.settings.viscous = reynolds > 0
    return sol
end

"""
    set_mach!(sol, mach)

Change the Mach number from the next point on, like [`set_reynolds!`](@ref).
"""
function set_mach!(sol::Solver, mach::Real)
    0 <= mach < 1 || throw(ArgumentError("mach must be at least 0 and below 1, got $mach"))
    sol.settings.mach = mach
    return sol
end

"Columns of numbers along the surface, read like `p.x`. Works with anything that takes a Julia table, such as `DataFrame(p)`."
struct Profile{C<:NamedTuple}
    title::String
    columns::C
end
Base.getproperty(p::Profile, name::Symbol) = getproperty(getfield(p, :columns), name)
Base.propertynames(p::Profile) = propertynames(getfield(p, :columns))

"For titles: says so if the last point is not a solution."
doubt(sol) = sol.valid.solved_converged ? "" : ", NOT CONVERGED"

"""
    pressures(sol) -> (; x, y, cp, cp_inviscid)

Panel nodes and pressure coefficients on the airfoil for the last point solved, from the trailing edge over the
top, around the nose and back along the bottom.
"""
function pressures(sol::Solver)
    sol.valid.solved || throw(ArgumentError("no point has been solved yet"))
    r, inv = 1:sol.panels.n, sol.inviscid
    cp = sol.valid.solved_viscous ? inv.cp_visc[r] : inv.cp_inv[r]
    return Profile("Surface of $(sol.airfoil.name)" * doubt(sol), (; x = sol.panels.x[r], y = sol.panels.y[r], cp, cp_inviscid = inv.cp_inv[r]))
end
