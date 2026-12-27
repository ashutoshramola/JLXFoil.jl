# SPDX-License-Identifier: GPL-2.0-or-later

"""
Results of one operating point. `converged` is false if the solution was not found within the iteration limit; the
other values are then not usable.

- `alpha`: angle of attack, degrees
- `cl`, `cd`, `cm`: lift, drag and moment coefficient (`cd` is 0 without viscosity)
- `cd_pressure`: the part of the drag that is not friction. In inviscid flow the integrated pressure drag, which
  would be 0 without numerical errors
- `xtr_top`, `xtr_bottom`: x/c where the flow becomes turbulent, `NaN` in inviscid flow
- `mach`, `reynolds`: actual values, which can depend on the lift
- `iterations`: number of iterations of the last attempt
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

"The last point that was solved: what was given, the flow it led to, the speeds at all nodes, with and without a boundary layer, and the layer."
struct Point{T<:Real,G}
    given::G
    result::Result{T}
    flow::Conditions{T}
    speeds::Vector{T}
    inviscid::Vector{T}
    layer::Union{Nothing,Layer{T}}
end
is_viscous(point::Point) = point.layer !== nothing

"""
    Solver(airfoil; settings...)
    Solver(airfoil, settings)

An airfoil with its flow solution. Each point starts from the boundary layer of the one before.

    sol = Solver(naca_airfoil(2412); reynolds = 1e6, mach = 0.1)
    solve_alpha!(sol, 4)
"""
mutable struct Solver{T<:Real}
    const airfoil::Airfoil{T}
    settings::Settings{T}
    applied::Settings{T}        # those of the last point
    panels::Panels{T}
    # what has been computed so far
    potential::Union{Nothing,PotentialFlow{T}}
    wake::Union{Nothing,Wake{T}}
    layer::Union{Nothing,Layer{T}}
    system::NewtonSystem{T}
    point::Union{Nothing,Point{T,GivenAlpha{T}},Point{T,GivenLift{T}}}
end

function Solver(airfoil::Airfoil{T}, settings::Settings{T}) where {T}
    check_settings(settings)
    panels = Panels(airfoil, settings)
    if !isapprox(chord(panels), 1; atol = T(0.01))
        @warn "The airfoil's chord is $(round(chord(panels); sigdigits = 4)), not 1, and the coefficients scale with it. See `unit_chord`."
    end
    return Solver{T}(airfoil, copy(settings), copy(settings), panels, nothing, nothing, nothing, NewtonSystem{T}(0), nothing)
end
Solver(airfoil::Airfoil{T}; settings...) where {T} = Solver(airfoil, Settings{T}(; settings...))

need_point(sol::Solver) = sol.point === nothing ? throw(ArgumentError("no point has been solved yet")) : sol.point

new_panels_needed((; settings, applied)::Solver) = paneling(settings) != paneling(applied)

"Check the settings and take over those that were changed since the last point."
function apply_settings!(sol::Solver)
    (; settings, applied) = sol
    check_settings(settings)
    if new_panels_needed(sol)
        sol.panels = Panels(sol.airfoil, settings)
        sol.potential = sol.wake = sol.point = nothing
        restart!(sol)
    end
    settings.wake_length == applied.wake_length || (sol.wake = nothing)
    (; layer) = sol
    if settings.xtrip != applied.xtrip && layer !== nothing
        layer.trips = trip_places(sol.panels.outline, settings.xtrip)
    end
    sol.applied = copy(settings)
    return sol
end

"""
    restart!(sol)

Forget the boundary layer, so that the next point starts from scratch and does not depend on the one before.
"""
function restart!(sol::Solver)
    sol.layer = sol.wake = nothing
    return sol
end

"The flow without a boundary layer. It is computed when it is needed first."
function potential_flow!(sol::Solver)
    (; potential) = sol
    return potential === nothing ? (sol.potential = PotentialFlow(sol.panels)) : potential
end

# ---- Without a boundary layer ----

"""
    solve_inviscid(sol, given) -> given, cl, success

The lift, or the angle of attack if the lift is given, without a boundary layer.
"""
function solve_inviscid(sol::Solver{T}, given::GivenAlpha) where {T}
    q, z = real.(potential_flow!(sol).speeds .* cis(-given.α)), nodes(sol.panels)
    # the lift depends on the Mach number, which can depend on the lift
    cl = newton(cl -> lift(z, q, given.α, mach_at(sol.settings, cl)) - cl, one(T); tol = T(1e-6), iterations = 20)
    cl === nothing || return given, cl, true
    return given, lift(z, q, given.α, mach_at(sol.settings, one(T))), false
end

function solve_inviscid(sol::Solver{T}, given::GivenLift) where {T}
    (; speeds), z = potential_flow!(sol), nodes(sol.panels)
    mach = mach_at(sol.settings, given.cl)
    α = newton(α -> lift(z, real.(speeds .* cis(-α)), α, mach) - given.cl, given.α; tol = T(1e-6), iterations = 20)
    return GivenLift(given.cl, something(α, T(NaN))), given.cl, α !== nothing
end

# ---- With a boundary layer ----

"Whether a wake was traced for this angle of attack."
fits(wake::Wake, α) = abs(α - wake.α) <= 1e-5

"Trace the wake again if the angle of attack has changed, and give the boundary layer its new shape."
function wake_for!(sol::Solver{T}, α) where {T}
    (; wake, layer) = sol
    wake !== nothing && fits(wake, α) && return wake
    sol.wake = wake = Wake(potential_flow!(sol), α, sol.settings.wake_length)
    layer === nothing || follow_wake!(layer, wake)
    return wake
end

"The speeds on the airfoil and along the wake without a boundary layer, as complex numbers."
inviscid_speeds(sol::Solver, α) = [potential_flow!(sol).speeds; something(sol.wake).speeds] .* cis(-α)

"The present boundary layer, or a first estimate if there is none."
function layer_for!(sol::Solver{T}, wake, given, cl) where {T}
    (; layer) = sol
    layer === nothing || return layer
    layer = Layer(sol.panels, sol.settings, wake, real.(inviscid_speeds(sol, given.α)))
    sol.layer = march!(layer, Conditions(sol.settings, reference_lift(given, cl)), GivenSpeed)
    length(sol.system.known) == length(layer.states) || (sol.system = NewtonSystem{T}(length(layer.states)))
    return layer
end

"""
    solve_viscous!(sol, given, cl, iterations; portion = 1) -> given, cl, converged, iterations

Solve for the boundary layer and the outer flow together, starting from the present boundary layer. `portion` is the part of each step
that is taken.
"""
function solve_viscous!(sol::Solver{T}, given, cl, iterations; portion = 1) where {T}
    wake = wake_for!(sol, given.α)
    layer = layer_for!(sol, wake, given, cl)
    (; system) = sol

    for k in 1:iterations
        march!(layer, Conditions(sol.settings, reference_lift(given, cl)), NearPresent)
        given, cl, change = newton_step!(system, layer, sol.settings, given, cl, inviscid_speeds(sol, given.α), wake.response; portion)
        move_stagnation!(layer)
        surface = [speed(layer, i) for i in 1:length(sol.panels)]
        cl = lift(nodes(sol.panels), surface, given.α, mach_at(sol.settings, reference_lift(given, cl)))
        isfinite(change) || return given, cl, false, k
        # If the lift is given, the angle changes, and the wake with it. That can wait until the solution is close.
        if !fits(wake, given.α)
            change < T(1e-2) && (wake = wake_for!(sol, given.α))
        elseif change < T(1e-4)
            return given, cl, true, k
        end
    end
    return given, cl, false, iterations
end

# ---- Points ----

"Solve a point and collect its results. `cl` is a first estimate for the lift."
function solve_point!(sol::Solver{T}, given, cl, ok, iterations; portion = 1) where {T}
    (; settings, panels) = sol
    z, center = nodes(panels), complex(settings.xref, settings.yref)
    used = 0
    if settings.viscous
        given, cl, ok, used = solve_viscous!(sol, given, cl, iterations; portion)
    end
    layer = settings.viscous ? sol.layer : nothing
    inviscid = real.(layer === nothing ? potential_flow!(sol).speeds .* cis(-given.α) : inviscid_speeds(sol, given.α))
    flow = Conditions(settings, reference_lift(given, cl))
    speeds = layer === nothing ? inviscid : [speed(layer, i) for i in eachindex(inviscid)]

    cp = pressure.(flow.mach, view(speeds, 1:length(z)))
    force, cm = pressure_force(z, cp, given.α), pressure_moment(z, cp, center)
    cl = real(force)
    cd = layer === nothing ? zero(T) : profile_drag(layer, flow)
    finite = isfinite(cl) && isfinite(cm) && isfinite(cd)
    ok = ok && finite && has_lift(given, cl) && laws_hold(settings, flow, cl) && (layer === nothing || wake_fades(layer))

    cd_pressure, transition = -imag(force), (T(NaN), T(NaN))
    if layer !== nothing && finite
        cd_pressure = cd - friction_drag(layer, flow, given.α)
        c = panels.outline
        transition = map(k -> chordwise(c, c.curve(transition_point(layer, flow, k))), (1, 2))
    end
    result = Result{T}(rad2deg(given.α), cl, cd, cd_pressure, cm, transition..., flow.mach, settings.viscous ? flow.reynolds : zero(T), ok, used)
    sol.point = Point(given, result, flow, speeds, inviscid, layer)
    finite || (sol.layer = nothing)     # nothing useful is left to start from
    return result
end

"""
Whether the shape parameter of the wake falls towards its end, as it must. The equations have other solutions, too, in which the last part
of the wake grows without limit. Their drag has no meaning.
"""
function wake_fades(l::Layer)
    shapes = [l.states[i].δ / l.states[i].θ for i in wake_nodes(l)]
    return last(shapes) <= 1.5 * minimum(shapes)
end

"Whether the solution has the lift that was asked for."
has_lift(::GivenAlpha, cl) = true
has_lift(given::GivenLift, cl) = abs(cl - given.cl) <= 1e-4 * max(abs(given.cl), 1)

"""
Whether the Mach and Reynolds numbers belong to the lift, if `mach_type` and `re_type` make them depend on it. The solver limits both on
its way, and without a positive lift the laws have no meaning.
"""
function laws_hold(s::Settings, flow, cl)
    needs_lift(s) || return true
    cl > 0 || return false
    mach = s.mach_type == 2 ? s.mach / sqrt(cl) : s.mach
    reynolds = s.re_type == 1 ? s.reynolds : s.re_type == 2 ? s.reynolds / sqrt(cl) : s.reynolds / cl
    return isapprox(mach, flow.mach; rtol = 3e-4, atol = 1e-6) && (!s.viscous || isapprox(reynolds, flow.reynolds; rtol = 1e-3))
end
needs_lift(s::Settings) = s.mach_type == 2 && s.mach > 0 || s.viscous && s.re_type != 1

"Warn if the results are doubtful."
function finish!(sol::Solver, result)
    (; result, flow, speeds, inviscid) = need_point(sol)
    surface = 1:length(sol.panels)
    reliable(q) = all(i -> is_valid_speed(flow.mach, q[i]), surface)
    alpha, mach, cl = result.alpha, flow.mach, result.cl
    if !all(isfinite, speeds)
        return result       # there is no solution to warn about
    elseif needs_lift(sol.settings) && !laws_hold(sol.settings, flow, cl)
        @warn "The Mach or Reynolds number is to follow the lift, which is not possible here: there is too little lift." alpha cl maxlog = 5
    end
    if !reliable(speeds)
        @warn "The local flow is too fast for the compressibility correction, so pressures and forces are not reliable." alpha mach maxlog = 5
    elseif !reliable(inviscid)
        @warn "The inviscid flow is too fast for the compressibility correction, so `cp_inviscid` is not reliable. The viscous results are not affected." alpha mach maxlog = 5
    end
    return result
end

need_iterations(n) = n >= 1 || throw(ArgumentError("iterations must be at least 1, got $n"))
need_finite(x, name) = isfinite(x) ? x : throw(ArgumentError("$name must be a finite number, got $x"))

"""
Solve a point, starting from the boundary layer of the point before if that has converged. If this fails, start again without it: a boundary
layer from a different flow can be a worse start than none. If that does not help either, [`persist!`](@ref).
"""
function solve!(sol::Solver, given, iterations)
    apply_settings!(sol)
    return finish!(sol, whole(() -> attempt!(sol, given, iterations), sol))
end

function attempt!(sol::Solver, given, iterations)
    (; point) = sol
    point !== nothing && !point.result.converged && (sol.layer = nothing)
    given, cl, ok = solve_inviscid(sol, given)
    had_layer = sol.layer !== nothing
    result = solve_point!(sol, given, cl, ok, iterations)
    sol.settings.viscous && ok && !result.converged && may_have_lift(given, sol.settings) || return result
    if had_layer
        sol.layer = nothing
        result = solve_point!(sol, given, cl, ok, iterations)
        result.converged && return result
    end
    return persist!(sol, given, iterations)
end

"Whether there can be a Mach and a Reynolds number that follow the lift. At a given angle only the solution tells."
may_have_lift(given::GivenLift, settings) = given.cl > 0 || !needs_lift(settings)
may_have_lift(::GivenAlpha, settings) = true

"Call `solve`. If it is interrupted, or ends in an error, forget the unfinished point: its parts do not belong together."
function whole(solve, sol::Solver)
    try
        return solve()
    catch
        sol.point = sol.layer = nothing
        rethrow()
    end
end

# Where to look for a start if a point does not converge: this far away in degrees, or in tenths of the lift coefficient.
const NEIGHBOURS = (-1, 1, -0.25, 0.25)

"""
Try harder to solve a point that did not converge. Often the iteration jumps back and forth between two states, for example because the
transition moves from one panel to the next and back. Smaller steps can end this. Otherwise the solution at a neighbouring angle or lift
is a better start than none. If nothing helps, the point is left as it was, so that [`iterate!`](@ref) can continue it.
"""
function persist!(sol::Solver{T}, given, iterations) where {T}
    point, (; layer, wake) = need_point(sol), sol
    if layer !== nothing
        sol.layer = copy(layer)
        result = solve_point!(sol, point.given, point.result.cl, true, 2iterations; portion = 1 // 2)
        result.converged && return result
    end
    for distance in NEIGHBOURS
        near, cl, ok = solve_inviscid(sol, moved(given, T(distance)))
        sol.layer = nothing
        ok || continue
        start = solve_point!(sol, near, cl, ok, iterations)
        start.converged || continue
        result = solve_point!(sol, given, start.cl, true, iterations)
        result.converged && return result
    end
    sol.point, sol.layer, sol.wake = point, layer, wake
    return point.result
end

moved(given::GivenAlpha, distance) = GivenAlpha(given.α + deg2rad(distance))
moved(given::GivenLift, distance) = GivenLift(given.cl + distance / 10, given.α)

"""
    solve_alpha!(sol, alpha; iterations) -> Result

Analyse the airfoil at `alpha` degrees. Starts from the previous point's boundary layer. If this does not converge in the given number of
iterations, there are more attempts: from scratch, with smaller steps, and from the solutions of neighbouring angles. To continue a point
that has not converged, use [`iterate!`](@ref).
"""
function solve_alpha!(sol::Solver{T}, alpha::Real; iterations::Integer = sol.settings.max_iterations) where {T}
    alpha = need_finite(T(alpha), "alpha")
    need_iterations(iterations)
    return solve!(sol, GivenAlpha(deg2rad(alpha)), iterations)
end

"""
    solve_cl!(sol, cl; iterations) -> Result

Find the angle of attack that gives lift coefficient `cl`.
"""
function solve_cl!(sol::Solver{T}, cl::Real; iterations::Integer = sol.settings.max_iterations) where {T}
    cl = need_finite(T(cl), "cl")
    need_iterations(iterations)
    return solve!(sol, GivenLift(cl, zero(T)), iterations)
end

"""
    iterate!(sol; iterations) -> Result

Continue the last viscous point from where it stopped. Not possible after a change of paneling.
"""
function iterate!(sol::Solver; iterations::Integer = sol.settings.max_iterations)
    need_iterations(iterations)
    (; point) = sol
    point !== nothing && is_viscous(point) && sol.settings.viscous ||
        throw(ArgumentError("iterate! continues a viscous point, so solve one first"))
    new_panels_needed(sol) && throw(ArgumentError("the paneling was changed, so the last point cannot be continued: solve it again"))
    apply_settings!(sol)
    (; given, result) = point
    isfinite(result.cl) && return finish!(sol, whole(() -> solve_point!(sol, given, result.cl, true, iterations), sol))
    return solve!(sol, given isa GivenLift ? GivenLift(given.cl, zero(given.cl)) : given, iterations)
end

"""
    polar!(sol, alphas; iterations, max_failures = 4) -> Vector{Result}

Analyse a sequence of angles (degrees), each starting from the one before. Points that do not converge are kept and
marked. Stops after `max_failures` failures in a row.
"""
function polar!(sol::Solver{T}, alphas; iterations::Integer = sol.settings.max_iterations + 5, max_failures::Integer = 4) where {T}
    return sweep!(alpha -> solve_alpha!(sol, alpha; iterations), T, alphas, "alpha", max_failures)
end

"""
    cl_polar!(sol, cls; iterations, max_failures = 4) -> Vector{Result}

Like [`polar!`](@ref), for a sequence of lift coefficients.
"""
function cl_polar!(sol::Solver{T}, cls; iterations::Integer = sol.settings.max_iterations + 5, max_failures::Integer = 4) where {T}
    return sweep!(cl -> solve_cl!(sol, cl; iterations), T, cls, "cl", max_failures)
end

function sweep!(solve, T, values, name, max_failures)
    max_failures >= 1 || throw(ArgumentError("max_failures must be at least 1, got $max_failures"))
    # Lists are checked completely before the first point. Other iterators may allow only one pass.
    values isa Union{AbstractArray,Tuple} && foreach(v -> need_finite(v, name), values)
    results = Result{T}[]
    failures = 0
    for v in values
        push!(results, solve(v))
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
