# SPDX-License-Identifier: GPL-2.0-or-later
# The equations of the boundary layer. Three of them connect each station with the one upstream: one for the growth of
# disturbances (laminar) or of the shear stress (turbulent), one for the momentum and one for the kinetic energy.

"""
    LayerState(shear, θ, δ, u)

The unknowns at one station: momentum thickness `θ`, displacement thickness `δ` (in the wake including the dead air
behind the trailing edge) and the speed `u` at the edge of the layer. `shear` is the amplification exponent N where the
flow is laminar, and the square root of the shear stress coefficient where it is turbulent.
"""
struct LayerState{T<:Real} <: FieldVector{4,T}
    shear::T
    θ::T
    δ::T
    u::T
end
StaticArrays.similar_type(::Type{<:LayerState}, ::Type{T}, ::Size{(4,)}) where {T<:Real} = LayerState{T}

"The state with another value for `shear`."
with_shear(q::LayerState, shear) = LayerState(promote(shear, q.θ, q.δ, q.u)...)

"""
    station(regime, flow, q, x, gap)

Everything the equations need to know about the state `q` at the distance `x` from the stagnation point. `gap` is the
thickness of the dead air.
"""
station(regime, flow, q::LayerState, x, gap) = station(regime, flow, q.shear, q.θ, q.δ - gap, compressible(flow, q.u), x, gap)

function station(regime::Regime, flow, shear, θ, δ, u, x, gap = zero(x))
    temperature = 1 - u^2 * flow.heating / 2          # relative to the stagnation temperature
    if !(temperature > 0 && u > 0 && θ > 0)
        # such a flow does not exist. Not a number spoils the point, but does not end the program
        u *= oftype(u, NaN)
        temperature *= oftype(temperature, NaN)
    end
    m = edge_mach2(flow, u)
    density = flow.density * temperature^(1 / flow.g)
    h = δ / θ
    hk = at_least(kinematic_shape(h, m), least_shape(regime))
    rt = density * u * θ * flow.re / viscosity(temperature, flow.sutherland)
    hs = energy_shape(regime, hk, rt, m)
    cf = friction(regime, hk, rt, m)
    slip = regime isa Laminar ? zero(hs) : slip_speed(regime, h, hk, hs)
    equilibrium = regime isa Laminar ? zero(hs) : equilibrium_shear(regime, h, hk, hs, rt, slip)
    return (; x, shear, θ, δ, u, gap, density, h, m, hk, rt, hs, cf, slip, equilibrium, hc = density_shape(hk, m),
              cd = dissipation(regime, shear, slip, hs, hk, rt, m), thickness = layer_thickness(hk, θ, δ))
end

"Square of the Mach number at the edge of the boundary layer, for a compressible speed `u`."
edge_mach2(flow, u) = u^2 * flow.heating / (flow.g * (1 - u^2 * flow.heating / 2))

"`x`, or `limit` if `x` is smaller. The derivatives stay those of `x`, so that Newton's method can find the way back."
at_least(x, limit) = x < limit ? x + (limit - value(x)) : x

mean(a, b) = (a + b) / 2

"Weight of the downstream station: 1/2 in smooth flow, up to 1 where the shape parameter changes quickly."
@anyprecision function upwinding(regime, hk1, hk2)
    sharpness = (regime isa WakeFlow ? 1 : 5) / hk2^2
    return 1 - exp(-min(log(abs((hk2 - 1) / (hk1 - 1)))^2, 15) * sharpness) / 2
end

"""
    residuals(regime, flow, a, b)

By how much the stations `a` and `b` miss the three equations.
"""
function residuals(regime::Regime, flow, a, b)
    weight = upwinding(regime, a.hk, b.hk)
    upwind(p, q) = (1 - weight) * p + weight * q
    stretch, speedup = log(b.x / a.x), log(b.u / a.u)
    h = mean(a.h, b.h) + mean(a.gap / a.θ, b.gap / b.θ)
    ratio_a, ratio_b = a.x / a.θ, b.x / b.θ

    # the friction in the middle counts as much as that at both ends
    in_middle = friction(regime, mean(a.hk, b.hk), mean(a.rt, b.rt), mean(a.m, b.m))
    drag = in_middle * mean(a.x, b.x) / mean(a.θ, b.θ) / 2 + (a.cf * ratio_a + b.cf * ratio_b) / 4
    momentum = log(b.θ / a.θ) + (h + 2 - mean(a.m, b.m)) * speedup - stretch * drag / 2

    energy = log(b.hs / a.hs) + (2 * mean(a.hc, b.hc) / mean(a.hs, b.hs) + 1 - h) * speedup +
             stretch * (upwind(a.cf * ratio_a, b.cf * ratio_b) / 2 - upwind(a.cd * ratio_a, b.cd * ratio_b))
    return SVector(development(regime, flow, a, b, upwind, speedup), momentum, energy)
end

"Growth of the disturbances in laminar flow."
development(::Laminar, flow, a, b, upwind, speedup) = b.shear - a.shear - amplification(flow, a, b) * (b.x - a.x)

"The shear stress in turbulent flow follows its equilibrium value with a lag."
@anyprecision function development(regime::Union{Turbulent,WakeFlow}, flow, a, b, upwind, speedup)
    length = regime isa WakeFlow ? 0.9 : one(0.9)     # of the dissipating eddies, relative to those at a wall
    dx = b.x - a.x
    hk = upwind(a.hk, b.hk)
    locus = wall_corrected(regime, hk, mean(a.rt, b.rt)) / (LOCUS_A * length * hk)
    equilibrium_speedup = (upwind(a.cf, b.cf) / 2 - locus^2) / (LOCUS_B * mean(a.δ, b.δ)) * dx
    lag = 5.6 * 1.333 / (1 + mean(a.slip, b.slip)) * (upwind(a.equilibrium, b.equilibrium) - length * upwind(a.shear, b.shear)) * dx
    return lag + 2 * mean(a.thickness, b.thickness) * (equilibrium_speedup - speedup - log(b.shear / a.shear))
end

"Mean growth rate of N between two stations. The small second term keeps N growing just before transition."
@anyprecision function amplification(flow, a, b)
    rate_a, rate_b = growth_rate(flow.model, a.hk, a.θ, a.rt), growth_rate(flow.model, b.hk, b.θ, b.rt)
    squares = (rate_a^2 + rate_b^2) / 2
    rate = squares > 0 ? sqrt(squares) : zero(squares)
    margin = clamp(20 * (flow.ncrit - mean(a.shear, b.shear)), 0, 20)
    return rate + 0.002 * exp(-margin) / (a.θ + b.θ)
end

# ---- What lies upstream of a station decides about its equations ----

"The first station: a flow that spreads from the stagnation point, where all thicknesses are constant."
struct Nose end

"Ordinary flow of one kind, from the station `a` on."
struct Continues{R<:Regime,S}
    regime::R
    a::S
end

"The first node of the wake, with the state `start` that the two sides of the airfoil leave there."
struct Merges{T}
    start::LayerState{T}
end

"""
Laminar flow becomes turbulent on the way from station `a`. `n` is the amplification exponent that it would have had at
the station itself, `trip` the distance where it is forced to become turbulent, and `place` the fraction of the way at which this
happens.
"""
struct Transitions{S,T,V}
    a::S
    n::T
    trip::V
    place::T
end

"""
    equations(upstream, flow, q, x, gap) -> residuals, station

The three equations for the state `q` at `x`.
"""
function equations(::Nose, flow, q, x, gap)
    b = station(Laminar(), flow, q, x, gap)
    ratio = b.x / b.θ
    return SVector(b.shear, b.h + 2 - b.m - ratio * b.cf / 2, 2 * b.hc / b.hs + 1 - b.h + ratio * (b.cf / 2 - b.cd)), b
end

function equations(upstream::Continues, flow, q, x, gap)
    b = station(upstream.regime, flow, q, x, gap)
    return residuals(upstream.regime, flow, upstream.a, b), b
end

function equations(upstream::Merges, flow, q, x, gap)
    (; start) = upstream
    return SVector(q.shear - start.shear, q.θ - start.θ, q.δ - start.δ), station(WakeFlow(), flow, q, x, gap)
end

"The part before transition and the part behind it, added up."
function equations(upstream::Transitions, flow, q, x, gap)
    (; a) = upstream
    b = station(Turbulent(), flow, q, x, gap)
    place = transition_place(upstream, flow, b)
    x, θ, δ, u = between(a, b, place)
    before = station(Laminar(), flow, flow.ncrit, θ, δ, u, x)
    behind = station(Turbulent(), flow, zero(x), θ, δ, u, x)
    behind = station(Turbulent(), flow, initial_shear(behind.hk, behind.equilibrium), θ, δ, u, x)
    return residuals(Turbulent(), flow, behind, b) + SVector(0, 1, 1) .* residuals(Laminar(), flow, a, before), b
end

"Position, thicknesses and speed at a fraction of the way from `a` to `b`."
between(a, b, fraction) = map((p, q) -> p + (q - p) * fraction, (a.x, a.θ, a.δ, a.u), (b.x, b.θ, b.δ, b.u))

"""
The equation for the amplification exponent `n` at `b`, and the fraction of the way at which the flow becomes turbulent:
where N reaches its critical value or at the trip, or 1 if neither happens before `b`. N grows only up to there.
"""
function amplification_balance(flow, a, b, trip, n)
    free, forced = max((flow.ncrit - a.shear) / (n - a.shear), 0), max((trip - a.x) / (b.x - a.x), 0)
    place = min(n <= flow.ncrit ? one(free) : free, trip < b.x ? forced : one(forced))
    x, θ, δ, u = between(a, b, place)
    there = station(Laminar(), flow, min(n, flow.ncrit), θ, δ, u, x)
    return n - a.shear - amplification(flow, a, there) * (b.x - a.x), place
end

"Where transition happens, with derivatives if the arguments have them: they follow from one step of Newton's method."
function transition_place(upstream::Transitions, flow, b)
    (; a, n, trip) = upstream
    plain(x) = map(value, x)
    _, slope = linearize(n -> amplification_balance(plain_conditions(flow), plain(a), plain(b), value(trip), n)[1], n)
    moved = n - amplification_balance(flow, a, b, trip, n)[1] / slope
    return amplification_balance(flow, a, b, trip, moved)[2]
end
plain_conditions(f::Conditions) = Conditions(map(k -> value(getfield(f, k)), fieldnames(Conditions)[1:end-1])..., f.model)

"""
    amplify(flow, a, b, trip) -> n, happens, place

Solve for the amplification exponent at `b`, starting from the laminar station `a`, and tell whether and where between
the two the flow becomes turbulent.
"""
function amplify(flow, a, b, trip)
    n = solve_amplification(flow, a, b, trip)
    return n, n >= flow.ncrit || trip <= b.x, amplification_balance(flow, a, b, trip, n)[2]
end

"Newton's method for `amplification_balance`. If it gets lost, the solution is found by halving an interval that holds it."
function solve_amplification(flow, a, b, trip)
    T = typeof(a.shear)
    balance(n) = amplification_balance(flow, a, b, trip, n)
    n = start = a.shear + amplification(flow, a, b) * (b.x - a.x)
    for _ in 1:30
        (missing_part, place), (slope, place_slope) = linearize(balance, n)
        step = -missing_part / slope
        limit = min(T(0.05) / max(abs(place_slope * step), T(0.05)), 1 / max(abs(step), 1))
        next = n + limit * step
        # do not jump over the point where transition begins
        n = (n - flow.ncrit) * (next - flow.ncrit) < 0 ? flow.ncrit : next
        abs(step) < T(1e-7) && return n
    end
    abs(balance(n)[1]) <= sqrt(eps(T)) * max(n, 1) && return n      # as good as rounding allows
    high = max(start, flow.ncrit) + 1
    for _ in 1:100
        balance(high)[1] >= 0 && return bisect(n -> balance(n)[1] < 0, a.shear, high)
        high *= 2
    end
    return n
end
