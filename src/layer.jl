# SPDX-License-Identifier: GPL-2.0-or-later
# The boundary layer around the airfoil and in the wake, and its solution station by station.
#
# Everything belongs to nodes: first those of the airfoil, in their usual order, and then those of the wake. When the
# stagnation point moves, the nodes it passes change sides and all others keep their state.

"""
    Stagnation(s, q)

The place where the flow divides: the first one along the airfoil where the speed `q` changes from positive to negative.

- `node`: the node before it
- `s`: its arc length
- `gaps`: its distances from this node and from the next. They are not calculated from `s`, because the difference of two almost
  equal numbers is inexact, and the first station depends on the ratio of speed and distance
- `moves`: the changes of `s` with the speeds at these two nodes
"""
struct Stagnation{T<:Real}
    node::Int
    s::T
    gaps::NTuple{2,T}
    moves::SVector{2,T}
end

"The smallest speed at the edge of a boundary layer."
const MIN_SPEED = 1e-7

function Stagnation(s, q::Vector{T}) where {T}
    n = length(q)
    i = something(findfirst(i -> q[i] >= 0 && q[i+1] < 0, 1:n-1), n ÷ 2)
    before, after = max(q[i], T(MIN_SPEED)), max(-q[i+1], T(MIN_SPEED))
    panel = s[i+1] - s[i]
    gap, moves = linearize(((a, b),) -> panel * a / (a - b), SVector(before, -after))
    return Stagnation(i, s[i] + gap, (gap, panel * after / (before + after)), moves)
end

"""
    Layer(panels, settings, wake, speeds)

The boundary layer for the inviscid `speeds` at all nodes.

- `s`: distance of the nodes along the surface; the wake continues from the lower trailing edge
- `dead_air`: thickness of the air at rest behind the trailing edge, part of the displacement thickness
- `wake`: positions of the wake's nodes
- `states`: the [`LayerState`](@ref) at each node
- `turbulent_from`: the first turbulent node of the upper and of the lower side
- `trips`: arc lengths where the user forces transition, or the trailing edge
"""
mutable struct Layer{T<:Real}
    const panels::Panels{T}
    const states::Vector{LayerState{T}}
    trips::NTuple{2,T}
    s::Vector{T}
    dead_air::Vector{T}
    wake::Vector{Complex{T}}
    stagnation::Stagnation{T}
    turbulent_from::NTuple{2,Int}
end

"A layer whose states can be changed without changing those of `l`."
Base.copy(l::Layer) = Layer(l.panels, copy(l.states), l.trips, l.s, l.dead_air, l.wake, l.stagnation, l.turbulent_from)

function Layer(panels::Panels{T}, settings, wake, speeds) where {T}
    states = [LayerState(zero(T), zero(T), zero(T), max(abs(q), T(MIN_SPEED))) for q in speeds]
    stagnation = Stagnation(panels.outline.curve.s, speeds[1:length(panels)])
    layer = Layer(panels, states, trip_places(panels.outline, settings.xtrip), T[], T[], Complex{T}[], stagnation, (0, length(speeds) + 1))
    return follow_wake!(layer, wake)
end

"Fit the layer to a new wake. Its states are kept."
function follow_wake!(layer::Layer, wake::Wake)
    behind = arc_lengths(wake.nodes)
    layer.wake = wake.nodes
    surface = layer.panels.outline.curve.s
    layer.s = [surface; last(surface) .+ behind]
    layer.dead_air = [zero(surface); dead_air.(Ref(layer.panels), behind)]
    return layer
end

"Thickness of the dead air at a distance behind an open trailing edge: a cubic that starts tangentially to the airfoil."
function dead_air(panels::Panels{T}, distance) where {T}
    height = imag(panels.gap)
    (panels.sharp || height <= 0) && return zero(T)
    reach = T(2.5)                                    # its length / its height
    (; slopes) = panels.outline.curve
    turn = last(slopes) * conj(first(slopes))
    slope = clamp(imag(turn) / abs(real(turn)), -3 / reach, 3 / reach)
    left = 1 - distance / (reach * height)
    return left < 0 ? zero(T) : height * (3 + reach * slope - (2 + reach * slope) * left) * left^2
end

function trip_places(c::Contour, xtrip)
    ends = (first(c.curve.s), last(c.curve.s))
    return map((x, te) -> x >= 1 ? te : bisect(s -> chordwise(c, c.curve(s)) > x, te, c.s_le), xtrip, ends)
end

# ---- places ----

"The nodes of a side of the airfoil, 1 for the upper and 2 for the lower one, in the direction of the flow."
side(l::Layer, k) = k == 1 ? (l.stagnation.node:-1:1) : (l.stagnation.node+1:1:length(l.panels))
wake_nodes(l::Layer) = length(l.panels)+1:length(l.states)

"The flow is in the direction of the nodes on the lower side and in the wake: -1 there, and 1 on the upper side."
orientation(l::Layer, i) = i <= l.stagnation.node ? 1 : -1

"Distance of a node from the stagnation point."
function distance(l::Layer, i)
    (; node, s, gaps) = l.stagnation
    return i == node ? gaps[1] : i == node + 1 ? gaps[2] : abs(s - l.s[i])
end

"Distance of the forced transition. A trip on the wrong side of the stagnation point has no effect."
function trip_distance(l::Layer, k)
    at_te = distance(l, last(side(l, k)))
    trip = k == 1 ? l.stagnation.s - l.trips[1] : l.trips[2] - l.stagnation.s
    return trip < 0 ? at_te : min(trip, at_te)
end

is_turbulent(l::Layer, i) = i <= l.stagnation.node ? i <= l.turbulent_from[1] : i >= l.turbulent_from[2]
regime(l::Layer, i) = i > length(l.panels) ? WakeFlow() : is_turbulent(l, i) ? Turbulent() : Laminar()

"The speed at a node of the airfoil or the wake: positive in the direction of the upper side."
speed(l::Layer, i) = orientation(l, i) * l.states[i].u

"Find the stagnation point again. Nodes that change sides get the state of the first node that was already there."
function move_stagnation!(l::Layer{T}) where {T}
    old = l.stagnation.node
    l.stagnation = Stagnation(l.panels.outline.curve.s, [speed(l, i) for i in 1:length(l.panels)])
    new = l.stagnation.node
    model = new > old ? old : old + 1
    q = l.states[model]
    for i in min(old, new)+1:max(old, new)
        l.states[i] = LayerState(q.shear, q.θ, q.δ, q.u * distance(l, i) / distance(l, model))
    end
    map!(q -> LayerState(q.shear, q.θ, q.δ, max(q.u, T(MIN_SPEED))), l.states, l.states)
    return l
end

# ---- One station: three equations, and a fourth that says what is prescribed ----

"Laminar flow up to station `a`. It may become turbulent on the way to the next one, at the latest at `trip`."
struct Undecided{S,T}
    a::S
    trip::T
end

"Find out what connects the state `q` with what lies upstream. Laminar states get their amplification exponent."
connect(upstream, flow, q, x, gap) = upstream, q
connect(upstream::Nose, flow, q, x, gap) = upstream, with_shear(q, zero(x))
function connect((; a, trip)::Undecided, flow, q, x, gap)
    n, happens, place = amplify(flow, a, station(Laminar(), flow, q, x, gap), trip)
    return happens ? (Transitions(a, n, trip, place), q) : (Continues(Laminar(), a), with_shear(q, n))
end

is_turbulent(::Union{Nose,Continues{Laminar}}) = false
is_turbulent(::Union{Transitions,Continues,Merges}) = true

"The state behind the trailing edge, where the layers of the upper and the lower side meet."
function merged(upper::LayerState, lower::LayerState, gap)
    θ = upper.θ + lower.θ
    return LayerState(promote((upper.shear * upper.θ + lower.shear * lower.θ) / θ, θ, upper.δ + lower.δ + gap, lower.u)...)
end

"""
The speed is prescribed, for a first solution. Where the flow would separate, this has no solution. There the shape
parameter `hk` is prescribed instead, and the speed follows from it.
"""
struct GivenSpeed{T<:Real}
    hk::T       # NaN while the speed is prescribed
end

"""
The speed and the shape parameter stay close to their present values: they may move together along a line that is nearly at
right angles to the one on which the boundary layer equations keep them. This works in attached and in separated flow.
"""
struct NearPresent{T<:Real}
    u::T
    hk::T       # NaN: take the value of the first iteration, unless the flow turned laminar
    weight::T
end

tolerance(::GivenSpeed{T}) where {T} = T(1e-5)
tolerance(::NearPresent{T}) where {T} = T(5e-6)
shear_scale(::GivenSpeed) = 1
shear_scale(::NearPresent) = 10

"""
    prescribe(rule, link, k, q, y, slopes) -> rule, row, miss

The fourth equation: its derivatives and by how much it is missed. `y` holds the misses of the first three equations, the speed
and the shape parameter; `slopes` their derivatives. `k` counts the iterations.
"""
prescribe(rule, ::Union{Nose,Merges}, k, q, y, slopes) = rule, SVector(0, 0, 0, one(q.u)), zero(q.u)

function prescribe(rule::GivenSpeed{T}, link::Union{Transitions,Continues}, k, q, y, slopes) where {T}
    if isnan(rule.hk)
        limit = is_turbulent(link) ? T(2.5) : T(3.8)
        keep_speed = SVector{4,T}(0, 0, 0, 1)
        step = newton_step(y, slopes, keep_speed, zero(T))
        step *= min(1, T(0.3) / largest_change(rule, link, q, step))
        y[5] + dot(slopes[5, :], step) < limit && return rule, keep_speed, zero(T)
        rule = GivenSpeed(max(separated_shape(link, y[6]), link isa Continues{WakeFlow} ? T(1.01) : limit))
    end
    return rule, slopes[5, :], y[5] - rule.hk
end

"""
How the shape parameter develops in separated flow, for lack of anything better: it grows slowly where the flow is
laminar, falls where it is turbulent, and approaches 1 in the wake. `x` is the distance of the station.
"""
@anyprecision separated_shape((; a)::Continues{Laminar}, x) = a.hk + 0.03 * (x - a.x) / a.θ
@anyprecision separated_shape((; a)::Continues{Turbulent}, x) = a.hk - 0.15 * (x - a.x) / a.θ
@anyprecision function separated_shape((; a)::Continues{WakeFlow}, x)
    rate = 0.03 * (x - a.x) / a.θ
    return something(newton(hk -> hk + rate * (hk - 1)^3 - a.hk, a.hk; tol = 1e-4), a.hk)
end
@anyprecision function separated_shape((; a, place)::Transitions, x)
    return a.hk + (0.03 * place - 0.15 * (1 - place)) * (x - a.x) / a.θ
end

function prescribe(rule::NearPresent{T}, link::Union{Transitions,Continues}, k, q, y, slopes) where {T}
    if k == 1
        # `rule.hk` is for a node that was turbulent and is laminar now, unless its state is a solution already: then the transition
        # is just behind it.
        keeps_shape = isnan(rule.hk) || is_turbulent(link) ||
                      largest_change(rule, link, q, newton_step(y, slopes, slopes[5, :], zero(T))) < T(0.01)
        rule = NearPresent(y[4], keeps_shape ? y[5] : rule.hk, zero(T))
    end
    (; u, hk) = rule
    if k <= 15
        answer = solve_small([slopes[SOneTo(3), :]; slopes[5, :]'], SVector{4,T}(0, 0, 0, 1))      # to a change of hk by 1
        new = 1000 * answer[4] * hk / u
        rule = NearPresent(u, hk, k <= 5 ? new : mean(rule.weight, new))
    end
    (; weight) = rule
    return rule, slopes[5, :] * hk + slopes[4, :] * (weight / u), hk * (y[5] - hk) + weight * (y[4] / u - 1)
end

newton_step(y, slopes, row, miss) = -solve_small([slopes[SOneTo(3), :]; row'], SVector(y[1], y[2], y[3], miss))

"The largest relative change of a state."
function largest_change(rule, link, q, step)
    shear = is_turbulent(link) ? abs(step[1] / q.shear) / shear_scale(rule) : zero(q.u)
    return max(shear, abs(step[2] / q.θ), abs(step[3] / q.δ), abs(step[4] / q.u))
end

"""
    solve_station(rule, upstream, flow, q, x, gap) -> state, turbulent, change

Solve for the state at one station, starting from `q`. `change` is the last relative change, small after success.
"""
function solve_station(rule, upstream, flow, q::LayerState{T}, x, gap) where {T}
    shear, turbulent, change = q.shear, false, T(Inf)
    for k in 1:25
        link, q = connect(upstream, flow, with_shear(q, shear), x, gap)
        turbulent = is_turbulent(link)
        rule, q, change = improve(rule, link, flow, q, x, gap, k)
        turbulent && (shear = q.shear)
        change <= tolerance(rule) && break
    end
    return q, turbulent, change
end

function improve(rule, link, flow, q::LayerState{T}, x, gap, k) where {T}
    y, slopes = linearize(q) do q
        misses, b = equations(link, flow, q, x, gap)
        SVector(misses..., b.u, kinematic_shape(b.h, b.m), b.x)
    end
    rule, row, miss = prescribe(rule, link, k, q, y, slopes)
    step = newton_step(y, slopes, row, miss)
    change = largest_change(rule, link, q, step)
    q += min(1, T(0.3) / change) * step
    return rule, sensible(q, flow, gap, link), change
end

"""
Keep a state in the range where the formulas have a meaning: the shape parameter at least 1.02, or just above 1 in the wake.
This only matters on the way to a solution.
"""
function sensible(q::LayerState{T}, flow, gap, wake::Bool, max_shear) where {T}
    least = thickness_ratio(wake ? T(1.00005) : T(1.02), edge_mach2(flow, compressible(flow, q.u)))
    return LayerState(min(q.shear, max_shear), q.θ, max(q.δ, gap + least * q.θ), q.u)
end
function sensible(q::LayerState{T}, flow, gap, link) where {T}
    q = sensible(q, flow, gap, link isa Union{Merges,Continues{WakeFlow}}, is_turbulent(link) ? T(0.3) : T(Inf))
    return is_turbulent(link) ? with_shear(q, max(q.shear, T(1e-7))) : q
end

# ---- All stations in the direction of the flow ----

"""
    march!(layer, flow, rule)

Solve one station after the other, from the stagnation point to the end of the wake. `rule` is `GivenSpeed` for a first
solution, or `NearPresent` to find the transition again and to smooth the state before each step of Newton's method.
"""
function march!(l::Layer, flow::Conditions, rule::Type)
    l.turbulent_from = (march_side!(l, flow, rule, 1), march_side!(l, flow, rule, 2))
    march_wake!(l, flow, rule)
    return l
end

"Solve one side of the airfoil. Returns its first turbulent node."
function march_side!(l::Layer{T}, flow, rule, k) where {T}
    nodes, trip = side(l, k), trip_distance(l, k)
    first_turbulent = last(nodes)
    # Thwaites' solution for the flow at a stagnation point
    x, u = distance(l, first(nodes)), l.states[first(nodes)].u
    θ = sqrt(T(0.45) * x / (6 * u * flow.re))
    before = LayerState(T(0.03), θ, T(2.2) * θ, u)
    before_x, shear = x, T(0.03)
    upstream, turbulent = Nose(), false
    for (m, i) in enumerate(nodes)
        x, gap = distance(l, i), l.dead_air[i]
        guess, prescribed = starting_point(rule, l, i, with_shear(before, shear), turbulent, upstream)
        q, now_turbulent, change = solve_station(prescribed, upstream, flow, guess, x, gap)
        if !(change <= T(0.1)) && m > 2        # also if it is not a number
            q = extrapolated(before, x / before_x, now_turbulent, turbulent)
            link, q = connect(upstream, flow, q, x, gap)
            now_turbulent = is_turbulent(link)
        end
        now_turbulent && !turbulent && (first_turbulent = i)
        now_turbulent && (shear = q.shear)
        turbulent = now_turbulent
        upstream = turbulent ? Continues(Turbulent(), station(Turbulent(), flow, q, x, gap)) : Undecided(station(Laminar(), flow, q, x, gap), trip)
        before, before_x, l.states[i] = q, x, q
    end
    return first_turbulent
end

function march_wake!(l::Layer{T}, flow, rule) where {T}
    nodes = wake_nodes(l)
    before = merged(l.states[1], l.states[length(l.panels)], l.dead_air[first(nodes)])
    before_x, upstream = distance(l, first(nodes)), Merges(before)
    for i in nodes
        x, gap = distance(l, i), l.dead_air[i]
        guess, prescribed = starting_point(rule, l, i, before, true, upstream)
        q, _, change = solve_station(prescribed, upstream, flow, guess, x, gap)
        if !(change <= T(0.1))
            relaxed = (x - before_x) / (10 * before.δ)
            q = LayerState(before.shear, before.θ, (before.δ + before.θ * relaxed) / (1 + relaxed), before.u)
        end
        upstream = Continues(WakeFlow(), station(WakeFlow(), flow, q, x, gap))
        before, before_x, l.states[i] = q, x, q
    end
end

"The state at a station whose equations could not be solved: the layer grows as in a uniform flow."
function extrapolated(before::LayerState{T}, stretch, turbulent, was_turbulent) where {T}
    growth = sqrt(stretch)
    shear = turbulent && !was_turbulent ? T(0.05) : before.shear
    return LayerState(shear, before.θ * growth, before.δ * growth, before.u)
end

"The state from which the iteration starts, and the [`prescribe`](@ref) rule."
function starting_point(::Type{GivenSpeed}, l::Layer{T}, i, before, turbulent, upstream) where {T}
    return LayerState(before.shear, before.θ, before.δ, l.states[i].u), GivenSpeed(T(NaN))
end
function starting_point(::Type{NearPresent}, l::Layer{T}, i, before, turbulent, upstream) where {T}
    q = l.states[i]
    was_turbulent = i > length(l.panels) || is_turbulent(l, i)
    shear = was_turbulent && q.shear > 0 ? q.shear : turbulent ? before.shear : T(0.03)
    # a shape parameter from turbulent flow is no guide for laminar flow
    hk = was_turbulent && upstream isa Undecided ? upstream.a.hk : T(NaN)
    return with_shear(q, shear), NearPresent(q.u, hk, zero(T))
end
