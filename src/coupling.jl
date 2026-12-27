# SPDX-License-Identifier: GPL-2.0-or-later
# The boundary layer and the outer flow, solved together by Newton's method.
#
# The displacement of the boundary layer acts on the outer flow like sources. Their strength follows from the mass defect u * δ,
# and changes the speed at every node: q = q_inviscid + (response) * (mass defect). Each station has three equations for
# its shear, its momentum thickness and the mass defects everywhere. The first two are eliminated station by station, in the direction
# of the flow, which leaves one equation per station for the mass defects.
#
# Mass defects are counted like speeds, positive in the direction of the upper side, so no signs depend on the side.

"The angle of attack is given, and the lift follows."
struct GivenAlpha{T<:Real}
    α::T
end

"The lift is given, and the angle of attack `α` follows. Its value is the present estimate."
struct GivenLift{T<:Real}
    cl::T
    α::T
end

"The lift that sets the Mach and Reynolds numbers."
reference_lift(::GivenAlpha, cl) = cl
reference_lift(given::GivenLift, cl) = given.cl

"""
Storage for the linear equations of [`newton_step!`](@ref), for `n` nodes. For station `i`

    change of the shear, change of the momentum thickness = known[i] - by_mass[:, 1:2, i]' * (changes of all mass defects)
                                                        0 = right_side[i, :] - by_mass[:, 3, i]' * (changes of all mass defects)

`known` and `right_side` have a second column for the change with the number that is not known in advance: the lift or the angle of
attack.
"""
struct NewtonSystem{T<:Real}
    by_mass::Array{T,3}
    right_side::Matrix{T}
    known::Vector{SMatrix{2,2,T,4}}
end
NewtonSystem{T}(n::Integer) where {T} = NewtonSystem{T}(zeros(T, n, 3, n), zeros(T, n, 2), zeros(SMatrix{2,2,T,4}, n))

"The derivatives (`slopes`) of a station's three equations by the state `q` at a node."
struct StateSlopes{T<:Real}
    node::Int
    slopes::SMatrix{3,4,T,12}
    q::LayerState{T}
    orientation::Int
end
StateSlopes(l::Layer, node, slopes) = StateSlopes(node, slopes, l.states[node], orientation(l, node))

# The displacement thickness is not an unknown of its own: δ = mass defect / speed.
by_speed((; node, slopes, q, orientation)::StateSlopes) = node, (slopes[:, 4] - slopes[:, 3] * q.δ / q.u) * orientation
by_mass((; slopes, q, orientation)::StateSlopes) = -slopes[:, 3] * orientation / q.u

"""
    eliminate!(system, i, upstream, here, stagnation, right_side, response, speed_changes)

Enter the equations of station `i` and solve them for its first two unknowns. `here` and the tuple `upstream` hold the derivatives by the
states at the station and before it ([`StateSlopes`](@ref)), `stagnation` those by the speeds on both sides of the stagnation point.
"""
function eliminate!(system::NewtonSystem, i, upstream, here, stagnation, right_side, response, speed_changes)
    # Multiplying the equations by this matrix leaves the shear in the first one only, the momentum thickness in the second, and
    # most of the station's own mass defect in the third. Its own must be part of this: with a fixed displacement the equations
    # are unstable in the direction of the flow, and errors would grow by many orders of magnitude.
    by_speeds = (map(by_speed, (here, upstream...))..., stagnation...)
    own_mass = by_mass(here) + sum(((node, slopes),) -> slopes * response[i, node], by_speeds)
    solve = inv([here.slopes[:, SOneTo(2)] own_mass])
    rows = view(system.by_mass, :, :, i)
    fill!(rows, 0)

    # what the shear and the momentum thickness upstream do is known already
    for a in upstream
        by_unknowns = a.slopes[:, SOneTo(2)]
        right_side -= by_unknowns * system.known[a.node]
        add_multiples!(rows, -solve * by_unknowns[:, 1], view(system.by_mass, :, 1, a.node))
        add_multiples!(rows, -solve * by_unknowns[:, 2], view(system.by_mass, :, 2, a.node))
    end
    for (node, slopes) in by_speeds
        right_side -= slopes * speed_changes[node]'
        add_multiples!(rows, solve * slopes, view(response, :, node))
    end
    for a in (here, upstream...)
        rows[a.node, :] += solve * by_mass(a)
    end

    right_side = solve * right_side
    system.known[i] = right_side[SOneTo(2), :]
    system.right_side[i, :] = right_side[3, :]
    return system
end

"Add multiples of `values` to the three columns of `rows`."
function add_multiples!(rows, (c1, c2, c3), values)
    @inbounds @simd ivdep for j in eachindex(values)
        rows[j, 1] += c1 * values[j]
        rows[j, 2] += c2 * values[j]
        rows[j, 3] += c3 * values[j]
    end
end

"""
    station_equations(link, flow, states, place) -> function of 9 numbers

The equations of a station, as a function of the state upstream, the state at the station and the shift of all distances when the
stagnation point moves. `place` holds the distances and the dead air at both stations.
"""
function station_equations(kind, flow, place)
    return function (v)
        a, b, shift = LayerState(v[1], v[2], v[3], v[4]), LayerState(v[5], v[6], v[7], v[8]), v[9]
        return equations(link_to(kind, flow, a, place, shift), flow, b, place.b + shift, place.gap_b)[1]
    end
end

"Transition as a kind of station: see [`Transitions`](@ref)."
struct Transition{T}
    n::T
    trip::T
    place::T
end

link_to(kind::Nose, flow, a, place, shift) = kind
link_to(kind::Regime, flow, a, place, shift) = Continues(kind, station(kind, flow, a, place.a + shift, place.gap_a))
function link_to(kind::Transition, flow, a, place, shift)
    return Transitions(station(Laminar(), flow, a, place.a + shift, place.gap_a), kind.n, kind.trip + shift, kind.place)
end

"What kind of station node `i` is, with node `before` upstream."
function kind_of_station(l::Layer, flow, i, before, trip)
    i > length(l.panels) && return WakeFlow()
    is_turbulent(l, i) || return Laminar()
    is_turbulent(l, before) && return Turbulent()
    a, b = (station(Laminar(), flow, l.states[j], distance(l, j), l.dead_air[j]) for j in (before, i))
    n, _, place = amplify(flow, a, b, trip)
    return Transition(n, trip, place)
end

"Where transition happens on a side: its arc length."
function transition_point(l::Layer, flow, k)
    i = l.turbulent_from[k]
    before = i + (k == 1 ? 1 : -1)
    before in side(l, k) || return l.s[i]
    kind = kind_of_station(l, flow, i, before, trip_distance(l, k))
    return l.s[before] + kind.place * (l.s[i] - l.s[before])
end

"""
    newton_step!(system, layer, settings, given, cl, inviscid, response; portion = 1) -> given, cl, change

One step of Newton's method for the boundary layer and the outer flow. `inviscid` holds the speeds without a boundary layer as
complex numbers, with the derivative by the angle of attack as the imaginary part. Returns the new angle and lift, and how
much the states changed (root mean square, relative), `NaN` if the equations have no solution.
"""
function newton_step!(system::NewtonSystem{T}, l::Layer{T}, settings, given, cl, inviscid, response; portion = 1) where {T}
    (; states, stagnation) = l
    reference = reference_lift(given, cl)
    flow = Conditions(settings, reference)
    everywhere = eachindex(states)
    masses = [-orientation(l, i) * states[i].u * states[i].δ for i in everywhere]
    # How the speeds must change to fit the present mass defects, and how they change with the unknown number.
    mismatch = real.(inviscid) .+ transpose(response) * masses .- [speed(l, i) for i in everywhere]
    speed_changes = SVector.(mismatch, speeds_by_unknown(given, inviscid))

    enter!(i, k, before, trip) = begin
        kind = before === nothing ? Nose() : kind_of_station(l, flow, i, before, trip)
        j = something(before, i)
        place = (; a = distance(l, j), gap_a = l.dead_air[j], b = distance(l, i), gap_b = l.dead_air[i])
        enter_station!(system, l, kind, flow, settings, given, reference, i, before, place, response, speed_changes)
    end
    for k in (1, 2)
        before, trip = nothing, trip_distance(l, k)
        for i in side(l, k)
            enter!(i, k, before, trip)
            before = i
        end
    end
    enter_wake_start!(system, l, response, speed_changes)
    foreach(i -> enter!(i, 2, i - 1, zero(T)), Iterators.drop(wake_nodes(l), 1))

    # The equations are stored with one column per station, so the transposed system is solved.
    equations = system.by_mass[:, 3, :]
    all(isfinite, equations) && all(isfinite, system.right_side) || return given, cl, T(NaN)
    factors = lu!(equations; check = false)
    issuccess(factors) || return given, cl, T(NaN)
    mass_changes = ldiv!(transpose(factors), system.right_side)
    all_speed_changes = transpose(response) * mass_changes
    changes = map(everywhere) do i
        first_two = system.known[i] - SMatrix{2,2}(dot(view(system.by_mass, :, r, i), view(mass_changes, :, c)) for r in 1:2, c in 1:2)
        speeds = SVector(all_speed_changes[i, 1], all_speed_changes[i, 2]) + speed_changes[i]
        [first_two; -orientation(l, i) .* SVector(mass_changes[i, 1], mass_changes[i, 2])'; orientation(l, i) .* speeds']
    end
    return apply!(l, flow, settings, given, cl, changes, portion)
end

speeds_by_unknown(::GivenAlpha, inviscid) = zero(real(inviscid))
speeds_by_unknown(::GivenLift, inviscid) = imag(inviscid)

"How the equations change with the lift, through the Mach and Reynolds numbers, if it is not given."
function by_lift(kind, settings, ::GivenAlpha, cl, v, place)
    settings.re_type == 1 && settings.mach_type != 2 && return zero(SVector{3,eltype(v)})
    return linearize(cl -> station_equations(kind, Conditions(settings, cl), place)(v), cl)[2]
end
by_lift(kind, settings, ::GivenLift, cl, v, place) = zero(SVector{3,eltype(v)})

function enter_station!(system, l, kind, flow, settings, given, cl, i, before, place, response, speed_changes)
    b = l.states[i]
    a = before === nothing ? b : l.states[before]
    v = SVector(a..., b..., zero(cl))
    y, slopes = linearize(station_equations(kind, flow, place), v)
    right_side = -[y by_lift(kind, settings, given, cl, v, place)]
    here = StateSlopes(l, i, slopes[:, SVector(5, 6, 7, 8)])
    upstream = before === nothing ? () : (StateSlopes(l, before, slopes[:, SVector(1, 2, 3, 4)]),)
    # the distance grows on one side when the stagnation point moves towards the other
    by_stagnation = slopes[:, 9] * orientation(l, i)
    (; node, moves) = l.stagnation
    stagnation = ((node, by_stagnation * moves[1]), (node + 1, by_stagnation * moves[2]))
    return eliminate!(system, i, upstream, here, stagnation, right_side, response, speed_changes)
end

"The first node of the wake takes over the states at both trailing edges."
function enter_wake_start!(system, l::Layer, response, speed_changes)
    i = first(wake_nodes(l))
    upper, lower, b = l.states[1], l.states[i-1], l.states[i]
    y, slopes = linearize(SVector(upper..., lower..., b...)) do v
        start = merged(LayerState(v[1], v[2], v[3], v[4]), LayerState(v[5], v[6], v[7], v[8]), l.dead_air[i])
        SVector(v[9] - start.shear, v[10] - start.θ, v[11] - start.δ)
    end
    upstream = (StateSlopes(l, 1, slopes[:, SVector(1, 2, 3, 4)]), StateSlopes(l, i - 1, slopes[:, SVector(5, 6, 7, 8)]))
    here = StateSlopes(l, i, slopes[:, SVector(9, 10, 11, 12)])
    return eliminate!(system, i, upstream, here, (), [-y zero(y)], response, speed_changes)
end

"""
Change the states by the solution of Newton's equations. `changes` holds, for each node, the changes of shear, momentum
thickness, mass defect and speed: a fixed part, and a part for each unit of change of the unknown lift or angle.
"""
function apply!(l::Layer{T}, flow, settings, given, cl, changes, portion) where {T}
    unknown, damping = step_of_unknown(l, settings, given, cl, changes)
    steps = map(l.states, changes) do q, change
        shear, θ, mass, u = change * SVector(one(T), unknown)
        LayerState(shear, θ, (mass - q.δ * u) / q.u, u)
    end

    total = zero(T)
    for (i, (q, step)) in enumerate(zip(l.states, steps))
        relative = SVector(step.shear / (is_turbulent(l, i) || i > length(l.panels) ? q.shear : 10), step.θ / q.θ, step.δ / q.δ, abs(step.u) * 4)
        total += sum(abs2, relative)
        # no value may more than double, roughly, or fall below half
        damping = min(damping, minimum(r -> r > 0 ? T(1.5) / r : r < 0 ? T(-0.5) / r : T(Inf), relative))
    end

    damping *= T(portion)
    for (i, (q, step)) in enumerate(zip(l.states, steps))
        turbulent = is_turbulent(l, i) || i > length(l.panels)
        l.states[i] = sensible(q + damping * step, flow, l.dead_air[i], i > length(l.panels), turbulent ? T(0.25) : T(Inf))
    end
    # single negative speeds away from the stagnation point
    for k in (1, 2)
        s = side(l, k)
        for (before, i) in zip(s, Iterators.drop(s, 1))
            q = l.states[i]
            q.u <= 0 < l.states[before].u && (l.states[i] = LayerState(q.shear, q.θ, q.δ, l.states[before].u))
        end
    end
    return advance(given, cl, damping * unknown)..., sqrt(total / (4 * length(steps)))
end

advance(given::GivenAlpha, cl, step) = given, cl + step
advance(given::GivenLift, cl, step) = GivenLift(given.cl, given.α + step), cl

"""
The change of the lift, or of the angle of attack if the lift is given, from one step of Newton's method. Also returns the
damping that keeps this step small.
"""
function step_of_unknown(l::Layer{T}, settings, given, cl, changes) where {T}
    z = nodes(l.panels)
    new_speed(i, x) = speed(l, i) + orientation(l, i) * (changes[i][4, 1] + changes[i][4, 2] * x)
    miss, slope = linearize(x -> lift_mismatch(settings, given, cl, x, z, [new_speed(i, x) for i in eachindex(z)]), zero(T))
    step = -miss / slope
    lower, upper = largest_steps(settings, given, cl)
    return step, step > upper ? upper / step : step < lower ? lower / step : one(T)
end

lift_mismatch(settings, given::GivenAlpha, cl, x, z, q) = lift(z, q, given.α, mach_at(settings, cl + x)) - (cl + x)
lift_mismatch(settings, given::GivenLift, cl, x, z, q) = lift(z, q, given.α + x, mach_at(settings, given.cl)) - given.cl

"The limits of a step, from below and above. A Mach number that follows from the lift needs a lift above 0."
largest_steps(settings, ::GivenAlpha, cl) = (settings.mach_type == 2 && cl > 0 ? max(-one(cl) / 2, -9cl / 10) : -one(cl) / 2, one(cl) / 2)
largest_steps(settings, ::GivenLift{T}, cl) where {T} = (-T(π) / 360, T(π) / 360)
