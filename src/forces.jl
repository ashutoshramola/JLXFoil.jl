# SPDX-License-Identifier: GPL-2.0-or-later

"""
    pressure_force(z, cp, α)

Force of the pressures `cp` at the nodes `z` on the closed outline, as a complex number: lift is the real part, pressure drag the
negative imaginary part.
"""
function pressure_force(z, cp, α)
    n = length(z)
    return sum(i -> mean(cp[i], cp[mod1(i + 1, n)]) * (z[mod1(i + 1, n)] - z[i]), 1:n) * cis(-α)
end

"Moment coefficient of the pressures about the point `center`, positive nose up."
function pressure_moment(z, cp, center)
    n = length(z)
    return -sum(1:n) do i
        j = mod1(i + 1, n)
        panel = z[j] - z[i]
        mean(cp[i], cp[j]) * along(mean(z[i], z[j]) - center, panel) + (cp[j] - cp[i]) * abs2(panel) / 12
    end
end

"Lift coefficient for the speeds `q` at the nodes `z`."
lift(z, q, α, mach) = real(pressure_force(z, pressure.(mach, q), α))

"""
    profile_drag(layer, flow)

Drag coefficient from the momentum that is missing at the end of the wake, extrapolated far downstream (Squire and Young).
"""
function profile_drag(l::Layer, flow)
    q = last(l.states)
    return 2 * q.θ * compressible(flow, q.u)^((5 + q.δ / q.θ) / 2)
end

"Friction coefficient at each node of the airfoil, based on the freestream."
function friction_coefficients(l::Layer, flow)
    return map(1:length(l.panels)) do i
        b = station(regime(l, i), flow, l.states[i], distance(l, i), l.dead_air[i])
        b.density * b.u^2 * b.cf
    end
end

"Drag coefficient from the friction on the surface."
function friction_drag(l::Layer, flow, α)
    z, cf = nodes(l.panels), friction_coefficients(l, flow)
    return sum((1, 2)) do k
        s = side(l, k)
        sum(((i, j),) -> mean(cf[i], cf[j]) * along(z[j] - z[i], cis(α)), zip(s, Iterators.drop(s, 1)); init = zero(α))
    end
end
