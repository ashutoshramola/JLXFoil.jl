# SPDX-License-Identifier: GPL-2.0-or-later
# Potential flow around the airfoil: a panel method with vorticity on the airfoil, and sources on the airfoil and the wake
# that stand for the boundary layer's displacement. All strengths vary linearly along a panel.
#
# A vortex of strength 1 at the origin has the streamfunction real(log(z)) / 2π, a source imag(log(z)) / 2π. So one complex
# integral of the logarithm along a panel serves both, and its derivative gives the velocity in any direction.
#
# A flow at the angle of attack α is cos(α) times the flow at 0° plus sin(α) times the flow at 90°. The two are stored
# as one complex number, q = q0 + im*q90, so that q * cis(-α) has the speed as its real part and the speed's
# derivative with respect to α as its imaginary part.

"""
    cut_log(z, turn)

The logarithm of `z * turn`, which jumps where `z * turn` is negative. `turn` is chosen so that no point of interest lies
beyond the jump. The logarithm of 0 is taken as 0: such terms cancel between neighbouring panels.
"""
@inline function cut_log(z::Complex{T}, turn) where {T}
    iszero(z) && return zero(z)
    return complex(log(abs2(z)) / 2, angle(z * turn))
end

# where the logarithm jumps, seen from a panel that points to the right
const JUMP_OUTWARD = -im    # away from the airfoil, for points on the airfoil or in line with the panel
const JUMP_BEHIND = 1       # to the left, for points beside the panel
const JUMP_AHEAD = -1       # to the right, for points upstream of the wake

"""
Integrals of the logarithm along a panel from `p` to `p - q` before the point, for a strength of 1 at the panel's start that
falls to 0 at its end, and the other way round. `log_p` and `log_q` are the logarithms at the ends.
"""
@inline function potential(p, q, log_p, log_q)
    length = real(p - q)
    total = p * log_p - q * log_q - length
    ends = (p * total - (p^2 * log_p - q^2 * log_q) / 2 + (p^2 - q^2) / 4) / length
    return total - ends, ends
end

"The derivatives of [`potential`](@ref) with respect to the point."
@inline function velocity(p, q, log_p, log_q)
    total = log_p - log_q
    ends = p * total / real(p - q) - 1
    return total - ends, ends
end

"What the direction of a panel does to its influence: nothing to the streamfunction, but velocities turn with it."
turned(::typeof(potential), direction) = one(direction)
turned(::typeof(velocity), direction) = conj(direction)

"""
    influence(rule, points, nodes, jump; gap = nothing, sources = true) -> vortices, sources

The influence of vorticity and of sources along `nodes` on each of the `points`: complex matrices with one column for
each point and one row for each node. `rule` is `potential` or `velocity`. Vorticity counts by its real part, sources by
their imaginary part.

A row of `vortices` belongs to the vorticity at a node. A row of `sources` belongs to the mass defect m at a node, because the
source strength is dm/ds: at the nodes and the middle of the panels it is the slope between the neighbouring nodes.

`gap` closes the trailing edge with a panel of constant source and vortex strength, see [`gap_direction`](@ref). Without `sources` the
second matrix is `nothing`.
"""
function influence(rule::R, points, nodes::Vector{Complex{T}}, jump; gap = nothing, sources = true) where {R,T}
    n = length(nodes)
    vortices = zeros(Complex{T}, n, length(points))
    at_nodes, between = (zeros(Complex{T}, sources ? size(vortices) : (0, 0)) for _ in 1:2)
    has_gap = gap !== nothing && abs(nodes[1] - nodes[n]) >= T(1e-5) * sum(abs, diff(nodes))
    for (k, z) in enumerate(points)
        for j in 1:n-1
            panel = nodes[j+1] - nodes[j]
            size = abs(panel)
            iszero(size) && continue
            direction = panel / size
            p, q = (z - nodes[j]) * conj(direction), (z - nodes[j+1]) * conj(direction)
            log_p, log_q = cut_log(p, jump), cut_log(q, jump)
            turn = turned(rule, direction) / 2T(π)
            first, last = rule(p, q, log_p, log_q)
            vortices[j, k] += first * turn
            vortices[j+1, k] += last * turn
            sources || continue
            # linear from the nodes to the middle of the panel
            middle = (p + q) / 2
            log_m = cut_log(middle, jump)
            first, last = rule(p, middle, log_p, log_m)
            at_nodes[j, k] += first * turn
            between[j, k] += last * turn
            first, last = rule(middle, q, log_m, log_q)
            between[j, k] += first * turn
            at_nodes[j+1, k] += last * turn
        end
        if has_gap
            direction = (nodes[1] - nodes[n]) / abs(nodes[1] - nodes[n])
            p, q = (z - nodes[n]) * conj(direction), (z - nodes[1]) * conj(direction)
            total = sum(rule(p, q, cut_log(p, jump), cut_log(q, jump))) * turned(rule, direction) / 2T(π)
            vortices[1, k] -= total * gap / 2
            vortices[n, k] += total * gap / 2
        end
    end
    sources || return vortices, nothing
    slope_at_nodes, slope_between = mass_slopes(nodes)
    return vortices, transpose(slope_at_nodes) * at_nodes + transpose(slope_between) * between
end

"The matrices that turn mass defects at the nodes into source strengths at the nodes and in the middle of the panels."
function mass_slopes(nodes)
    h, wide = abs.(diff(nodes)), abs.(nodes[3:end] .- nodes[1:end-2])
    inverse(x) = iszero(x) ? x : inv(x)
    ends = inverse.([h[1]; wide; h[end]])
    at_nodes = Tridiagonal(-ends[2:end], [-ends[1]; zero(wide); ends[end]], ends[1:end-1])
    between = Bidiagonal([-inverse.(h); 0], inverse.(h), :U)
    return at_nodes, between
end

"""
The trailing edge panel carries a source and a vortex whose strengths follow from the difference of the speeds at the two
edges and from the direction of the gap: across the flow it is a source, along the flow a vortex. As in XFOIL, the
length of this direction is the cosine of half the trailing edge angle, not 1.
"""
gap_direction(p::Panels{T}) where {T} = p.sharp ? complex(zero(T), one(T)) : p.gap / abs(first(nodes(p)) - last(nodes(p)))

"""
    PotentialFlow(panels)

The flow past the airfoil without a boundary layer, for all angles of attack.

- `speeds`: speed along the surface at each node, for 0° and 90° as one complex number
- `response`: change of these speeds with the mass defect at each node (one column for each speed)
- `factors`: the factorised equations, for the influence of the wake
"""
struct PotentialFlow{T<:Real}
    panels::Panels{T}
    factors::LU{T,Matrix{T},Vector{Int}}
    speeds::Vector{Complex{T}}
    response::Matrix{T}
end

function PotentialFlow(panels::Panels{T}) where {T}
    z = nodes(panels)
    n = length(z)
    gap = gap_direction(panels)
    vortices, sources = influence(potential, z, z, JUMP_OUTWARD; gap)

    # The streamfunction on the airfoil is the same unknown constant everywhere, the last unknown.
    # The last equation is the Kutta condition: the flow leaves the trailing edge smoothly.
    equations = [transpose(real(vortices)) fill(-one(T), n); zeros(T, 1, n + 1)]
    equations[n+1, 1] = equations[n+1, n] = 1
    freestream = [im .* z; 0]
    by_mass = [-transpose(imag(sources)); zeros(T, 1, n)]

    if panels.sharp
        # The first and the last equation are then the same. Instead there is no flow along the line that halves the
        # trailing edge, at a point just inside.
        (; slopes) = panels.outline.curve
        direction = last(slopes) / abs(last(slopes)) - first(slopes) / abs(first(slopes))
        direction /= abs(direction)
        inside = panels.outline.te - T(0.1) * min(abs(z[2] - z[1]), abs(z[n] - z[n-1])) * direction
        vortices, sources = influence(velocity, [inside], z, JUMP_BEHIND; gap)
        equations[n, :] = [real(vortices .* (im * direction)); 0]
        by_mass[n, :] = -imag(sources .* (im * direction))
        freestream[n] = -direction
    end

    factors = lu!(equations)
    return PotentialFlow(panels, factors, (factors \ freestream)[1:n], permutedims((factors \ by_mass)[1:n, :]))
end

"Velocity of the inviscid flow, as a complex number, at a point outside the airfoil."
function flow_velocity(flow::PotentialFlow{T}, z, α) where {T}
    vortices, _ = influence(velocity, (z,), nodes(flow.panels), JUMP_BEHIND; gap = gap_direction(flow.panels), sources = false)
    strength = real.(flow.speeds .* cis(-α))
    return cis(α) - im * conj(sum(vortices .* strength))
end

"""
    Wake(flow, α, wake_length)

Nodes along the streamline that leaves the trailing edge at the angle of attack `α`.

- `speeds`: speed at each node, for 0° and 90°
- `response`: change of the speed at all nodes, first the airfoil's and then the wake's, with the mass defect at all
  nodes (one column for each speed)
"""
struct Wake{T<:Real}
    α::T
    nodes::Vector{Complex{T}}
    speeds::Vector{Complex{T}}
    response::Matrix{T}
end

function Wake(flow::PotentialFlow{T}, α, wake_length) where {T}
    (; panels, factors) = flow
    (; curve, te) = panels.outline
    n = length(panels)
    s = wake_places(panels, wake_length)

    # Each step goes in the direction of the flow at the node before. The first node is just behind the trailing edge.
    direction = last(curve.slopes) - first(curve.slopes)
    direction /= abs(direction)
    z = [te + T(1e-4) * direction]
    normals = [-im * direction]
    for step in diff(s)
        v = flow_velocity(flow, last(z), α)
        push!(normals, -im * v / abs(v))
        push!(z, last(z) + step * v / abs(v))
    end

    airfoil = nodes(panels)
    _, sources = influence(potential, airfoil, z, JUMP_AHEAD)
    by_mass = [-transpose(imag(sources)); zeros(T, 1, length(z))]
    panels.sharp && (by_mass[n, :] .= 0)
    on_airfoil = [flow.response; permutedims((factors \ by_mass)[1:n, :])]

    vortices, airfoil_sources = influence(velocity, z, airfoil, JUMP_BEHIND; gap = gap_direction(panels))
    _, wake_sources = influence(velocity, z, z, JUMP_OUTWARD)
    across(influences) = influences .* transpose(normals)
    by_vorticity = real(across(vortices))
    in_wake = [imag(across(airfoil_sources)); imag(across(wake_sources))] + on_airfoil * by_vorticity
    speeds = transpose(by_vorticity) * flow.speeds - im .* normals

    # the first node belongs to the trailing edge
    in_wake[:, 1] = on_airfoil[:, n]
    speeds[1] = flow.speeds[n]
    return Wake(T(α), z, speeds, [on_airfoil in_wake])
end

"""
Distances of the wake's nodes from the trailing edge. The first step is as long as the airfoil's last panels, and each
following one is longer by the same factor. If the wake is too short for that, all steps are equal.
"""
function wake_places(panels::Panels{T}, wake_length) where {T}
    (; s) = panels.outline.curve
    steps = length(panels) ÷ 8 + 1
    len = wake_length * chord(panels)
    first_step = min((s[2] - s[1] + s[end] - s[end-1]) / 2, len / steps)
    total = len / first_step
    growth = bisect(r -> sum(k -> r^k, 0:steps-1) < total, one(T), 1 + total^(one(T) / (steps - 1)))
    return first_step .* [zero(T); cumsum(growth .^ (0:steps-1))]
end
