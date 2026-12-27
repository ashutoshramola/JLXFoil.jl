# SPDX-License-Identifier: GPL-2.0-or-later
# An airfoil's outline as a curve. Points are complex numbers x + im*y, so `z * cis(a)` turns a point by the angle a,
# and `along(z, d)` is its position along the direction d.

"""
    Contour(airfoil)

An airfoil's outline as a [`Spline`](@ref) over its arc length, from the upper trailing edge around the nose to the
lower one, with its leading edge (at `s_le`) and the middle of its trailing edge.
"""
struct Contour{T<:Real}
    curve::Spline{T,Complex{T}}
    s_le::T
    le::Complex{T}
    te::Complex{T}
end

Contour(airfoil::Airfoil) = Contour(complex.(check_shape(airfoil).x, airfoil.y))

function Contour(points::Vector{<:Complex})
    curve = Spline(arc_lengths(points), points)
    te = (first(points) + last(points)) / 2
    s_le = leading_edge(curve, te)
    return Contour(curve, s_le, curve(s_le), te)
end

"Distance along the points, from the first one."
arc_lengths(points) = [zero(real(eltype(points))); cumsum(abs.(diff(points)))]

"The arc length where the outline is at right angles to the line towards the trailing edge."
function leading_edge(curve::Spline{T}, te) where {T}
    (; s, values) = curve
    n = length(s)
    turns_back(i) = along(values[i] - te, values[i+1] - values[i]) < 0
    i = something(findfirst(turns_back, 3:n-2), n - 3) + 2
    s[i] == s[i-1] && return s[i]    # a sharp leading edge
    found = newton(s[i]; tol = sqrt(eps(T)) * span(curve), limit = T(0.02) * abs(values[i] - te)) do t
        along(curve(t) - te, derivative(curve, t))
    end
    return something(found, s[i])
end

"Whether the leading edge is a corner."
is_sharp(c::Contour) = count(==(c.s_le), c.curve.s) > 1

chord(c::Contour) = abs(c.te - c.le)

"The direction of the chord line, with length 1."
axis(c::Contour) = (c.te - c.le) / chord(c)

"Position along the chord line as a fraction of the chord."
chordwise(c::Contour, z) = along(z - c.le, axis(c)) / chord(c)

"The outline in the chord's own axes: the nose at 0 and the trailing edge on the x axis. `restore` turns points back."
function upright(c::Contour)
    (; s, values, slopes) = c.curve
    turned = conj(axis(c))
    return Contour(Spline(s, (values .- c.le) .* turned, slopes .* turned), c.s_le, zero(c.le), complex(chord(c)))
end
restore(c::Contour, points) = c.le .+ points .* axis(c)

"An airfoil with the same name and other points."
Airfoil(old::Airfoil{T}, points::AbstractVector{Complex{T}}) where {T} = Airfoil{T}(old.name, reim(points)...)

"""
    opposite(c, s, s_nose = c.s_le)

The arc length of the point across from `s`, on the other surface at the same position along the chord line.
"""
function opposite(c::Contour{T}, s::T, s_nose::T = c.s_le) where {T}
    nose = c.curve(s_nose)
    direction = (c.te - nose) / abs(c.te - nose)
    upper, lower = first(c.curve.s), last(c.curve.s)
    here, across = s < s_nose ? (upper, lower) : (lower, upper)
    fraction = (s - s_nose) / (here - s_nose)
    abs(fraction) <= T(1e-5) && return s_nose
    guess = s_nose + fraction * (across - s_nose)

    z = c.curve(s)
    tol = T(1e-5) * span(c.curve)
    return something(newton(t -> along(c.curve(t) - z, direction), guess; tol, accept = tol, iterations = 12), guess)
end

"The arc length of the point furthest left, where the outline is vertical."
function leftmost(curve::Spline{T}) where {T}
    (; s, values) = curve
    i = argmin(real(values))
    1 < i < length(s) || return s[i]
    s[i] in (s[i-1], s[i+1]) && return s[i]    # a sharp nose
    found = newton(t -> real(derivative(curve, t)), s[i]; tol = T(1e-5) * span(curve), limit = T(0.01) * span(curve))
    return something(found, s[i])
end

"The arc lengths where the upper and the lower surface pass `x`, or their ends if they do not reach it."
function surfaces_at(curve::Spline, x, nose = leftmost(curve))
    return bisect(s -> real(curve(s)) > x, first(curve.s), nose), bisect(s -> real(curve(s)) > x, last(curve.s), nose)
end
