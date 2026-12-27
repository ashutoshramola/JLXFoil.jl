# SPDX-License-Identifier: GPL-2.0-or-later
# The tools for changing an airfoil's shape (flap.jl, shape.jl). Points are complex numbers x + im*y, so
# `z * cis(a)` turns a point by the angle a, and `real(z * conj(d))` is its position along the direction d.

"""
    Spline(s, values)

A cubic spline that is called like a function: `f(s)`. The values can be real or complex. Two equal parameters in
a row mark a corner. See also [`derivative`](@ref).
"""
struct Spline{T<:Real,V<:Number}
    s::Vector{T}
    values::Vector{V}
    slopes::Vector{V}
end
Spline(s, values) = Spline(s, values, segmented_spline!(similar(values), values, s))
(f::Spline)(s) = spline_eval(s, f.values, f.slopes, f.s)
span(f::Spline) = last(f.s) - first(f.s)

"The first or second derivative of a spline at `s`."
derivative(f::Spline, s) = spline_deriv(s, f.values, f.slopes, f.s)
derivative2(f::Spline, s) = spline_deriv2(s, f.values, f.slopes, f.s)

"""
    newton(f, x; tol, limit = Inf, accept = 0, iterations = 50)

Solve `f(x) = 0` with Newton's method. `f` returns the value and the slope. The result is accepted if a step is
smaller than `tol` or a value smaller than `accept`. No step is longer than `limit`. Returns `nothing` on failure.
"""
function newton(f, x; tol, limit = oftype(x, Inf), accept = zero(x), iterations = 50)
    for _ in 1:iterations
        value, slope = f(x)
        abs(value) < accept && return x
        iszero(slope) && return nothing
        step = clamp(-value / slope, -limit, limit)
        x += step
        abs(step) < tol && return x
    end
    return nothing
end

"The part of `z` along the direction `d`, times the length of `d`."
along(z, d) = real(z * conj(d))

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

function Contour(airfoil::Airfoil)
    (; x, y) = check_shape(airfoil)
    curve = Spline(arc_length!(similar(x), x, y), complex.(x, y))
    xs, ys = reim(curve.slopes)
    s_le = leading_edge(x, xs, y, ys, curve.s)
    return Contour(curve, s_le, curve(s_le), (first(curve.values) + last(curve.values)) / 2)
end

"Whether the leading edge is a corner."
is_sharp(c::Contour) = count(==(c.s_le), c.curve.s) > 1

"The direction of the chord line, with length 1."
axis(c::Contour) = (c.te - c.le) / abs(c.te - c.le)

"The outline in the chord's own axes: the nose at 0 and the trailing edge on the x axis. `restore` turns points back."
function upright(c::Contour)
    (; s, values, slopes) = c.curve
    turned = conj(axis(c))
    return Contour(Spline(s, (values .- c.le) .* turned, slopes .* turned), c.s_le, zero(c.le), complex(abs(c.te - c.le)))
end
restore(c::Contour, points) = c.le .+ points .* axis(c)

"An airfoil with the same name and other points."
Airfoil(old::Airfoil{T}, points::AbstractVector{Complex{T}}) where {T} = Airfoil{T}(old.name, reim(points)...)

"""
    opposite(c, s, s_nose = c.s_le)

The arc length of the point across from `s`, on the other surface at the same position along the chord line.
Fortran: `SOPPS` (xgeom.f)
"""
function opposite(c::Contour{T}, s::T, s_nose::T = c.s_le) where {T}
    nose = c.curve(s_nose)
    chord = (c.te - nose) / abs(c.te - nose)
    upper, lower = first(c.curve.s), last(c.curve.s)
    here, across = s < s_nose ? (upper, lower) : (lower, upper)
    fraction = (s - s_nose) / (here - s_nose)
    abs(fraction) <= T(1e-5) && return s_nose
    guess = s_nose + fraction * (across - s_nose)

    z = c.curve(s)
    tol = T(1e-5) * span(c.curve)
    found = newton(guess; tol, accept = tol, iterations = 12) do t
        along(c.curve(t) - z, chord), along(derivative(c.curve, t), chord)
    end
    return something(found, guess)
end

"The arc length of the point furthest left, where the outline is vertical. Fortran: `XLFIND` (xgeom.f)"
function leftmost(curve::Spline{T}) where {T}
    (; s, values) = curve
    i = argmin(real(values))
    1 < i < length(s) || return s[i]
    s[i] in (s[i-1], s[i+1]) && return s[i]    # a sharp nose
    found = newton(t -> (real(derivative(curve, t)), real(derivative2(curve, t))), s[i];
                   tol = T(1e-5) * span(curve), limit = T(0.01) * span(curve))
    return something(found, s[i])
end

"The arc lengths where the upper and the lower surface pass `x`, or their ends if they do not reach it."
function surfaces_at(curve::Spline, x, nose = leftmost(curve))
    return bisect(s -> real(curve(s)) > x, first(curve.s), nose), bisect(s -> real(curve(s)) > x, last(curve.s), nose)
end

"The place between `yes` and `no` where `condition` stops being true, as exactly as the numbers allow."
function bisect(condition, yes, no)
    while true
        middle = (yes + no) / 2
        (middle == yes || middle == no) && return middle
        condition(middle) ? (yes = middle) : (no = middle)
    end
end
