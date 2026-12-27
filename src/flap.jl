# SPDX-License-Identifier: GPL-2.0-or-later

"""
    deflect_flap(airfoil, angle; x, y = nothing, yt = 0.5)

A new airfoil whose part behind `x` is turned about a hinge by `angle` degrees, positive down. The hinge height is `y`,
or, without it, the fraction `yt` of the way from the bottom surface (0) to the top surface (1).

On the side the flap turns towards, the surface folds into a corner. On the other side it opens, and an arc closes it.
"""
function deflect_flap(airfoil::Airfoil{T}, angle::Real; x::Real, y::Union{Nothing,Real} = nothing, yt::Real = 0.5) where {T}
    turn = deg2rad(checked(T, "angle", angle; low = -90, high = 90))
    (; curve, le, te) = Contour(airfoil)
    z = curve.values
    x = checked(T, "x", x)
    nose = leftmost(curve)
    real(curve(nose)) < x < min(real(first(z)), real(last(z))) || throw(ArgumentError("x is $x, but the hinge must be between the nose and the trailing edge"))
    s_top, s_bottom = surfaces_at(curve, x, nose)
    top, bottom = imag(curve(s_top)), imag(curve(s_bottom))
    height = y === nothing ? bottom + checked(T, "yt", yt) * (top - bottom) : checked(T, "y", y)
    abs(height - (top + bottom) / 2) <= abs(te - le) || throw(ArgumentError("the hinge is more than a chord length away from the airfoil"))
    hinge = complex(x, height)
    iszero(turn) && return Airfoil(airfoil, copy(z))

    # How far each surface folds together. If the hinge is outside the airfoil, both do the same.
    down, up = max(turn, 0), max(-turn, 0)
    fold_top, fold_bottom = height > top ? (down, down) : height < bottom ? (up, up) : (up, down)
    upper = pass_hinge(curve, s_top, fold_top, hinge, turn, -1)
    lower = pass_hinge(curve, s_bottom, fold_bottom, hinge, turn, 1)
    if !(1 <= upper.flap && upper.fixed < lower.fixed && lower.flap <= length(z))
        throw(ArgumentError("the hinge is too close to an edge of the airfoil"))
    end

    points = [rotate.(z[begin:upper.flap], hinge, turn); reverse(upper.new); z[upper.fixed:lower.fixed]
              lower.new; rotate.(z[lower.flap:end], hinge, turn)]
    return Airfoil(airfoil, merge_short_segments!(points, T(0.2)))
end

"Turn `z` clockwise about `center`."
rotate(z, center, angle) = center + (z - center) * cis(-angle)

"""
    pass_hinge(curve, s, fold, hinge, turn, side)

How one surface continues past the hinge near arc length `s`: the last `fixed` point, the `new` points, and the first point
of the `flap`. `side` is the direction along the outline from the fixed part to the flap: -1 on top, 1 at the bottom.
"""
function pass_hinge(curve::Spline{T}, s, fold, hinge, turn, side) where {T}
    s_fixed, s_flap = break_points(curve, s, fold, hinge, side)
    fixed = searchsortedlast(curve.s, s_fixed) + (side < 0)
    flap = searchsortedfirst(curve.s, s_flap) - (side < 0)
    if !(1 < fixed + (side > 0) <= length(curve.s) && 1 <= flap - (side > 0) < length(curve.s))
        throw(ArgumentError("the hinge is too close to an edge of the airfoil"))
    end
    corner = curve(s_fixed)
    tiny = T(1e-5) * span(curve)
    if abs(corner - hinge) <= tiny              # the surface bends at the hinge itself
        abs(curve.values[fixed] - corner) <= tiny && (fixed -= side)
        abs(curve.values[flap] - corner) <= tiny && (flap += side)
        new = [corner]
    elseif iszero(fold)
        spacing = span(curve) / (length(curve.s) - 1)
        count = floor(Int, T(1.5) * abs(turn) * abs(corner - hinge) / spacing + 1)
        new = [rotate(corner, hinge, turn * (i - T(0.5)) / count) for i in 1:count]
    else
        if abs(rotate(curve(s_flap), hinge, turn) - corner) > T(1e-3) * span(curve)
            throw(ArgumentError("the surface cannot fold by this angle about this hinge"))
        end
        fixed, before = beside_corner(curve, s_fixed, fixed, -side)
        flap, after = beside_corner(curve, s_flap, flap, side)
        new = [before, corner, rotate(after, hinge, turn)]
    end
    return (; fixed, new, flap)
end

"A point a third of the way from a new corner to the next. It replaces point `i` if that is even closer to the corner."
function beside_corner(curve::Spline{T}, s_corner, i, direction) where {T}
    third(j) = s_corner + T(0.33333) * (curve.s[clamp(j, 1, end)] - s_corner)
    close = abs(curve.s[i] - s_corner) < abs(third(i + direction) - s_corner)
    return close ? (i + direction, curve(third(i + direction))) : (i, curve(third(i)))
end

"""
    break_points(curve, s, fold, hinge, side) -> (s_fixed, s_flap)

The ends of the piece of surface near `s` that disappears when it folds by the angle `fold`: they are equally far from the
hinge, which sees them under that angle. If `fold` is 0, both are the point where the surface breaks open: the hinge's nearest.
"""
function break_points(curve::Spline{T}, s, fold, hinge, side) where {T}
    tol = T(1e-5) * span(curve)
    longest = T(0.01) * span(curve)
    half = sin(fold / 2)
    reach = half * abs(curve(s) - hinge) + tol
    ends = SVector(s - side * reach, s + side * reach)
    # Both numbers must become 0. Folds that are nearly flat need another form, because the two ends almost coincide.
    mismatch((s1, s2)) = begin
        z1, z2 = curve(s1) - hinge, curve(s2) - hinge
        r1, r2 = abs(z1), abs(z2)
        half > T(0.01) ? SVector(-along(z1, z2 - z1) / abs(z2 - z1) - half * r1, r1 - r2) :
            SVector((r1 + r2) * half + (s1 - s2) * side, along(z1 + z2, derivative(curve, s1) + derivative(curve, s2)))
    end
    for _ in 1:10
        minimum(s -> abs(curve(s) - hinge), ends) <= tol && return s, s
        half > T(0.01) && curve(ends[1]) == curve(ends[2]) && return Tuple(ends)     # no direction between them
        error, slopes = linearize(mismatch, ends)
        step = clamp.(-(slopes \ error), -longest, longest)
        ends += step
        if sum(abs, step) < tol
            iszero(fold) && return sum(ends) / 2, sum(ends) / 2
            return side * (ends[2] - ends[1]) >= 0 ? Tuple(ends) : (ends[2], ends[1])     # the equations do not tell the two apart
        end
    end
    return s, s
end

"Merge the ends of segments shorter than `ratio` times a neighbour, but leave doubled points, which mark corners."
function merge_short_segments!(points, ratio)
    i = 2
    while i <= length(points) - 2
        before, here, after = (abs(points[j+1] - points[j]) for j in i-1:i+1)
        if min(before, here, after) > 0 && here < ratio * max(before, after)
            points[i] = (points[i] + points[i+1]) / 2
            deleteat!(points, i + 1)
            i = max(2, i - 2)    # the points before may have become too close by comparison
        else
            i += 1
        end
    end
    return points
end
