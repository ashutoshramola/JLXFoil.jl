# SPDX-License-Identifier: GPL-2.0-or-later
# Trailing edge gap, nose radius, thickness and camber. All of these work in the chord's own axes, so an airfoil that is
# inclined or moved gives the same result.

"Convert an argument to the airfoil's number type and check it."
function checked(::Type{T}, name, value; above = nothing, low = -Inf, high = Inf) where {T}
    x = T(value)
    isfinite(x) || throw(ArgumentError("$name is $value, but must be a finite number"))
    above === nothing || x > above || throw(ArgumentError("$name is $value, but must be above $above"))
    low <= x <= high || throw(ArgumentError("$name is $value, but must be " *
        (isfinite(high) ? "between $low and $high" : "$low or more")))
    return x
end

"""
    set_te_gap(airfoil, gap; blend = 1)

A new airfoil with the given trailing edge gap, in the units of the coordinates. The change fades out towards the nose:
the smaller `blend` (0 to 1), the closer it stays to the trailing edge.
Fortran: `TGAP` (xgdes.f)
"""
function set_te_gap(airfoil::Airfoil{T}, gap::Real; blend::Real = 1) where {T}
    gap = checked(T, "gap", gap; low = 0)
    decay = 1 / checked(T, "blend", blend; low = 0, high = 1) - 1
    placed = Contour(airfoil)
    c = upright(placed)
    (; s, values, slopes) = c.curve
    chord = real(c.te)
    old = first(values) - last(values)
    if abs(old) < 100 * eps(chord)      # closed: open it at right angles to the mean direction of the surfaces
        old = zero(old)
        direction = im * (last(slopes) - first(slopes))
    else
        direction = old
    end
    change = (gap * direction / abs(direction) - old) / 2

    points = map(s, values) do s, z
        x = real(z) / chord
        fade = isfinite(decay) ? x * exp(-clamp((1 - x) * decay, 0, 15)) : zero(x)
        s <= c.s_le ? z + fade * change : z - fade * change
    end
    middle = (first(values) + last(values)) / 2
    points[begin], points[end] = middle + (old / 2 + change), middle - (old / 2 + change)
    return Airfoil(airfoil, restore(placed, points))
end

"""
    scale_profile(factors, airfoil)

A new airfoil whose thickness and camber are multiplied, at each point, by the two numbers `factors(x)` returns. `x` is
the position along the chord, from 0 at the nose to 1. This is the common part of XFOIL's `THKCAM` and `LERSCL`.
"""
function scale_profile(factors, airfoil::Airfoil)
    placed = Contour(airfoil)
    c = upright(placed)
    points = map(c.curve.s, c.curve.values) do s, z
        across = c.curve(opposite(c, s))
        middle, half = (z + across) / 2, (z - across) / 2
        thickness, camber = factors(real(z) / real(c.te))
        complex(real(z), camber * imag(middle) + thickness * imag(half))
    end
    return Airfoil(airfoil, restore(placed, points))
end

"""
    scale_nose_radius(airfoil, factor; blend = 1)

A new airfoil with roughly `factor` times the leading edge radius. The change fades out over `blend` chord lengths.
Fortran: `LERAD` (xgdes.f), `LERSCL` (xgeom.f)
"""
function scale_nose_radius(airfoil::Airfoil{T}, factor::Real; blend::Real = 1) where {T}
    thicker = sqrt(checked(T, "factor", factor; above = 0))     # the radius grows with the square of the thickness
    distance = max(checked(T, "blend", blend; low = 0), T(0.001))
    is_sharp(Contour(airfoil)) && throw(ArgumentError("the nose is sharp, so it has no radius to change"))
    return scale_profile(x -> (1 - (1 - thicker) * exp(-min(x / distance, 15)), 1), airfoil)
end

"""
    nose_radius(airfoil)

The smallest radius of curvature around the leading edge, or 0 if the nose is sharp.
Fortran: `LERAD` (xgdes.f)
"""
function nose_radius(airfoil::Airfoil{T}) where {T}
    c = Contour(airfoil)
    is_sharp(c) && return zero(T)
    (; curve, s_le) = c
    curvature(s) = (d = derivative(curve, s); abs(imag(conj(d) * derivative2(curve, s))) / abs(d)^3)
    return 1 / maximum(curvature, [s_le; filter(s -> abs(s - s_le) < span(curve) / 4, curve.s)])
end

"""
    scale_thickness_camber(airfoil; thickness = 1, camber = 1)

A new airfoil with thickness and camber multiplied by these factors.
Fortran: `TCSCAL`, `THKCAM` (xtcam.f)
"""
function scale_thickness_camber(airfoil::Airfoil{T}; thickness::Real = 1, camber::Real = 1) where {T}
    factors = checked(T, "thickness", thickness; above = 0), checked(T, "camber", camber)
    return scale_profile(_ -> factors, airfoil)
end

"""
    set_thickness_camber(airfoil; thickness = nothing, camber = nothing)

A new airfoil scaled to the given largest thickness, camber, or both. `nothing` leaves one as it is.
Fortran: `TCSET` (xtcam.f)
"""
function set_thickness_camber(airfoil::Airfoil{T}; thickness::Union{Nothing,Real} = nothing,
                              camber::Union{Nothing,Real} = nothing) where {T}
    now = thickness_camber(airfoil)
    function factor(name, wanted, present; limits...)
        wanted === nothing && return one(T)
        value = checked(T, name, wanted; limits...)
        ratio = iszero(value) ? value : value / present
        abs(ratio) <= 100 || throw(ArgumentError("the airfoil has almost no $name, so it cannot be scaled to a $name of $wanted"))
        return ratio
    end
    return scale_thickness_camber(airfoil; thickness = factor("thickness", thickness, now.thickness; above = 0),
                                  camber = factor("camber", camber, now.camber))
end

"""
    camber_and_thickness(c)

The camber line and the half-thickness as [`Spline`](@ref)s over x. The camber line starts at zero.
Fortran: `GETCAM` (xtcam.f)
"""
function camber_and_thickness(c::Contour{T}) where {T}
    (; curve) = c
    s_left = leftmost(curve)
    left = curve(s_left)
    across = [curve(opposite(c, s, s_left)) for s in curve.s]
    middle = (curve.values .+ across) ./ 2
    half = abs.(imag.(curve.values .- across)) ./ 2

    tol = max(T(1e-5), sqrt(eps(T))) * span(curve)
    camber = in_order([middle; left], tol)
    thickness = in_order([complex.(real.(middle), half); real(left)], tol)
    return Spline(real(camber), imag(camber) .- imag(first(camber))), Spline(reim(thickness)...)
end

"The points in order of x, without those closer than `tol` to the one before. Fortran: `SORTOL` (sort.f)"
function in_order(points, tol)
    kept = empty(points)
    for z in sort(points; by = real)
        (isempty(kept) || abs(z - last(kept)) >= tol) && push!(kept, z)
    end
    return kept
end

"Where a spline is largest in magnitude, and its value there. Fortran: `GETMAX` (xtcam.f)"
function peak(f::Spline{T}) where {T}
    x = f.s
    i = argmax(abs.(f.values))
    low, high = x[max(i - 1, 1)], x[min(i + 1, end)]
    top = newton(t -> (derivative(f, t), derivative2(f, t)), x[i]; tol = T(1e-6) * span(f), limit = (high - low) / 4, iterations = 20)
    # The largest value can also be at an end or a kink, where the slope is not zero. And with very few points the
    # spline can swing far beyond them.
    better = top !== nothing && low < top < high && 1 < f(top) / f.values[i] < T(1.5)
    return better ? (top, f(top)) : (x[i], f.values[i])
end

"""
    thickness_camber(airfoil)

The largest thickness and camber and where they are: `(; thickness, x_thickness, camber, x_camber)`. All are measured from
the chord line, the positions from the nose along it.
Fortran: `TCBUF` (xtcam.f)
"""
function thickness_camber(airfoil::Airfoil)
    camber, half = camber_and_thickness(upright(Contour(airfoil)))
    (x_camber, c), (x_thickness, t) = peak(camber), peak(half)
    return (; thickness = 2t, x_thickness, camber = c, x_camber)
end

"""
    move_thickness_camber(airfoil; x_thickness = nothing, x_camber = nothing)

A new airfoil whose largest thickness or camber lies elsewhere, with the same values. The positions are measured from the
nose along the chord. `nothing` leaves one where it is.
Fortran: `HIPNT` (xtcam.f)
"""
function move_thickness_camber(airfoil::Airfoil{T}; x_thickness::Union{Nothing,Real} = nothing,
                               x_camber::Union{Nothing,Real} = nothing) where {T}
    x_thickness === x_camber === nothing && return Airfoil(airfoil, complex.(airfoil.x, airfoil.y))
    placed = Contour(airfoil)
    c = upright(placed)
    x_all = real(c.curve.values)
    nose = argmin(x_all)
    if !(issorted(x_all[1:nose]; rev = true) && issorted(x_all[nose:end]))
        throw(ArgumentError("the airfoil's surface turns back along the chord, so its thickness is not defined everywhere"))
    end
    camber, half = camber_and_thickness(c)
    # Each new point takes the camber and thickness that the airfoil had at these places.
    camber_from = unstretch(camber, x_camber, "camber")
    half_from = unstretch(half, x_thickness, "thickness")
    s_left = leftmost(c.curve)
    heights(x) = imag.(c.curve.(surfaces_at(c.curve, x, s_left)))      # of the top and bottom surface
    points = map(c.curve.s, c.curve.values) do s, z
        x = real(z)
        y = sum(heights(camber_from(x))) / 2
        top, bottom = heights(half_from(x))
        complex(x, s <= s_left ? y + (top - bottom) / 2 : y - (top - bottom) / 2)
    end
    return Airfoil(airfoil, restore(placed, points))
end

"""
    unstretch(f, x, name)

Stretching the x axis, with its ends fixed, moves the peak of `f` to `x`. Returns the function that undoes this.
"""
unstretch(f::Spline, ::Nothing, name) = identity
function unstretch(f::Spline{T}, x::Real, name) where {T}
    low, high = first(f.s), last(f.s)
    to = checked(T, "x_$name", x)
    low < to < high || throw(ArgumentError("x_$name is $x, but must be inside the airfoil"))
    from, value = peak(f)
    if !(low < from < high) || abs(value) < T(1e-5) * span(f)
        throw(ArgumentError("the airfoil has almost no $name, so there is no peak to move"))
    end
    old, new = [low, from, high], [low, to, high]
    stretch = Spline(old, new, spline_averaged!(similar(new), new, old))
    if !issorted(stretch.(range(low, high; length = 200)))
        throw(ArgumentError("x_$name is $x, too far from the present peak at $(round(from; digits = 4))"))
    end
    return x -> bisect(t -> stretch(t) < x, low, high)
end
