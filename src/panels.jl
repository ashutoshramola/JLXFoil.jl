# SPDX-License-Identifier: GPL-2.0-or-later
# Straight panels between nodes on the airfoil. More nodes go where the curvature is large.

"""
    Panels(airfoil, settings)

The airfoil as straight panels between nodes. `outline` is a [`Contour`](@ref) through the nodes. `gap` is the open
trailing edge, seen along the flow that leaves it: the real part along this direction, the imaginary part across it.
"""
struct Panels{T<:Real}
    outline::Contour{T}
    normals::Vector{Complex{T}}
    gap::Complex{T}
    sharp::Bool
end

function Panels(points::Vector{<:Complex})
    outline = Contour(points)
    (; curve) = outline
    te_direction = (last(curve.slopes) - first(curve.slopes)) / 2
    gap = (first(points) - last(points)) * conj(te_direction)
    sharp = abs(first(points) - last(points)) < 1e-4 * chord(outline)
    return Panels(outline, -im .* curve.slopes ./ abs.(curve.slopes), gap, sharp)
end

function Panels(airfoil::Airfoil{T}, settings::Settings) where {T}
    settings.npanel >= 10 || throw(ArgumentError("npanel must be at least 10, got $(settings.npanel)"))
    original = Contour(airfoil)
    s = node_places(original, settings)
    (; curve) = original
    for corner in curve.s[findall(iszero, diff(curve.s))]
        i = searchsortedlast(s, corner) + 1
        insert!(s, i, corner)
        # keep the panels beside the corner similar in size
        i > 2 && (s[i-1] = (s[i-2] + s[i]) / 2)
        i < length(s) - 1 && (s[i+1] = (s[i] + s[i+2]) / 2)
    end
    return Panels(curve.(s))
end

nodes(p::Panels) = p.outline.curve.values
Base.length(p::Panels) = length(nodes(p))
chord(p::Panels) = chord(p.outline)

"""
How much the curvature at each place on the outline attracts nodes, from 0 to 1, as a [`Spline`](@ref). The curvature is
smoothed, and set by hand at the trailing edge and in the areas the user wants refined.
"""
function attraction(c::Contour{T}, settings) where {T}
    (; curve, s_le) = c
    half = span(curve) / 2
    bend(s) = curvature(curve, s) * half
    at_nose = bend(s_le)
    # mean over a piece of the nose about as long as its radius
    nose = is_sharp(c) ? T(10) : sum(k -> bend(s_le + k * half / max(at_nose, 20)), -1:T(1)/3:1) / 7
    smoothing = (half * max(1 / max(nose, 20), T(0.25) / (settings.npanel ÷ 2)))^2

    # The leading edge takes part as a point of its own, with a fixed value.
    extra = !(s_le in curve.s)
    i_le = searchsortedfirst(curve.s, s_le)
    s = extra ? [curve.s[1:i_le-1]; s_le; curve.s[i_le:end]] : curve.s
    n = length(s)
    x = chordwise.(Ref(c), curve.(s))
    value = bend.(s)
    fixed = [i in (1, n) || s[i] == s_le || s[i] == s[i-1] || s[i] == s[i+1] for i in 1:n]
    value[1] = value[n] = nose * settings.te_density
    for i in 2:n-1
        low, high = s[i] < s_le ? settings.refine_top : settings.refine_bottom
        if low < x[i] < high && !(extra && s[i] == s_le)
            value[i], fixed[i] = at_nose * settings.refine_density, true
        end
    end

    # value - smoothing * value'' = bend, except where the value is fixed
    h = diff(s)
    lower, main, upper = zeros(T, n - 1), ones(T, n), zeros(T, n - 1)
    for i in findall(!, fixed)
        width = (h[i-1] + h[i]) / 2
        lower[i-1], upper[i] = -smoothing / (h[i-1] * width), -smoothing / (h[i] * width)
        main[i] -= lower[i-1] + upper[i]
    end
    smooth = Tridiagonal(lower, main, upper) \ value
    extra && deleteat!(smooth, i_le)
    return Spline(curve.s, smooth ./ maximum(abs, smooth))
end

"""
Arc lengths of the nodes. A panel's length times (1 + a constant times the attraction) is the same for all panels.
This is solved for five times as many nodes, of which every fifth is used.
"""
function node_places(c::Contour{T}, settings) where {T}
    fine, te_ratio = 5, T(0.334)          # the last fine panel at each end is this much shorter than its neighbour
    weight = attraction(c, settings)
    strength = 6 * settings.bunching
    stretched(ends) = (ends[2] - ends[1]) * (1 + strength * hypot(weight(ends[1]), weight(ends[2])))
    first_guess(from, to, n) = from .+ (to - from) .* [zero(T); (0:n-2) .+ te_ratio] ./ (n - 2 + te_ratio)

    (; s) = c.curve
    n = fine * (settings.npanel - 1) + 1
    fixed = [1, n]
    if is_sharp(c)
        i_le = findfirst(==(c.s_le), s)
        nodes_before = clamp((settings.npanel * i_le) ÷ length(s), 3, settings.npanel - 2)     # up to the nose
        middle = fine * (nodes_before - 1) + 1
        insert!(fixed, 2, middle)
        place = [first_guess(s[1], c.s_le, middle); reverse(first_guess(s[end], c.s_le, n - middle + 1))[2:end]]
    else
        place = s[1] .+ span(c.curve) .* [zero(T); (0:n-3) .+ te_ratio; n - 3 + 2te_ratio] ./ (n - 3 + 2te_ratio)
    end

    for _ in 1:20
        parts = [linearize(stretched, SVector(place[i], place[i+1])) for i in 1:n-1]
        error = zeros(T, n)
        lower, main, upper = zeros(T, n - 1), ones(T, n), zeros(T, n - 1)
        for i in setdiff(2:n-1, fixed)
            (before, slopes_before), (after, slopes_after) = parts[i-1], parts[i]
            if i == 2 || i == n - 1
                # the panel length at the trailing edge follows from its neighbour's instead
                r1, r2 = i == 2 ? (one(T), te_ratio) : (te_ratio, one(T))
                before, slopes_before = place[i] - place[i-1], SVector(-one(T), one(T))
                after, slopes_after = place[i+1] - place[i], SVector(-one(T), one(T))
                before, slopes_before, after, slopes_after = r1 * before, r1 * slopes_before, r2 * after, r2 * slopes_after
            end
            error[i] = before - after
            lower[i-1], main[i], upper[i] = slopes_before[1], slopes_before[2] - slopes_after[1], -slopes_after[2]
        end
        step = -(Tridiagonal(lower, main, upper) \ error)
        # keep the nodes in order: no panel may grow to more than 4 times or shrink to less than 0.2 times its length
        growth = diff(step) ./ diff(place)
        damping = minimum(g -> g > 3 ? 3 / g : g < T(-0.8) ? T(-0.8) / g : one(T), growth)
        place .+= damping .* step
        maximum(abs, step) < T(1e-3) && break
    end
    return place[1:fine:end]
end
