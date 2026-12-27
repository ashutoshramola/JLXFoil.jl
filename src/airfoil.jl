# SPDX-License-Identifier: GPL-2.0-or-later

"""
    Airfoil(name, x, y)

Airfoil coordinates as given: trailing edge, over the top, around the nose and back along the bottom
(counterclockwise). Points in the other order are reversed.
"""
struct Airfoil{T<:Real}
    name::String
    x::Vector{T}
    y::Vector{T}
    function Airfoil{T}(name, x, y) where {T}
        length(x) == length(y) || throw(ArgumentError("airfoil has $(length(x)) x and $(length(y)) y coordinates"))
        all(isfinite, x) && all(isfinite, y) || throw(ArgumentError("airfoil coordinates must be finite numbers"))
        return signed_area(x, y) < 0 ? new{T}(name, reverse(x), reverse(y)) : new{T}(name, x, y)
    end
end

function Airfoil(name, x::AbstractVector, y::AbstractVector)
    return Airfoil{float(promote_type(eltype(x), eltype(y)))}(name, x, y)
end

"Area inside the closed contour, positive if it runs counterclockwise."
signed_area(x, y) = sum((y .+ circshift(y, -1)) .* (x .- circshift(x, -1)); init = zero(eltype(x)) / 2) / 2

"Throws an `ArgumentError` for shapes that cannot be paneled."
function check_shape(airfoil::Airfoil)
    (; x, y) = airfoil
    n = length(x)
    n >= 5 || throw(ArgumentError("airfoil has $n points: at least 5 are needed"))
    # Compare distances along the contour as the splines do: rounding can make distinct points coincide.
    same = iszero.(diff(arc_lengths(complex.(x, y))))
    i = findfirst(same[1:end-1] .& same[2:end])
    i === nothing || throw(ArgumentError("airfoil points $i to $(i + 2) coincide (two coinciding points mark a sharp corner)"))
    same[1] && throw(ArgumentError("airfoil points 1 and 2 coincide"))
    same[end] && throw(ArgumentError("airfoil points $(n-1) and $n coincide"))
    size = max(-(-(extrema(x)...)), -(-(extrema(y)...)))
    signed_area(x, y) > 1e-7 * size^2 || throw(ArgumentError("airfoil has no thickness"))
    if hypot(x[1] - x[n], y[1] - y[n]) > size / 2
        throw(ArgumentError("airfoil is open: its first and last points must both be at the trailing edge"))
    end
    return airfoil
end

"""
    unit_chord(airfoil) -> Airfoil

Move the leading edge to the origin and scale the chord to 1. Coefficients assume a chord of 1, so do
this for coordinates in percent or millimetres. The airfoil is not rotated.
"""
function unit_chord(airfoil::Airfoil)
    c = Contour(airfoil)
    return Airfoil(airfoil, (c.curve.values .- c.le) ./ chord(c))
end

"Position of the largest camber and size of the 5-digit NACA camber lines."
const FIVE_DIGIT = Dict(210 => (0.0580, 361.4), 220 => (0.1260, 51.64), 230 => (0.2025, 15.957), 240 => (0.2900, 6.643), 250 => (0.3910, 3.230))

"""
    naca_airfoil(designation; T = Float64, nside = 120) -> Airfoil

A NACA 4-digit or 5-digit airfoil (210xx to 250xx) with `nside` points on each side.
"""
function naca_airfoil(designation::Integer; T::Type{<:Real} = Float64, nside::Integer = 120)
    nside >= 2 || throw(ArgumentError("nside must be at least 2, got $nside"))
    series, thickness = fldmod(designation, 100)
    camber = if 1 <= designation <= 9999
        four_digit_camber(T(series ÷ 10) / 100, T(series % 10) / 10)
    elseif haskey(FIVE_DIGIT, series)
        five_digit_camber(T.(FIVE_DIGIT[series])...)
    else
        throw(ArgumentError("NACA $designation is not available: only 4 digits, and 5 digits starting with 210, 220, 230, 240 or 250"))
    end
    half = x -> T(thickness) / 20 * evalpoly(sqrt(x), T.((0, 0.2969, -0.126, 0, -0.3516, 0, 0.2843, 0, -0.1015)))
    # points close together at the nose and somewhat closer at the trailing edge
    x = [1 - T(2.5) * f * (1 - f)^T(1.5) - (1 - f)^T(2.5) for f in range(zero(T), one(T); length = nside)]
    y = [camber.(reverse(x)) .+ half.(reverse(x)); (camber.(x).-half.(x))[2:end]]
    digits = string(designation; pad = 4)
    return Airfoil{T}("NACA $digits", [reverse(x); x[2:end]], y)
end

# The camber line as a function of x/c. `m` and `p` are the largest camber and its place; `m` and `k` are constants from NACA's tables.
four_digit_camber(m, p) = x -> x < p ? m / p^2 * (2p * x - x^2) : m / (1 - p)^2 * (1 - 2p + 2p * x - x^2)
five_digit_camber(m, k) = x -> k / 6 * (x < m ? x^3 - 3m * x^2 + m^2 * (3 - m) * x : m^3 * (1 - x))

"""
    read_airfoil(path; element, T = Float64) -> Airfoil

Read an airfoil coordinate file: plain, labeled (first line is a name), MSES, or Lednicer (point
counts, then the upper and lower surfaces, each from the leading edge). Skips `#` and `!` comments
and accepts spaces, tabs or commas. For a file with several elements, choose one with `element`.
"""
function read_airfoil(path; element::Union{Nothing,Integer} = nothing, T::Type{F} = Float64) where {F<:Real}
    fail(why) = throw(ArgumentError("read_airfoil: $why in $path"))
    numbers(line) = leading_numbers(F, line)
    text = replace(read(path, String), '\ufeff' => "")
    lines = [(i, l) for (i, l) in enumerate(eachline(IOBuffer(text))) if !occursin(r"^\s*([#!]|$)", l)]
    length(lines) < 2 && fail("no coordinates")

    name = ""
    if length(numbers(lines[1][2])) < 2
        name = String(strip(lines[1][2]))
        popfirst!(lines)
        columns = length(numbers(lines[1][2]))
        columns < 2 && fail("no coordinates after the name")
        # four numbers are the domain limits of an MSES file, unless every row has that many
        columns >= 4 && length(lines) > 1 && length(numbers(lines[2][2])) < 4 && popfirst!(lines)
    end

    elements = [Tuple{F,F}[]]
    for (i, line) in lines
        row = numbers(line)
        length(row) >= 2 && all(isfinite, row[1:2]) || fail("line $i does not hold two numbers")
        row[1] == row[2] == 999 ? push!(elements, []) : push!(elements[end], (row[1], row[2]))
    end
    filter!(!isempty, elements)
    isempty(elements) && fail("no coordinates")
    if length(elements) > 1 && element === nothing
        fail("found $(length(elements)) elements, so choose one with `element = 1`, for example,")
    end
    k = something(element, 1)
    k in eachindex(elements) || fail("there is no element $k")
    points = join_surfaces(elements[k])
    return Airfoil{F}(name, first.(points), last.(points))
end

"The numbers a line starts with. Everything after a `!` is ignored, and Fortran's 1.0D0 is understood."
function leading_numbers(::Type{T}, line) where {T}
    words = split(first(split(line, '!'; limit = 2)), (' ', '\t', ','); keepempty = false)
    found = Iterators.takewhile(!isnothing, (tryparse(T, replace(w, r"[dD]" => "e")) for w in words))
    return T[x for x in found]
end

"""
Joins the two surfaces if the first row holds their point counts, as in Lednicer files. The surfaces must also
start close together and end close together, because the first point of an ordinary contour can look like counts.
"""
function join_surfaces(points)
    (nu, nl), rows = points[1], points[2:end]
    isinteger(nu) && isinteger(nl) && nu > 1 && nl > 1 && nu + nl == length(rows) || return points
    upper, lower = rows[1:Int(nu)], rows[Int(nu)+1:end]
    size = hypot(-(extrema(first, rows)...), -(extrema(last, rows)...))
    close(p, q) = hypot((p .- q)...) <= size / 4
    close(upper[1], lower[1]) && close(upper[end], lower[end]) || return points
    # both surfaces normally start at the same leading edge point: keep it once
    return [reverse(upper); upper[1] == lower[1] ? lower[2:end] : lower]
end
