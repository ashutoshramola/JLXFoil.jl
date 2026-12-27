# SPDX-License-Identifier: GPL-2.0-or-later
# Draws the logo: a NACA 4421 at 12 degrees in Julia's colours. The lines are streamlines, computed by JLXFoil without friction, with the
# same amount of air (nearly) between each two of them. That they come closer above the airfoil means that the air is faster there: this is the lift.
#
#     julia --project=examples docs/logo.jl
using JLXFoil, CairoMakie       # Makie only for its font
using JLXFoil: PotentialFlow, flow_velocity
using CairoMakie.Makie: assetpath
using CairoMakie.Makie.FreeTypeAbstraction: FTFont, FreeType

const PURPLE, RED, GREEN, BLUE = "#9558B2", "#CB3C33", "#389826", "#4063D8"
const ALPHA = deg2rad(12)
const SIZE, MARGIN, WIDTH = 512, 6, 30                  # of the picture, around it, and of the lines

"A line of the flow, starting at `z` and going on until `x` along the freestream."
function streamline(flow, z; x, step = 0.01)
    direction(z) = (v = flow_velocity(flow, z, ALPHA); v / abs(v))
    points = [z]
    while real(z * cis(-ALPHA)) < x
        z += step * direction(z + step / 2 * direction(z))
        push!(points, z)
    end
    return points
end
upstream(height) = complex(-1.2, height) * cis(ALPHA)

"The height far in front of the airfoil at which the flow divides."
function dividing_height(flow)
    low, high = -1.0, 0.6
    for _ in 1:25
        middle = (low + high) / 2
        passes_above = imag(last(streamline(flow, upstream(middle); x = 0.6))) > 0.03
        low, high = passes_above ? (low, middle) : (middle, high)
    end
    return (low + high) / 2
end

"From chord lengths, y up, to the picture, y down and with the freestream horizontal."
to_picture(z) = complex(SIZE, SIZE) / 2 + 318 * conj((z - (0.47 - 0.065im)) * cis(-ALPHA))

point(z) = string(round(real(z); digits = 1), " ", round(imag(z); digits = 1))
polygon(points) = "M" * join(map(point, points), "L")

"The symbol as SVG elements. `ink` is the colour of the airfoil."
function symbol(ink)
    foil = naca_airfoil(4421; nside = 70)
    flow = PotentialFlow(Solver(foil).panels)
    middle = dividing_height(flow)
    fits(z) = abs(z - complex(SIZE, SIZE) / 2) <= SIZE / 2 - MARGIN - WIDTH / 2     # the ends lie on a circle
    lines = map((1.5, 0.5, -0.5, -1.5), (PURPLE, RED, GREEN, BLUE)) do place, color
        points = filter(fits, to_picture.(streamline(flow, upstream(middle + 0.31 * place); x = 1.9)))
        "<path d=\"$(polygon(points[1:3:end]))\" fill=\"none\" stroke=\"$color\" stroke-width=\"$WIDTH\" stroke-linecap=\"round\" stroke-linejoin=\"round\"/>"
    end
    return join([lines..., "<path d=\"$(polygon(to_picture.(complex.(foil.x, foil.y))))Z\" fill=\"$ink\"/>"], "\n")
end

"The outlines of a text, so that the picture needs no font, and its width."
function lettering(text, origin, size)
    face = FTFont(joinpath(assetpath("fonts"), "TeXGyreHerosMakie-Bold.otf"))
    record() = unsafe_load(getfield(face, :ft_ptr))
    scale, x, path = size / record().units_per_EM, 0, IOBuffer()
    for letter in text
        FreeType.FT_Load_Char(face, letter, FreeType.FT_LOAD_NO_SCALE) == 0 || error("the font has no $letter")
        glyph = unsafe_load(record().glyph)
        (; points, tags, contours, n_contours) = glyph.outline
        at(i) = (p = unsafe_load(points, i); point(origin + scale * complex(x + p.x, -p.y)))
        first_point = 1
        for contour in 1:n_contours
            last_point = Int(unsafe_load(contours, contour)) + 1
            print(path, "M", at(first_point))
            i = first_point + 1
            while i <= last_point
                on_curve = isodd(unsafe_load(tags, i))      # otherwise two control points and an end, which can be the first point
                on_curve ? print(path, "L", at(i)) : print(path, "C", at(i), " ", at(i + 1), " ", at(i + 2 > last_point ? first_point : i + 2))
                i += on_curve ? 1 : 3
            end
            print(path, "Z")
            first_point = last_point + 1
        end
        x += glyph.advance.x
    end
    return String(take!(path)), scale * x
end

function save_logo(name, ink; text = nothing)
    body, width = symbol(ink), SIZE
    if text !== nothing
        path, length = lettering(text, complex(SIZE + 48, 346), 250)
        body *= "\n<path d=\"$path\" fill=\"$ink\"/>"
        width += 48 + ceil(Int, length) + MARGIN
    end
    write(joinpath(@__DIR__, "src", "assets", name), """
        <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 $width $SIZE" role="img" aria-label="JLXFoil">
        $body
        </svg>
        """)
end

for (ending, ink) in ("" => "#1F2A44", "-dark" => "#E8ECF6")       # for a light and for a dark background
    save_logo("logo$ending.svg", ink)
    save_logo("logo-text$ending.svg", ink; text = "JLXFoil")
end
