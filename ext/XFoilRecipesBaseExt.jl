# SPDX-License-Identifier: GPL-2.0-or-later
# What `plot` shows for airfoils, solvers, pressures, boundary layers and polars, once Plots.jl is loaded.
module XFoilRecipesBaseExt

using XFoil, RecipesBase
using XFoil: Profile, LayerProfiles, short

const BLUE, ORANGE, GREY = "#0072B2", "#D55E00", "#7F7F7F"      # distinct with any colour vision
const SWEEPS = [BLUE, ORANGE, "#009E73", "#CC79A7", "#56B4E9", "#E69F00", GREY]

"Set attributes that the user has not set."
function defaults!(attributes; values...)
    for (name, value) in pairs(values)
        RecipesBase.is_explicit(attributes, name) || (attributes[name] = value)
    end
end
"Set the title of a new figure. What `plot!` adds to a figure must not replace the title it has."
function title!(attributes, title)
    figure = get(attributes, :plot_object, nothing)
    figure === nothing || iszero(figure.n) ? defaults!(attributes; title) : nothing
end
calm!(attributes) = defaults!(attributes; framestyle = :box, gridalpha = 0.2, linewidth = 1.8, titlefontsize = 10,
                              guidefontsize = 9, legendfontsize = 8, foreground_color_legend = nothing)

@recipe function f(airfoil::Airfoil)
    calm!(plotattributes)
    title!(plotattributes, airfoil.name)
    defaults!(plotattributes; xguide = "x", yguide = "y", label = "", aspect_ratio = :equal,
              seriestype = :shape, fillcolor = BLUE, linecolor = BLUE, fillalpha = 0.12, linewidth = 1.5)
    airfoil.x, airfoil.y
end

# Pressures. Suction points up, as usual for airfoils.
@recipe function f(p::Profile)
    :cp in propertynames(p) || throw(ArgumentError("only pressures(sol) or a whole boundary_layer(sol) can be plotted"))
    calm!(plotattributes)
    title!(plotattributes, getfield(p, :title))
    defaults!(plotattributes; xguide = "x", yguide = "Cp", yflip = true)
    lines = [(p.cp, "Cp", BLUE, :solid), (p.cp_inviscid, "Cp inviscid", ORANGE, :dash)]
    for (cp, name, color, style) in (isequal(p.cp, p.cp_inviscid) ? lines[1:1] : lines)
        @series begin
            label --> name
            seriescolor --> color
            linestyle --> style
            p.x, cp
        end
    end
end

# Pressures above the airfoil.
@recipe function f(sol::Solver)
    p = pressures(sol)
    r = sol.point.result
    facts = ["alpha $(round(r.alpha; digits = 3))°", "CL $(round(r.cl; digits = 4))"]
    r.reynolds > 0 && push!(facts, "CD $(round(r.cd; digits = 5))", "Re $(short(r.reynolds))")
    push!(facts, "Mach $(short(r.mach))")
    r.converged || push!(facts, "NOT CONVERGED")

    layout --> @layout [pressure{0.72h}; outline]
    size --> (750, 620)
    link --> :x
    @series begin
        subplot := 1
        title!(plotattributes, join([sol.airfoil.name; facts], "   "))
        xguide --> ""
        p
    end
    @series begin
        subplot := 2
        title := ""
        Airfoil(sol.airfoil.name, p.x, p.y)
    end
end

const SIDES = (; top = BLUE, bottom = ORANGE, wake = GREY)

@recipe function f(b::LayerProfiles)
    calm!(plotattributes)
    layout --> (2, 2)
    size --> (850, 620)
    endswith(getfield(b.top, :title), "NOT CONVERGED") && (plot_title --> "NOT CONVERGED")
    panels = [("Shape parameter H", (:h,), keys(SIDES)),
              ("Skin friction Cf", (:cf,), (:top, :bottom)),
              ("Displacement (solid) and momentum (dashed) thickness", (:dstar, :theta), keys(SIDES)),
              ("Edge velocity / freestream", (:ue,), keys(SIDES))]
    for (panel, (name, quantities, sides)) in enumerate(panels), side in sides, (quantity, style) in zip(quantities, (:solid, :dash))
        profile = getfield(b, side)
        @series begin
            subplot := panel
            title --> name
            xguide --> "x"
            seriescolor --> SIDES[side]
            linestyle --> style
            label := panel == 1 ? string(side) : ""
            profile.x, getproperty(profile, quantity)
        end
    end
end

const NAMES = (; alpha = "angle of attack (°)", cl = "CL", cd = "CD", cm = "Cm", xtr_top = "transition x (dashed: bottom)")

# Points that did not converge leave a gap. `plot!` adds another sweep to the same panels. Lift and moment come first,
# so that an inviscid sweep, which has only these, can be added to a viscous one.
@recipe function f(points::AbstractVector{<:Result{T}}) where {T}
    calm!(plotattributes)
    column(name) = T[p.converged ? getproperty(p, name) : NaN for p in points]
    viscous = isempty(points) || any(p -> p.reynolds > 0, points)
    panels = [(:alpha, (:cl,)), (:alpha, (:cm,)), (:cd, (:cl,)), (:alpha, (:xtr_top, :xtr_bottom))][1:(viscous ? 4 : 2)]
    layout --> (viscous ? (2, 2) : (1, 2))
    viscous && (size --> (850, 650))        # an added inviscid sweep must not shrink the figure
    color_palette --> SWEEPS
    sweep = get(plotattributes, :label, "")
    for (panel, (x, quantities)) in enumerate(panels), (y, style) in zip(quantities, (:solid, :dash))
        @series begin
            subplot := panel
            primary := style == :solid          # the dashed line keeps the colour of the solid one
            xguide --> NAMES[x]
            yguide --> NAMES[first(quantities)]
            linestyle --> style
            markershape --> :circle
            markersize --> 2.5
            markerstrokewidth --> 0
            label := panel == 1 ? sweep : ""
            column(x), column(y)
        end
    end
end

end # module
