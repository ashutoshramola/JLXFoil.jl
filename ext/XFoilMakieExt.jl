# SPDX-License-Identifier: GPL-2.0-or-later
# Figures of airfoils, solvers, pressures, boundary layers and sweeps, once Makie is loaded through CairoMakie, GLMakie or WGLMakie.
#
# `panels` describes a figure as a value. Makie draws it, and if a new description takes its place, changes only what is different.
# So the same code makes the pictures and the window of `explore`.
module XFoilMakieExt

using XFoil, Makie, Logging
using XFoil: Profile, LayerProfiles, short
import Makie.SpecApi as S

const BLUE, ORANGE, GREY, RED = "#0072B2", "#D55E00", "#7F7F7F", "#B00020"
const COLORS = [BLUE, ORANGE, "#009E73", "#CC79A7", "#56B4E9", "#E69F00", GREY]      # distinct with any colour vision
color(i) = COLORS[mod1(i, end)]

const Sweep = AbstractVector{<:Result}
const Shown = Union{Airfoil,Solver,Profile,LayerProfiles,Sweep}
const Named{X} = Pair{<:AbstractString,<:X}

axis(plots; kw...) = S.Axis(; plots, topspinevisible = false, rightspinevisible = false, titlealign = :left, titlesize = 14, kw...)
curve(x, y, color; kw...) = S.Lines(x, y; color, linewidth = 2, kw...)
sample(curve) = curve.type === :Scatter ? MarkerElement(; color = curve.kwargs[:color], marker = :circle, markersize = 13) :
                LineElement(; color = curve.kwargs[:color], linewidth = 2, linestyle = get(curve.kwargs, :linestyle, nothing))
legend(curves, names) = S.Legend(map(sample, curves), collect(names); orientation = :horizontal, framevisible = false, tellheight = true, tellwidth = false)

"Panels in rows, below a legend if there is one."
function grid(rows, key = nothing; kw...)
    cells = Pair[(i, j) => panel for (i, row) in enumerate(rows) for (j, panel) in enumerate(row)]
    key === nothing || push!(cells, (0, 1:maximum(length, rows)) => key)
    return S.GridLayout(cells; kw...)
end

# ---- What each thing looks like ----

panels(airfoil::Airfoil) = grid([[outline_panel([outline(airfoil, 1)]; title = airfoil.name)]])
panels(airfoils::Named{Airfoil}...) =
    (curves = [outline(last(a), i) for (i, a) in enumerate(airfoils)]; grid([[outline_panel(curves)]], legend(curves, first.(airfoils))))

outline(airfoil, i) = curve(airfoil.x, airfoil.y, color(i))
outline_panel(curves; kw...) = axis(curves; xlabel = "x", ylabel = "y", autolimitaspect = 1, yticks = LinearTicks(3), kw...)

function panels(p::Profile)
    curves, names = pressure_curves(p)
    return grid([[pressure_panel(curves; title = getfield(p, :title))]], legend(curves, names))
end

function pressure_curves(p::Profile)
    :cp in propertynames(p) || throw(ArgumentError("only pressures(sol) or a whole boundary_layer(sol) can be plotted"))
    curves, names = [curve(p.x, p.cp, BLUE)], ["Cp"]
    if !isequal(p.cp, p.cp_inviscid)
        push!(curves, curve(p.x, p.cp_inviscid, ORANGE; linestyle = :dash))
        push!(names, "Cp inviscid")
    end
    return curves, names
end
pressure_panel(curves; kw...) = axis(curves; xlabel = "x", ylabel = "Cp", yreversed = true, kw...)       # suction points up

"Pressures above the airfoil."
function panels(sol::Solver)
    p = pressures(sol)
    curves, names = pressure_curves(p)
    r = sol.point.result
    pressure = pressure_panel(curves; title = facts(sol), titlecolor = r.converged ? :black : RED, xlabelvisible = false)
    shape = outline_panel([curve(p.x, p.y, BLUE)])
    return grid([[pressure], [shape]], legend(curves, names); xaxislinks = [pressure, shape], rowsizes = Makie.GridLayoutBase.ContentSize[Auto(), Auto(), Aspect(1, 0.24)])
end

function facts(sol::Solver)
    r = sol.point.result
    parts = [sol.airfoil.name, "α $(round(r.alpha; digits = 3))°", "CL $(round(r.cl; digits = 4))"]
    r.reynolds > 0 && push!(parts, "CD $(round(r.cd; digits = 5))", "Re $(short(r.reynolds))")
    push!(parts, "Mach $(short(r.mach))")
    r.converged || push!(parts, "NOT CONVERGED")
    return join(parts, "   ")
end

const SIDES = (; top = BLUE, bottom = ORANGE, wake = GREY)

function panels(b::LayerProfiles)
    lines(quantity, sides = keys(SIDES); kw...) = [curve(getfield(b, side).x, getproperty(getfield(b, side), quantity), SIDES[side]; kw...) for side in sides]
    shape = lines(:h)
    failed = endswith(getfield(b.top, :title), "NOT CONVERGED")
    title, titlecolor = failed ? ("Shape parameter H   NOT CONVERGED", RED) : ("Shape parameter H", :black)
    return grid([[axis(shape; title, titlecolor, xlabel = "x"),
                  axis(lines(:cf, (:top, :bottom)); title = "Skin friction Cf", xlabel = "x")],
                 [axis([lines(:dstar); lines(:theta; linestyle = :dash)]; title = "Thicknesses δ*, θ (dashed)", xlabel = "x"),
                  axis(lines(:ue); title = "Edge velocity / freestream", xlabel = "x")]],
                legend(shape, string.(keys(SIDES))))
end

panels(points::Sweep) = polar_panels([points])
panels(sweeps::Named{Sweep}...) = polar_panels(last.(sweeps), first.(sweeps))

"A quantity along a sweep. Points that did not converge leave a gap."
column(points, name) = [p.converged ? getproperty(p, name) : oftype(p.cl, NaN) for p in points]

"Lift, moment, drag and transition."
function polar_panels(sweeps, names = nothing)
    line(i, points, x, y; kw...) = S.ScatterLines(column(points, x), column(points, y); color = color(i), linewidth = 2, markersize = 7, kw...)
    draw(x, y; kw...) = [line(i, points, x, y; kw...) for (i, points) in enumerate(sweeps)]
    angle, lift = "angle of attack (°)", draw(:alpha, :cl)
    rows = [[axis(lift; xlabel = angle, ylabel = "CL"), axis(draw(:alpha, :cm); xlabel = angle, ylabel = "Cm")]]
    if any(points -> any(p -> p.reynolds > 0, points), sweeps)
        transition = [draw(:alpha, :xtr_top); draw(:alpha, :xtr_bottom; linestyle = :dash)]
        push!(rows, [axis(draw(:cd, :cl); xlabel = "CD", ylabel = "CL"), axis(transition; xlabel = angle, ylabel = "transition x (dashed: bottom)")])
    end
    return grid(rows, names === nothing ? nothing : legend(lift, names))
end

"Lift and drag of a sweep, with a dot at the result `r`. The sweep is grey if it belongs to other conditions than `r`."
function panels(points::Sweep, r::Result; is_current = true)
    line(x, y) = curve(column(points, x), column(points, y), is_current ? BLUE : "#C8C8C8")
    dot(x, y) = S.Scatter(column([r], x), column([r], y); color = ORANGE, markersize = 13)
    # far behind the stall the drag is so large that nothing could be seen of the rest
    drags = [p.cd for p in points if p.converged]
    largest = max(isempty(drags) ? 0.02 : 5 * minimum(drags), r.converged ? 1.1 * r.cd : 0)
    lift = [line(:alpha, :cl), dot(:alpha, :cl)]
    return grid([[axis(lift; title = "Lift", xlabel = "angle of attack (°)", ylabel = "CL")],
                 [axis([line(:cd, :cl), dot(:cd, :cl)]; title = "Drag", xlabel = "CD", ylabel = "CL", limits = ((0, largest), nothing))]],
                legend(lift, ["polar", "this point"]))
end

# ---- Makie's side ----

const WholeFigure = Type{<:Plot{plot}}
Makie.plottype(::Union{Shown,Named{Airfoil},Named{Sweep}}, more...) = Plot{plot}
Makie.convert_arguments(::WholeFigure, x::Shown) = panels(x)
Makie.convert_arguments(::WholeFigure, x::Named{Airfoil}, more::Named{Airfoil}...) = panels(x, more...)
Makie.convert_arguments(::WholeFigure, x::Named{Sweep}, more::Named{Sweep}...) = panels(x, more...)

# `lines(foil)`, `scatter!(axis, foil)`, `lines!(axis, pressures(sol))`
Makie.convert_arguments(P::Makie.PointBased, airfoil::Airfoil) = convert_arguments(P, airfoil.x, airfoil.y)
Makie.convert_arguments(P::Makie.PointBased, p::Profile) = convert_arguments(P, p.x, p.cp)

figure_size(::Union{Airfoil,Named{Airfoil}}) = (850, 300)
figure_size(::Profile) = (750, 480)
figure_size(::Any) = (850, 650)

"A figure in a size that suits it. In a figure of your own, `plot(figure[1, 2], sol)` draws the same."
function new_figure(x...; figure = (;))
    fig = Figure(; size = figure_size(first(x)), figure...)
    plot(fig[1, 1], x...)
    return fig
end
Makie.plot(x::Shown; kw...) = new_figure(x; kw...)
Makie.plot(x::Named{Airfoil}, more::Named{Airfoil}...; kw...) = new_figure(x, more...; kw...)
Makie.plot(x::Named{Sweep}, more::Named{Sweep}...; kw...) = new_figure(x, more...; kw...)

# ---- The window ----

function XFoil.explore(airfoil::Airfoil; alpha = 4, reynolds = 1e6, mach = 0, hinge = 0.75, figure = (;), kw...)
    fig = Figure(; size = (1500, 820), figure...)
    controls = SliderGrid(fig[2, 1:3],
        (label = "angle of attack", range = -10:0.25:20, startvalue = alpha, format = "{:.2f}°"),
        (label = "Reynolds number", range = 4.5:0.05:7.5, startvalue = log10(reynolds), format = x -> short(round(exp10(x); sigdigits = 2))),
        (label = "Mach number", range = 0:0.01:0.7, startvalue = mach),
        (label = "flap", range = -20:1:30, startvalue = 0, format = "{:.0f}°"); tellheight = true)
    α, log_re, m, flap = (s.value for s in controls.sliders)

    # a flap makes a new airfoil, everything else continues with the same solver
    bent = map(δ -> iszero(δ) ? airfoil : deflect_flap(airfoil, δ; x = hinge), flap)
    solver = map(foil -> Solver(foil; reynolds, mach, kw...), bent)
    state = map(solver, α, log_re, m) do sol, α, log_re, mach
        set_mach!(set_reynolds!(sol, exp10(log_re)), mach)
        result = solve_alpha!(sol, α)
        (; result, conditions = (sol.airfoil, log_re, mach), flow = panels(sol), layer = panels(boundary_layer(sol)))
    end
    polar = polar_of(state, fig) do (foil, log_re, mach)
        () -> Solver(foil; kw..., reynolds = exp10(log_re), mach)
    end
    plot(fig[1, 1], map(s -> s.flow, state))
    plot(fig[1, 2], map(s -> s.layer, state))
    plot(fig[1, 3], map((s, p) -> panels(p.points, s.result; is_current = p.conditions == s.conditions), state, polar))
    colsize!(fig.layout, 3, Relative(0.2))
    return fig
end

"""
The polar for the conditions of `state`, as an observable. This takes up to a second or two, so it is computed in the background, and only once
the mouse button is up. `new_solver(conditions)` returns a function that makes a solver.
"""
function polar_of(new_solver, state, fig)
    job = Threads.Atomic{Int}(0)        # number of the newest one; the others stop
    wanted = state[].conditions
    compute(number) = whole_polar(new_solver(wanted), () -> job[] == number)
    polar = Observable((; conditions = wanted, points = compute(0)))
    onany(state, events(fig).mousebutton) do (; conditions), _
        (conditions == wanted || ispressed(fig, Mouse.left)) && return
        wanted = conditions
        number = Threads.atomic_add!(job, 1) + 1
        background = Threads.@spawn compute(number)
        errormonitor(@async begin       # the figure may only be changed by the thread that draws it
            points = fetch(background)
            number == job[] && (polar[] = (; conditions, points))
        end)
    end
    return polar
end

"Solve from 0 up to 20 and down to -10 degrees, or as far as there are solutions. Stops when `is_wanted()` is false."
function whole_polar(new_solver, is_wanted)
    up, down = map((0:0.5:20, -0.5:-0.5:-10)) do angles
        Threads.@spawn with_logger(NullLogger()) do
            # `yield` lets the window react if Julia has only one thread
            polar!(new_solver(), Iterators.takewhile(_ -> (yield(); is_wanted()), angles); max_failures = 2)
        end
    end
    return [reverse(fetch(down)); fetch(up)]
end

# Make some figures while the package is being precompiled, so that the first ones in a new session come quickly.
if ccall(:jl_generating_output, Cint, ()) == 1
    let foil = naca_airfoil(2412), points = polar!(Solver(foil; reynolds = 1e6), 0:1)
        plot(foil)
        plot("a" => foil, "b" => foil)
        plot(points)
        plot("a" => points, "b" => points)
        window = explore(foil)
        set_close_to!(only(filter(block -> block isa SliderGrid, window.content)).sliders[1], 5)
    end
end

end # module
