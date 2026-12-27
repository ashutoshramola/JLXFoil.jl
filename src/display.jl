# SPDX-License-Identifier: GPL-2.0-or-later
# How results look in the terminal. `print` gives one line; the REPL and `display` give a table.

const TABLE_FORMAT = TextTableFormat(
    borders = text_table_borders__unicode_rounded,
    horizontal_line_at_beginning = false,
    horizontal_line_after_data_rows = false,
    vertical_line_at_beginning = false,
    vertical_lines_at_data_columns = :none,
    vertical_line_after_data_columns = false,
)

free_lines(io) = displaysize(io)[1] - 3     # leaves room for the prompt

"Prints text cells under a title. Rows in the middle are left out if the terminal is too small, and rows in `dim` are grey."
function show_table(io::IO, title, labels, cells::Matrix{String}; dim = Int[], alignment = :r, lines = free_lines(io))
    limit = get(io, :limit, false)::Bool
    printstyled(io, title, "\n"; bold = true)
    pretty_table(IOContext(io, :displaysize => (max(lines, 9), displaysize(io)[2])), cells;
                 column_labels = labels, alignment, table_format = TABLE_FORMAT, new_line_at_end = false,
                 highlighters = [TextHighlighter((_, i, _) -> i in dim, crayon"dark_gray")],
                 fit_table_in_display_vertically = limit, fit_table_in_display_horizontally = limit,
                 vertical_crop_mode = :middle)
end

digits_text(x, d) = isnan(x) ? "-" : Printf.format(Printf.Format("%.$(d)f"), x)
short(x) = @sprintf("%.4g", x)
count_text(n, what) = "$n $what$(n == 1 ? "" : "s")"

# points and polars

Base.show(io::IO, ::MIME"text/plain", r::Result) = show_points(io, [r])

function Base.show(io::IO, ::MIME"text/plain", points::AbstractVector{<:Result})
    isempty(points) ? print(io, "0 points") : show_points(io, points)
end

function show_points(io, points)
    viscous = any(r -> r.reynolds > 0, points)
    failed = findall(r -> !r.converged, points)
    title = count_text(length(points), "point")
    columns = Pair{String,Vector{String}}["alpha" => [digits_text(r.alpha, 3) for r in points], "CL" => [digits_text(r.cl, 4) for r in points]]
    add(name, value) = push!(columns, name => [value(r) for r in points])
    viscous && add("CD", r -> digits_text(r.cd, 5))
    viscous && add("CD pressure", r -> digits_text(r.cd_pressure, 5))
    add("Cm", r -> digits_text(r.cm, 4))
    viscous && add("xtr top", r -> digits_text(r.xtr_top, 3))
    viscous && add("xtr bottom", r -> digits_text(r.xtr_bottom, 3))
    # conditions go into the title if they are the same for all points
    for (name, value) in ("Re" => r -> r.reynolds, "Mach" => r -> r.mach)
        if all(r -> isequal(value(r), value(first(points))), points)
            v = value(first(points))
            title *= name == "Re" && v == 0 ? ", inviscid" : ", $name $(short(v))"
        else
            add(name, r -> short(value(r)))
        end
    end
    if !isempty(failed)
        title *= ", $(length(failed)) not converged"
        add("converged", r -> r.converged ? "yes" : "NO")
    end
    show_table(io, title, first.(columns), reduce(hcat, last.(columns)); dim = failed)
end

# columns along the surface

const COLUMN_LABELS = (; cp = "Cp", cp_inviscid = "Cp inviscid", ue = "Ue", h = "H", cf = "Cf", n = "N")
const COLUMN_DIGITS = (; dstar = 6, theta = 6, cf = 6, h = 3, n = 3)

Base.show(io::IO, p::Profile) = print(io, getfield(p, :title), " (", length(first(getfield(p, :columns))), " rows: ", join(propertynames(p), ", "), ")")
Base.show(io::IO, ::MIME"text/plain", p::Profile) = show_profile(io, p, free_lines(io))

function show_profile(io, p::Profile, lines)
    columns = getfield(p, :columns)
    cells = reduce(hcat, [digits_text.(v, get(COLUMN_DIGITS, name, 5)) for (name, v) in pairs(columns)])
    labels = [get(COLUMN_LABELS, name, String(name)) for name in keys(columns)]
    show_table(io, "$(getfield(p, :title)), $(count_text(size(cells, 1), "row"))", labels, cells; lines)
end

Base.show(io::IO, l::LayerProfiles) = print(io, "Boundary layer (top, bottom, wake)")

function Base.show(io::IO, ::MIME"text/plain", l::LayerProfiles)
    for (i, p) in enumerate((l.top, l.bottom, l.wake))
        i > 1 && print(io, "\n\n")
        show_profile(io, p, (free_lines(io) - 2) ÷ 3)
    end
end

# so that DataFrame(pressures(sol)), CSV.write and similar work
Tables.istable(::Type{<:Profile}) = true
Tables.columnaccess(::Type{<:Profile}) = true
Tables.columns(p::Profile) = getfield(p, :columns)

# airfoils, settings and solvers

Base.show(io::IO, a::Airfoil) = print(io, "Airfoil ", repr(a.name), " (", count_text(length(a.x), "point"), ")")

"Names of the settings that differ from the defaults."
function changed_settings(s::Settings{T}) where {T}
    default = Settings{T}(; reynolds = s.reynolds)
    return [f for f in fieldnames(Settings) if f === :reynolds ? s.reynolds != 0 : getfield(s, f) != getfield(default, f)]
end
setting_text(x::AbstractFloat) = short(x)
setting_text(x::Tuple) = string("(", join(short.(x), ", "), ")")
setting_text(x) = string(x)

function Base.show(io::IO, s::Settings)
    print(io, "Settings(", join(("$f = $(setting_text(getfield(s, f)))" for f in changed_settings(s)), ", "), ")")
end

function Base.show(io::IO, ::MIME"text/plain", s::Settings{T}) where {T}
    names, default = collect(fieldnames(Settings)), Settings{T}()
    cells = [String.(names) [setting_text(getfield(s, f)) for f in names] [setting_text(getfield(default, f)) for f in names]]
    show_table(io, "Settings", ["setting", "value", "default"], cells; alignment = [:l, :r, :r])
end

function Base.show(io::IO, sol::Solver)
    s = sol.settings
    print(io, "Solver for ", repr(sol.airfoil.name), " (", length(sol.panels), " nodes, ", s.viscous ? "Re $(short(s.reynolds))" : "inviscid", ", Mach ", short(s.mach), ")")
end

function Base.show(io::IO, ::MIME"text/plain", sol::Solver)
    show(io, sol)
    other = setdiff(changed_settings(sol.settings), (:reynolds, :mach, :npanel))
    isempty(other) || print(io, "\n  ", join(("$f = $(setting_text(getfield(sol.settings, f)))" for f in other), ", "))
end

# plots

"""
    explore(airfoil; alpha = 4, reynolds = 1e6, mach = 0, hinge = 0.75, options...) -> Figure

A window with sliders for the angle of attack, the Reynolds number, the Mach number and a flap, in which the pressures and the
boundary layer follow at once. The polar for these conditions follows when the slider is let go. `hinge` is where the flap begins. Other options go to the [`Solver`](@ref), for example `ncrit`.

Needs GLMakie for the window: `using GLMakie`.
"""
function explore end

"What to do if the functions that need Makie are called without it."
function hint_makie(io, err, args, kwargs)
    err.f === explore && isempty(methods(explore)) && print(io, "\n`explore` needs Makie. Load it with `using GLMakie`.")
end
__init__() = Base.Experimental.register_error_hint(hint_makie, MethodError)
