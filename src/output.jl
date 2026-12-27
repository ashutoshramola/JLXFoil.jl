# SPDX-License-Identifier: GPL-2.0-or-later
# Boundary layer results, and files in XFOIL's formats.

"Columns of numbers along the surface, read like `p.x`. Works with anything that takes a Julia table, such as `DataFrame(p)`."
struct Profile{C<:NamedTuple}
    title::String
    columns::C
end
Base.getproperty(p::Profile, name::Symbol) = getproperty(getfield(p, :columns), name)
Base.propertynames(p::Profile) = propertynames(getfield(p, :columns))

"Results of one viscous point along the `top` side, the `bottom` side and the `wake`."
struct LayerProfiles{P<:Profile}
    top::P
    bottom::P
    wake::P
end

"""
    boundary_layer(sol) -> (; top, bottom, wake)

Boundary layer of the last viscous point. Each part has these columns, ordered downstream:

- `x`, `y`: position
- `s`: distance along the surface from the stagnation point (the wake continues from the bottom side)
- `ue`: speed at the edge of the boundary layer / freestream speed
- `dstar`, `theta`: displacement and momentum thickness
- `h`: kinematic shape parameter (above about 4 in laminar flow or 2.5 to 3 in turbulent flow, separation is near)
- `cf`: skin friction coefficient, based on the freestream; negative where the flow is separated
- `n`: amplification exponent of the free transition model, `NaN` where the flow is turbulent
"""
function boundary_layer(sol::Solver)
    layer, flow = need_layer(sol)
    profile(title, nodes) = begin
        rows = [node_values(layer, flow, i) for i in nodes]
        names = (:x, :y, :s, :ue, :dstar, :theta, :h, :cf, :n)
        Profile(title * doubt(sol), NamedTuple{names}(map(name -> getproperty.(rows, name), names)))
    end
    return LayerProfiles(profile("Top side", side(layer, 1)), profile("Bottom side", side(layer, 2)), profile("Wake", wake_nodes(layer)))
end

"The boundary layer of the last point, and the conditions of the flow."
function need_layer((; point)::Solver)
    layer = point === nothing ? nothing : point.layer
    layer === nothing && throw(ArgumentError("there is no boundary layer: the last point was not viscous, or none has been solved"))
    return layer, point.flow
end

"The boundary layer at a node. `s` is the distance from the stagnation point."
function node_values(layer::Layer{T}, flow, i) where {T}
    q = layer.states[i]
    b = station(regime(layer, i), flow, q, distance(layer, i), layer.dead_air[i])
    z = i <= length(layer.panels) ? nodes(layer.panels)[i] : layer.wake[i-length(layer.panels)]
    return (; x = real(z), y = imag(z), s = b.x, ue = b.u, dstar = q.δ, theta = q.θ,
            h = kinematic_shape(q.δ / q.θ, b.m), cf = b.density * b.u^2 * b.cf, n = regime(layer, i) isa Laminar ? q.shear : T(NaN))
end

"For titles: says so if the last point is not a solution."
doubt(sol) = need_point(sol).result.converged ? "" : ", NOT CONVERGED"

"""
    pressures(sol) -> (; x, y, cp, cp_inviscid)

Panel nodes and pressure coefficients on the airfoil for the last point solved, from the trailing edge over the
top, around the nose and back along the bottom.
"""
function pressures(sol::Solver)
    (; flow, speeds, inviscid) = need_point(sol)
    x, y = reim(nodes(sol.panels))
    cp(q) = pressure.(flow.mach, q[eachindex(x)])
    return Profile("Surface of $(sol.airfoil.name)" * doubt(sol), (; x, y, cp = cp(speeds), cp_inviscid = cp(inviscid)))
end

# Writes the whole text first, so that an error cannot leave a damaged file behind.
function save(write_text, path, force)
    text = sprint(write_text)
    ispath(path) && !force && throw(ArgumentError("$path exists already: use `force = true` to overwrite it"))
    write(path, text)
    return path
end

"Fortran's `Fw.d`. A number too wide for its column is kept, with a space before it, instead of becoming asterisks."
function fixed(x, width, digits)
    s = @sprintf("%*.*f", width, digits, x)
    return length(s) > width ? " " * s : s
end

"Fortran's `G15.7`: seven significant digits, with an exponent only for very large and small numbers."
function general(x)
    mantissa, exponent = split(@sprintf("%.6e", x), 'e')
    e = x == 0 ? 0 : parse(Int, exponent) + 1
    x == 0 && return "   0.000000    "
    0 <= e <= 7 && return fixed(x, 11, 7 - e) * "    "
    digits = replace(mantissa, "." => "", "-" => "")
    return lpad((x < 0 ? "-0." : "0.") * digits * @sprintf("E%+03d", e), 15)
end

"""
    save_airfoil(path, airfoil; force = false)
    save_airfoil(path, sol; force = false)

Write the coordinates of an airfoil, or the panel nodes of a solver, with the name on the first line and seven
significant digits. [`read_airfoil`](@ref) and XFOIL can read the file. An existing file is only overwritten with
`force = true`. Instead of a path, all `save_` functions also take an open stream.
"""
save_airfoil(path::AbstractString, shape; force = false) = save(io -> save_airfoil(io, shape), path, force)
save_airfoil(io::IO, a::Airfoil) = write_coordinates(io, a.name, a.x, a.y)
save_airfoil(io::IO, sol::Solver) = write_coordinates(io, sol.airfoil.name, reim(nodes(sol.panels))...)

function write_coordinates(io, name, x, y)
    name = join(split(name), " ")
    length(leading_numbers(Float64, name)) >= 2 && throw(ArgumentError("the name \"$name\" would be read as coordinates: choose another"))
    isempty(name) || println(io, name)
    for i in eachindex(x, y)
        println(io, " ", general(x[i]), general(y[i]))
    end
end

"""
    save_polar(path, sol, points; force = false)

Write the converged points of a sweep as an XFOIL polar file. The header describes the last point solved with
`sol`, so save a sweep before changing the settings and solving again.

    save_polar("e387.pol", sol, polar!(sol, -4:0.5:12))

"""
save_polar(path::AbstractString, sol, points; force = false) = save(io -> save_polar(io, sol, points), path, force)

function save_polar(io::IO, sol::Solver, points)
    need_point(sol)
    s = sol.applied
    points = filter(r -> r.converged, collect(points))
    all(r -> matches_header(r, s), points) ||
        throw(ArgumentError("these points were solved at another Reynolds or Mach number than the last point of the solver"))
    law = ("fixed", "~ 1/sqrt(CL)", "~ 1/CL")
    mach_type = s.mach_type == 2 ? 2 : 1        # 3 is fixed, too, although XFOIL writes the law of the Reynolds number
    blank = "  "
    println(io, blank, "\n", " "^7, "JLXFoil", " "^10, "Version ", something(pkgversion(@__MODULE__), "unknown"))
    println(io, blank, "\n Calculated polar for: ", join(split(sol.airfoil.name), " "), "\n", blank)
    println(io, " ", s.re_type, " ", mach_type, rpad(" Reynolds number " * law[s.re_type], 29), rpad("   Mach number " * law[mach_type], 29))
    println(io, blank, "\n xtrf = ", fixed(s.xtrip[1], 7, 3), " (top)    ", fixed(s.xtrip[2], 9, 3), " (bottom)  ")
    println(io, " Mach = ", fixed(s.mach, 7, 3), "     Re = ", fixed(s.reynolds / 1.0e6, 9, 3), " e 6     Ncrit = ", fixed(s.ncrit, 7, 3), "\n", blank)
    println(io, "   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr")
    println(io, "  ------ -------- --------- --------- -------- -------- --------")
    for r in points
        xtr = isnan(r.xtr_top) ? (0.0, 0.0) : (r.xtr_top, r.xtr_bottom)
        println(io, " ", fixed(r.alpha, 7, 3), fixed(r.cl, 9, 4), fixed(r.cd, 10, 5), fixed(r.cd_pressure, 10, 5), fixed(r.cm, 9, 4),
                fixed(xtr[1], 9, 4), fixed(xtr[2], 9, 4))
    end
end

"True if a point's Mach and Reynolds numbers follow from the settings."
function matches_header(r::Result, s::Settings)
    follows(reference, power) = iszero(reference) ? reference : reference / max(r.cl, 0)^power
    fits(value, reference, power) = isapprox(value, follows(reference, power); rtol = 1e-2, atol = 1e-6)
    return fits(r.reynolds, s.viscous ? s.reynolds : 0, (0, 0.5, 1)[s.re_type]) && fits(r.mach, s.mach, s.mach_type == 2 ? 0.5 : 0)
end

warn_unconverged(sol) = need_point(sol).result.converged || @warn "The last point did not converge, so the file does not hold a solution."

"""
    save_boundary_layer(path, sol; force = false)

Write the boundary layer of the last viscous point: arc length from the trailing edge over the top, position, edge
speed (negative on the bottom), thicknesses, friction and shape parameter, then the same for the wake.
"""
save_boundary_layer(path::AbstractString, sol; force = false) = save(io -> save_boundary_layer(io, sol), path, force)

function save_boundary_layer(io::IO, sol::Solver)
    layer, flow = need_layer(sol)
    warn_unconverged(sol)
    bottom = side(layer, 2)
    println(io, "#    s        x        y     Ue/Vinf    Dstar     Theta      Cf       H")
    for i in eachindex(layer.states)
        (; x, y, ue, dstar, theta, cf, h) = node_values(layer, flow, i)
        println(io, " ", fixed(layer.s[i], 9, 5), fixed(x, 9, 5), fixed(y, 9, 5), fixed(i in bottom ? -ue : ue, 9, 5),
                fixed(dstar, 10, 6), fixed(theta, 10, 6), fixed(cf, 10, 6), fixed(h, 10, 3))
    end
end

"""
    save_pressures(path, sol; force = false)

Write x and the pressure coefficient of the last point along the airfoil.
"""
save_pressures(path::AbstractString, sol; force = false) = save(io -> save_pressures(io, sol), path, force)

function save_pressures(io::IO, sol::Solver)
    c = pressures(sol)
    warn_unconverged(sol)
    println(io, "#      x          Cp  ")
    for i in eachindex(c.x)
        println(io, " ", fixed(c.x[i], 11, 5), fixed(c.cp[i], 11, 5))
    end
end
