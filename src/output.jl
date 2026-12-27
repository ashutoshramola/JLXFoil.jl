# SPDX-License-Identifier: GPL-2.0-or-later
# Boundary layer results, and files in XFOIL's formats.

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
    need_layer(sol)
    bl = sol.bl
    top = layer_profile(sol, "Top side", 1, 2:bl.ite[1])
    bottom = layer_profile(sol, "Bottom side", 2, 2:bl.ite[2])
    wake = layer_profile(sol, "Wake", 2, bl.ite[2]+1:bl.nbl[2])
    return LayerProfiles(top, bottom, wake)
end

need_layer(sol) = sol.valid.solved && sol.valid.solved_viscous ||
    throw(ArgumentError("there is no boundary layer: the last point was not viscous, or none has been solved"))

function layer_profile(sol::Solver{T}, title, side, stations) where {T}
    bl, p = sol.bl, sol.panels
    rows = map(stations) do i
        ue, dstar, theta, h, cf = layer_values(sol, bl.ue[i, side], i, side)
        n = i < bl.itran[side] ? bl.ctau[i, side] : T(NaN)
        node = bl.ipan[i, side]
        (; x = p.x[node], y = p.y[node], s = bl.xi[i, side], ue, dstar, theta, h, cf, n)
    end
    names = (:x, :y, :s, :ue, :dstar, :theta, :h, :cf, :n)
    return Profile(title * doubt(sol), NamedTuple{names}(map(name -> T[r[name] for r in rows], names)))
end

"Compressible edge speed, thicknesses, kinematic shape parameter and friction at a station with panel speed `q`."
function layer_values(sol::Solver{T}, q, station, side) where {T}
    op, bl, qinf = sol.op, sol.bl, sol.settings.qinf
    gamm1 = sol.settings.gamma_gas - one(T)
    hstinv = gamm1 * (op.mach / qinf)^2 / (one(T) + T(0.5) * gamm1 * op.mach^2)
    dstar, theta = bl.dstar[station, side], bl.theta[station, side]
    cf = station > bl.ite[side] ? zero(T) : bl.tau[station, side] / (T(0.5) * qinf^2)
    h = theta == 0 ? one(T) : dstar / theta
    ue = (q / qinf) * (one(T) - op.tklam) / (one(T) - op.tklam * (q / qinf)^2)
    msq = ue * ue * hstinv / (gamm1 * (one(T) - T(0.5) * ue * ue * hstinv))
    return ue, dstar, theta, kinematic_shape(h, msq)[1], cf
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
    s = Printf.format(Printf.Format("%$width.$(digits)f"), x)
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
Fortran: `SAVE` (xfoil.f)
"""
save_airfoil(path::AbstractString, shape; force = false) = save(io -> save_airfoil(io, shape), path, force)
save_airfoil(io::IO, a::Airfoil) = write_coordinates(io, a.name, a.x, a.y)
save_airfoil(io::IO, sol::Solver) = write_coordinates(io, sol.airfoil.name, sol.panels.x[1:sol.panels.n], sol.panels.y[1:sol.panels.n])

function write_coordinates(io, name, x, y)
    name = join(split(name), " ")
    vals, bad = _parse_floats(Float64, name, 2)
    !bad && length(vals) == 2 && throw(ArgumentError("the name \"$name\" would be read as coordinates: choose another"))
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

Fortran: `POLWRIT` (iopol.f)
"""
save_polar(path::AbstractString, sol, points; force = false) = save(io -> save_polar(io, sol, points), path, force)

function save_polar(io::IO, sol::Solver, points)
    sol.valid.solved || throw(ArgumentError("no point has been solved yet"))
    s = sol.applied
    points = filter(r -> r.converged, collect(points))
    all(r -> matches_header(r, s), points) ||
        throw(ArgumentError("these points were solved at another Reynolds or Mach number than the last point of the solver"))
    law = ("fixed", "~ 1/sqrt(CL)", "~ 1/CL")
    blank = "  "
    println(io, blank, "\n", " "^7, "XFOIL.jl", " "^9, "Version ", something(pkgversion(@__MODULE__), "unknown"))
    println(io, blank, "\n Calculated polar for: ", join(split(sol.airfoil.name), " "), "\n", blank)
    println(io, " ", s.re_type, " ", s.mach_type, rpad(" Reynolds number " * law[s.re_type], 29), rpad("   Mach number " * law[s.mach_type], 29))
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
    r.cl < 0.05 && !(s.re_type == s.mach_type == 1) && return true     # the variation with lift is capped here
    fits(value, reference, power) = isapprox(value, reference / r.cl^power; rtol = 1e-2, atol = 1e-6)
    return fits(r.reynolds, s.viscous ? s.reynolds : 0, (0, 0.5, 1)[s.re_type]) && fits(r.mach, s.mach, s.mach_type == 2 ? 0.5 : 0)
end

warn_unconverged(sol) = sol.valid.solved_converged || @warn "The last point did not converge, so the file does not hold a solution."

"""
    save_boundary_layer(path, sol; force = false)

Write the boundary layer of the last viscous point: arc length from the trailing edge over the top, position, edge
speed (negative on the bottom), thicknesses, friction and shape parameter, then the same for the wake.
Fortran: `BLDUMP` (xoper.f), command `DUMP`
"""
save_boundary_layer(path::AbstractString, sol; force = false) = save(io -> save_boundary_layer(io, sol), path, force)

function save_boundary_layer(io::IO, sol::Solver)
    need_layer(sol)
    warn_unconverged(sol)
    p, bl, inv = sol.panels, sol.bl, sol.inviscid
    println(io, "#    s        x        y     Ue/Vinf    Dstar     Theta      Cf       H")
    for i in 1:p.n+p.nw
        side = i <= inv.i_stag ? 1 : 2
        station = side == 1 ? bl.ite[1] - i + 1 : bl.ite[2] + i - p.n
        q = i <= p.n ? inv.gamma[i] : bl.ue[station, side]
        ue, dstar, theta, h, cf = layer_values(sol, q, station, side)
        println(io, " ", fixed(p.s[i], 9, 5), fixed(p.x[i], 9, 5), fixed(p.y[i], 9, 5), fixed(ue, 9, 5),
                fixed(dstar, 10, 6), fixed(theta, 10, 6), fixed(cf, 10, 6), fixed(h, 10, 3))
    end
end

"""
    save_pressures(path, sol; force = false)

Write x and the pressure coefficient of the last point along the airfoil. Fortran: `CPDUMP` (xoper.f), command `CPWR`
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
