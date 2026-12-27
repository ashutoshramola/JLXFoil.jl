# SPDX-License-Identifier: GPL-2.0-or-later
# Flows whose solution is known without any airfoil program.

# ---- Potential flow: the Kármán–Trefftz airfoil ----

"""
The image of a circle through `1` with the given `center`, under a map that makes the trailing edge angle `angle` (radians).
The flow around the circle is known in closed form, so the flow around the airfoil is, too.
"""
struct KarmanTrefftz
    center::ComplexF64
    n::Float64
    scale::Float64      # to unit chord
    origin::ComplexF64
end
function KarmanTrefftz(center, angle)
    raw = KarmanTrefftz(center, 2 - angle / π, 1.0, 0.0)
    z = [airfoil_point(raw, t) for t in range(0, 2π; length = 100_001)]
    left, right = extrema(real, z)
    return KarmanTrefftz(center, raw.n, 1 / (right - left), left)
end
radius(k) = abs(1 - k.center)
circle(k, t) = k.center + radius(k) * cis(t + angle(1 - k.center))      # t = 0 is the trailing edge
map_point(k, ζ) = (a = (ζ + 1)^k.n; b = (ζ - 1)^k.n; k.scale * (k.n * (a + b) / (a - b) - k.origin))
airfoil_point(k, t) = t in (0, 2π) ? complex(k.scale * (k.n - k.origin)) : map_point(k, circle(k, t))
map_slope(k, ζ) = 4 * k.scale * k.n^2 * (ζ + 1)^(k.n - 1) * (ζ - 1)^(k.n - 1) / ((ζ + 1)^k.n - (ζ - 1)^k.n)^2

circulation(k, α) = 4π * radius(k) * sin(α - angle(1 - k.center))
exact_lift(k, α) = 2 * circulation(k, α) * k.scale
"Pressure coefficient at the point `t` of the circle."
function exact_pressure(k, α, t)
    away = circle(k, t) - k.center
    w = cis(-α) - cis(α) * radius(k)^2 / away^2 + im * circulation(k, α) / (2π * away)
    return 1 - abs2(w / (map_slope(k, circle(k, t)) / k.scale))
end

"Points of the airfoil, close together at the trailing edge."
function contour_points(k, count)
    t = [π * (1 - cos(π * i / count)) for i in 0:count]      # close together at the trailing edge
    return t, airfoil_point.(Ref(k), t)
end

"Errors in lift and pressure for several numbers of panels."
function potential_flow(k; α = 4.0, panels = (80, 160, 320))
    t, z = contour_points(k, 400)
    foil = Airfoil("Kármán–Trefftz", real.(z), imag.(z))
    fine = range(0, 2π; length = 200_001)
    fine_z = airfoil_point.(Ref(k), fine)
    return map(panels) do npanel
        sol = Solver(foil; npanel)
        r = solve_alpha!(sol, α)
        (; x, y, cp) = pressures(sol)
        errors = map(2:length(x)-1) do i
            nearest = argmin(j -> abs2(fine_z[j] - complex(x[i], y[i])), eachindex(fine))
            cp[i] - exact_pressure(k, deg2rad(α), fine[nearest])
        end
        (; npanel, cl = r.cl, exact = exact_lift(k, deg2rad(α)), cl_error = abs(r.cl - exact_lift(k, deg2rad(α))),
           cp_error = sqrt(sum(abs2, errors) / length(errors)))
    end
end

# ---- Laminar boundary layers: the Falkner–Skan flows ----

"""
Exact boundary layer for an outer flow `u = x^m`, from the similarity equation f''' + (m+1)/2 f f'' + m (1 - f'^2) = 0.
Returns θ√Re/x, H = δ*/θ and cf √Re.
"""
function falkner_skan(m; ymax = 12.0, steps = 6000)
    slope((f, u, s, d, t)) = SVector(u, s, -(m + 1) / 2 * f * s - m * (1 - u^2), 1 - u, u * (1 - u))
    h = ymax / steps
    function profile(wall_shear)
        y = SVector(0.0, 0.0, wall_shear, 0.0, 0.0)
        for _ in 1:steps
            a = slope(y); b = slope(y + h / 2 * a); c = slope(y + h / 2 * b); d = slope(y + h * c)
            y += h / 6 * (a + 2b + 2c + d)
            y[2] > 1 + 1e-9 && return y, true        # too much shear
            y[3] < 0 && return y, false
        end
        return y, y[2] > 1
    end
    low, high = 0.0, 2.0
    for _ in 1:60
        middle = (low + high) / 2
        profile(middle)[2] ? (high = middle) : (low = middle)
    end
    y, _ = profile(low)
    return (; θ = y[5], H = y[4] / y[5], cf = 2low)
end

"The state at `x` for a given speed `u`, starting from the guess `q`."
function state_at(link, flow, q, x, u)
    for _ in 1:50
        y, slopes = JLXFoil.linearize(p -> JLXFoil.equations(link, flow, JLXFoil.LayerState(promote(p..., u)...), x, 0.0)[1], SVector(q.shear, q.θ, q.δ))
        step = -(slopes \ y)
        size = max(abs(step[2] / q.θ), abs(step[3] / q.δ))
        limited = step * min(1, 0.3 / size)
        q = JLXFoil.LayerState(q.shear + limited[1], q.θ + limited[2], q.δ + limited[3], u)
        size < 1e-12 && break
    end
    return q
end

still_air(reynolds) = JLXFoil.Conditions(Settings{Float64}(; reynolds, ncrit = 1e6), 0.0, reynolds)

"March XFOIL's laminar equations along `u = x^m`, far enough to forget the start."
function similar_layer(m; reynolds = 1e6)
    exact, flow = falkner_skan(m), still_air(reynolds)
    laminar = JLXFoil.Laminar()
    u(x) = x^m
    θ(x) = exact.θ * sqrt(x / u(x) / reynolds)
    x = 1e-4
    q = JLXFoil.LayerState(0.0, θ(x), exact.H * θ(x), u(x))
    while x < 1
        before, q0 = JLXFoil.station(laminar, flow, q, x, 0.0), q
        x = min(1.02x, 1.0)
        q = state_at(JLXFoil.Continues(laminar, before), flow, q0, x, u(x))
    end
    s = JLXFoil.station(laminar, flow, q, 1.0, 0.0)
    return exact, (; θ = s.θ * sqrt(reynolds), H = s.h, cf = s.cf * sqrt(reynolds))
end

# ---- Turbulent flat plate ----

"Friction on a smooth flat plate, by the formula of Kármán and Schoenherr."
plate_friction(rt) = 1 / (17.08 * log10(rt)^2 + 25.11 * log10(rt) + 6.012)

"March the turbulent equations along a flat plate and note the friction at some values of Re_θ."
function flat_plate(wanted = (1e3, 3e3, 1e4, 3e4))
    flow, turbulent = still_air(1e7), JLXFoil.Turbulent()
    x, θ = 0.01, 3e-5
    first_guess = JLXFoil.station(turbulent, flow, 0.05, θ, 1.5θ, 1.0, x)
    q = JLXFoil.LayerState(first_guess.equilibrium, θ, 1.5θ, 1.0)
    found, previous = [], JLXFoil.station(turbulent, flow, q, x, 0.0)
    while length(found) < length(wanted) && x < 100
        x *= 1.02
        q = state_at(JLXFoil.Continues(turbulent, previous), flow, q, x, 1.0)
        s = JLXFoil.station(turbulent, flow, q, x, 0.0)
        next = wanted[length(found)+1]
        if s.rt >= next
            at(p, r) = p + (r - p) * (log(next / previous.rt) / log(s.rt / previous.rt))
            push!(found, (; rt = next, cf = at(previous.cf, s.cf), H = at(previous.h, s.h), formula = plate_friction(next)))
        end
        previous = s
    end
    return found
end

"The same viscous point with more and more panels."
function refinement(; panels = (80, 120, 160, 240, 320), foil = naca_airfoil(2412), α = 4.0)
    return map(npanel -> (; npanel, result = solve_alpha!(Solver(foil; reynolds = 1e6, npanel), α)), panels)
end
