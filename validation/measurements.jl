# SPDX-License-Identifier: GPL-2.0-or-later
# Wind tunnel measurements. The files in `data` name their sources. Differences here say how good the method is, and how good the
# measurements are. They do not come from the program alone.

"The rows of a data file as numbers."
rows(file) = [parse.(Float64, split(line)) for line in eachline(joinpath(@__DIR__, "data", file)) if !startswith(line, '#')]
rms(x) = sqrt(sum(abs2, x) / length(x))

"NACA 0012 with fixed transition at Re = 6e6: measured and computed lift and drag."
function ladson(; angles = (-5, 17))
    sol = Solver(naca_airfoil(12); reynolds = 6e6, mach = 0.15, xtrip = (0.05, 0.05))
    measured = sort(filter(r -> angles[1] < r[2] < angles[2], rows("naca0012_ladson.txt")); by = r -> r[2])
    return [(; grit = Int(grit), alpha, cl, cd, result = solve_alpha!(sol, alpha)) for (grit, alpha, cl, cd) in measured]
end

"Pressure on the upper surface of the NACA 0012 at Re = 2.88e6."
function gregory()
    data = rows("naca0012_gregory.txt")
    return map((0.0, 10.0, 15.0)) do alpha
        sol = Solver(naca_airfoil(12); reynolds = 2.88e6)
        r = solve_alpha!(sol, alpha)
        (; x, cp) = pressures(sol)
        front = argmin(x)
        top_x, top_cp = reverse(x[1:front]), reverse(cp[1:front])
        points = [(; x, cp, computed = between_nodes(top_x, top_cp, x)) for (a, x, cp) in data if a == alpha]
        (; alpha, result = r, points)
    end
end
function between_nodes(xs, values, x)
    i = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    return values[i] + (values[i+1] - values[i]) * (x - xs[i]) / (xs[i+1] - xs[i])
end

"Eppler 387 with laminar separation bubbles at low Reynolds numbers."
function uiuc(; angles = (-3, 7.5))
    foil = read_airfoil(joinpath(@__DIR__, "..", "test", "data", "e387.dat"))
    data = filter(r -> angles[1] < r[2] < angles[2], rows("e387_uiuc.txt"))
    return map(unique(first.(data))) do reynolds
        sol = Solver(foil; reynolds)
        (; reynolds, points = [(; alpha, cl, cd, result = solve_alpha!(sol, alpha)) for (re, alpha, cl, cd) in data if re == reynolds])
    end
end
