# SPDX-License-Identifier: GPL-2.0-or-later
# Boundary layer results, files and terminal display.
lines_of(f, args...) = split(sprint(f, args...), "\n")
terminal(x; size = (24, 100)) = sprint((io, x) -> show(io, MIME("text/plain"), x), x; context = (:limit => true, :displaysize => size))

@testset "boundary layer" begin
    sol = Solver(naca_airfoil(2412); reynolds = 1e6)
    @test_throws ArgumentError boundary_layer(sol)
    r = solve_alpha!(sol, 4)
    l = boundary_layer(sol)
    for p in (l.top, l.bottom, l.wake)
        @test issorted(p.s) && allunique(p.s) && all(>(0), p.ue) && all(>(0), p.dstar) && all(>(0), p.theta)
        @test all(isfinite, p.h) && allequal(length(getproperty(p, k)) for k in propertynames(p))
    end
    @test length(l.top.x) + length(l.bottom.x) == 160
    @test l.top.x[end] ≈ l.bottom.x[end] ≈ 1 && l.wake.x[end] > 1.9
    @test all(iszero, l.wake.cf)
    # in the file the speed is negative on the bottom only
    file = [parse.(Float64, split(line)) for line in split(sprint(save_boundary_layer, sol), '\n')[2:end-1]]
    @test all(<(1e-5), abs.([row[4] for row in file] - [reverse(l.top.ue); -l.bottom.ue; l.wake.ue]))
    # turbulent behind transition, and N has just reached Ncrit there
    laminar = l.top.x[.!isnan.(l.top.n)]
    @test maximum(laminar[20:end]) <= r.xtr_top + 1e-6 < l.top.x[findfirst(isnan, l.top.n)] + 1e-6
    @test 6 < maximum(filter(!isnan, l.top.n)) <= 9
    # drag from the wake by the Squire-Young formula, as XFOIL computes it
    w = l.wake
    @test 2 * w.theta[end] * w.ue[end]^((5 + w.dstar[end] / w.theta[end]) / 2) ≈ r.cd rtol = 1e-6
    # friction drag: Cf along the surface
    solve_alpha!(sol, 4)
    @test r.cd - r.cd_pressure ≈ sum(sum((p.cf[2:end] + p.cf[1:end-1]) .* diff(p.x)) / 2 for p in (l.top, l.bottom)) rtol = 0.03
    solve_alpha!(set_reynolds!(sol, 0), 4)
    @test_throws ArgumentError boundary_layer(sol)
end

@testset "files" begin
    dir = mktempdir()
    foil = naca_airfoil(4415)
    path = joinpath(dir, "a.dat")
    @test save_airfoil(path, foil) == path
    back = read_airfoil(path)
    @test back.name == foil.name && maximum(abs, back.x - foil.x) < 1e-7 && maximum(abs, back.y - foil.y) < 1e-7
    before = read(path, String)
    @test_throws ArgumentError save_airfoil(path, naca_airfoil(12))
    @test read(path, String) == before          # nothing was overwritten
    save_airfoil(path, naca_airfoil(12); force = true)
    @test read_airfoil(path).name == "NACA 0012"
    @test read_airfoil(IOBuffer(sprint(save_airfoil, Airfoil("", foil.x, foil.y)))).name == ""
    @test_throws ArgumentError sprint(save_airfoil, Airfoil("0012 64", foil.x, foil.y))
    @test read_airfoil(IOBuffer(sprint(save_airfoil, Airfoil("two\nlines", foil.x, foil.y)))).name == "two lines"
    big = Airfoil("mm", 12345 .* foil.x, 12345 .* foil.y)
    @test read_airfoil(IOBuffer(sprint(save_airfoil, big))).x ≈ big.x rtol = 1e-6

    sol = Solver(foil; reynolds = 1e6)
    @test_throws ArgumentError sprint(save_polar, sol, [])
    @test_throws ArgumentError sprint(save_boundary_layer, sol)
    # an error leaves an existing file alone, even with force
    @test_throws ArgumentError save_boundary_layer(path, sol; force = true)
    @test read_airfoil(path).name == "NACA 0012"
    points = polar!(sol, 0:4:20; iterations = 8)
    @test !all(r -> r.converged, points)
    rows(sol, points) = filter(l -> occursin(r"^ +-?\d+\.\d{3} ", l), lines_of(save_polar, sol, points))
    @test length(rows(sol, points)) == count(r -> r.converged, points)
    @test maximum(abs, parse.(Float64, split(rows(sol, points)[1])) - [points[1].alpha, points[1].cl, points[1].cd, points[1].cd_pressure, points[1].cm, points[1].xtr_top, points[1].xtr_bottom]) < 6e-5
    # a header that does not belong to the points
    set_reynolds!(sol, 2e6)
    @test length(rows(sol, points)) > 0         # still the conditions of the last point solved
    solve_alpha!(sol, 0)
    @test_throws ArgumentError sprint(save_polar, sol, points)

    # the header names the laws that were used: with `mach_type = 3` the Mach number is fixed
    laws = Solver(naca_airfoil(2412); reynolds = 1e6, mach = 0.2, re_type = 3, mach_type = 3)
    lifting = cl_polar!(laws, (0.4, 0.6))
    @test any(l -> startswith(l, " 3 1 Reynolds number ~ 1/CL") && occursin("Mach number fixed", l), lines_of(save_polar, laws, lifting))
    for alpha in (-4, 4)        # with and without lift
        other = solve_alpha!(Solver(naca_airfoil(2412); reynolds = 1e6, mach = 0.2), alpha)
        @test other.converged
        @test_throws ArgumentError sprint(save_polar, laws, [other])
    end
    for kw in ((; re_type = 2, mach_type = 2, mach = 0.2), (; re_type = 3), (; mach = 0.3))
        s = Solver(foil; reynolds = 1e6, kw...)
        pts = polar!(s, 1:6)
        @test length(rows(s, pts)) == count(r -> r.converged, pts) > 2
    end
    inviscid = Solver(foil)
    @test length(rows(inviscid, polar!(inviscid, 0:2))) == 3
end

@testset "terminal" begin
    sol = Solver(naca_airfoil(2412); reynolds = 1e6)
    point = solve_alpha!(sol, 4)
    points = polar!(restart!(sol), 0:0.5:10)
    failed = polar!(sol, 11:12; iterations = 1)
    cl_points = polar!(Solver(naca_airfoil(2412); reynolds = 1e6, re_type = 2), 2:3)
    for size in ((24, 80), (24, 100), (60, 200), (5, 30)), x in (sol.airfoil, sol, sol.settings, point, points, failed, points[1:0], pressures(sol), boundary_layer(sol))
        text = terminal(x; size)
        @test maximum(length, split(text, "\n")) <= max(size[2], 80) && !endswith(text, "\n")
        @test count('\n', text) + 1 <= max(size[1] - 2, 29)      # room for the prompt
        @test length(repr(x)) < 3000
    end
    @test count('\n', sprint(show, MIME("text/plain"), points)) == 1 + 1 + length(points)     # complete without a limit
    @test occursin("2 not converged", terminal(failed)) && occursin("NO", terminal(failed)) && !occursin("converged", terminal(points[1:3]))
    @test occursin("Mach 0", terminal(points)) && occursin(r"alpha.* Re"m, terminal(cl_points))
    inviscid = Solver(naca_airfoil(2412))
    @test occursin("inviscid", terminal(polar!(inviscid, 0:2))) && !occursin("CD", terminal(polar!(inviscid, 0:2)))
    @test repr(point) == "alpha 4.0°  CL 0.7146  CD 0.00693  Cm -0.0573  xtr 0.398/1.0"
    # numbers that are not a solution are marked
    @test !solve_alpha!(sol, 14; iterations = 1).converged
    @test all(x -> occursin("NOT CONVERGED", terminal(x)), (pressures(sol), boundary_layer(sol)))
    @test_logs (:warn, r"did not converge") sprint(save_boundary_layer, sol)
    @test_logs (:warn, r"did not converge") sprint(save_pressures, sol)
    solve_alpha!(restart!(sol), 4)
    restart!(sol)
    @test !any(x -> occursin("NOT CONVERGED", terminal(x)), (pressures(sol), boundary_layer(sol)))
    @test_logs sprint(save_boundary_layer, sol)
    p = pressures(sol)
    @test propertynames(p) == (:x, :y, :cp, :cp_inviscid) && JLXFoil.Tables.istable(p) && JLXFoil.Tables.columntable(p).cp == p.cp
end

# the message says what to do
@testset "explore without Makie" begin
    @test Base.get_extension(JLXFoil, :JLXFoilMakieExt) === nothing
    @test_throws "using GLMakie" explore(naca_airfoil(2412))
end
