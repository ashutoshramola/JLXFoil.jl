# SPDX-License-Identifier: GPL-2.0-or-later
# Boundary layer results, files and terminal display. Needs no Fortran.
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
@test propertynames(p) == (:x, :y, :cp, :cp_inviscid) && XFoil.Tables.istable(p) && XFoil.Tables.columntable(p).cp == p.cp
end

"Files written by both programs from the same state must be the same text, and the Fortran must be able to read ours."
function test_files(l)
    dir = mktempdir()
    fortran_file(f) = cd(dir) do
        rm("f.txt"; force = true); f("f.txt"); map(rstrip, readlines("f.txt"))
    end
    julia_lines(f, args...) = map(rstrip, lines_of(f, args...)[1:end-1])
    strings(call_name, args, texts) = GC.@preserve args texts FortranRef.rawcall(Cvoid, FortranRef.dlsym(l.handle, call_name), map(a -> Ptr{Cvoid}(pointer(a)), args)..., map(t -> Ptr{Cvoid}(length(t)), texts)...)
    b(x) = FortranRef.box(l, x)
    for (des, alpha, kw) in ((4415, 5.0, (;)), (2412, -3.0, (; mach = 0.4)), (12, 0.0, (; xtrip = (0.2, 0.3))), (23012, 14.0, (; reynolds = 3e5)))
        s = settings(; kw...)
        fortran_point!(l, s, des, alpha; iterations = 20)
        foil = X.naca_airfoil(des)
        sol = X.Solver(foil, s)
        FortranRef.pull!(sol, l)
        sol.valid.solved = sol.valid.solved_viscous = sol.valid.solved_converged = true
        @test fortran_file(f -> FortranRef.callstring(l, :BLDUMP, f)) == julia_lines(X.save_boundary_layer, sol)
        @test fortran_file(f -> FortranRef.callstring(l, :CPDUMP, f)) == julia_lines(X.save_pressures, sol)
        name = Vector{UInt8}("f.txt")
        @test fortran_file(_ -> strings(:save_, (b(1), name), (name,))) == julia_lines(X.save_airfoil, sol)
    end
    l[:NW] = 0
    for kw in ((; mach = 0.2), (; re_type = 2, mach_type = 2, mach = 0.1, xtrip = (0.1, 0.55)), (; re_type = 3, ncrit = 5), (; reynolds = 0, viscous = false))
        s = settings(; kw...)
        sol = X.Solver(X.naca_airfoil(2412), s)
        points = filter(r -> r.converged, X.polar!(sol, 2:9))
        n = length(points)
        @test n > 5
        cpol, sides = zeros(n, 14), zeros(n, 2, 2)
        for (i, r) in enumerate(points)
            cpol[i, [1, 2, 3, 4, 7]] = [r.alpha, r.cl, r.cd, r.cm, r.cd_pressure]
            sides[i, :, 2] = s.viscous ? [r.xtr_top, r.xtr_bottom] : [0, 0]
        end
        file, name, code = Vector{UInt8}.(("f.txt", "NACA 2412", "XFOIL"))
        reference = fortran_file() do _
            strings(:polwrit_, (b(3), file, b(0), b(true), b(n), b(1), b(n), cpol, Int32[1, 2, 3, 7, 4, zeros(9)...], b(5), b(s.reynolds), b(s.mach), b(s.ncrit), collect(s.xtrip),
                                b(0.0), b(0.0), name, b(s.re_type), b(s.mach_type), b(2), b(1), sides, Int32[2, 0], b(1), code, b(6.97), b(false)), (file, name, code))
        end
        ours = julia_lines(X.save_polar, sol, points)
        @test length(ours) == length(reference) == n + 12 && [i for i in eachindex(ours) if ours[i] != reference[i]] == [2]    # program name
        # the Fortran reads the polar back
        save_polar(joinpath(dir, "j.txt"), sol, points; force = true)
        back, back_sides, count, bad = zeros(50, 14), zeros(50, 2, 2), Int32[0], Int32[0]
        header = [zeros(1) for _ in 1:3]; trips = zeros(2); types = [Int32[0], Int32[0]]; name, code = fill(UInt8(' '), 40), fill(UInt8(' '), 40)
        file = Vector{UInt8}("j.txt")
        cd(dir) do
            strings(:polread_, (b(3), file, bad, b(50), count, back, header..., trips, [0.0], [0.0], name, types..., b(2), Int32[1], back_sides, code, [0.0]), (file, name, code))
        end
        @test bad[1] == 0 && count[1] == n && strip(String(name)) == "NACA 2412" && strip(String(code)) == "XFOIL.jl"
        @test back[1:n, [1, 2, 3, 4, 7]] ≈ cpol[:, [1, 2, 3, 4, 7]] atol = 1e-3
        @test [header[1][1], header[2][1], header[3][1]] ≈ [s.reynolds, s.mach, s.ncrit] && trips ≈ collect(s.xtrip) && only.(types) == [s.re_type, s.mach_type]
    end
    # and the airfoil
    path = joinpath(dir, "foil.dat")
    foil = X.naca_airfoil(4415)
    X.save_airfoil(path, foil)
    FortranRef.loadfile(l, path)
    @test l[:NB] == length(foil.x) && maximum(abs, l[:XB][1:length(foil.x)] - foil.x) < 1e-7
end
