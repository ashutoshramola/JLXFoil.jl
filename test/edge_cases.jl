# SPDX-License-Identifier: GPL-2.0-or-later
# What a user gets for unusual input.
const FOIL = naca_airfoil(2412)
viscous(; kw...) = Solver(FOIL; reynolds = 1e6, kw...)
same(a, b; atol = 1e-9) = a.converged && b.converged && isapprox(a.cl, b.cl; atol) && isapprox(a.cd, b.cd; atol)

@testset "settings without meaning are refused" begin
    for kw in ((; mach = 1.2), (; mach = 1), (; mach = -0.1), (; mach = NaN), (; reynolds = -5), (; reynolds = NaN), (; reynolds = Inf), (; ncrit = -3), (; xtrip = (-1, 1)),
               (; re_type = 7), (; mach_type = 0), (; amplification_model = 5), (; wake_length = 0), (; wake_length = 1e-6), (; npanel = 1), (; npanel = 9), (; max_iterations = 0), (; viscous = true, reynolds = 0))
        @test_throws ArgumentError Solver(FOIL; merge((; reynolds = 1e6), kw)...)
    end
    @test_throws MethodError Solver(FOIL; reynold = 1e6)
    sol = viscous()
    sol.settings.mach = 2
    @test_throws ArgumentError solve_alpha!(sol, 2)
    @test_throws ArgumentError set_mach!(sol, 1.2)
    @test_throws ArgumentError set_reynolds!(sol, -1)
end

@testset "requests without meaning are refused" begin
    sol = viscous()
    for x in (NaN, Inf, -Inf)
        @test_throws ArgumentError solve_alpha!(sol, x)
        @test_throws ArgumentError solve_cl!(sol, x)
        @test_throws ArgumentError polar!(sol, [0, x])
    end
    @test_throws ArgumentError solve_alpha!(sol, 2; iterations = 0)
    @test_throws ArgumentError polar!(sol, 0:2; max_failures = 0)
    @test_throws ArgumentError pressures(sol)
    @test_throws ArgumentError iterate!(sol)
    @test isempty(polar!(sol, Float64[]))
    # an iterator that can be read only once
    count = Ref(0)
    @test [r.alpha for r in polar!(Solver(FOIL), (count[] += 1 for _ in 1:3))] ≈ 1:3
    @test length(cl_polar!(Solver(FOIL), Iterators.Stateful([0.1, 0.2]))) == 2
    @test length(polar!(viscous(), Iterators.countfrom(0); iterations = 1, max_failures = 2)) == 2
    @test solve_alpha!(sol, 2).converged    # and the solver still works
end

@testset "shapes" begin
    x, y = FOIL.x, FOIL.y
    good = solve_alpha!(viscous(), 4)
    @test same(solve_alpha!(Solver(Airfoil("clockwise", reverse(x), reverse(y)); reynolds = 1e6), 4), good)
    @test same(solve_alpha!(Solver(Airfoil("doubled point", [x[1:50]; x[50:end]], [y[1:50]; y[50:end]]); reynolds = 1e6), 4), good; atol = 1e-3)
    @test_throws ArgumentError Airfoil("lengths", x[1:end-1], y)
    @test_throws ArgumentError Airfoil("NaN", [NaN; x[2:end]], y)
    for bad in (Airfoil("none", Float64[], Float64[]), Airfoil("two points", [1, 0], [0, 1]), Airfoil("one place", ones(50), zeros(50)), Airfoil("half", x[1:120], y[1:120]),
                Airfoil("tripled", [x[1:50]; x[50]; x[50:end]], [y[1:50]; y[50]; y[50:end]]), naca_airfoil(2400), naca_airfoil(22000))
        @test_throws ArgumentError Solver(bad)
    end
    for d in (0, -2412, 23112, 30012, 123456)
        @test_throws ArgumentError naca_airfoil(d)
    end
    big = Airfoil("percent", 100 .* x .+ 3, 100 .* y .- 1)
    @test_logs (:warn, r"chord") Solver(big)
    @test same(solve_alpha!(Solver(unit_chord(big); reynolds = 1e6), 4), good; atol = 1e-3)
    # the chord counts, not its horizontal extent
    for t in (0.5, pi / 2)
        inclined = Airfoil("inclined", 3(cos(t) * x - sin(t) * y), 3(sin(t) * x + cos(t) * y))
        @test JLXFoil.chord(Solver(unit_chord(inclined)).panels) ≈ 1 atol = 1e-3
    end
    # three different points that rounding puts at the same place
    close = Airfoil("", Float32[1, 0.5, 0, 1e-10, 2e-10, 0.5, 1], Float32[0.01, 0.1, 0, 0, 0, -0.1, -0.01])
    @test_throws ArgumentError Solver(close)
    @test_throws ArgumentError unit_chord(close)
    @test Airfoil("integers", [1, 0, 0, 1], [0, 1, -1, 0]).x isa Vector{Float64}
    # a sharp nose with nearly all points on one side of it
    behind = range(0.0, 1.0; length = 50)
    uneven = Airfoil("", [1.0; 0.5; 0.0; behind], [0.0; 0.1; 0.0; -0.4 .* behind .* (1 .- behind)])
    @test all(npanel -> issorted(Solver(uneven; npanel).panels.outline.curve.s), (10, 20))
    # a wake of any length has different nodes
    for T in (Float64, Float32), wake_length in (1e-3, 0.05, 3), npanel in (10, 160, 400)
        sol = Solver(naca_airfoil(12; T); reynolds = 1e6, wake_length, npanel)
        steps = diff(JLXFoil.arc_lengths(JLXFoil.Wake(JLXFoil.potential_flow!(sol), zero(T), sol.settings.wake_length).nodes))
        @test sum(steps) ≈ wake_length rtol = 1e-2
        @test all(>(wake_length / 1000), steps)
    end
    for npanel in (10, 11, 15, 20, 33)      # coarse, but no crash
        @test solve_alpha!(viscous(; npanel), 2) isa Result
    end
end

@testset "files" begin
    dir = mktempdir()
    readtext(s; kw...) = (p = joinpath(dir, "a.dat"); write(p, s); read_airfoil(p; kw...))
    x, y = FOIL.x, FOIL.y
    rows(a, b) = join(("$u $v" for (u, v) in zip(a, b)), "\n")
    pts = rows(x, y)
    le = argmin(x)
    equals(a, name) = a.x == x && a.y == y && a.name == name
    @test equals(readtext(pts), "")
    @test equals(readtext("NACA 2412\n" * pts), "NACA 2412")
    @test equals(readtext("\ufeffNACA 2412\r\n" * replace(pts, "\n" => "\r\n") * "\r\n\r\n"), "NACA 2412")
    @test equals(readtext("\n# comment\n2412\n" * replace(pts, " " => ",\t")), "2412")
    @test equals(readtext("three columns\n" * replace(pts, "\n" => " 0.5\n") * " 0.5"), "three columns")
    @test equals(readtext("exponents\n" * replace(pts, r"$"m => "D0")), "exponents")
    @test equals(readtext("MSES\n-1.0 2.0 -1.5 1.5\n" * pts), "MSES")
    @test equals(readtext("clockwise\n" * rows(reverse(x), reverse(y))), "clockwise")
    @test equals(readtext("Lednicer\n $le. $(length(x) - le + 1).\n\n" * rows(x[le:-1:1], y[le:-1:1]) * "\n\n" * rows(x[le:end], y[le:end])), "Lednicer")
    # an ordinary contour whose first point could be point counts, and one with four columns
    @test readtext("4 4\n3 4.2\n2 4.3\n1 4.2\n0 4\n1 3.8\n2 3.7\n3 3.8\n4 4\n").x == [4, 3, 2, 1, 0, 1, 2, 3, 4]
    @test equals(readtext("four columns\n" * replace(pts, "\n" => " 0 0\n") * " 0 0"), "four columns")
    two = "two\n-1 2 -1 2\n" * pts * "\n999. 999.\n" * rows(x .+ 1, y)
    @test_throws ArgumentError readtext(two)
    @test equals(readtext(two; element = 1), "two")
    @test readtext(two; element = 2).x == x .+ 1
    @test_throws ArgumentError readtext(two; element = 3)
    for bad in ("", "only a name\n", "hello\nworld\n", "half a row\n" * pts * "\n0.5\n", "NaN\n1 0\n0.5 NaN\n0 0\n")
        @test_throws ArgumentError readtext(bad)
    end
end

@testset "a failure is reported, and forgotten" begin
    good = solve_alpha!(viscous(), 4)
    # no solution exists
    for r in (solve_cl!(Solver(FOIL), 8), solve_cl!(Solver(FOIL), 50), solve_cl!(viscous(), 5), solve_alpha!(viscous(), 90), solve_alpha!(viscous(), 180), solve_alpha!(viscous(), -30))
        @test !r.converged
    end
    # an earlier success at the same angle must not count
    sol = viscous()
    solve_alpha!(sol, 4)
    sol.settings.xtrip = (0.1, 0.1)
    @test !solve_alpha!(sol, 4; iterations = 1).converged
    @test iterate!(sol).converged
    solve_alpha!(sol, 8)
    @test !solve_cl!(sol, solve_alpha!(Solver(FOIL), 8).cl; iterations = 1).converged
    # nor must a point that ends in an error or is interrupted
    sol = viscous()
    solve_alpha!(sol, 4)
    sol.settings.ncrit = 4
    @test_throws ArgumentError solve_alpha!(sol, big"1e400")
    @test sprint(save_polar, sol, [good]) == sprint(save_polar, (s = viscous(); solve_alpha!(s, 4); s), [good])     # nothing has changed
    @test_throws InterruptException JLXFoil.whole(() -> (sol.layer = nothing; throw(InterruptException())), sol)
    @test_throws ArgumentError pressures(sol)
    @test same(solve_alpha!(sol, 4), solve_alpha!(viscous(; ncrit = 4), 4); atol = 1e-6)
    # a hopeless point does not spoil the next one
    sol = viscous()
    @test !solve_alpha!(sol, 90).converged
    @test same(solve_alpha!(sol, 4), good; atol = 1e-6)
    # stopping and continuing gives the uninterrupted result
    a = viscous(; re_type = 2); solve_alpha!(a, 0; iterations = 2); ra = iterate!(a; iterations = 2)
    b = viscous(; re_type = 2); rb = solve_alpha!(b, 0; iterations = 4)
    @test ra.cl == rb.cl && ra.reynolds == rb.reynolds
    @test_logs (:warn, r"pressures and forces") match_mode = :any solve_alpha!(Solver(FOIL; mach = 0.6), 12)
    @test_logs (:warn, r"cp_inviscid") match_mode = :any polar!(viscous(; mach = 0.6), 0:12)
    # close to a pole of the compressibility correction a tiny step in angle changes the lift completely
    @test !solve_cl!(Solver(FOIL; mach = 0.6), 2.35).converged
    # laws that need a positive lift
    @test !solve_alpha!(Solver(naca_airfoil(12); mach = 0.0005, mach_type = 2), -2).converged
    @test !solve_alpha!(viscous(; re_type = 2), -4).converged
    @test_logs (:warn, r"too little lift") match_mode = :any solve_alpha!(viscous(; re_type = 3), -4)
    @test_logs solve_cl!(Solver(FOIL), 10)      # no solution, so nothing to say about its speeds
    @test !solve_cl!(Solver(naca_airfoil(12); mach = 1e-8, mach_type = 2), 1e-8).converged
    # nothing depends on the point before after a restart
    @test solve_alpha!(restart!((s = viscous(); solve_alpha!(s, 14.0005); s)), 14) == solve_alpha!(viscous(), 14)
    # the Mach number must belong to the lift
    @test !solve_alpha!(Solver(FOIL; mach = 0.3, mach_type = 2), -2).converged
    r = solve_alpha!(Solver(FOIL; mach = 0.3, mach_type = 2), 4)
    @test r.converged && isapprox(r.mach * sqrt(r.cl), 0.3; atol = 1e-4)
end

@testset "changed settings take effect" begin
    for (f, v) in (:ncrit => 5, :xtrip => (0.1, 0.1), :mach => 0.3, :reynolds => 3e6, :npanel => 200, :bunching => 1.5, :wake_length => 2, :re_type => 2, :xref => 0, :te_density => 0.3)
        sol = viscous()
        solve_alpha!(sol, 4)
        setproperty!(sol.settings, f, v)
        @test same(solve_alpha!(restart!(sol), 4), solve_alpha!(viscous(; (f => v,)...), 4); atol = 1e-6)
    end
    sol = viscous(; npanel = 100)
    solve_alpha!(sol, 4)
    sol.settings.npanel = 200
    solve_alpha!(sol, 4)
    @test length(pressures(sol).x) == 200
    # the last solved pressures stay available until the next point
    sol = viscous()
    solve_alpha!(sol, 4)
    cp = pressures(sol).cp
    sol.settings.npanel = 200
    polar!(sol, Float64[])
    @test_throws ArgumentError iterate!(sol)
    @test pressures(sol).cp == cp
    sol = Solver(FOIL)
    solve_alpha!(sol, 4)
    cp = pressures(sol).cp
    set_reynolds!(sol, 1e6)
    @test pressures(sol).cp == cp
    solve_alpha!(sol, 4)
    @test pressures(sol).cp != cp == pressures(Solver(FOIL) |> s -> (solve_alpha!(s, 4); s)).cp
    @test solve_alpha!(set_reynolds!(sol, 0), 4).cd == 0
    @test solve_alpha!(Solver(FOIL, Settings{Float64}(reynolds = 1e6)), 4).cd > 0
    # solvers made from the same settings stay independent
    common = Settings{Float64}(reynolds = 1e6)
    a, b = Solver(FOIL, common), Solver(FOIL, common)
    set_mach!(a, 0.5)
    @test a.settings.mach == 0.5 && b.settings.mach == common.mach == 0
end
