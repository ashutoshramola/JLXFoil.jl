# SPDX-License-Identifier: GPL-2.0-or-later
# Whole solutions: some fixed points, so that a change of the results does not go unnoticed, and what must hold for any solution.
using Logging
include("random_cases.jl")

# alpha, cl, cd, cm, transition on top and bottom. The validation compares these flows with the original XFOIL.
const REFERENCE = [
    (2412, (reynolds = 1.0e6,), solve_alpha!, 4, (4.0, 0.714588, 0.006933, -0.05732, 0.398018, 1.0)),
    (12, (reynolds = 3.0e6, mach = 0.5), solve_alpha!, 3, (3.0, 0.394267, 0.006353, 0.003486, 0.174255, 0.750862)),
    (4415, (reynolds = 3.0e6,), solve_alpha!, 12, (12.0, 1.609103, 0.017154, -0.071339, 0.052853, 1.0)),
    (23012, (reynolds = 2.0e6,), solve_cl!, 0.6, (4.346143, 0.6, 0.006799, -0.005945, 0.197056, 0.98068)),
    (2412, (reynolds = 1.0e6, xtrip = (0.1, 0.1)), solve_alpha!, 2, (2.0, 0.445775, 0.010938, -0.048773, 0.1, 0.1)),
    (:e387, (reynolds = 200000.0,), solve_alpha!, 5, (5.0, 0.941467, 0.012721, -0.078808, 0.573721, 1.0)),
    (2412, (reynolds = 1.0e6, mach = 0.2, re_type = 2, mach_type = 2), solve_cl!, 0.5, (2.246222, 0.5, 0.005596, -0.05007, 0.464495, 0.937529)),
    (3405, (reynolds = 127000.0, mach = 0.593, ncrit = 4, amplification_model = 1, npanel = 131), solve_alpha!, 3, (3.0, 0.822528, 0.012978, -0.085506, 0.516292, 1.0)),
]
@testset "reference points" begin
    e387 = read_airfoil(joinpath(@__DIR__, "data", "e387.dat"))
    for (airfoil, settings, solve, value, expected) in REFERENCE
        foil = airfoil isa Integer ? naca_airfoil(airfoil) : e387
        r = solve(Solver(foil; settings...), value)
        @test r.converged
        @test all(isapprox.((r.alpha, r.cl, r.cd, r.cm, r.xtr_top, r.xtr_bottom), expected; atol = 2e-5))
    end
end

"The result after some more iterations, so that nothing changes any more."
settled(sol) = (foreach(_ -> iterate!(sol), 1:4); iterate!(sol))

@testset "interface" begin
    sol = Solver(naca_airfoil(2412); reynolds = 1e6)
    r = solve_alpha!(sol, 4)
    @test r.converged && occursin("CL", sprint(show, r))
    @test solve_cl!(restart!(sol), 0.7).cl ≈ 0.7 atol = 1e-6
    @test length(pressures(sol).cp) == length(pressures(sol).x) == 160
    @test solve_alpha!(set_reynolds!(sol, 0), 4).cl ≈ 0.73757 atol = 1e-4
    @test solve_alpha!(set_mach!(sol, 0.3), 4).cl > 0.75
end

@testset "a given lift and the angle it leads to are the same flow" begin
    for settings in ((; reynolds = 1e6), (; reynolds = 2e6, mach = 0.4), (; reynolds = 1e6, re_type = 2, mach = 0.2, mach_type = 2))
        by_lift, by_angle = Solver(naca_airfoil(21017); settings...), Solver(naca_airfoil(21017); settings...)
        solve_cl!(by_lift, 0.95)
        a = settled(by_lift)
        solve_alpha!(by_angle, a.alpha)
        b = settled(by_angle)
        @test a.converged && b.converged
        @test a.cl ≈ 0.95 atol = 1e-8
        # the wakes may belong to angles that differ by 1e-5
        @test b.cl ≈ 0.95 atol = 1e-6
        @test a.cd ≈ b.cd atol = 1e-8
        @test a.cm ≈ b.cm atol = 1e-6
    end
end

@testset "symmetry" begin
    up, down = map((3, -3)) do alpha
        sol = Solver(naca_airfoil(12); reynolds = 1e6)
        solve_alpha!(sol, alpha)
        settled(sol)
    end
    # The method itself is not quite symmetric, because its wake continues the lower side. XFOIL has the same difference in lift: 1.3e-5.
    @test up.cl ≈ -down.cl atol = 2e-5
    @test up.cd ≈ down.cd atol = 1e-7
    @test up.xtr_top ≈ down.xtr_bottom atol = 1e-5
end

@testset "single precision" begin
    for (number, settings) in ((2412, (; reynolds = 1e6)), (12, (; reynolds = 3e6, mach = 0.5)), (4415, (; reynolds = 2e5)))
        single = polar!(Solver(naca_airfoil(number; T = Float32); settings...), 0:4)
        double = polar!(Solver(naca_airfoil(number); settings...), 0:4)
        @test all(r -> r.cl isa Float32 && r.converged, single)
        @test all(((a, b),) -> isapprox(a.cl, b.cl; atol = 2e-3) && isapprox(a.cd, b.cd; atol = 5e-5), zip(single, double))
    end
end

"Solves the points of a random case. Returns the solver and the results."
function solve_case(c)
    foil, settings, points = random_case(c)
    sol = Solver(naca_airfoil(foil), Settings{Float64}(; settings...))
    return sol, [kind === :alpha ? solve_alpha!(sol, value) : solve_cl!(sol, value) for (kind, value) in points]
end

@testset "difficult points" begin
    # the transition is just behind a node
    @test all(r -> r.converged, solve_case(61)[2])
    @test all(r -> r.converged, solve_case(71)[2])
    # it jumps from one panel to the next, and a single attempt goes round in circles
    foil, settings, points = random_case(64)
    single = Solver(naca_airfoil(foil), Settings{Float64}(; settings...))
    given, cl, ok = JLXFoil.solve_inviscid(single, JLXFoil.GivenAlpha(deg2rad(last(points)[2])))
    @test first(last(points)) === :alpha && ok && !JLXFoil.solve_point!(single, given, cl, ok, 20).converged
    @test last(solve_case(64)[2]).converged
    # with friction there is some lift, without there is none, so the Reynolds number can follow it after all
    r = solve_alpha!(Solver(naca_airfoil(2412); npanel = 80, reynolds = 5e4, re_type = 2), -2.16)
    @test r.converged && r.cl > 0
    @test r.reynolds ≈ 5e4 / sqrt(r.cl) rtol = 1e-3
    # a wake that grows without limit at its end solves the equations, but its drag can be less than that of a laminar plate
    for c in (341, 665)
        sol, results = solve_case(c)
        @test all(r -> !r.converged || r.cd > 2 * 1.328 / sqrt(r.reynolds), results)
        @test !last(results).converged || JLXFoil.wake_fades(sol.layer)
    end
    sol, _ = solve_case(61)
    i = lastindex(sol.layer.states)
    q = sol.layer.states[i]
    sol.layer.states[i] = JLXFoil.LayerState(q.shear, q.θ, 18 * q.θ, q.u)
    @test !JLXFoil.wake_fades(sol.layer)
    # attempts that do not help leave no trace: the point can be continued as if there had been none
    sol = Solver(naca_airfoil(2412); reynolds = 1e6)
    @test !solve_alpha!(sol, 4; iterations = 1).converged
    single = Solver(naca_airfoil(2412); reynolds = 1e6)
    given, cl, ok = JLXFoil.solve_inviscid(single, JLXFoil.GivenAlpha(deg2rad(4.0)))
    JLXFoil.solve_point!(single, given, cl, ok, 1)
    @test sol.layer.states == single.layer.states && sol.layer.s == single.layer.s && sol.layer.wake == sol.wake.nodes == single.wake.nodes
    @test isequal(sol.point.result, single.point.result) && sol.point.layer === sol.layer
    @test iterate!(sol).cl ≈ solve_alpha!(Solver(naca_airfoil(2412); reynolds = 1e6), 4).cl
end

@testset "a difficult point is tried again from scratch" begin
    # after 90 degrees nothing of the old boundary layer is of any use
    sol = Solver(naca_airfoil(2412); reynolds = 1e6)
    solve_alpha!(sol, 90)
    r = solve_alpha!(sol, 4)
    @test r.converged
    @test r.cl ≈ solve_alpha!(Solver(naca_airfoil(2412); reynolds = 1e6), 4).cl atol = 1e-6
end

@testset "random cases never end in an error: $T" for T in (Float64, Float32)
    converged = Threads.Atomic{Int}(0)
    failed = Threads.Atomic{Int}(0)
    Threads.@threads for c in 1:100
        foil, settings, points = random_case(c)
        with_logger(NullLogger()) do
            sol = Solver(naca_airfoil(foil; T), Settings{T}(; settings...))
            for (kind, value) in points
                r = try
                    kind === :alpha ? solve_alpha!(sol, value) : solve_cl!(sol, value)
                catch
                    Threads.atomic_add!(failed, 1)
                    continue
                end
                r.converged && Threads.atomic_add!(converged, all(isfinite, (r.cl, r.cd, r.cm)) && r.cd > 0 ? 1 : -1000)
            end
        end
    end
    @test failed[] == 0
    @test converged[] > 240       # of 300. About 20 have too little lift for the law that their Mach or Reynolds number follows
end
