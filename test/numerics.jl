# SPDX-License-Identifier: GPL-2.0-or-later
# The tools that everything else is built from.
using JLXFoil: Spline, SVector, curvature, derivative, derivative2, linearize, newton

@testset "splines" begin
    s = [0.0, 0.3, 0.9, 1.4, 2.0]
    line = Spline(s, @. 2s + 1)
    @test line(0.55) ≈ 2.1 && derivative(line, 0.55) ≈ 2 && abs(derivative2(line, 0.55)) < 1e-12
    parabola = Spline(s, s .^ 2)            # the third derivative at the ends is 0
    @test all(t -> all(isapprox.((parabola(t), derivative(parabola, t), derivative2(parabola, t)), (t^2, 2t, 2); atol = 1e-13)), 0:0.13:2)
    t = range(0, 2π; length = 61)
    circle = Spline(collect(t), 3 .* cis.(t))
    @test all(a -> isapprox(abs(circle(a)), 3; atol = 1e-5) && isapprox(curvature(circle, a), 1 / 3; rtol = 1e-2), 0.5:0.37:5.5)
    rising(values) = JLXFoil.never_falls(Spline([0.0, 0.3, 1.0], values, JLXFoil.steady_slopes([0.0, 0.3, 1.0], values)))
    @test rising([0.0, 0.3, 1.0]) && rising([0.0, 0.1, 1.0]) && !rising([0.0, 0.05769, 1.0])    # the last one falls by less than 1e-6
    corner = Spline([0.0, 1, 1, 2], [0.0, 1, 1, 0])     # a doubled point
    @test corner(0.5) ≈ 0.5 && corner(1.5) ≈ 0.5
end

@testset "derivatives" begin
    @test all(linearize(x -> x^3, 2.0) .≈ (8, 12))
    value, jacobian = linearize(((x, y),) -> SVector(x * y, x + sin(y)), SVector(2.0, 0.5))
    @test value ≈ [1, 2 + sin(0.5)] && jacobian ≈ [0.5 2; 1 cos(0.5)]
    @test JLXFoil.solve_small(JLXFoil.SMatrix{2,2}(2.0, 0, 0, 4), SVector(1.0, 2)) == [0.5, 0.5]
    @test all(isnan, JLXFoil.solve_small(JLXFoil.SMatrix{4,4}(ones(4, 4)), SVector(1.0, 2, 3, 4)))      # no solution
    @test newton(x -> x^2 - 2, 1.0; tol = 1e-12) ≈ sqrt(2)
    @test newton(x -> x^2 + 1, 0.0; tol = 1e-12) === nothing
    @test newton(x -> sqrt(x) + 1, 0.0; tol = 1e-6) === nothing     # an infinite slope
    @test newton(x -> x^2, 0.0; tol = 1e-6) == 0

    # the place of transition where Newton's method gets lost
    fast = JLXFoil.Conditions(Settings{Float64}(; reynolds = 1e8), 0.5)
    laminar(n, h, x) = JLXFoil.station(JLXFoil.Laminar(), fast, n, 5e-6, h * 5e-6, 1.0, x)
    a, b = laminar(0.0, 2.4, 0.10), laminar(0.03, 3.0, 0.14)
    n, happens, place = JLXFoil.amplify(fast, a, b, 1.0)
    @test happens && abs(JLXFoil.amplification_balance(fast, a, b, 1.0, n)[1]) < 1e-9
    @test JLXFoil.transition_place(JLXFoil.Transitions(a, n, 1.0, place), fast, b) ≈ place

    # the equations of the boundary layer in all kinds of flow
    flow = JLXFoil.Conditions(Settings{Float64}(; reynolds = 1e6, mach = 0.4), 0.4, 1e6)
    for (regime, a, b) in ((JLXFoil.Laminar(), [1.0, 1e-3, 2.5e-3, 1.0], [1.4, 1.05e-3, 2.7e-3, 1.02]), (JLXFoil.Turbulent(), [0.05, 2e-3, 3e-3, 1.1], [0.052, 2.2e-3, 3.4e-3, 1.08]),
                           (JLXFoil.WakeFlow(), [0.05, 3e-3, 4.5e-3, 0.9], [0.049, 2.9e-3, 4.1e-3, 0.92]))
        upstream = JLXFoil.Continues(regime, JLXFoil.station(regime, flow, JLXFoil.LayerState(a...), 0.3, 0.0))
        residual(q) = JLXFoil.equations(upstream, flow, JLXFoil.LayerState(q...), 0.32, 0.0)[1]
        _, slopes = linearize(residual, SVector{4}(b))
        for k in 1:4
            h = 1e-6 * b[k]
            step = [j == k ? h : 0.0 for j in 1:4]
            @test slopes[:, k] ≈ (residual(b + step) - residual(b - step)) / 2h rtol = 1e-5
        end
    end
end
