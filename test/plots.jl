# SPDX-License-Identifier: GPL-2.0-or-later
# The figures: what is in them, without looking at them.

# before Makie is loaded, the message says what to do
@testset "explore without Makie" begin
    Base.get_extension(JLXFoil, :JLXFoilMakieExt) === nothing &&
        @test_throws "using GLMakie" explore(naca_airfoil(2412))
end

using Makie

@testset "plots" begin
    panels(x...) = Base.get_extension(JLXFoil, :JLXFoilMakieExt).panels(x...)
    axes(x...) = [block for (_, block) in panels(x...).content if block.type === :Axis]
    title(x...) = first(axes(x...)).title
    legends(x...) = count(((_, block),) -> block.type === :Legend, panels(x...).content)

    foil, thin = naca_airfoil(2412), naca_airfoil(2408)
    @test only(only(axes(foil)).plots).args == [foil.x, foil.y] && legends(foil) == 0
    @test length(only(axes("a" => foil, "b" => thin)).plots) == 2 && legends("a" => foil, "b" => thin) == 1

    sol = Solver(foil; reynolds = 1e6)
    @test_throws ArgumentError panels(sol)
    points = polar!(sol, 0:2:4)
    p, b = pressures(sol), boundary_layer(sol)
    @test length(axes(sol)) == 2 && occursin("CL", title(sol))
    @test [curve.args[2] for curve in only(axes(p)).plots] == [p.cp, p.cp_inviscid]
    @test only(axes(p)).yreversed
    @test [length(a.plots) for a in axes(b)] == [3, 2, 6, 3]
    @test_throws ArgumentError panels(b.top)

    a, moment, drag, transition = axes(points)
    @test only(a.plots).args == [[p.alpha for p in points], [p.cl for p in points]]
    @test only(drag.plots).args == [[p.cd for p in points], [p.cl for p in points]]
    @test length(transition.plots) == 2 && legends(points) == 0
    @test all(axis -> length(axis.plots) == 2, axes("a" => points, "b" => points)[1:3])

    # points that failed leave a gap in a sweep and are marked elsewhere
    failed = solve_alpha!(sol, 3; iterations = 1)
    @test !failed.converged && isnan(only(axes([points; failed])[1].plots).args[2][end])
    @test occursin("NOT CONVERGED", title(sol)) && occursin("NOT CONVERGED", title(boundary_layer(sol)))
    @test length(axes(polar!(Solver(foil), 0:2))) == 2      # no drag without a boundary layer
    @test length(axes(points[1:0])) == 2

    single = polar!(Solver(naca_airfoil(2412; T = Float32); reynolds = 1e6), 0:2:4)
    @test all(axis -> all(curve -> all(x -> eltype(x) == Float32, curve.args), axis.plots), axes(single))

    # Makie accepts all of them, in a figure of its own and in one of ours
    for x in ((foil,), (sol,), (p,), (b,), (points,), ("a" => points, "b" => points), ("a" => foil, "b" => thin))
        @test plot(x...) isa Figure
    end
    figure = Figure()
    plot(figure[1, 1], sol)
    axis = Axis(figure[1, 2])
    @test lines!(axis, foil) isa Lines && scatter!(axis, p) isa Scatter
end

@testset "explore" begin
    figure = explore(naca_airfoil(2412); alpha = 2, reynolds = 1e6)
    α, reynolds, mach, flap = only(filter(block -> block isa SliderGrid, figure.content)).sliders
    title() = only(filter(contains("NACA"), [block.title[] for block in figure.content if block isa Axis]))
    @test occursin("α 2.0°", title()) && occursin("CL 0.4496", title())
    set_close_to!(α, 4)
    @test occursin("CL 0.7146", title())
    set_close_to!(mach, 0.3)
    @test occursin("Mach 0.3", title())
    set_close_to!(reynolds, 3e6)
    @test occursin("Re 3e+06", title())
    before = title()
    set_close_to!(flap, 10)
    @test occursin("α 4.0°", title()) && title() != before
end

@testset "the polar in explore" begin
    figure = explore(naca_airfoil(2412); alpha = 2, npanel = 80)
    α, reynolds = only(filter(block -> block isa SliderGrid, figure.content)).sliders
    lift() = only(block for block in figure.content if block isa Axis && block.title[] == "Lift").scene.plots
    line() = only(filter(p -> p isa Lines, lift()))
    dot() = only(filter(p -> p isa Scatter, lift()))
    is_current() = line().color[] == Makie.to_color("#0072B2")
    on_line() = any(p -> isapprox(p, only(dot()[1][]); atol = 1e-3), line()[1][])
    mouse(action) = (events(figure).mousebutton[] = Makie.MouseButtonEvent(Mouse.left, action))

    @test is_current() && on_line()
    points = copy(line()[1][])
    set_close_to!(α, 6)                 # moves the dot along the same polar
    @test is_current() && on_line() && line()[1][] == points
    mouse(Mouse.press)
    foreach(x -> set_close_to!(reynolds, x), (6e5, 4e5, 3e5))
    sleep(1)
    @test !is_current() && line()[1][] == points     # the slider is still held
    mouse(Mouse.release)
    @test timedwait(is_current, 60) === :ok
    @test on_line() && line()[1][] != points
    points = line()[1][]
    foreach(x -> set_close_to!(reynolds, x), (1e6, 3e6, 1e7))        # only the last one counts
    @test timedwait(is_current, 60) === :ok
    @test on_line() && line()[1][] != points

    # with little lift there is no Mach number that fits, but the polar begins where there is one
    figure = explore(naca_airfoil(12); npanel = 80, alpha = 6, mach = 0.3, mach_type = 2)
    @test is_current() && on_line() && count(p -> isfinite(p[2]), line()[1][]) > 5

    # mistakes show at once, not when a slider moves
    for kw in ((; viscous = false), (; reynolds = 0), (; reynolds = 1e9), (; alpha = 50), (; hinge = 2))
        @test_throws ArgumentError explore(naca_airfoil(2412); kw...)
    end
end

@testset "jobs in the background" begin
    polar_of = Base.get_extension(JLXFoil, :JLXFoilMakieExt).polar_of
    figure, state = Figure(), Observable((; conditions = 1))
    release, started, broken = Channel{Nothing}(Inf), Threads.Atomic{Int}(0), Threads.Atomic{Bool}(false)
    polar = polar_of(state, figure) do conditions
        if conditions > 1
            Threads.atomic_add!(started, 1)
            take!(release)
            broken[] && error("a test: this job fails")
        end
        Solver(naca_airfoil(2412); npanel = 40)
    end
    start(conditions) = (n = started[]; state[] = (; conditions); timedwait(() -> started[] > n, 30))
    finish(jobs = 1) = (foreach(_ -> put!(release, nothing), 1:jobs); sleep(1))
    shown() = polar[].conditions

    @test start(2) === :ok && shown() == 1
    @test start(3) === :ok
    finish(2)
    @test shown() == 3
    # after an error the next event tries again
    broken[] = true
    @test_logs (:error, r"could not be computed") match_mode = :any (start(4); finish())
    @test shown() == 3
    broken[] = false
    @test start(4) === :ok
    finish()
    @test shown() == 4
    # nothing arrives in a window that is closed
    events(figure).window_open[] = true
    @test start(5) === :ok
    events(figure).window_open[] = false
    finish()
    @test shown() == 4
end
