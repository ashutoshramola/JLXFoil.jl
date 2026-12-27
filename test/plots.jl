# SPDX-License-Identifier: GPL-2.0-or-later
# The plot recipes, without drawing anything: what they hand over to Plots.jl.
using RecipesBase

@testset "plots" begin
    lines(x; kw...) = RecipesBase.apply_recipe(Dict{Symbol,Any}(kw...), x)
    foil = naca_airfoil(2412)
    @test only(lines(foil)).args == (foil.x, foil.y)
    sol = Solver(foil; reynolds = 1e6)
    @test_throws ArgumentError lines(sol)
    points = polar!(sol, 0:2:4)

    @test length(lines(sol)) == 2 && occursin("CL", lines(sol)[1].plotattributes[:title])
    pressure = lines(pressures(sol))
    @test [l.args[2] for l in pressure] == [pressures(sol).cp, pressures(sol).cp_inviscid]
    @test pressure[1].plotattributes[:yflip]
    @test !lines(pressures(sol); yflip = false)[1].plotattributes[:yflip]      # the user's choice wins
    @test length(lines(boundary_layer(sol))) == 3 + 2 + 6 + 3
    @test_throws ArgumentError lines(boundary_layer(sol).top)

    # only a new figure gets a title, and the user's own title wins
    for x in (foil, pressures(sol), sol)
        title(n; kw...) = get(lines(x; plot_object = (; n), kw...)[1].plotattributes, :title, nothing)
        @test occursin("2412", title(0)) && title(2) === nothing && title(0; title = "mine") == "mine"
    end

    polar = lines(points; label = "a")
    @test length(polar) == 5 && [l.plotattributes[:label] for l in polar] == ["a", "", "", "", ""]
    @test polar[1].args == ([p.alpha for p in points], [p.cl for p in points])
    @test polar[3].args == ([p.cd for p in points], [p.cl for p in points])
    failed = solve_alpha!(sol, 3; iterations = 1)
    @test !failed.converged && isnan(lines([points; failed])[1].args[2][end])
    @test occursin("NOT CONVERGED", lines(sol)[1].plotattributes[:title])
    @test length(lines(polar!(Solver(foil), 0:2))) == 2
    @test length(lines(solve_alpha!(Solver(foil), 2) |> x -> [x])) == 2
    @test length(lines(points[1:0])) == 5
    @test eltype(lines(XFoil.Result{Float32}[])[1].args[1]) == Float32
    # the shared panels are the same for viscous and inviscid sweeps
    inviscid = lines(polar!(Solver(foil), 0:2))
    @test all(a.plotattributes[k] == b.plotattributes[k] for (a, b) in zip(inviscid, polar), k in (:subplot, :xguide, :yguide))
    single = Solver(naca_airfoil(2412; T = Float32); reynolds = 1e6)
    mixed = [polar!(single, 0:2:4); solve_alpha!(single, 3; iterations = 1)]
    @test all(l -> all(c -> eltype(c) == Float32, l.args), lines(mixed)) && isnan(lines(mixed)[1].args[1][end])
end
