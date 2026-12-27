# SPDX-License-Identifier: GPL-2.0-or-later
# Changing an airfoil's shape. Needs no Fortran.

"Number of places where an outline crosses itself."
function crossings(a)
    z = complex.(Float64.(a.x), Float64.(a.y))
    side(p, q, r) = imag(conj(q - p) * (r - p))
    cross(i, j) = side(z[i], z[i+1], z[j]) * side(z[i], z[i+1], z[j+1]) < 0 && side(z[j], z[j+1], z[i]) * side(z[j], z[j+1], z[i+1]) < 0
    return count(cross(i, j) for i in 1:length(z)-1 for j in i+2:length(z)-1)
end
turned(a, degrees; shift = 0) = (z = complex.(a.x, a.y) .* cis(oftype(a.x[1], deg2rad(degrees))) .+ oftype(a.x[1], shift) * (2 + im); Airfoil(a.name, real(z), imag(z)))

@testset "design" begin
    foils = (naca_airfoil(2412), naca_airfoil(12), naca_airfoil(23015), naca_airfoil(4409; T = Float32))
    points_of(a) = (copy(a.x), copy(a.y))
    for foil in foils
        T = eltype(foil.x)
        before = points_of(foil)
        shape = thickness_camber(foil)
        same_shape(a, b; atol = 2e-4) = all(isapprox(p, q; atol) for (p, q) in zip(a.x, b.x)) && all(isapprox(p, q; atol) for (p, q) in zip(a.y, b.y)) && length(a.x) == length(b.x)

        # thickness and camber
        thick = set_thickness_camber(foil; thickness = 0.1)
        @test thickness_camber(thick).thickness ≈ 0.1 atol = 2e-4
        @test thickness_camber(thick).camber ≈ shape.camber atol = 2e-4
        @test same_shape(scale_thickness_camber(foil), foil)
        @test thickness_camber(scale_thickness_camber(foil; thickness = 1.5)).thickness ≈ 1.5 * shape.thickness atol = 3e-4
        flat = scale_thickness_camber(foil; camber = 0)
        @test abs(thickness_camber(flat).camber) < 2e-4
        @test thickness_camber(flat).thickness ≈ shape.thickness atol = 5e-4
        moved = move_thickness_camber(foil; x_thickness = 0.4)
        @test thickness_camber(moved).x_thickness ≈ 0.4 atol = 0.02
        @test thickness_camber(moved).thickness ≈ shape.thickness atol = 2e-3
        if shape.camber > 0.01
            @test thickness_camber(set_thickness_camber(foil; camber = 0.03)).camber ≈ 0.03 atol = 3e-4
            @test thickness_camber(move_thickness_camber(foil; x_camber = 0.5)).x_camber ≈ 0.5 atol = 0.03
        else
            @test_throws ArgumentError set_thickness_camber(foil; camber = 0.03)
            @test_throws ArgumentError move_thickness_camber(foil; x_camber = 0.5)
        end

        # edges
        gap(a) = hypot(a.x[1] - a.x[end], a.y[1] - a.y[end])
        for g in (0, 0.005, 0.02), blend in (0, 0.3, 1)
            @test gap(set_te_gap(foil, g; blend)) ≈ g atol = 1e-6
            @test gap(set_te_gap(set_te_gap(foil, 0), g; blend)) ≈ g atol = 1e-6
        end
        @test nose_radius(scale_nose_radius(foil, 1.5)) ≈ 1.5 * nose_radius(foil) rtol = 0.15
        @test same_shape(scale_nose_radius(foil, 1), foil; atol = 1e-5)

        # flap
        down = deflect_flap(foil, 10; x = 0.75)
        @test (down.y[1] + down.y[end]) / 2 ≈ (foil.y[1] + foil.y[end]) / 2 - 0.25 * sind(10) atol = 5e-3
        @test (deflect_flap(foil, -10; x = 0.75).y[1]) > 0.03
        @test deflect_flap(foil, 0; x = 0.75).x == foil.x

        # new airfoils of the same kind, with the old one unchanged, that can be analysed
        for a in (thick, flat, moved, set_te_gap(foil, 0.01), scale_nose_radius(foil, 1.2), down)
            @test a isa Airfoil{T} && a.name == foil.name && all(isfinite, a.x) && all(isfinite, a.y)
            @test solve_alpha!(Solver(a), 2).converged
        end
        @test points_of(foil) == before
    end

    foil = naca_airfoil(2412)
    lift(a) = solve_alpha!(Solver(a; reynolds = 1e6), 2)
    r0, r1 = lift(foil), lift(deflect_flap(foil, 5; x = 0.8))
    @test r0.converged && r1.converged && 0.15 < r1.cl - r0.cl < 0.5 && r1.cm < r0.cm
    # hinge on the surfaces and off the airfoil
    for (angle, kw) in ((10, (; yt = 0)), (10, (; yt = 1)), (-10, (; yt = 0)), (-10, (; yt = 1)), (15, (; y = -0.05)), (-8, (; y = 0.1)), (0.1, (;)), (40, (;)))
        @test solve_alpha!(Solver(deflect_flap(foil, angle; x = 0.7, kw...)), 0) isa Result
    end

    for bad in (() -> deflect_flap(foil, NaN; x = 0.7), () -> deflect_flap(foil, 5; x = 1.2), () -> deflect_flap(foil, 5; x = -0.01), () -> deflect_flap(foil, 5; x = 0.99999),
                () -> set_te_gap(foil, -0.1), () -> set_te_gap(foil, NaN), () -> set_te_gap(foil, 0.01; blend = NaN), () -> scale_nose_radius(foil, 0), () -> scale_nose_radius(foil, -1),
                () -> scale_nose_radius(foil, Inf), () -> scale_thickness_camber(foil; thickness = NaN), () -> set_thickness_camber(foil; thickness = Inf), () -> move_thickness_camber(foil; x_thickness = 1.5),
                () -> move_thickness_camber(foil; x_camber = -0.5), () -> move_thickness_camber(foil; x_camber = NaN), () -> move_thickness_camber(foil; x_thickness = 0.95), () -> deflect_flap(foil, 120; x = 0.7), () -> set_thickness_camber(naca_airfoil(12); camber = 0.02))
        @test_throws ArgumentError bad()
    end

    # no outline may cross itself, wherever the hinge is and however far the flap turns
    refused = 0
    for foil in (naca_airfoil(2412), naca_airfoil(12; nside = 30), naca_airfoil(4412; T = Float32), turned(naca_airfoil(2412), -8)),
        x in (0.05, 0.3, 0.5, 0.75, 0.9, 0.97), yt in (-0.5, 0, 0.5, 1, 1.05, 2), angle in (-40, -20, -19, -5, -0.5, 0.5, 5, 20, 40)
        try
            flapped = deflect_flap(foil, angle; x, yt)
            @test crossings(flapped) == 0
            @test JLXFoil.check_shape(flapped) === flapped
        catch e
            e isa ArgumentError || rethrow()
            refused += 1
        end
    end
    @test refused < 200     # of 1296
    # a hinge exactly on a point, and one step beside it
    for i in (40, 210), x in (prevfloat(foil.x[i]), foil.x[i], nextfloat(foil.x[i])), angle in (-10, 10)
        @test solve_alpha!(Solver(deflect_flap(foil, angle; x, y = foil.y[i])), 2).converged
    end
    @test maximum(deflect_flap(foil, 10; x = 0.75, yt = 1.05).y) ≈ maximum(foil.y)

    # inclined and moved airfoils behave like upright ones
    for change in (a -> set_te_gap(a, 0.01), a -> scale_nose_radius(a, 1.5), a -> scale_thickness_camber(a; thickness = 0.8, camber = 0.5),
                   a -> set_thickness_camber(a; thickness = 0.1, camber = 0.03), a -> move_thickness_camber(a; x_thickness = 0.4, x_camber = 0.5))
        a, b = change(turned(foil, 5; shift = 3)), turned(change(foil), 5; shift = 3)
        @test a.x ≈ b.x atol = 1e-9
        @test a.y ≈ b.y atol = 1e-9
        for sparse in (naca_airfoil(2412; nside = 30), naca_airfoil(2412; nside = 8))
            @test crossings(change(sparse)) == 0
        end
    end
    @test all(isapprox.(values(thickness_camber(turned(foil, 5))), values(thickness_camber(foil)); atol = 1e-9))
    @test abs(thickness_camber(turned(naca_airfoil(12), 5)).camber) < 1e-8
    @test move_thickness_camber(foil).y ≈ foil.y atol = 1e-12
    slanted = deflect_flap(foil, 10; x = 0.75)
    for blend in (0, 1e-5, 1e-4, 0.01, 1)
        wide = set_te_gap(slanted, 0.01; blend)
        @test hypot(wide.x[1] - wide.x[end], wide.y[1] - wide.y[end]) ≈ 0.01 atol = 1e-9
        @test maximum(abs, wide.y - slanted.y) < 0.01 && crossings(wide) == 0
    end
    # peaks at a kink or an end stay inside; a sharp nose has radius 0
    for y in (0.05, 0.06)
        wedge = thickness_camber(Airfoil("", [1, 0.5, 0, 0, 0.5, 1.0], [0.1, y, 0, 0, -y, -0.1]))
        @test wedge.thickness ≈ 0.2 && wedge.x_thickness ≈ 1
    end
    @test nose_radius(Airfoil("", [1, 0.5, 0, 0, 0.5, 1.0], [0, 0.1, 0, 0, -0.1, 0])) == 0
    keep = [1:10:110; 111:239]
    @test nose_radius(Airfoil("", naca_airfoil(12).x[keep], naca_airfoil(12).y[keep])) ≈ nose_radius(naca_airfoil(12)) rtol = 0.02
    @test JLXFoil.merge_short_segments!(ComplexF64[0, 1, 1, 1.01, 2], 0.2) == [0, 1, 1, 1.01, 2]
    dropped = deflect_flap(foil, 90; x = 0.85)
    @test move_thickness_camber(dropped).y == dropped.y
    @test_throws ArgumentError move_thickness_camber(dropped; x_thickness = 0.4)
    for T in (Float64, Float32), (nside, error) in ((4, 0.03), (12, 0.005), (30, 0.002), (120, 0.001))
        moved = thickness_camber(move_thickness_camber(naca_airfoil(2412; nside, T); x_thickness = 0.4))
        @test moved.thickness ≈ 0.12 atol = error
        nside > 10 && @test moved.x_thickness ≈ 0.4 atol = 0.02
    end
    @test_throws ArgumentError scale_nose_radius(Airfoil("", [1, 0.5, 0, 0, 0.5, 1.0], [0, 0.1, 0, 0, -0.1, 0]), 2)
    @test_throws ArgumentError deflect_flap(set_te_gap(foil, 0), 10; x = 0.99999)
    single = naca_airfoil(2412; T = Float32)
    @test deflect_flap(single, 1e-60; x = 0.75).x == single.x
    for bad in (() -> scale_nose_radius(single, 1e-60), () -> set_te_gap(foil, 0.01; blend = 2), () -> set_thickness_camber(foil; thickness = 0),
                () -> scale_thickness_camber(foil; thickness = 0), () -> deflect_flap(foil, -10; x = 0.75, y = 1e30),
                () -> deflect_flap(naca_airfoil(2412; nside = 3), 10; x = 0.01))
        @test_throws ArgumentError bad()
    end
end
