# SPDX-License-Identifier: GPL-2.0-or-later

"Every shape change against the Fortran's, point by point. Returns the number of shapes and the largest difference for each command."
function compare_design(l)
    dir = joinpath(FortranRef.ROOT, "source", "xfoil", "runs")
    set(airfoil) = (n = length(airfoil.x); l[:NB] = n; l[:XB][1:n] = airfoil.x; l[:YB][1:n] = airfoil.y; respline())
    respline() = (n = b(Int(l[:NB])); FortranRef.call(l, :SCALC, l[:XB], l[:YB], l[:SB], n); FortranRef.call(l, :SEGSPL, l[:XB], l[:XBP], l[:SB], n); FortranRef.call(l, :SEGSPL, l[:YB], l[:YBP], l[:SB], n);
                  FortranRef.call(l, :LEFIND, l.vars[:SBLE], l[:XB], l[:XBP], l[:YB], l[:YBP], l[:SB], n))
    b(x) = FortranRef.box(l, x)
    turn(a, t) = JLXFoil.Airfoil(a.name, cosd(t) .* a.x .+ sind(t) .* a.y, cosd(t) .* a.y .- sind(t) .* a.x)
    foils = [JLXFoil.naca_airfoil(2412), JLXFoil.naca_airfoil(12), JLXFoil.naca_airfoil(23015), JLXFoil.naca_airfoil(6409), turn(JLXFoil.naca_airfoil(4412), 5), JLXFoil.set_te_gap(JLXFoil.naca_airfoil(4415), 0)]
    append!(foils, [JLXFoil.read_airfoil(joinpath(dir, f)) for f in ("e387.dat", "dae11.dat", "la203.dat") if isfile(joinpath(dir, f))])
    worst = Dict{Symbol,Tuple{Int,Float64}}()
    upright(a) = JLXFoil.Airfoil(a, JLXFoil.upright(JLXFoil.Contour(a)).curve.values)     # the Fortran measures in x and y
    # Both programs stop a search when a step is below 1e-5. After that step of Newton's method the error is of the order 1e-10.
    function compare(name, foil, input, ours; tol = 1e-8, part = :)
        set(foil)
        FortranRef.call(l, name, Float64.(collect(input)), length(input))
        n = Int(l[:NB])
        ok = length(ours.x) == n
        d = ok ? max(maximum(abs, (ours.x-l[:XB][1:n])[part]), maximum(abs, (ours.y-l[:YB][1:n])[part])) : Inf
        count, largest = get(worst, name, (0, 0.0))
        worst[name] = (count + 1, max(largest, d))
        @test d < tol || (println("  $name$(Tuple(input)) on $(foil.name): ", ok ? "difference $d" : "$(length(ours.x)) points, Fortran $n"); false)
    end
    FortranRef.call(l, :INIT); l[:LPLOT] = 1
    @testset "design" begin
        for given in foils
            foil = upright(given)
            for g in (0.0, 0.004, 0.02), blend in (0.0, 0.2, 0.7, 1.0)
                # The Fortran misses the gap by up to 1 % if the trailing edge was closed or is slanted.
                compare(:TGAP, foil, (g, blend), JLXFoil.set_te_gap(foil, g; blend); tol = max(0.01g, 1e-8))
            end
            for f in (0.5, 0.9, 1.4, 2.0), blend in (0.05, 0.3, 1.0)
                compare(:LERAD, foil, (f, blend), JLXFoil.scale_nose_radius(foil, f; blend))
            end
            for t in (0.5, 1.0, 1.7), c in (0.0, 0.6, 1.0, 1.5)
                compare(:TCSCAL, foil, (t, c), JLXFoil.scale_thickness_camber(foil; thickness = t, camber = c))
            end
            shape = JLXFoil.thickness_camber(foil)
            compare(:TCSET, foil, (0.11, 999.0), JLXFoil.set_thickness_camber(foil; thickness = 0.11))
            shape.camber > 0.005 && compare(:TCSET, foil, (0.09, 0.025), JLXFoil.set_thickness_camber(foil; thickness = 0.09, camber = 0.025))
            for (t, c) in ((0.35, 0.0), (0.0, 0.45), (0.25, 0.5), (0.4, 0.35))
                c > 0 && shape.camber < 1e-6 && continue    # refused here: there is nothing to move
                compare(:HIPNT, foil, (t, c), JLXFoil.move_thickness_camber(foil; x_thickness = t > 0 ? t : nothing, x_camber = c > 0 ? c : nothing);
                        tol = 4e-5, part = foil.x .> 0.05)    # the Fortran interpolates twice, and its nose has waves
            end
            # the measured values themselves
            set(foil)
            n = Int(l[:NB])
            xc, yc, xt, yt = (zeros(2n) for _ in 1:4); nc, nt = Int32[0], Int32[0]
            FortranRef.call(l, :GETCAM, xc, yc, nc, xt, yt, nt, l[:XB], l[:XBP], l[:YB], l[:YBP], l[:SB], b(n))
            peak(x, y, n) = (xm = [0.0]; ym = [0.0]; FortranRef.call(l, :GETMAX, x, y, zeros(length(x)), n, xm, ym); (xm[1], ym[1]))
            (xc, yc), (xt, yt) = peak(xc, yc, nc), peak(xt, yt, nt)
            @test shape.thickness ≈ 2yt atol = 1e-10
            @test shape.camber ≈ yc atol = 1e-10
            @test shape.x_thickness ≈ xt atol = 1e-8
            abs(yc) > 1e-6 && @test shape.x_camber ≈ xc atol = 1e-8
            # flap: hinge inside, above and below
            foil = given
            for x in (0.5, 0.72, 0.9), angle in (-25.0, -10.0, -1.0, 0.3, 5.0, 12.0, 30.0)
                curve = JLXFoil.Contour(foil).curve
                top, bottom = imag.(curve.(JLXFoil.surfaces_at(curve, x)))
                for h in (0.5, 0.1, 0.95, 1.6, -0.7)
                    # here the Fortran swaps the ends of the piece that folds away
                    (foil.name, x, angle, h) in (("NACA 4415", 0.9, 5.0, 0.1), ("DAE 11", 0.9, -25.0, 0.95)) && continue
                    y = top * h + bottom * (1 - h)
                    compare(:FLAP, foil, (x, y, angle), JLXFoil.deflect_flap(foil, angle; x, y))
                    h == 0.5 && @test JLXFoil.deflect_flap(foil, angle; x).y ≈ JLXFoil.deflect_flap(foil, angle; x, y).y atol = 1e-12
                end
            end
        end
    end
    return sort(collect(worst); by = first)
end
