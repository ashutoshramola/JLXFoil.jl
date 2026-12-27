# SPDX-License-Identifier: GPL-2.0-or-later
# Compares each ported routine with the original Fortran, called through reference/build/dp.
using Test, Random

using .FortranRef: call, callf, pull!, push_settings!, differences, loadfile, clearwake!

const X = XFoil
const DTOR = pi / 180
const TOL = 1e-12

rel(a, b) = a == b ? 0.0 : abs(a - b) / max(abs(b), 1e-12)
reldiff(a, b) = maximum(rel.(a, b); init = 0.0)
arraydiff(a, b) = maximum(abs.(a .- b); init = 0.0) / max(maximum(abs, b; init = 0.0), 1e-300)

"Passes when `sol` and the Fortran agree; otherwise prints the worst fields."
function agree(label, sol, l; tol = TOL, kw...)
    isdefined(XFoil, :SAMEMATH) && (tol = 1e-15)     # one or two bits; most differences are exactly 0
    bad = differences(sol, l; tol, kw...)
    isempty(bad) || println("  ", label, ": ", length(bad), " fields differ; worst: ",
                            join(("$(b[1])$(b[3] === nothing ? "" : string(Tuple(b[3]))) $(round(b[2]; sigdigits = 2))" for b in first(bad, 6)), ", "))
    return isempty(bad)
end

settings(; kw...) = X.Settings{Float64}(; viscous = true, reynolds = 1e6, kw...)
blank(l, s) = X.Solver(X.Airfoil("", [0.0], [0.0]), s, X.Panels{Float64}(Int(l[:N])))

"Puts the Fortran at a point, stopping before the viscous solution if `iterations` is 0."
function fortran_point!(l, s, designation, alpha; iterations = 0)
    call(l, :INIT); push_settings!(l, s)
    call(l, :NACA, designation)
    l[:LALFA] = 1; l[:ALFA] = alpha * DTOR
    call(l, :SPECAL)
    l[:LWAKE] = 0; l[:LVCONV] = 0
    iterations > 0 && call(l, :VISCAL, iterations)
    return l
end

function test_spline(l)
    @testset "spline" begin
        rng = Xoshiro(1)
        for n in (2, 3, 12, 60)
            s = cumsum(0.1 .+ rand(rng, n)); x = cumsum(randn(rng, n)); y = cumsum(randn(rng, n))
            fx, fy = zeros(n), zeros(n)
            for (a, b) in ((999.0, 999.0), (-999.0, -999.0), (0.3, -0.7), (999.0, 0.2))
                xs = zeros(n)
                X.spline_derivs!(xs, x, s, a, b); call(l, :SPLIND, x, fx, s, n, a, b); @test arraydiff(xs, fx) < TOL
            end
            xs, ys = zeros(n), zeros(n)
            X.spline!(xs, x, s); call(l, :SPLINE, x, fx, s, n); @test arraydiff(xs, fx) < TOL
            X.spline!(ys, y, s); call(l, :SPLINE, y, fy, s, n); @test arraydiff(ys, fy) < TOL
            if n > 2
                X.spline_averaged!(xs, x, s); call(l, :SPLINA, x, fx, s, n); @test arraydiff(xs, fx) < TOL
                X.spline!(xs, x, s); call(l, :SPLINE, x, fx, s, n)
            end
            for ss in range(s[1] - 0.05, s[end] + 0.05, 15)
                @test rel(X.spline_eval(ss, x, xs, s), callf(l, :SEVAL, ss, x, xs, s, n)) < 1e-11
                @test rel(X.spline_deriv(ss, x, xs, s), callf(l, :DEVAL, ss, x, xs, s, n)) < 1e-11
                @test abs(X.spline_deriv2(ss, x, xs, s) - callf(l, :D2VAL, ss, x, xs, s, n)) < 1e-9
                @test abs(X.spline_curvature(ss, x, xs, y, ys, s) - callf(l, :CURV, ss, x, xs, y, ys, s, n)) < 1e-9
                @test rel(X.spline_curvature_deriv(ss, x, xs, y, ys, s), callf(l, :CURVS, ss, x, xs, y, ys, s, n)) < 1e-8
            end
            t = cumsum(0.1 .+ rand(rng, n)); ts = zeros(n); X.spline!(ts, t, s)
            si = [s[n÷2+1] + 0.02]; xi = t[n÷2+1] + 0.01; guess = si[1]
            call(l, :SINVRT, si, xi, t, ts, s, n); @test rel(X.spline_invert(guess, xi, t, ts, s), si[1]) < TOL
            fs = zeros(n); js = zeros(n); call(l, :SCALC, x, y, fs, n); X.arc_length!(js, x, y); @test arraydiff(js, fs) < TOL
        end
        s = [0.0, 1, 2, 3, 3, 4, 5.5, 7]; x = [0.0, 1, 0.5, 2, 2, 1, 1.5, 0]
        a, b = zeros(8), zeros(8)
        X.segmented_spline!(a, x, s); call(l, :SEGSPL, x, b, s, 8); @test arraydiff(a, b) < TOL
        X.segmented_spline_derivs!(a, x, s, 0.1, -0.4); call(l, :SEGSPLD, x, b, s, 8, 0.1, -0.4); @test arraydiff(a, b) < TOL
    end
end

function test_linsolve(l)
    @testset "linear solvers" begin
        rng = Xoshiro(2)
        z = randn(rng, 4, 5); r = randn(rng, 4); fz, fr = copy(z), copy(r)
        X.gauss_solve!(z, r); call(l, :GAUSS, 4, 4, fz, fr, 1); @test arraydiff(r, fr) < 1e-11
        a = randn(rng, 40, 40); b = randn(rng, 40); fa, fb = copy(a), copy(b); p = zeros(Int, 40); fp = zeros(Int32, 40)
        X.lu_factor!(a, p); call(l, :LUDCMP, 40, 40, fa, fp); @test p == fp; @test arraydiff(a, fa) < 1e-11
        X.lu_solve!(a, p, b); call(l, :BAKSUB, 40, 40, fa, fp, fb); @test arraydiff(b, fb) < 1e-11
    end
end

function test_closures(l)
    @testset "closures" begin
        rng = Xoshiro(3)
        cases = [(:HKIN, X.kinematic_shape, ((1.0, 9.0), (0.0, 0.5)), 3), (:DIL, X.laminar_dissipation, ((1.05, 8.0), (50.0, 5000.0)), 3),
                 (:DILW, X.wake_laminar_dissipation, ((1.01, 4.0), (50.0, 5000.0)), 3), (:HSL, X.laminar_energy_shape, ((1.05, 9.0), (50.0, 5000.0), (0.0, 0.5)), 4),
                 (:CFL, X.laminar_friction, ((1.05, 9.0), (50.0, 5000.0), (0.0, 0.5)), 4), (:HST, X.turbulent_energy_shape, ((1.05, 9.0), (50.0, 9000.0), (0.0, 0.5)), 4),
                 (:CFT, (a, b, c) -> X.turbulent_friction(a, b, c, 1.0), ((1.05, 20.0), (20.0, 9000.0), (0.0, 0.5)), 4),
                 (:DIT, X.turbulent_dissipation, ((1.4, 2.0), (0.0, 0.9), (0.0, 0.01), (0.0, 0.2)), 5), (:HCT, X.density_shape, ((1.05, 9.0), (0.0, 0.5)), 3),
                 (:DAMPL, X.amplification_rate, ((1.5, 9.0), (1e-4, 1e-2), (50.0, 9000.0)), 4), (:DAMPL2, X.amplification_rate2, ((1.5, 9.0), (1e-4, 1e-2), (50.0, 9000.0)), 4)]

        for (name, f, ranges, nout) in cases
            worst = 0.0
            for _ in 1:4000
                args = map(r -> r[1] + rand(rng) * (r[2] - r[1]), ranges)
                out = [zeros(1) for _ in 1:nout]
                call(l, name, args..., out...)
                worst = max(worst, reldiff(f(args...), first.(out)))
            end
            worst < 1e-11 || println("  ", name, " worst relative difference ", worst)
            @test worst < 1e-11
        end
        worst = 0.0
        for _ in 1:4000, model in (0, 1)
            a1, a2 = 12rand(rng), 12rand(rng)
            args = (1.5 + 6rand(rng), 1e-4 + 1e-3rand(rng), 50 + 2000rand(rng), a1, 1.5 + 6rand(rng), 1e-4 + 1e-3rand(rng), 50 + 2000rand(rng), a2, 9.0, model)
            out = [zeros(1) for _ in 1:9]; call(l, :AXSET, args..., out...)
            worst = max(worst, reldiff(X.average_amplification(args...), first.(out)))
        end
        @test worst < 1e-11
        @test X.wake_laminar_dissipation(2.0, 2000.0, true)[2] ≈ (X.wake_laminar_dissipation(2.0001, 2000.0)[1] - X.wake_laminar_dissipation(1.9999, 2000.0)[1]) / 2e-4 rtol = 1e-5
    end
end

function test_geometry(l)
    @testset "geometry" begin
        for des in (12, 2412, 4415, 6409, 23012, 25012), kw in ((;), (; npanel = 200, bunching = 1.3, te_density = 0.3), (; refine_top = (0.3, 0.6), refine_bottom = (0.1, 0.4), refine_density = 0.5))
            s = settings(; kw...)
            fortran_point!(l, s, des, 0.0); clearwake!(l)
            foil = X.naca_airfoil(des)
            nb = Int(l[:NB]); @test length(foil.x) == nb
            @test arraydiff(foil.x, l[:XB][1:nb]) < TOL && arraydiff(foil.y, l[:YB][1:nb]) < TOL
            sol = X.Solver(foil, s, X.make_panels(foil, s))
            @test sol.panels.n == l[:N]
            sol.panels.n == l[:N] && @test agree("panels NACA $des $kw", sol, l; tol = 1e-11, parts = (:panels,), skip = (:nw, :wake_gap))
        end
        for file in ("e387.dat", "dae11.dat", "dae21.dat", "dae31.dat", "dae51.dat", "la203.dat", "la203t.dat", "lnv109a.dat")
            path = joinpath(FortranRef.ROOT, "source", "xfoil", "runs", file)
            call(l, :INIT); push_settings!(l, settings())
            loadfile(l, path)
            nb = Int(l[:NB])
            foil = X.read_airfoil(path)
            @test length(foil.x) == nb
            length(foil.x) == nb || continue
            @test arraydiff(foil.x, l[:XB][1:nb]) < TOL && arraydiff(foil.y, l[:YB][1:nb]) < TOL
            call(l, :ABCOPY, true); clearwake!(l)
            sol = X.Solver(foil, settings(), X.panels_from_points(foil))
            @test sol.panels.n == l[:N] && agree("points of $file", sol, l; tol = 1e-11, parts = (:panels,), skip = (:nw, :wake_gap))
            call(l, :PANGEN, false); clearwake!(l)
            sol = X.Solver(foil, settings(), X.make_panels(foil, settings()))
            @test sol.panels.n == l[:N] && agree("panels of $file", sol, l; tol = 1e-11, parts = (:panels,), skip = (:nw, :wake_gap))
        end
        fs, js = zeros(24), zeros(24)
        call(l, :SETEXP, fs, 0.003, 1.0, 24); X.expanding_spacing!(js, 0.003, 1.0); @test arraydiff(js, fs) < TOL
        for (y, x, t) in ((0.1, -1.0, 3.0), (-0.1, -1.0, 3.0), (0.5, 0.5, 7.0), (-1.0, 0.2, -4.0))
            @test rel(X.continuous_atan(y, x, t), callf(l, :ATANC, y, x, t)) < TOL
        end
    end
end

# With Julia's own math functions a tie between two pivot rows can go the other way, which changes the
# LU factors but not the solution. The strict tests compare the factors too.
const FACTORS = isdefined(XFoil, :SAMEMATH) ? () : (:aij, :pivot)
const WORK = (:dzdg, :dzdm, :dqdg, :dqdm, :qtan1, :qtan2)

"Runs one routine in both languages from the Fortran's current state and compares everything."
function same!(l, s, name, f!; tol = TOL, skip = (), args = (), parts = (:panels, :inviscid, :bl, :op, :valid), erase = ())
    sol = pull!(blank(l, s), l)
    # remove answers the Fortran had already worked out, so a routine that does nothing cannot pass
    for (part, field) in erase
        a = getfield(getfield(sol, part), field)
        a isa AbstractArray ? fill!(a, zero(eltype(a))) : setfield!(getfield(sol, part), field, zero(a))
        l[Dict(Dict(FortranRef.FIELDS)[part])[field]] = 0       # the Fortran keeps leftovers in unused slots
    end
    f!(sol, args...)
    call(l, name, args...)
    ok = agree(name, sol, l; tol, parts, skip)
    @test ok
    return sol
end

function test_panel(l)
    @testset "panel method" begin
        for (des, alpha, kw) in ((2412, 4.0, (;)), (12, -3.0, (; mach = 0.4)), (4415, 9.0, (; npanel = 120)))
            s = settings(; kw...)
            call(l, :INIT); push_settings!(l, s); call(l, :NACA, des)
            l[:ALFA] = alpha * DTOR; l[:LALFA] = 1
            for sharp in (false, true)
                if sharp        # close the trailing edge
                    n = Int(l[:N]); for v in (:X, :Y); m = (l[v][1] + l[v][n]) / 2; l[v][1] = m; l[v][n] = m; end
                    call(l, :TECALC); l[:LGAMU] = 0; l[:LQAIJ] = 0
                end
                sol = same!(l, s, :GGCALC, X.solve_unit_vorticity!; tol = 1e-10, skip = (WORK..., FACTORS...))
                n = sol.panels.n
                @test arraydiff(sol.inviscid.bij[1:n+1, 1:n], l[:BIJ][1:n+1, 1:n]) < 1e-10  # log/atan rounding
                call(l, :SPECAL)
                l[:NW] = n ÷ 8 + 2
                bij = l[:BIJ][:, :]
                same!(l, s, :XYWAKE, X.trace_wake!; tol = 1e-10, skip = WORK)
                same!(l, s, :QWCALC, X.wake_unit_velocity!; tol = 1e-10, skip = WORK)
                same!(l, s, :QISET, X.inviscid_velocity!)
                sol = pull!(blank(l, s), l); X.source_influence!(sol); call(l, :QDCALC)
                @test agree("QDCALC", sol, l; tol = 1e-9, parts = (:panels, :inviscid, :valid), skip = WORK)
                same!(l, s, :STFIND, X.find_stagnation!); same!(l, s, :IBLPAN, X.map_stations!); same!(l, s, :XICALC, X.station_arc_lengths!; erase = ((:bl, :xi),))
                call(l, :IBLSYS)
                same!(l, s, :UICALC, X.inviscid_edge_velocity!; erase = ((:bl, :ue_inv), (:bl, :ue_inv_alpha)))
            end
        end
        s = settings(); fortran_point!(l, s, 2412, 3.0; iterations = 3)
        same!(l, s, :QVFUE, X.panel_velocity!); same!(l, s, :GAMQV, X.gamma_from_velocity!); same!(l, s, :UESET, X.edge_velocity_from_mass!; tol = 1e-11)
        for shift in (-3, -1, 0, 1, 2)
            fortran_point!(l, s, 2412, 3.0; iterations = 3)
            g = copy(l[:GAM]); n = Int(l[:N])   # move the sign change of GAM by `shift` panels
            for i in 1:n; l[:GAM][i] = g[clamp(i - shift, 1, n)]; end
            same!(l, s, :STMOVE, X.move_stagnation!; tol = 1e-11)
        end
    end
end

function test_blsys(l)
    @testset "boundary layer equations" begin
        rng = Xoshiro(4)
        for mach in (0.0, 0.5), hvrat in (0.0, 0.35)
            s = settings(; mach)
            fortran_point!(l, s, 2412, 3.0; iterations = 4)
            l[:HVRAT] = hvrat
            counts = Dict{Symbol,Int}()
            for trial in 1:600
                kind = (:simi, :laminar, :transition, :forced, :turbulent, :wake, :te)[mod1(trial, 7)]
                sol = pull!(blank(l, s), l); iv = sol.interval
                x1 = 0.05 + 0.5rand(rng); dx = 0.02rand(rng) + 1e-3
                t1 = 10.0^(-3.6 + rand(rng)); h1 = kind in (:turbulent, :wake, :te) ? 1.3 + 2rand(rng) : 2.1 + 4rand(rng)
                u1 = 0.6 + 0.9rand(rng); laminar = kind in (:simi, :laminar, :transition, :forced)
                a1 = laminar ? 8.9rand(rng) : 0.0; c1 = 0.02 + 0.1rand(rng); dw = kind === :wake ? 1e-3rand(rng) : 0.0
                vary(v, f) = v * (1 + f * (rand(rng) - 0.5))
                st1 = (x1, a1, c1, t1, t1 * h1 + dw, dw, u1)
                st2 = (x1 + dx, a1 + 3rand(rng), vary(c1, 0.3), vary(t1, 0.2), vary(t1 * h1, 0.2) + dw, dw, vary(u1, 0.1))
                flags = (; SIMI = kind === :simi, TRAN = false, TURB = kind in (:turbulent, :wake, :te), WAKE = kind in (:wake, :te))
                for (n, v) in pairs(flags); l[n] = v; setproperty!(iv, Symbol(lowercase(String(n))), v); end
                xf = kind === :forced ? x1 + dx * rand(rng) : 10.0
                l[:XIFORC] = xf; iv.xiforc = xf; l[:BULE] = 1.0; iv.bule = 1.0
                k = kind in (:wake, :te) ? 3 : kind === :turbulent ? 2 : 1
                call(l, :BLPRV, st1...); call(l, :BLKIN); call(l, :BLVAR, k); call(l, :BLMID, k); l[:COM1] .= l[:COM2]
                X.set_primary!(iv, st1...); X.kinematics!(iv); X.secondary_variables!(iv, k); X.midpoint_friction!(iv, k); X.copy_station!(iv.s1, iv.s2)
                call(l, :BLPRV, st2...); call(l, :BLKIN)
                X.set_primary!(iv, st2...); X.kinematics!(iv)
                if kind in (:laminar, :transition, :forced)
                    call(l, :TRCHEK2); X.check_transition!(iv)
                    agree("TRCHEK2 $kind", sol, l; tol = 1e-9, parts = (:interval,)) || (@test false; break)
                    l[:TRAN] != 0 && (kind = :transition)
                end
                if kind === :te
                    call(l, :TESYS, 0.05, t1, t1 * h1); X.trailing_edge_equations!(iv, 0.05, t1, t1 * h1)
                else
                    call(l, :BLSYS); X.assemble_interval!(iv)
                end
                counts[kind] = get(counts, kind, 0) + 1
                ok = agree("$kind M=$mach", sol, l; tol = 1e-9, parts = (:interval,))
                @test ok
                ok || break
            end
            @test all(k -> get(counts, k, 0) > 20, (:simi, :laminar, :transition, :turbulent, :wake, :te))
            l[:HVRAT] = 0.0     # XFOIL never sets it, so it would leak into later tests
        end
    end
end

const VMALIAS = (:va, :vb, :vm, :vdel)
const STATE = (:panels, :bl, :op, :valid)

function test_marching(l)
    @testset "marching" begin
        for (des, alpha, kw) in ((2412, 3.0, (;)), (12, 0.5, (; mach = 0.3)), (4415, 8.0, (; reynolds = 3e5)), (2412, 2.0, (; xtrip = (0.2, 0.3))))
            s = settings(; kw...)
            fortran_point!(l, s, des, alpha; iterations = 1)
            for is in 1:2
                sol = pull!(blank(l, s), l); X.set_trip!(sol, is); call(l, :XIFSET, is); @test rel(sol.interval.xiforc, l[:XIFORC]) < 1e-11
            end
            same!(l, s, :IBLSYS, X.number_equations!; erase = ((:bl, :isys), (:bl, :nsys)))
            # start both marches from the inviscid edge velocity
            l[:UEDG] = l[:UINV]
            same!(l, s, :MRCHUE, X.march_direct!; tol = 1e-8, parts = STATE)
            same!(l, s, :MRCHDU, X.march_mixed!; tol = 1e-8, parts = STATE)
        end
        dstr = [0.001]; call(l, :DSLIM, dstr, 0.002, 1.0, 0.1, 1.02); @test rel(X.limit_dstar(0.001, 0.002, 0.1, 1.02), dstr[1]) < TOL
    end
end

function test_newton(l)
    @testset "newton" begin
        for fixed in (true, false), (des, alpha, kw) in ((2412, 3.0, (;)), (12, 1.0, (; mach = 0.3, vaccel = 0.0)), (4415, 6.0, (; reynolds = 5e5, re_type = 2)))
            s = settings(; kw...)
            fortran_point!(l, s, des, alpha; iterations = 3)
            l[:LALFA] = fixed; l[:CLSPEC] = l[:CL]
            sol = pull!(blank(l, s), l)
            nsys = Int(l[:NSYS])
            X.build_newton_system!(sol); call(l, :SETBL)
            @test agree("SETBL", sol, l; tol = 1e-7, parts = (:panels, :bl, :op, :valid, :newton), skip = (:rms, :max_change, :max_station, :max_side, :relaxation))
            pull!(sol, l); X.solve_newton_system!(sol); call(l, :BLSOLV)
            @test arraydiff(sol.newton.vdel[:, :, 1:nsys], l[:VDEL][:, :, 1:nsys]) < 1e-9
            pull!(sol, l); X.update_solution!(sol); call(l, :UPDATE)
            @test agree("UPDATE", sol, l; tol = 1e-10, parts = (:panels, :bl, :op, :valid, :newton), skip = VMALIAS)
        end
    end
end

function test_operating(l)
    @testset "operating point" begin
        for (rt, mt) in ((1, 1), (2, 1), (3, 1), (2, 2)), cl in (0.3, 1.1, -0.2)
            s = settings(; mach = 0.2, re_type = rt, mach_type = mt)
            fortran_point!(l, settings(), 2412, 2.0); push_settings!(l, s)
            sol = pull!(blank(l, s), l); a, b = zeros(1), zeros(1)
            call(l, :MRCL, cl, a, b); @test reldiff(X.set_mach_reynolds!(sol, cl), (a[1], b[1])) < TOL
            @test agree("MRCL", sol, l; parts = (:op,))
            call(l, :COMSET); X.set_compressibility!(sol); @test agree("COMSET", sol, l; parts = (:op,))
        end
        for kw in ((;), (; mach = 0.3), (; mach = 0.3, mach_type = 2, re_type = 2), (; viscous = false))
            s = settings(; kw...)
            fortran_point!(l, s, 4415, 3.0)
            l[:NW] = l[:N] ÷ 8 + 2      # the port always has room for the wake
            l[:ALFA] = 5DTOR; same!(l, s, :SPECAL, X.solve_alpha_inviscid!; tol = 1e-10, skip = WORK)
            l[:CLSPEC] = 0.9; same!(l, s, :SPECCL, X.solve_cl_inviscid!; tol = 1e-10, skip = WORK)
            same!(l, s, :CDCALC, X.integrate_drag!; erase = ((:op, :cd), (:op, :cd_friction))); same!(l, s, :TECALC, X.te_strengths!)
        end
    end
end

const ROUTINE_TESTS = (test_spline, test_linsolve, test_closures, test_geometry, test_panel, test_blsys, test_marching, test_newton, test_operating)

"Everything a user can read after a point, against the Fortran's own variables."
function test_public(l)
    for kw in ((;), (; mach = 0.4), (; xtrip = (0.2, 0.2)), (; viscous = false))
        s = settings(; kw...)
        fortran_point!(l, s, 4415, 5.0; iterations = s.viscous ? 20 : 0)
        sol = X.Solver(X.naca_airfoil(4415), s)
        r, c, n = X.solve_alpha!(sol, 5.0), X.pressures(sol), sol.panels.n
        @test r.converged
        @test abs(r.cl - l[:CL]) < 1e-9 && abs(r.cm - l[:CM]) < 1e-9 && abs(r.cd_pressure - l[:CDP]) < 1e-9
        @test r.mach == l[:MINF]
        @test maximum(abs, c.x .- l[:X][1:n]) < 1e-12 && maximum(abs, c.y .- l[:Y][1:n]) < 1e-12
        @test maximum(abs, c.cp_inviscid .- l[:CPI][1:n]) < 1e-9
        @test maximum(abs, c.cp .- l[s.viscous ? :CPV : :CPI][1:n]) < 1e-7
    end
end
