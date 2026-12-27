# SPDX-License-Identifier: GPL-2.0-or-later
# Files in XFOIL's formats, written by both programs.

"Whether two lines have the same columns, and numbers that differ by one unit of the last digit at most."
function same_line(ours, theirs)
    a, b = split(ours), split(theirs)
    length(ours) == length(theirs) && length(a) == length(b) || return false
    return all(zip(a, b)) do (p, q)
        p == q && return true
        x, y = tryparse(Float64, p), tryparse(Float64, q)
        x === nothing || y === nothing || !occursin('.', p) ? false : abs(x - y) <= 1.01 * max(last_digit(p), last_digit(q))
    end
end

"The value of one unit in the last digit of a printed number."
function last_digit(number)
    digits, exponent = match(r"\.(\d*)(?:[ED]([-+]?\d+))?$", number)
    return exp10(something(tryparse(Int, something(exponent, "0")), 0) - length(digits))
end

"Compares all kinds of files. Returns the number of lines compared."
function compare_files(l)
    dir, compared = mktempdir(), 0
    fortran_file(f) = cd(dir) do
        rm("f.txt"; force = true)
        f("f.txt")
        map(rstrip, readlines("f.txt"))
    end
    julia_lines(f, args...) = map(rstrip, split(sprint(f, args...), '\n')[1:end-1])
    strings(call_name, args, texts) = GC.@preserve args texts FortranRef.rawcall(Cvoid, FortranRef.dlsym(l.handle, call_name), map(a -> Ptr{Cvoid}(pointer(a)), args)..., map(t -> Ptr{Cvoid}(length(t)), texts)...)
    b(x) = FortranRef.box(l, x)
    function compare(theirs, ours)
        @test length(ours) == length(theirs)
        wrong = findall(.!same_line.(ours, theirs))
        @test isempty(wrong) || (foreach(i -> println("  ", ours[i], "\n  ", theirs[i]), first(wrong, 3)); false)
        compared += length(ours)
    end
    for (number, alpha, kw) in ((4415, 5.0, (;)), (2412, -3.0, (; mach = 0.4)), (12, 0.0, (; xtrip = (0.2, 0.3))), (23012, 12.0, (; reynolds = 1e6)))
        s = Settings{Float64}(; merge((; reynolds = 1e6), kw)...)
        fortran_setup!(l, number, s)
        @test fortran_point!(l, :alpha, alpha, true; extra = 3).converged
        sol = Solver(naca_airfoil(number), s)
        @test julia_point!(sol, :alpha, alpha; extra = 3).converged
        compare(fortran_file(f -> FortranRef.callstring(l, :BLDUMP, f)), julia_lines(save_boundary_layer, sol))
        compare(fortran_file(f -> FortranRef.callstring(l, :CPDUMP, f)), julia_lines(save_pressures, sol))
        name = Vector{UInt8}("f.txt")
        compare(fortran_file(_ -> strings(:save_, (b(1), name), (name,))), julia_lines(save_airfoil, sol))
    end
    l[:NW] = 0
    for kw in ((; mach = 0.2), (; re_type = 2, mach_type = 2, mach = 0.1, xtrip = (0.1, 0.55)), (; re_type = 3, ncrit = 5), (; reynolds = 0, viscous = false))
        s = Settings{Float64}(; merge((; reynolds = 1e6), kw)...)
        sol = Solver(naca_airfoil(2412), s)
        points = filter(r -> r.converged, polar!(sol, 2:9))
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
        ours = julia_lines(save_polar, sol, points)
        @test length(ours) == length(reference) == n + 12 && [i for i in eachindex(ours) if ours[i] != reference[i]] == [2]    # program name
        compared += length(ours)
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
    foil = naca_airfoil(4415)
    save_airfoil(path, foil)
    FortranRef.loadfile(l, path)
    @test l[:NB] == length(foil.x) && maximum(abs, l[:XB][1:length(foil.x)] - foil.x) < 1e-7
    return compared
end
