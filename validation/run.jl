# SPDX-License-Identifier: GPL-2.0-or-later
# Judges the results of JLXFoil.jl against exact solutions, measurements and the original Fortran, and writes docs/VALIDATION.md.
# The tests in `test` ask whether the code works. This asks whether the numbers are right.
#
# usage: julia --project=. validation/run.jl [exact] [measurements] [fortran] [cases=1:60]
# Without a name it runs everything and writes the report. The comparison with the Fortran uses the library in reference/build if it
# is there, and the stored polars in any case.
using JLXFoil, LinearAlgebra, Logging, Printf, Test
using JLXFoil: SVector
BLAS.set_num_threads(1)     # a few of the random points depend on the rounding, which changes with the number of threads
include("exact.jl")
include("measurements.jl")
include("fortran_library.jl")
include("../test/random_cases.jl")
include("fortran.jl")
include("cases.jl")
include("design.jl")
include("files.jl")

table(io, head, lines) = (println(io, "| ", join(head, " | "), " |\n|", "---:|"^length(head)); foreach(l -> println(io, "| ", join(l, " | "), " |"), lines); println(io))
sci(x) = x == 0 ? "0" : @sprintf("%.0e", x)
f(x, digits) = string(round(x; digits))
percent(x, reference) = @sprintf("%+.1f %%", 100 * (x / reference - 1))

function exact(io)
    println(io, "## Exact solutions\n\nNo airfoil program is involved here: the reference values follow from formulas.\n")
    println(io, "### Potential flow: Kármán–Trefftz airfoils at 4°\n\nThe error in lift halves with twice as many panels.\n")
    lines = []
    for (name, center, angle) in (("cambered, 10° trailing edge", -0.08 + 0.08im, 10), ("symmetric, 15° trailing edge", -0.1 + 0.0im, 15))
        r = potential_flow(KarmanTrefftz(center, deg2rad(angle)))
        for p in r
            push!(lines, (name, p.npanel, f(p.cl, 5), f(p.exact, 5), sci(p.cl_error), sci(p.cp_error)))
        end
        @test r[end].cl_error < 1e-3 && r[end].cp_error < 1e-3
        @test r[1].cl_error > 1.8r[2].cl_error > 3.2r[3].cl_error
        @test r[1].cp_error > 3r[2].cp_error > 6r[3].cp_error
    end
    table(io, ("airfoil", "panels", "CL", "exact", "error", "rms error of Cp"), lines)

    println(io, "### Laminar boundary layers: Falkner–Skan flows u = x^m\n\nXFOIL's formulas are fits to these flows, so a small difference remains.\n")
    lines = []
    for (name, m) in (("slowing down", -0.05), ("flat plate (Blasius)", 0.0), ("wedge of 90°", 1 / 3), ("stagnation point (Hiemenz)", 1.0))
        exact, ours = similar_layer(m)
        push!(lines, (name, f(m, 2), (x for q in (:θ, :H, :cf) for x in (f(ours[q], 4), f(exact[q], 4)))...))
        @test all(q -> isapprox(ours[q], exact[q]; rtol = 0.025), (:θ, :H, :cf))
    end
    table(io, ("flow", "m", "θ√Re/x", "exact", "H", "exact", "cf√Re", "exact"), lines)

    println(io, "### Turbulent flat plate\n\nFriction against the formula of Kármán and Schoenherr, which describes measurements.\n")
    plate = flat_plate()
    @test all(p -> isapprox(p.cf, p.formula; rtol = 0.1), plate) && length(plate) == 4
    table(io, ("Re_θ", "cf", "formula", "difference", "H"), [(Int(p.rt), f(p.cf, 5), f(p.formula, 5), percent(p.cf, p.formula), f(p.H, 3)) for p in plate])

    println(io, "### Number of panels: NACA 2412, Re = 1e6, 4°\n")
    r = refinement()
    @test all(p -> p.result.converged, r)
    @test abs(r[3].result.cl - r[end].result.cl) < 1e-3 && abs(r[3].result.cd - r[end].result.cd) < 5e-5
    table(io, ("panels", "CL", "CD"), [(p.npanel, f(p.result.cl, 4), f(p.result.cd, 6)) for p in r])
end

function measurements(io)
    println(io, "## Measurements\n\nThese differences say how good the method is, not only how good the program is: XFOIL has the same ones.\nThe sources are named in the files in `validation/data`.\n")
    println(io, "### NACA 0012, transition fixed at 5 % chord, Re = 6e6, Mach 0.15 (Ladson, NASA TM 4074)\n")
    points = filter(p -> p.result.converged, ladson())
    @test length(points) == length(ladson())
    shown = filter(p -> p.grit == 80, points)
    table(io, ("α", "CL measured", "CL", "CD measured", "CD", "difference"), [(p.alpha, f(p.cl, 3), f(p.result.cl, 3), f(p.cd, 5), f(p.result.cd, 5), percent(p.result.cd, p.cd)) for p in shown])
    low = filter(p -> abs(p.alpha) < 12.5, points)
    drag, slope = rms([p.result.cd / p.cd - 1 for p in low]), sum(p.result.cl * p.cl for p in low) / sum(p.cl^2 for p in low)
    @printf(io, "The table shows one of three kinds of grit. Over all three, up to 12°, the drag differs by %.1f %% (root mean square), and\nthe lift is %.1f %% larger than measured.\n\n", 100drag, 100(slope - 1))
    @test drag < 0.06 && 1 < slope < 1.1

    println(io, "### NACA 0012, pressure on the upper surface, Re = 2.88e6 (Gregory and O'Reilly, ARC R&M 3726)\n")
    curves = gregory()
    behind(g) = [q.cp - q.computed for q in g.points if q.x > 0.02]
    table(io, ("α", "CL", "lowest Cp measured", "computed at the same places", "rms difference behind 2 % chord"),
          [(Int(g.alpha), f(g.result.cl, 3), f(minimum(q -> q.cp, g.points), 2), f(minimum(q -> q.computed, g.points), 2), f(rms(behind(g)), 3)) for g in curves])
    println(io, "The measured values were digitised from a photocopy, and close to the nose the pressure changes too quickly for that.\n")
    @test all(g -> g.result.converged && rms(behind(g)) < 0.15, curves)

    println(io, "### Eppler 387 with laminar separation bubbles (UIUC Low-Speed Airfoil Tests, volume 1)\n\nAngles from -3° to 7°. Points that do not converge are left out.\n")
    lines = []
    for s in uiuc()
        good = filter(p -> p.result.converged, s.points)
        push!(lines, (Int(s.reynolds), "$(length(good)) of $(length(s.points))", f(rms([p.result.cl - p.cl for p in good]), 3),
                      f(sum(p -> p.cd, good) / length(good), 4), f(sum(p -> p.result.cd, good) / length(good), 4), @sprintf("%.1f %%", 100rms([p.result.cd / p.cd - 1 for p in good]))))
        @test length(good) >= length(s.points) - 1
        @test rms([p.result.cd / p.cd - 1 for p in good]) < 0.1
        @test rms([p.result.cl - p.cl for p in good]) < 0.12
    end
    table(io, ("Re", "points", "rms difference of CL", "mean CD measured", "mean CD", "rms difference of CD"), lines)
end

# The limits for the random cases are wider, because some of them settle very slowly.
const POLAR_LIMITS = (alpha = 2e-6, cl = 2e-7, cd = 2e-8, cd_pressure = 2e-8, cm = 1e-7, xtr_top = 5e-6, xtr_bottom = 5e-6)
const LIMITS = (alpha = 2e-5, cl = 2e-6, cd = 5e-7, cd_pressure = 5e-7, cm = 2e-6, xtr_top = 5e-5, xtr_bottom = 5e-5)

function fortran(io; cases = 1:60)
    println(io, "## The original Fortran\n\nBoth programs solve the same discrete equations. Here both are iterated beyond XFOIL's own tolerance, so that only real\ndifferences remain. The library is XFOIL 6.97, compiled in double precision.\n")
    println(io, "### Polars\n\nLargest differences over all points that converge in both programs.\n")
    stored, lines = stored_polars(), []
    for (name, foil, kw, sweep) in POLAR_CASES
        theirs = stored[name]
        ours = with_logger(() -> julia_polar(foil, kw, sweep; extra = 3), NullLogger())[1:length(theirs)]
        both = filter(!isnothing, difference.(theirs, ours; viscous = Settings{Float64}(; kw...).viscous))
        worst = NamedTuple{QUANTITIES}(map(q -> maximum(d -> d[q], both), QUANTITIES))
        push!(lines, (name, "$(count(p -> p.converged, theirs)) of $(length(theirs))", count(p -> p.converged, ours), map(sci, values(worst))...))
        @testset "$name" begin
            @test within(worst, POLAR_LIMITS)
            @test all(((f, j),) -> j.converged || !f.converged, zip(theirs, ours))      # every point, not only as many
        end
    end
    names = ("α", "CL", "CD", "CD pressure", "Cm", "x top", "x bottom")
    table(io, ("polar", "converged", "here", names...), lines)

    FortranRef.available() || return println(io, "The other comparisons need the Fortran library (`reference/build.jl`).\n")
    l = FortranRef.load("dp")
    pairs, only_here, counts = with_logger(() -> compare_random(l, cases), NullLogger())
    agree(p) = within(p.difference, LIMITS)
    different, pairs = filter(!agree, pairs), filter(agree, pairs)
    explained = with_logger(() -> filter(p -> fortran_finds(l, p, LIMITS), different), NullLogger())
    println(io, "### Random airfoils and conditions\n\nCases $(first(cases)) to $(last(cases)), $(3length(cases)) points: Reynolds numbers from 5e4 to 5e7, Mach numbers up to 0.6, transition, panels, given angle or\ngiven lift. $(counts[:both]) points converge in both programs, $(counts[:julia]) only here, $(counts[:fortran]) only in the Fortran, $(counts[:none]) in neither.\n")
    confirmed = with_logger(() -> count(p -> fortran_finds(l, p, LIMITS), only_here), NullLogger())
    println(io, "In $confirmed of the $(length(only_here)) points that converge only here, the Fortran arrives at the same result if it comes from a neighbouring angle.\n")
    isempty(different) || println(io, "$(length(different)) of the points that converge in both have different results, and are not part of the table. In $(length(explained)) of them the Fortran arrives\nat the result of JLXFoil.jl, too, if it comes from a neighbouring angle: the flow has several solutions, or settles very slowly.\n")
    isempty(different) || table(io, ("case", "airfoil", "α Fortran", "α", "CL Fortran", "CL", "CD Fortran", "CD"), [(p.case, "NACA $(p.foil)", f(p.fortran.alpha, 3), f(p.julia.alpha, 3), f(p.fortran.cl, 4), f(p.julia.cl, 4), f(p.fortran.cd, 5), f(p.julia.cd, 5)) for p in different])
    of(q, part) = sort([p.difference[q] for p in pairs])[ceil(Int, part * length(pairs))]
    table(io, ("difference", names...), [(name, (sci(of(q, part)) for q in QUANTITIES)...) for (name, part) in (("median", 0.5), ("90 %", 0.9), ("99 %", 0.99), ("largest", 1.0))])
    @test counts[:julia] >= counts[:fortran]
    @test confirmed >= 0.75 * length(only_here)
    @testset "random cases" begin
        @test length(pairs) > length(cases)
        for p in different
            @test p in explained || (println("case $(p.case) NACA $(p.foil) $(p.kind) $(p.value): ", p.difference); false)
        end
    end

    println(io, "### Shape tools\n\nLargest distance between the points of the two shapes. `TGAP` and `HIPNT` differ because the Fortran is inexact there, see\n[PARITY.md](PARITY.md).\n")
    table(io, ("command", "shapes", "largest difference"), [(name, count, sci(largest)) for (name, (count, largest)) in compare_design(l)])

    lines = compare_files(l)
    println(io, "### Files\n\nThe files for polars, coordinates, pressures and boundary layers have XFOIL's format: $lines lines have the same columns, and numbers that\nagree up to rounding. XFOIL reads the polars and coordinates back.\n")
end

const PARTS = (; exact, measurements, fortran)

function main(args)
    chosen = filter(p -> string(p) in args, keys(PARTS))
    everything = isempty(chosen)
    range = findfirst(startswith("cases="), args)
    options = range === nothing ? (;) : (; cases = UnitRange(parse.(Int, split(args[range][7:end], ':'))...))
    report = IOBuffer()
    println(report, "# Validation\n\nWritten by `validation/run.jl` with Julia $VERSION. Do not edit.\n")
    results = @testset "validation" begin
        for part in (everything ? keys(PARTS) : chosen)
            @testset "$part" begin
                part === :fortran ? fortran(report; options...) : PARTS[part](report)
            end
        end
    end
    text = rstrip(String(take!(report))) * "\n"
    everything ? write(joinpath(@__DIR__, "..", "docs", "VALIDATION.md"), text) : print(text)
    return results
end
main(ARGS)
