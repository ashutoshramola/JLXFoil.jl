# SPDX-License-Identifier: GPL-2.0-or-later
# Random airfoils, conditions and sequences through both programs. Each case is reproducible from its number.
# To run more: julia test/strict.jl random FIRST LAST
using Random
using .FortranRef: call, push_settings!

const RAD = pi / 180
pick(r, xs...) = rand(r, xs)

"Airfoil, settings and a sequence of points and setting changes for case number `c`."
function random_case(c)
    r = Xoshiro(c)
    des = rand(r) < 0.8 ? 1000rand(r, 0:6) + 100rand(r, 2:6) + rand(r, 5:21) : pick(r, 21000, 22000, 23000, 24000, 25000) + rand(r, 6:21)
    rand(r) < 0.15 && (des = rand(r, 5:21))
    kw = (; reynolds = 10.0^(4.7 + 3rand(r)), mach = rand(r) < 0.5 ? 0.0 : 0.6rand(r), ncrit = pick(r, 9.0, 9.0, 4.0, 1.0, 12.0),
          npanel = pick(r, 160, 160, 100, 220, 131), xtrip = rand(r) < 0.7 ? (1.0, 1.0) : (rand(r), rand(r)),
          re_type = pick(r, 1, 1, 1, 2, 3), mach_type = pick(r, 1, 1, 1, 2, 3), amplification_model = pick(r, 0, 0, 1),
          vaccel = pick(r, 0.01, 0.01, 0.0), wake_length = pick(r, 1.0, 1.0, 2.0), te_density = pick(r, 0.15, 0.15, 0.3), xref = pick(r, 0.25, 0.0))
    steps = Any[]
    a = 16rand(r) - 6
    for _ in 1:4
        push!(steps, rand(r) < 0.8 ? (:alpha, a) : (:cl, 1.4rand(r) - 0.2))
        a += pick(r, 1.0, 0.5, -1.0, 2.0, 0.0, 6.0)
        rand(r) < 0.25 && push!(steps, pick(r, (:ncrit, 5.0), (:reynolds, 2.0e6), (:mach, 0.25), (:xtrip, (0.3, 0.5)), (:restart, 0)))
    end
    return des, kw, steps
end

"One menu command in the Fortran. Returns the results, or `nothing` for a changed setting."
function fortran_step(l, k, v)
    if !(k in (:alpha, :cl))
        k === :restart && (l[:LBLINI] = 0; l[:LIPAN] = 0)
        k === :xtrip && (l[:XSTRIP] = collect(v))
        k === :ncrit && (l[:ACRIT] = v)
        k === :reynolds && (l[:REINF1] = v)
        k === :mach && (l[:MINF1] = v)
        l[:LVCONV] = 0
        return nothing
    end
    l[:LALFA] = k === :alpha
    if k === :alpha
        l[:ALFA] = v * RAD
        call(l, :SPECAL)
    else
        l[:CLSPEC] = v; l[:ALFA] = 0.0
        call(l, :SPECCL)
    end
    abs(l[:ALFA] - l[:AWAKE]) > 1e-5 && (l[:LWAKE] = 0)
    abs(l[:ALFA] - l[:AVISC]) > 1e-5 && (l[:LVCONV] = 0)
    abs(l[:MINF] - l[:MVISC]) > 1e-5 && (l[:LVCONV] = 0)
    call(l, :VISCAL, 20)
    return (l[:ALFA] / RAD, l[:CL], l[:CD], l[:CM], l[:XOCTR][1], l[:XOCTR][2]), l[:LVCONV] != 0
end

function julia_step(sol, k, v)
    k === :restart && return (XFoil.restart!(sol); nothing)
    k in (:alpha, :cl) || return (setproperty!(sol.settings, k, v); nothing)
    r = k === :alpha ? XFoil.solve_alpha!(sol, v) : XFoil.solve_cl!(sol, v)
    return (r.alpha, r.cl, r.cd, r.cm, r.xtr_top, r.xtr_bottom), r.converged
end

"""
Runs the cases and counts what happened. A point is `clean` until one in its sequence fails: after that,
rounding alone can send the two programs different ways, so differences are counted separately.
"""
function compare_random(l, cases; verbose = true)
    n = (; points = Ref(0), converged = Ref(0), flag_differs = Ref(0), flag_differs_later = Ref(0), number_differs = Ref(0), nan = Ref(0), recovered = Ref(0), worst = Ref(0.0), worst_later = Ref(0.0), identical = Ref(0))
    for c in cases
        des, kw, steps = random_case(c)
        s = XFoil.Settings{Float64}(; kw...)
        call(l, :INIT); push_settings!(l, s); call(l, :NACA, des)
        sol = XFoil.Solver(XFoil.naca_airfoil(des), s)
        clean = true
        for (k, v) in steps
            f, j = fortran_step(l, k, v), julia_step(sol, k, v)
            f === nothing && continue
            n.points[] += 1
            if any(isnan, f[1])         # the Fortran never recovers from this; the port should
                n.nan[] += 1
                n.recovered[] += all(isfinite, julia_step(sol, :alpha, 1.0)[1])
                break
            end
            d = maximum(abs, f[1] .- j[1])
            n.identical[] += isequal(f, j)
            if f[2] != j[2]
                clean ? (n.flag_differs[] += 1) : (n.flag_differs_later[] += 1)
                clean && verbose && println("  case $c ($des, $k $v): converged in ", f[2] ? "Fortran" : "Julia", " only")
            elseif f[2]
                n.converged[] += 1
                worst = clean ? n.worst : n.worst_later
                worst[] = max(worst[], d)
                clean && !(d <= 1e-4) && (n.number_differs[] += 1; verbose && println("  case $c ($des, $k $v): ", f[1], " ", j[1]))
            end
            f[2] && j[2] || (clean = false)
        end
    end
    return map(getindex, n)
end
