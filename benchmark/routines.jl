# SPDX-License-Identifier: GPL-2.0-or-later
# Times the main routines on their own, from identical states. None of them prints anything.
# usage: julia --project=. benchmark/routines.jl      (needs reference/build)
using XFoil, Printf
include("../test/fortran.jl")
using .FortranRef: call, push_settings!, pull!

const L = FortranRef.load("dp")
s = XFoil.Settings{Float64}(; viscous = true, reynolds = 1e6)
push_settings!(L, s)
call(L, :NACA, 2412)
L[:ALFA] = 4pi / 180; L[:LALFA] = 1
call(L, :SPECAL); L[:LWAKE] = 0; L[:LVCONV] = 0
call(L, :VISCAL, 3)
const SOL = XFoil.Solver(XFoil.Airfoil("", [0.0], [0.0]), s, XFoil.Panels{Float64}(Int(L[:N])))
pull!(SOL, L)
const VARS = (:VA, :VB, :VM, :VDEL, :VZ, :THET, :DSTR, :CTAU, :UEDG, :MASS, :ITRAN, :LQAIJ, :LADIJ, :LWDIJ)
const SAVED = Dict(v => copy(L.vars[v]) for v in VARS)
const START = deepcopy(SOL)
resetf!() = for v in VARS; copyto!(L.vars[v], SAVED[v]); end
function resetj!()
    for part in (:newton, :bl), f in fieldnames(typeof(getfield(SOL, part)))
        a, b = getfield(getfield(SOL, part), f), getfield(getfield(START, part), f)
        a isa Array ? copyto!(a, b) : setfield!(getfield(SOL, part), f, b)
    end
    SOL.valid = deepcopy(START.valid)
end

function best(reset!, f; seconds = 1.0)
    t = Inf; stop = time() + seconds
    while time() < stop
        reset!(); t = min(t, @elapsed f())
    end
    return 1e3t
end
@printf("%-34s %10s %10s %7s %12s\n", "routine", "Fortran ms", "Julia ms", "ratio", "Julia bytes")
for (name, f!, what) in ((:GGCALC, XFoil.solve_unit_vorticity!, "panel matrix and solution"), (:QDCALC, XFoil.source_influence!, "source influence"),
                         (:SETBL, XFoil.build_newton_system!, "build Newton system"), (:BLSOLV, XFoil.solve_newton_system!, "solve Newton system"))
    fp = Symbol(name)
    tf = best(resetf!, () -> call(L, fp)); tj = best(resetj!, () -> f!(SOL))
    resetj!(); bytes = @allocated f!(SOL)
    @printf("%-34s %10.3f %10.3f %7.2f %12d\n", "$name ($what)", tf, tj, tj / tf, bytes)
end
