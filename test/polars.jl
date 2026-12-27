# SPDX-License-Identifier: GPL-2.0-or-later
# Runs the polar cases through the original Fortran, as OPER's ASEQ and CSEQ commands do.
using .FortranRef: call, push_settings!
const DEG = pi / 180

"Returns one row per point: (alpha, cl, cd, cd_friction, cm, xtr_top, xtr_bottom, converged)."
function fortran_polar(l, foil, kw, (kind, values))
    call(l, :INIT)
    s = XFoil.Settings{Float64}(; viscous = haskey(kw, :reynolds), kw...)
    push_settings!(l, s)
    if foil isa Integer
        call(l, :NACA, foil)
    else
        FortranRef.loadfile(l, joinpath(FortranRef.ROOT, "source", "xfoil", "runs", foil))
        call(l, :PANGEN, false)
    end
    visc = s.viscous
    rows = Vector{Float64}[]
    failures = 0
    for v in values
        l[:LALFA] = kind === :alpha
        if kind === :alpha
            l[:ALFA] = v * DEG
        else
            l[:CLSPEC] = v
            call(l, :SPECCL)
        end
        abs(l[:ALFA] - l[:AWAKE]) > 1e-5 && (l[:LWAKE] = 0)
        abs(l[:ALFA] - l[:AVISC]) > 1e-5 && (l[:LVCONV] = 0)
        abs(l[:MINF] - l[:MVISC]) > 1e-5 && (l[:LVCONV] = 0)
        call(l, :SPECAL)
        visc && call(l, :VISCAL, s.max_iterations + 5)
        ok = !visc || l[:LVCONV] != 0
        push!(rows, [l[:ALFA] / DEG, l[:CL], visc ? l[:CD] : 0.0, visc ? l[:CDF] : 0.0, l[:CM],
                     visc ? l[:XOCTR][1] : NaN, visc ? l[:XOCTR][2] : NaN, ok])
        failures = ok ? 0 : failures + 1
        failures >= 4 && break
    end
    return rows
end

