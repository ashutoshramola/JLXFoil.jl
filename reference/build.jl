# SPDX-License-Identifier: GPL-2.0-or-later
# Builds the original Fortran as shared libraries: reference/build/{dp,sp}/xfoilref.<ext>
using Libdl

const ROOT = dirname(@__DIR__)
const SRC = joinpath(ROOT, "source", "xfoil", "src")
const OUT = joinpath(@__DIR__, "build")
const FILES = split("xfoil xpanel xoper xtcam xgdes xqdes xmdes xsolve xbl xblsys xpol xplots pntops " *
                    "xgeom xutils modify blplot polplt aread naca spline plutil iopol gui sort dplot profil userio frplot0")
# Subroutines and COMMON blocks the tests use.
const EXPORTS = lowercase.(split("""
    INIT NACA LOAD PANGEN ABCOPY TECALC NCALC APCALC MRCL COMSET CPCALC CLCALC CDCALC SPECAL SPECCL VISCAL
    SPLINE SPLIND SPLINA TRISOL SEVAL DEVAL D2VAL CURV CURVS SINVRT SCALC SEGSPL SEGSPLD LEFIND SETEXP ATANC NACA4 NACA5
    GAUSS LUDCMP BAKSUB BLSOLV PSILIN PSWLIN GGCALC QWCALC QDCALC XYWAKE STFIND IBLPAN XICALC UICALC QVFUE QISET
    GAMQV STMOVE UESET SETBL IBLSYS MRCHUE MRCHDU XIFSET UPDATE DSLIM BLPINI TRCHEK2 AXSET BLSYS TESYS BLPRV BLKIN
    BLVAR BLMID TRDIF BLDIF DAMPL DAMPL2 HKIN DIL DILW HSL CFL DIT HST CFT HCT
    QMAT CR03 CR04 CR05 CR06 CR07 CR09 CR11 CR12 CI04 CL01 CR14 CR15 CI05 CL02 CR17 CI06 VMAT BLPAR
    XFQUIET XFPOW BLDUMP CPDUMP SAVE POLWRIT POLREAD SOPPS SSS SCHECK INSIDE GETXYF FLAP TGAP LERAD XLFIND GETCAM GETMAX SORTOL TCSCAL TCSET HIPNT V_VAR1 V_VAR2 V_VARA V_SAV V_VAR V_INT V_SYS"""))

function findflang()
    p = Sys.which("flang")
    p !== nothing && return p
    p = raw"C:\Program Files\LLVM\bin\flang.exe"
    isfile(p) || error("flang not found: install LLVM with flang, or put it on PATH")
    return p
end

function build(prec, flags; opt = ["-O2"])
    flang = findflang()
    dir = mkpath(joinpath(OUT, prec))
    objs = [joinpath(dir, f * ".obj") for f in [FILES; "stubs"]]
    Threads.@threads for f in FILES
        run(`$flang -c $opt $flags -I$SRC $(joinpath(SRC, f * ".f")) -o $(joinpath(dir, f * ".obj"))`)
    end
    run(`$flang -c $opt $flags $(joinpath(@__DIR__, "stubs.f")) -o $(joinpath(dir, "stubs.obj"))`)
    lib = joinpath(dir, "xfoilref." * Libdl.dlext)
    exports = Sys.iswindows() ? ["-Wl,/EXPORT:$(s)_" for s in EXPORTS] : String[]
    run(`$flang -shared $objs -o $lib $exports`)
    println("built ", lib)
end

if abspath(PROGRAM_FILE) == @__FILE__
    build("dp", ["-fdefault-real-8"])
    build("sp", String[])
    build("dp_native", ["-fdefault-real-8"]; opt = ["-O3", "-march=native"])   # for benchmark/speed.jl
end
