# SPDX-License-Identifier: GPL-2.0-or-later
# Calls the original Fortran from Julia and copies state between its COMMON blocks and a Solver.
module FortranRef

using Libdl
using ..XFoil
using ..XFoil: Solver, Station, Interval

const ROOT = dirname(@__DIR__)
const SRC = joinpath(ROOT, "source", "xfoil", "src")
libpath(prec) = joinpath(ROOT, "reference", "build", prec, "xfoilref." * Libdl.dlext)
available(prec = "dp") = isfile(libpath(prec)) && isdir(SRC)

# Array size parameters from XFOIL.INC
const PARAMS = let IQX = 360, IWX = IQX ÷ 8 + 2
    Dict("IQX" => IQX, "IPX" => 5, "ISX" => 2, "IWX" => IWX, "IBX" => 4IQX, "IZX" => IQX + IWX,
         "IVX" => IQX ÷ 2 + IWX + 50, "NCOM" => 73)
end
evaldim(s) = (m = match(r"^(\d+)\*(\w+)$", s)) !== nothing ? parse(Int, m[1]) * PARAMS[m[2]] :
             haskey(PARAMS, s) ? PARAMS[s] : parse(Int, s)

struct Ref_{F}
    handle::Ptr{Cvoid}
    vars::Dict{Symbol,Array}
    scalars::Set{Symbol}
end

"Finds `COMMON/NAME/ A, B(10,2), ...` in an include file and returns [(name, dims)]."
function commonlayout(file, block)
    text = String[]
    active = false
    for line in eachline(joinpath(SRC, file))
        (isempty(line) || line[1] in "Cc*!") && continue
        line = split(line, '!')[1]
        if occursin(Regex("^ +COMMON\\s*/$(block)/"), line)
            active = true
            push!(text, replace(line, Regex("^ +COMMON\\s*/$(block)/") => ""))
        elseif active && length(line) > 5 && line[6] != ' '
            push!(text, line[7:end])
        elseif active
            break
        end
    end
    s = replace(join(text), " " => "")
    isempty(s) && error("COMMON /$block/ not found in $file")
    return [(Symbol(m[1]), m[2] === nothing ? () : Tuple(evaldim.(split(m[2], ','))))
            for m in eachmatch(r"([A-Z]\w*)(?:\(([^)]*)\))?", s)]
end

function load(prec = "dp")
    F = startswith(prec, "dp") ? Float64 : Float32
    h = dlopen(libpath(prec))
    vars = Dict{Symbol,Array}()
    scalars = Set{Symbol}()
    blocks = [("XFOIL.INC", b) for b in split("QMAT CR03 CR04 CR05 CR06 CR07 CR09 CR11 CR12 CI04 CL01 CR14 CR15 CI05 CL02 CR17 CI06 VMAT")]
    append!(blocks, [("XBL.INC", b) for b in split("V_VAR1 V_VAR2 V_VARA V_SAV V_VAR V_INT V_SYS")])
    for (file, block) in blocks
        E = startswith(block, "CI") || startswith(block, "CL") || block == "V_INT" ? Int32 : F
        p = Ptr{E}(dlsym(h, lowercase(block) * "_"))
        for (name, dims) in commonlayout(file, block)
            haskey(vars, name) && error("$name appears twice")
            vars[name] = unsafe_wrap(Array, p, isempty(dims) ? (1,) : dims)
            isempty(dims) && push!(scalars, name)
            p += sizeof(E) * prod(dims; init = 1)
        end
    end
    vm = pointer(vars[:VM])     # BIJ and CIJ share memory with VM
    iq, iz, iw = PARAMS["IQX"], PARAMS["IZX"], PARAMS["IWX"]
    vars[:BIJ] = unsafe_wrap(Array, vm, (iq, iz))
    vars[:CIJ] = unsafe_wrap(Array, vm + sizeof(F) * 3 * iz * (iz ÷ 2 - 1), (iw, iq))
    com(name) = unsafe_wrap(Array, pointer(vars[name]), 73)
    vars[:COM1], vars[:COM2] = com(:X1), com(:X2)
    lib = Ref_{F}(h, vars, scalars)
    null = Sys.iswindows() ? "NUL" : "/dev/null"
    callstring(lib, :XFQUIET, null)
    call(lib, :INIT)
    call(lib, :BLPINI)
    return lib
end

Base.getindex(l::Ref_, s::Symbol) = s in l.scalars ? l.vars[s][1] : l.vars[s]
Base.setindex!(l::Ref_, v, s::Symbol) = s in l.scalars ? (l.vars[s][1] = v) : (l.vars[s] .= v)

@generated rawcall(::Type{R}, f::Ptr{Cvoid}, a::Vararg{Ptr{Cvoid},N}) where {R,N} =
    :(ccall(f, R, ($(fill(Ptr{Cvoid}, N)...),), $((:(a[$i]) for i in 1:N)...)))

box(::Ref_{F}, x::Bool) where {F} = Int32[x]
box(::Ref_{F}, x::Integer) where {F} = Int32[x]
box(::Ref_{F}, x::AbstractFloat) where {F} = F[x]
box(::Ref_, x::Array) = x

"Calls a Fortran subroutine. Numbers are passed by reference; arrays may be written to."
call(l::Ref_, name::Symbol, args...) = callr(l, Cvoid, name, args...)
function callr(l::Ref_, ::Type{R}, name::Symbol, args...) where {R}
    b = map(a -> box(l, a), args)
    GC.@preserve b return rawcall(R, dlsym(l.handle, lowercase(String(name)) * "_"), map(x -> Ptr{Cvoid}(pointer(x)), b)...)
end
"Calls a Fortran REAL function."
callf(l::Ref_{F}, name::Symbol, args...) where {F} = callr(l, F, name, args...)
"Calls a subroutine whose first argument is a string; its length is a hidden last argument."
function callstring(l::Ref_, name::Symbol, str::String, args...)
    b = map(a -> box(l, a), args)
    c = Vector{UInt8}(str)
    GC.@preserve b c rawcall(Cvoid, dlsym(l.handle, lowercase(String(name)) * "_"), Ptr{Cvoid}(pointer(c)),
                             map(x -> Ptr{Cvoid}(pointer(x)), b)..., Ptr{Cvoid}(length(c)))
    return b
end

"Loads an airfoil file. XFOIL cuts long paths short and then silently keeps the old airfoil, so use the bare name."
function loadfile(l::Ref_, path)
    l[:NB] = 0
    cd(() -> callstring(l, :LOAD, basename(path), 0), dirname(path))
    l[:NB] > 0 || error("Fortran could not load $path")
    return l
end

"Zeroes panel data past the last airfoil node, where the Fortran keeps leftovers from earlier airfoils."
function clearwake!(l::Ref_)
    for v in (:X, :Y, :S, :XP, :YP, :NX, :NY, :APANEL)
        l[v][Int(l[:N])+1:end] .= 0
    end
    return l
end

# (part of Solver, field, Fortran name)
const FIELDS = [
    (:panels, [:x => :X, :y => :Y, :s => :S, :xs => :XP, :ys => :YP, :nx => :NX, :ny => :NY, :angle => :APANEL,
               :s_le => :SLE, :x_le => :XLE, :y_le => :YLE, :x_te => :XTE, :y_te => :YTE, :chord => :CHORD,
               :te_gap => :DSTE, :te_normal => :ANTE, :te_stream => :ASTE, :sharp => :SHARP, :wake_gap => :WGAP]),
    (:inviscid, [:gamma_unit => :GAMU, :gamma => :GAM, :gamma_alpha => :GAM_A, :psi0 => :PSIO, :aij => :AIJ, :pivot => :AIJPIV,
                 :dij => :DIJ, :q_unit => :QINVU, :q => :QINV, :q_alpha => :QINV_A, :q_visc => :QVIS, :cp_inv => :CPI,
                 :cp_visc => :CPV, :sigte => :SIGTE, :gamte => :GAMTE, :sigte_alpha => :SIGTE_A, :gamte_alpha => :GAMTE_A,
                 :s_stag => :SST, :s_stag_go => :SST_GO, :s_stag_gp => :SST_GP, :i_stag => :IST, :dzdg => :DZDG,
                 :dzdm => :DZDM, :dqdg => :DQDG, :dqdm => :DQDM, :qtan1 => :QTAN1, :qtan2 => :QTAN2]),
    (:bl, [:xi => :XSSI, :ue => :UEDG, :ue_inv => :UINV, :ue_inv_alpha => :UINV_A, :mass => :MASS, :theta => :THET,
           :dstar => :DSTR, :ctau => :CTAU, :delta => :DELT, :theta_star => :TSTR, :uslip => :USLP, :tau => :TAU,
           :dissipation => :DIS, :ctau_eq => :CTQ, :vti => :VTI, :ipan => :IPAN, :isys => :ISYS, :ite => :IBLTE,
           :nbl => :NBL, :itran => :ITRAN, :nsys => :NSYS, :forced => :TFORCE, :xtr => :XOCTR, :ytr => :YOCTR,
           :xi_tr => :XSSITR]),
    (:newton, [:va => :VA, :vb => :VB, :vdel => :VDEL, :vm => :VM, :vz => :VZ, :rms => :RMSBL, :max_change => :RMXBL,
               :max_station => :IMXBL, :max_side => :ISMXBL, :relaxation => :RLX]),
    (:op, [:fixed_alpha => :LALFA, :alpha => :ALFA, :cl_spec => :CLSPEC, :cl => :CL, :cm => :CM, :cd => :CD,
           :cd_friction => :CDF, :cd_pressure => :CDP, :cl_alpha => :CL_ALF, :cl_msq => :CL_MSQ, :mach => :MINF,
           :mach_cl => :MINF_CL, :re => :REINF, :re_cl => :REINF_CL, :tklam => :TKLAM, :tkl_msq => :TKL_MSQ,
           :cp_sonic => :CPSTAR, :q_sonic => :QSTAR, :alpha_wake => :AWAKE, :alpha_visc => :AVISC, :mach_visc => :MVISC]),
    (:valid, [:gamma_unit => :LGAMU, :aij => :LQAIJ, :dij_airfoil => :LADIJ, :dij_wake => :LWDIJ, :wake => :LWAKE,
              :ipan => :LIPAN, :bl => :LBLINI, :converged => :LVCONV]),
    (:interval, [f => Symbol(uppercase(String(f))) for f in fieldnames(Interval)
                 if !(f in (:s1, :s2, :save1, :save2, :con, :fix_dilw, :work1, :work2, :work3, :work4, :workv))]),
]
const SETTINGS = [:npanel => :NPAN, :bunching => :CVPAR, :te_density => :CTERAT, :refine_density => :CTRRAT, :viscous => :LVISC,
                  :reynolds => :REINF1, :mach => :MINF1, :re_type => :RETYP, :mach_type => :MATYP, :ncrit => :ACRIT,
                  :amplification_model => :IDAMP, :wake_length => :WAKLEN, :xref => :XCMREF, :yref => :YCMREF,
                  :max_iterations => :ITMAX, :vaccel => :VACCEL]
const STATIONS = [:s1 => :COM1, :s2 => :COM2]

"Copies the Julia settings to the Fortran."
function push_settings!(l::Ref_, s)
    for (f, n) in SETTINGS
        l[n] = getproperty(s, f)
    end
    l[:XSTRIP] = collect(s.xtrip)
    l[:XSREF1], l[:XSREF2] = s.refine_top
    l[:XPREF1], l[:XPREF2] = s.refine_bottom
    return l
end

"Copies the complete Fortran state into `sol`."
function pull!(sol::Solver{T}, l::Ref_) where {T}
    for (part, fields) in FIELDS, (f, n) in fields
        obj = getproperty(sol, part)
        v = getproperty(obj, f)
        v isa AbstractArray ? (v .= view(l[n], axes(v)...)) : setproperty!(obj, f, v isa Bool ? l[n] != 0 : l[n])
    end
    sol.inviscid.bij .= view(l[:BIJ], axes(sol.inviscid.bij)...)
    iv = sol.interval
    for (f, n) in STATIONS
        setstation!(getproperty(iv, f), l[n])
    end
    setstation!(iv.save1, l[:C1SAV]); setstation!(iv.save2, l[:C2SAV])
    return sol
end
setstation!(st::Station, a) = (for (i, f) in enumerate(fieldnames(Station)); setproperty!(st, f, a[i]); end; st)

"""
Largest difference per field between `sol` and the Fortran, relative to the field's largest value.
Returns the fields worse than `tol` as `(name, relative difference, index)`, worst first.
"""
function differences(sol::Solver, l::Ref_; tol = 1e-12, parts = nothing, skip = ())
    bad = Tuple{String,Float64,Any}[]
    function check(name, a, b)
        if a isa AbstractArray
            b = view(b, axes(a)...)
            isempty(a) && return
            scale = max(maximum(x -> isfinite(x) ? abs(float(x)) : 0.0, b), 1e-300)
            d, i = findmax(((x, y),) -> isequal(x, y) || x == y ? 0.0 : (e = abs(float(x) - float(y)) / scale; isnan(e) ? Inf : e), collect(zip(a, b)))
        else
            i = nothing
            # below 1e-3 compare absolutely: the leading edge height of a symmetric airfoil is 0 or 1e-17
            d = a == b ? 0.0 : abs(float(a) - float(b)) / max(abs(float(b)), 1e-3)
            isnan(d) && (d = Inf)
        end
        d > tol && push!(bad, (name, d, i))
    end
    for (part, fields) in FIELDS, (f, n) in fields
        (parts !== nothing && !(part in parts)) || f in skip || check("$part.$f", getproperty(getproperty(sol, part), f), l[n])
    end
    if parts === nothing || :interval in parts
        for (st, n) in STATIONS, (i, f) in enumerate(fieldnames(Station))
            f in skip || check("interval.$st.$f", getproperty(getproperty(sol.interval, st), f), l[n][i])
        end
    end
    return sort!(bad; by = x -> -x[2])
end

end # module
