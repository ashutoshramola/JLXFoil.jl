# SPDX-License-Identifier: GPL-2.0-or-later
# Calls the original Fortran from Julia: its subroutines, and the variables in its COMMON blocks.
module FortranRef

using Libdl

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

# setting, Fortran name
const SETTINGS = [:npanel => :NPAN, :bunching => :CVPAR, :te_density => :CTERAT, :refine_density => :CTRRAT, :viscous => :LVISC,
                  :reynolds => :REINF1, :mach => :MINF1, :re_type => :RETYP, :mach_type => :MATYP, :ncrit => :ACRIT,
                  :amplification_model => :IDAMP, :wake_length => :WAKLEN, :xref => :XCMREF, :yref => :YCMREF,
                  :max_iterations => :ITMAX]

"Copies the Julia settings to the Fortran."
function push_settings!(l::Ref_, s)
    for (f, n) in SETTINGS
        l[n] = getproperty(s, f)
    end
    l[:XSTRIP] = collect(s.xtrip)
    l[:XSREF1], l[:XSREF2] = s.refine_top
    l[:XPREF1], l[:XPREF2] = s.refine_bottom
    l[:HVRAT] = s.hvrat
    return l
end

end # module
