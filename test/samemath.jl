# SPDX-License-Identifier: GPL-2.0-or-later
# Included inside `module XFoil` by the strict tests, after src/fortran_math.jl: makes the port use the
# C runtime's math functions, as the Fortran does. Julia's own differ in the last bit, which hides
# small translation errors. With these, whole solutions agree with the Fortran bit for bit.
const SAMEMATH = true
import Libdl
for (f, c) in ((:log, "log"), (:exp, "exp"), (:sin, "sin"), (:cos, "cos"), (:tan, "tan"), (:tanh, "tanh"), (:sinh, "sinh"),
               (:cosh, "cosh"), (:atan, "atan"), (:acos, "acos"), (:asin, "asin"), (:log10, "log10"))
    @eval $f(x::Float64) = ccall(($c, "ucrtbase"), Float64, (Float64,), x)
    f in (:log, :log10, :sin, :cos) || @eval $f(x::Real) = Base.$f(x)
end
atan(y::Float64, x::Float64) = ccall((:atan2, "ucrtbase"), Float64, (Float64, Float64), y, x)
atan(y::Real, x::Real) = Base.atan(y, x)
# The Fortran library has its own copy of `pow`, which differs from ucrtbase about once in 6000 calls.
const POW = Libdl.dlsym(Libdl.dlopen(joinpath(@__DIR__, "..", "reference", "build", "dp", "xfoilref." * Libdl.dlext)), :xfpow_)
function ^(x::Float64, y::Float64)
    r = Ref(0.0)
    ccall(POW, Cvoid, (Ref{Float64}, Ref{Float64}, Ref{Float64}), x, y, r)
    return r[]
end
Base.literal_pow(::typeof(^), x::Float64, ::Val{4}) = ((x * x) * x) * x       # as flang computes X**4
