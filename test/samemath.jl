# SPDX-License-Identifier: GPL-2.0-or-later
# Included inside `module XFoil` by the strict tests, before the source files: makes the port use the
# C runtime's math functions, as the Fortran does. Julia's own differ in the last bit, which hides
# small translation errors. With these, most routines agree with the Fortran bit for bit.
const SAMEMATH = true
for (f, c) in ((:log, "log"), (:exp, "exp"), (:sin, "sin"), (:cos, "cos"), (:tan, "tan"), (:tanh, "tanh"), (:sinh, "sinh"),
               (:cosh, "cosh"), (:atan, "atan"), (:acos, "acos"), (:asin, "asin"), (:log10, "log10"))
    @eval $f(x::Float64) = ccall(($c, "ucrtbase"), Float64, (Float64,), x)
    @eval $f(x::Real) = Base.$f(x)
end
atan(y::Float64, x::Float64) = ccall((:atan2, "ucrtbase"), Float64, (Float64, Float64), y, x)
atan(y::Real, x::Real) = Base.atan(y, x)
^(x::Float64, y::Float64) = ccall((:pow, "ucrtbase"), Float64, (Float64, Float64), x, y)
^(x, y) = Base.:^(x, y)
