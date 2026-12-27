# SPDX-License-Identifier: GPL-2.0-or-later
# Math with Fortran's behaviour for bad numbers, used throughout this module instead of Base's.
#
# While iterating, XFOIL sometimes takes the root, logarithm or power of a negative number. Fortran gives
# NaN and carries on, and the next MAX or MIN limit often removes the NaN, so the point still converges.
# Base would throw a DomainError, and its max and min keep a NaN.

"Fortran `MAX(a, b)` as compiled: `b` unless `a > b`, so a NaN in `a` is dropped."
max(a::T, b::T) where {T<:AbstractFloat} = ifelse(a > b, a, b)
max(a, b) = Base.max(a, b)
max(a, b, c...) = max(max(a, b), c...)

"Fortran `MIN(a, b)` as compiled: `b` unless `a < b`, so a NaN in `a` is dropped."
min(a::T, b::T) where {T<:AbstractFloat} = ifelse(a < b, a, b)
min(a, b) = Base.min(a, b)
min(a, b, c...) = min(min(a, b), c...)

sqrt(x::T) where {T<:AbstractFloat} = x < 0 ? T(NaN) : Base.sqrt(x)
sqrt(x) = Base.sqrt(x)
log(x::T) where {T<:AbstractFloat} = x < 0 ? T(NaN) : Base.log(x)
log(x) = Base.log(x)
log10(x::T) where {T<:AbstractFloat} = x < 0 ? T(NaN) : Base.log10(x)
log10(x) = Base.log10(x)
sin(x::T) where {T<:AbstractFloat} = isfinite(x) ? Base.sin(x) : T(NaN)
sin(x) = Base.sin(x)
cos(x::T) where {T<:AbstractFloat} = isfinite(x) ? Base.cos(x) : T(NaN)
cos(x) = Base.cos(x)
function ^(x::T, y::T) where {T<:AbstractFloat}
    x < 0 && isfinite(y) && !isinteger(y) || return Base.:^(x, y)
    return isinf(x) ? Base.:^(-x, y) : T(NaN)
end
^(x, y) = Base.:^(x, y)
Base.literal_pow(::typeof(^), x, p::Val) = Base.literal_pow(Base.:^, x, p)    # keeps x^2 as x * x
