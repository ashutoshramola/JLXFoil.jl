# SPDX-License-Identifier: GPL-2.0-or-later
# Derivatives, root finding and splines: the tools everything else is written with.

"Marks the derivatives taken by [`linearize`](@ref)."
struct Slope end

"`x` as variable number `i` of `N`: arithmetic with it also carries the derivatives with respect to all `N`."
seed(x::T, i, ::Val{N}) where {T,N} = Dual{Slope}(x, Partials(ntuple(j -> T(i == j), Val(N))))

"""
    linearize(f, x) -> value, derivatives

The value of `f` at `x` and its exact derivatives, by automatic differentiation. For a static vector `x` the
derivatives are the gradient, or the Jacobian matrix if `f` returns a static vector too. For a number `x`, `f` may
also return several numbers.
"""
function linearize(f, x::T) where {T<:Real}
    return value_and_slope(f(seed(x, 1, Val(1))))
end
value_and_slope(y::Real) = value(y), partials(y, 1)
value_and_slope(y) = map(value, y), map(d -> partials(d, 1), y)

function linearize(f, x::StaticVector{N,T}) where {N,T}
    variables = similar_type(x, Dual{Slope,T,N})(ntuple(i -> seed(x[i], i, Val(N)), Val(N)))
    return values_and_jacobian(f(variables), Val(N))
end

values_and_jacobian(y::Real, ::Val{N}) where {N} = value(y), SVector{N}(ntuple(k -> partials(y, k), Val(N)))
function values_and_jacobian(y::StaticVector{M}, ::Val{N}) where {M,N}
    return map(value, y), SMatrix{M,N}(ntuple(k -> partials(y[mod1(k, M)], fld1(k, M)), Val(M * N)))
end

"The precision that a calculation with these arguments has. Derivatives do not matter, nor arguments without decimals."
floattype(args...) = promote_type(map(precision_of, args)...)
precision_of(x) = Union{}
precision_of(x::AbstractFloat) = typeof(x)
precision_of(x::Dual) = precision_of(value(x))

"""
    @anyprecision function f(x, ...) ... end

Lets formulas use plain decimals such as `0.29` and still work in the precision of their arguments. A decimal
would otherwise turn every `Float32` calculation into `Float64`.
"""
macro anyprecision(definition)
    signature = definition.args[1]
    while signature.head in (:where, :(::))
        signature = signature.args[1]
    end
    names = filter(a -> !(a isa Expr && a.head === :parameters), signature.args[2:end])
    name(a) = a isa Symbol ? a : a.head === :(::) && length(a.args) == 1 ? nothing : name(a.args[1])
    F = gensym("F")
    convert_decimals(x) = x
    convert_decimals(x::AbstractFloat) = :($F($x))
    convert_decimals(x::Expr) = Expr(x.head, map(convert_decimals, x.args)...)
    body = convert_decimals(definition.args[2])
    definition.args[2] = Expr(:block, __source__, :($F = floattype($(filter(!isnothing, map(name, names))...))), body)
    return esc(definition)
end

"Solve a few linear equations. If they have no solution, the result is not a number, instead of an error."
function solve_small(matrix::StaticMatrix, right)
    factors = lu(matrix; check = false)
    return any(iszero, diag(factors.U)) ? right * eltype(right)(NaN) : factors \ right
end

"""
    newton(f, x; tol, limit = Inf, accept = 0, iterations = 50)

Solve `f(x) = 0` with Newton's method. The result is accepted if a step is smaller than `tol` or a value not larger
than `accept`. No step is longer than `limit`. Returns `nothing` on failure.
"""
function newton(f, x; tol, limit = oftype(x, Inf), accept = zero(x), iterations = 50)
    for _ in 1:iterations
        y, slope = linearize(f, x)
        abs(y) <= accept && return x
        (iszero(slope) || !isfinite(slope) || !isfinite(y)) && return nothing
        step = clamp(-y / slope, -limit, limit)
        x += step
        abs(step) < tol && return x
    end
    return nothing
end

"The place between `yes` and `no` where `condition` stops being true, as exactly as the numbers allow."
function bisect(condition, yes, no)
    while true
        middle = (yes + no) / 2
        (middle == yes || middle == no) && return middle
        condition(middle) ? (yes = middle) : (no = middle)
    end
end

"""
    Spline(s, values)

A cubic spline that is called like a function: `f(s)`. The values can be real or complex. Two equal parameters in
a row mark a corner. See also [`derivative`](@ref).
"""
struct Spline{T<:Real,V<:Number}
    s::Vector{T}
    values::Vector{V}
    slopes::Vector{V}
end
Spline(s, values) = Spline(s, values, reduce(vcat, (smooth_slopes(s[r], values[r]) for r in smooth_pieces(s))))

"The index ranges between corners."
function smooth_pieces(s)
    corners = findall(iszero, diff(s))
    return [i:j for (i, j) in zip([1; corners .+ 1], [corners; length(s)])]
end

"Slopes that make the curvature continuous; the third derivative is zero in the first and the last interval."
function smooth_slopes(s, values)
    h, rise = diff(s), diff(values)
    n = length(h)
    n == 1 && return [rise; rise] ./ h
    before, after = 1:n-1, 2:n
    middle = @. 3 * (rise[after] * h[before] / h[after] + rise[before] * h[after] / h[before])
    matrix = Tridiagonal([h[after]; 1], [1; 2 .* (h[before] .+ h[after]); 1], [1; h[before]])
    return matrix \ [2rise[1] / h[1]; middle; 2rise[n] / h[n]]
end

"Slopes that let the curve swing little between its points: the mean of the neighbouring intervals' slopes."
function steady_slopes(s, values)
    k = diff(values) ./ diff(s)
    return [k[1]; (k[1:end-1] .+ k[2:end]) ./ 2; k[end]]
end

"The interval that holds `s`: its length, the place in it from 0 to 1, and the coefficients of the cubic."
function piece(f::Spline, s)
    i = clamp(searchsortedlast(f.s, s), 1, length(f.s) - 1)
    h = f.s[i+1] - f.s[i]
    rise = f.values[i+1] - f.values[i]
    return i, h, (s - f.s[i]) / h, rise, h * f.slopes[i] - rise, h * f.slopes[i+1] - rise
end

function (f::Spline)(s::Real)
    i, _, t, rise, a, b = piece(f, s)
    return f.values[i] + t * rise + t * (1 - t) * ((1 - t) * a - t * b)
end

"The first or second derivative of a spline at `s`."
function derivative(f::Spline, s::Real)
    _, h, t, rise, a, b = piece(f, s)
    return (rise + (1 - 4t + 3t^2) * a + t * (3t - 2) * b) / h
end
function derivative2(f::Spline, s::Real)
    _, h, t, _, a, b = piece(f, s)
    return ((6t - 4) * a + (6t - 2) * b) / h^2
end

"Whether a curve never falls. In each interval its slope is a parabola, which is smallest at one of the ends or at its vertex."
function never_falls(f::Spline)
    return all(1:length(f.s)-1) do i
        _, h, _, _, a, b = piece(f, f.s[i])
        vertex = iszero(a + b) ? zero(a) : clamp((2a + b) / (3 * (a + b)), 0, 1)
        all(t -> derivative(f, f.s[i] + t * h) >= 0, (0, vertex, 1))
    end
end

"Length of the parameter range."
span(f::Spline) = last(f.s) - first(f.s)

"The part of `z` along the direction `d`, times the length of `d`."
along(z, d) = real(z * conj(d))

"Curvature of a plane curve, 1 / radius, without its sign."
function curvature(curve::Spline{T,Complex{T}}, s) where {T}
    d = derivative(curve, s)
    return abs(imag(conj(d) * derivative2(curve, s))) / max(abs(d), T(0.001))^3
end
