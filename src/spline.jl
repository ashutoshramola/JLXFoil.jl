# SPDX-License-Identifier: GPL-2.0-or-later

"""
    spline!(xs, x, s)

Calculate cubic spline derivatives `xs = dx/ds` for `x(s)` using zero second-derivative
end conditions.
Fortran: `SPLINE` (spline.f)
"""
function spline!(xs::AbstractVector{T}, x::AbstractVector{T}, s::AbstractVector{T}) where {T}
    n = length(s)
    a = zeros(T, n)
    b = zeros(T, n)
    c = zeros(T, n)

    @inbounds for i in 2:(n - 1)
        dsm = s[i] - s[i - 1]
        dsp = s[i + 1] - s[i]
        b[i] = dsp
        a[i] = T(2) * (dsm + dsp)
        c[i] = dsm
        xs[i] = T(3) * ((x[i + 1] - x[i]) * dsm / dsp + (x[i] - x[i - 1]) * dsp / dsm)
    end

    # set zero second derivative end conditions
    @inbounds begin
        a[1] = T(2)
        c[1] = one(T)
        xs[1] = T(3) * (x[2] - x[1]) / (s[2] - s[1])
        b[n] = one(T)
        a[n] = T(2)
        xs[n] = T(3) * (x[n] - x[n - 1]) / (s[n] - s[n - 1])
    end

    # solve for derivative array xs
    tridiagonal_solve!(a, b, c, xs)
    return xs
end

"""
    spline_derivs!(xs, x, s, xs1, xs2)

Calculate cubic spline derivatives `xs = dx/ds` for `x(s)` with endpoint conditions
`xs1` and `xs2` (`999` = zero 2nd derivative, `-999` = zero 3rd derivative, otherwise
specified 1st derivative).
Fortran: `SPLIND` (spline.f)
"""
function spline_derivs!(xs::AbstractVector{T}, x::AbstractVector{T}, s::AbstractVector{T},
                        xs1::Real, xs2::Real) where {T}
    n = length(s)
    xs1_t = T(xs1)
    xs2_t = T(xs2)
    a = zeros(T, n)
    b = zeros(T, n)
    c = zeros(T, n)

    @inbounds for i in 2:(n - 1)
        dsm = s[i] - s[i - 1]
        dsp = s[i + 1] - s[i]
        b[i] = dsp
        a[i] = T(2) * (dsm + dsp)
        c[i] = dsm
        xs[i] = T(3) * ((x[i + 1] - x[i]) * dsm / dsp + (x[i] - x[i - 1]) * dsp / dsm)
    end

    @inbounds if xs1_t == T(999)
        # set zero second derivative end condition
        a[1] = T(2)
        c[1] = one(T)
        xs[1] = T(3) * (x[2] - x[1]) / (s[2] - s[1])
    elseif xs1_t == T(-999)
        # set zero third derivative end condition
        a[1] = one(T)
        c[1] = one(T)
        xs[1] = T(2) * (x[2] - x[1]) / (s[2] - s[1])
    else
        # set specified first derivative end condition
        a[1] = one(T)
        c[1] = zero(T)
        xs[1] = xs1_t
    end

    @inbounds if xs2_t == T(999)
        b[n] = one(T)
        a[n] = T(2)
        xs[n] = T(3) * (x[n] - x[n - 1]) / (s[n] - s[n - 1])
    elseif xs2_t == T(-999)
        b[n] = one(T)
        a[n] = one(T)
        xs[n] = T(2) * (x[n] - x[n - 1]) / (s[n] - s[n - 1])
    else
        a[n] = one(T)
        b[n] = zero(T)
        xs[n] = xs2_t
    end

    # avoid singular 2x2 system when both ends request zero third derivative on 2 points
    @inbounds if n == 2 && xs1_t == T(-999) && xs2_t == T(-999)
        b[n] = one(T)
        a[n] = T(2)
        xs[n] = T(3) * (x[n] - x[n - 1]) / (s[n] - s[n - 1])
    end

    # solve for derivative array xs
    tridiagonal_solve!(a, b, c, xs)
    return xs
end

"""
    spline_averaged!(xs, x, s)

Calculate non-oscillatory spline derivatives `xs = dx/ds` by averaging adjacent
segment slopes, using end-segment slopes at endpoints and segment joints.
Fortran: `SPLINA` (spline.f)
"""
function spline_averaged!(xs::AbstractVector{T}, x::AbstractVector{T}, s::AbstractVector{T}) where {T}
    n = length(s)
    lend = true
    xs1 = zero(T)
    xs2 = zero(T)
    @inbounds for i in 1:(n - 1)
        ds = s[i + 1] - s[i]
        if ds == zero(T)
            xs[i] = xs1
            lend = true
        else
            dx = x[i + 1] - x[i]
            xs2 = dx / ds
            if lend
                xs[i] = xs2
                lend = false
            else
                xs[i] = T(0.5) * (xs1 + xs2)
            end
        end
        xs1 = xs2
    end
    @inbounds xs[n] = xs1
    return xs
end

"""
    tridiagonal_solve!(a, b, c, d)

Solve the tridiagonal system with subdiagonal `b`, diagonal `a`, superdiagonal `c`,
and right-hand side `d`. Replaces `d` with the solution and overwrites `a` and `c`.
Fortran: `TRISOL` (spline.f)
"""
function tridiagonal_solve!(a::AbstractVector{T}, b::AbstractVector{T},
                            c::AbstractVector{T}, d::AbstractVector{T}) where {T}
    kk = length(d)
    @inbounds for k in 2:kk
        km = k - 1
        c[km] = c[km] / a[km]
        d[km] = d[km] / a[km]
        a[k] = a[k] - b[k] * c[km]
        d[k] = d[k] - b[k] * d[km]
    end

    @inbounds d[kk] = d[kk] / a[kk]

    @inbounds for k in (kk - 1):-1:1
        d[k] = d[k] - c[k] * d[k + 1]
    end

    return d
end

"""
    spline_eval(ss, x, xs, s)

Evaluate the cubic spline `x(ss)` using previously computed derivatives `xs`.
Fortran: `SEVAL` (spline.f)
"""
function spline_eval(ss::Real, x::AbstractVector{T}, xs::AbstractVector{T},
                     s::AbstractVector{T}) where {T}
    n = length(s)
    ss_t = T(ss)
    ilow = 1
    i = n

    @inbounds while i - ilow > 1
        imid = (i + ilow) ÷ 2
        if ss_t < s[imid]
            i = imid
        else
            ilow = imid
        end
    end

    @inbounds begin
        ds = s[i] - s[i - 1]
        t = (ss_t - s[i - 1]) / ds
        cx1 = ds * xs[i - 1] - x[i] + x[i - 1]
        cx2 = ds * xs[i] - x[i] + x[i - 1]
        return t * x[i] + (one(T) - t) * x[i - 1] + (t - t * t) * ((one(T) - t) * cx1 - t * cx2)
    end
end

"""
    spline_deriv(ss, x, xs, s)

Evaluate the first derivative `dx/ds` of the cubic spline at `s = ss`.
Fortran: `DEVAL` (spline.f)
"""
function spline_deriv(ss::Real, x::AbstractVector{T}, xs::AbstractVector{T},
                      s::AbstractVector{T}) where {T}
    n = length(s)
    ss_t = T(ss)
    ilow = 1
    i = n

    @inbounds while i - ilow > 1
        imid = (i + ilow) ÷ 2
        if ss_t < s[imid]
            i = imid
        else
            ilow = imid
        end
    end

    @inbounds begin
        ds = s[i] - s[i - 1]
        t = (ss_t - s[i - 1]) / ds
        cx1 = ds * xs[i - 1] - x[i] + x[i - 1]
        cx2 = ds * xs[i] - x[i] + x[i - 1]
        deval = x[i] - x[i - 1] + (one(T) - T(4) * t + T(3) * t * t) * cx1 + t * (T(3) * t - T(2)) * cx2
        deval = deval / ds
        return deval
    end
end

"""
    spline_deriv2(ss, x, xs, s)

Evaluate the second derivative `d2x/ds2` of the cubic spline at `s = ss`.
Fortran: `D2VAL` (spline.f)
"""
function spline_deriv2(ss::Real, x::AbstractVector{T}, xs::AbstractVector{T},
                       s::AbstractVector{T}) where {T}
    n = length(s)
    ss_t = T(ss)
    ilow = 1
    i = n

    @inbounds while i - ilow > 1
        imid = (i + ilow) ÷ 2
        if ss_t < s[imid]
            i = imid
        else
            ilow = imid
        end
    end

    @inbounds begin
        ds = s[i] - s[i - 1]
        t = (ss_t - s[i - 1]) / ds
        cx1 = ds * xs[i - 1] - x[i] + x[i - 1]
        cx2 = ds * xs[i] - x[i] + x[i - 1]
        d2val = (T(6) * t - T(4)) * cx1 + (T(6) * t - T(2)) * cx2
        d2val = d2val / ds^2
        return d2val
    end
end

"""
    spline_curvature(ss, x, xs, y, ys, s)

Evaluate the curvature of a splined 2-D curve `(x(s), y(s))` at `s = ss`.
Fortran: `CURV` (spline.f)
"""
function spline_curvature(ss::Real, x::AbstractVector{T}, xs::AbstractVector{T},
                          y::AbstractVector{T}, ys::AbstractVector{T},
                          s::AbstractVector{T}) where {T}
    n = length(s)
    ss_t = T(ss)
    ilow = 1
    i = n

    @inbounds while i - ilow > 1
        imid = (i + ilow) ÷ 2
        if ss_t < s[imid]
            i = imid
        else
            ilow = imid
        end
    end

    @inbounds begin
        ds = s[i] - s[i - 1]
        t = (ss_t - s[i - 1]) / ds

        cx1 = ds * xs[i - 1] - x[i] + x[i - 1]
        cx2 = ds * xs[i] - x[i] + x[i - 1]
        xd = x[i] - x[i - 1] + (one(T) - T(4) * t + T(3) * t * t) * cx1 + t * (T(3) * t - T(2)) * cx2
        xdd = (T(6) * t - T(4)) * cx1 + (T(6) * t - T(2)) * cx2

        cy1 = ds * ys[i - 1] - y[i] + y[i - 1]
        cy2 = ds * ys[i] - y[i] + y[i - 1]
        yd = y[i] - y[i - 1] + (one(T) - T(4) * t + T(3) * t * t) * cy1 + t * (T(3) * t - T(2)) * cy2
        ydd = (T(6) * t - T(4)) * cy1 + (T(6) * t - T(2)) * cy2

        sd = sqrt(xd * xd + yd * yd)
        sd = max(sd, T(0.001) * ds)

        return (xd * ydd - yd * xdd) / sd^3
    end
end

"""
    spline_curvature_deriv(ss, x, xs, y, ys, s)

Evaluate the curvature derivative of a splined 2-D curve `(x(s), y(s))` at `s = ss`.
Fortran: `CURVS` (spline.f)
"""
function spline_curvature_deriv(ss::Real, x::AbstractVector{T}, xs::AbstractVector{T},
                                y::AbstractVector{T}, ys::AbstractVector{T},
                                s::AbstractVector{T}) where {T}
    n = length(s)
    ss_t = T(ss)
    ilow = 1
    i = n

    @inbounds while i - ilow > 1
        imid = (i + ilow) ÷ 2
        if ss_t < s[imid]
            i = imid
        else
            ilow = imid
        end
    end

    @inbounds begin
        ds = s[i] - s[i - 1]
        t = (ss_t - s[i - 1]) / ds

        cx1 = ds * xs[i - 1] - x[i] + x[i - 1]
        cx2 = ds * xs[i] - x[i] + x[i - 1]
        xd = x[i] - x[i - 1] + (one(T) - T(4) * t + T(3) * t * t) * cx1 + t * (T(3) * t - T(2)) * cx2
        xdd = (T(6) * t - T(4)) * cx1 + (T(6) * t - T(2)) * cx2
        xddd = T(6) * cx1 + T(6) * cx2

        cy1 = ds * ys[i - 1] - y[i] + y[i - 1]
        cy2 = ds * ys[i] - y[i] + y[i - 1]
        yd = y[i] - y[i - 1] + (one(T) - T(4) * t + T(3) * t * t) * cy1 + t * (T(3) * t - T(2)) * cy2
        ydd = (T(6) * t - T(4)) * cy1 + (T(6) * t - T(2)) * cy2
        yddd = T(6) * cy1 + T(6) * cy2

        sd = sqrt(xd * xd + yd * yd)
        sd = max(sd, T(0.001) * ds)

        bot = sd^3
        dbotdt = T(3) * sd * (xd * xdd + yd * ydd)

        top = xd * ydd - yd * xdd
        dtopdt = xd * yddd - yd * xddd

        # XFOIL quirk: computes d(curv)/dt rather than d(curv)/ds (missing 1/ds factor)
        return (dtopdt * bot - dbotdt * top) / bot^2
    end
end

"""
    spline_invert(si, xi, x, xs, s)

Invert the cubic spline `x(s)` by Newton iteration from initial guess `si` to find `s`
satisfying `x(s) = xi`. Returns the input `si` if convergence fails.
Fortran: `SINVRT` (spline.f)
"""
function spline_invert(si::Real, xi::Real, x::AbstractVector{T}, xs::AbstractVector{T},
                       s::AbstractVector{T}) where {T}
    n = length(s)
    si_cur = T(si)
    xi_t = T(xi)
    sisav = si_cur

    for _ in 1:10
        res = spline_eval(si_cur, x, xs, s) - xi_t
        resp = spline_deriv(si_cur, x, xs, s)
        ds = -res / resp
        si_cur = si_cur + ds
        if abs(ds / (s[n] - s[1])) < T(1.0e-5)
            return si_cur
        end
    end

    @debug "spline_invert: spline inversion failed; input value returned" si=sisav xi=xi_t
    return sisav
end

"""
    arc_length!(s, x, y)

Calculate cumulative chordal arc length `s` for a 2-D curve `(x, y)`.
Fortran: `SCALC` (spline.f)
"""
function arc_length!(s::AbstractVector{T}, x::AbstractVector{T}, y::AbstractVector{T}) where {T}
    n = length(s)
    @inbounds s[1] = zero(T)
    @inbounds for i in 2:n
        s[i] = s[i - 1] + sqrt((x[i] - x[i - 1])^2 + (y[i] - y[i - 1])^2)
    end
    return s
end

"""
    segmented_spline!(xs, x, s)

Calculate spline derivatives `xs = dx/ds` for `x(s)`, allowing slope discontinuities at
duplicate consecutive `s` values and using zero third-derivative end conditions on each
segment.
Fortran: `SEGSPL` (spline.f)
"""
function segmented_spline!(xs::AbstractVector{T}, x::AbstractVector{T}, s::AbstractVector{T}) where {T}
    n = length(s)
    if s[1] == s[2]
        throw(ArgumentError("segmented_spline!: first input point duplicated"))
    end
    if s[n] == s[n - 1]
        throw(ArgumentError("segmented_spline!: last input point duplicated"))
    end

    iseg0 = 1
    for iseg in 2:(n - 2)
        if s[iseg] == s[iseg + 1]
            spline_derivs!(view(xs, iseg0:iseg), view(x, iseg0:iseg), view(s, iseg0:iseg),
                           T(-999), T(-999))
            iseg0 = iseg + 1
        end
    end

    spline_derivs!(view(xs, iseg0:n), view(x, iseg0:n), view(s, iseg0:n),
                   T(-999), T(-999))
    return xs
end

"""
    segmented_spline_derivs!(xs, x, s, xs1, xs2)

Calculate spline derivatives `xs = dx/ds` for `x(s)` with endpoint conditions `xs1`, `xs2`,
allowing slope discontinuities at duplicate consecutive `s` values.
Fortran: `SEGSPLD` (spline.f)
"""
function segmented_spline_derivs!(xs::AbstractVector{T}, x::AbstractVector{T},
                                  s::AbstractVector{T}, xs1::Real, xs2::Real) where {T}
    n = length(s)
    if s[1] == s[2]
        throw(ArgumentError("segmented_spline_derivs!: first input point duplicated"))
    end
    if s[n] == s[n - 1]
        throw(ArgumentError("segmented_spline_derivs!: last input point duplicated"))
    end

    iseg0 = 1
    for iseg in 2:(n - 2)
        if s[iseg] == s[iseg + 1]
            spline_derivs!(view(xs, iseg0:iseg), view(x, iseg0:iseg), view(s, iseg0:iseg),
                           xs1, xs2)
            iseg0 = iseg + 1
        end
    end

    spline_derivs!(view(xs, iseg0:n), view(x, iseg0:n), view(s, iseg0:n),
                   xs1, xs2)
    return xs
end
