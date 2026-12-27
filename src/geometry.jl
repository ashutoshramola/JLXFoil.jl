# SPDX-License-Identifier: GPL-2.0-or-later

"""
    naca_airfoil(designation::Integer; T=Float64, nside=120) -> Airfoil{T}

Generate a NACA 4-digit or 5-digit airfoil (210xx–250xx) with `nside` points per side
in counterclockwise order from the trailing edge. Throws `ArgumentError` if the
designation is not supported. Fortran: `NACA` (xfoil.f), `NACA4`, `NACA5` (naca.f)
"""
function naca_airfoil(designation::Integer; T::Type{F}=Float64, nside::Integer=120) where {F<:Real}
    ides = Int(designation)
    ns = Int(nside)
    ns < 2 && throw(ArgumentError("naca_airfoil: nside must be at least 2, got $ns"))

    itype = 0
    if ides > 0
        if ides <= 25099
            itype = 5
        end
        if ides <= 9999
            itype = 4
        end
    end

    if itype == 4
        return _naca4(F, ides, ns)
    elseif itype == 5
        return _naca5(F, ides, ns)
    else
        throw(ArgumentError("naca_airfoil: designation $ides is not implemented"))
    end
end

function _naca4(::Type{T}, ides::Int, nside::Int) where {T<:Real}
    # TE point bunching parameter
    an = T(1.5)

    n4 = ides ÷ 1000
    n3 = (ides - n4 * 1000) ÷ 100
    n2 = (ides - n4 * 1000 - n3 * 100) ÷ 10
    n1 = ides - n4 * 1000 - n3 * 100 - n2 * 10

    m = T(n4) / T(100)
    p = T(n3) / T(10)
    thk = T(n2 * 10 + n1) / T(100)

    xx = Vector{T}(undef, nside)
    yt = Vector{T}(undef, nside)
    yc = Vector{T}(undef, nside)

    anp = an + one(T)
    for i in 1:nside
        frac = T(i - 1) / T(nside - 1)
        if i == nside
            xx[i] = one(T)
        else
            xx[i] = one(T) - anp * frac * (one(T) - frac)^an - (one(T) - frac)^anp
        end
        yt[i] = (T(0.29690) * sqrt(xx[i]) -
                 T(0.12600) * xx[i] -
                 T(0.35160) * xx[i]^2 +
                 T(0.28430) * xx[i]^3 -
                 T(0.10150) * xx[i]^4) * thk / T(0.20)
        if xx[i] < p
            yc[i] = m / p^2 * (2 * p * xx[i] - xx[i]^2)
        else
            yc[i] = m / (one(T) - p)^2 * ((one(T) - 2 * p) + 2 * p * xx[i] - xx[i]^2)
        end
    end

    nb = 2 * nside - 1
    xb = Vector{T}(undef, nb)
    yb = Vector{T}(undef, nb)
    ib = 0
    for i in nside:-1:1
        ib += 1
        xb[ib] = xx[i]
        yb[ib] = yc[i] + yt[i]
    end
    for i in 2:nside
        ib += 1
        xb[ib] = xx[i]
        yb[ib] = yc[i] - yt[i]
    end

    name = "NACA $(n4)$(n3)$(n2)$(n1)"
    return Airfoil{T}(name, xb, yb)
end

function _naca5(::Type{T}, ides::Int, nside::Int) where {T<:Real}
    # TE point bunching parameter
    an = T(1.5)

    n5 = ides ÷ 10000
    n4 = (ides - n5 * 10000) ÷ 1000
    n3 = (ides - n5 * 10000 - n4 * 1000) ÷ 100
    n2 = (ides - n5 * 10000 - n4 * 1000 - n3 * 100) ÷ 10
    n1 = ides - n5 * 10000 - n4 * 1000 - n3 * 100 - n2 * 10

    n543 = 100 * n5 + 10 * n4 + n3

    if n543 == 210
        m = T(0.0580)
        c = T(361.4)
    elseif n543 == 220
        m = T(0.1260)
        c = T(51.64)
    elseif n543 == 230
        m = T(0.2025)
        c = T(15.957)
    elseif n543 == 240
        m = T(0.2900)
        c = T(6.643)
    elseif n543 == 250
        m = T(0.3910)
        c = T(3.230)
    else
        throw(ArgumentError("naca_airfoil: illegal 5-digit designation $ides; first three digits must be 210, 220, ..., 250"))
    end

    thk = T(n2 * 10 + n1) / T(100)

    xx = Vector{T}(undef, nside)
    yt = Vector{T}(undef, nside)
    yc = Vector{T}(undef, nside)

    anp = an + one(T)
    for i in 1:nside
        frac = T(i - 1) / T(nside - 1)
        if i == nside
            xx[i] = one(T)
        else
            xx[i] = one(T) - anp * frac * (one(T) - frac)^an - (one(T) - frac)^anp
        end
        yt[i] = (T(0.29690) * sqrt(xx[i]) -
                 T(0.12600) * xx[i] -
                 T(0.35160) * xx[i]^2 +
                 T(0.28430) * xx[i]^3 -
                 T(0.10150) * xx[i]^4) * thk / T(0.20)
        if xx[i] < m
            yc[i] = (c / 6) * (xx[i]^3 - 3 * m * xx[i]^2 + m * m * (3 - m) * xx[i])
        else
            yc[i] = (c / 6) * m^3 * (one(T) - xx[i])
        end
    end

    nb = 2 * nside - 1
    xb = Vector{T}(undef, nb)
    yb = Vector{T}(undef, nb)
    ib = 0
    for i in nside:-1:1
        ib += 1
        xb[ib] = xx[i]
        yb[ib] = yc[i] + yt[i]
    end
    for i in 2:nside
        ib += 1
        xb[ib] = xx[i]
        yb[ib] = yc[i] - yt[i]
    end

    name = "NACA $(n5)$(n4)$(n3)$(n2)$(n1)"
    return Airfoil{T}(name, xb, yb)
end

function _is_comment_line(line::AbstractString)
    s = lstrip(line)
    return !isempty(s) && (s[1] == '#' || s[1] == '!')
end

function _parse_floats(::Type{T}, line::AbstractString, maxn::Int) where {T<:Real}
    # Ignore everything after '!' and split on spaces, tabs, and commas (like GETFLT)
    body = first(split(line, '!'; limit=2))
    vals = T[]
    for tok in split(body, (' ', '\t', ','); keepempty=false)
        v = tryparse(T, replace(tok, r"[dD]" => "e"))      # Fortran writes 1.0D0
        v === nothing && return vals, true
        push!(vals, v)
        length(vals) == maxn && break
    end
    return vals, false
end

"""
    read_airfoil(path; element, T=Float64) -> Airfoil{T}

Read an airfoil coordinate file: plain, labeled (first line is a name), MSES, or Lednicer (point
counts, then the upper and lower surfaces, each from the leading edge). Skips `#` and `!` comments
and accepts spaces, tabs or commas. For a file with several elements, choose one with `element`.
Fortran: `AREAD` (aread.f), `LOAD` (xfoil.f); XFOIL does not read the Lednicer format.
"""
function read_airfoil(path; element::Union{Nothing,Integer}=nothing, T::Type{F}=Float64) where {F<:Real}
    fail(why) = throw(ArgumentError("read_airfoil: $why in $path"))
    text = replace(read(path, String), '\ufeff' => "")
    lines = [(i, l) for (i, l) in enumerate(eachline(IOBuffer(text))) if !isempty(strip(l)) && !_is_comment_line(l)]
    length(lines) < 2 && fail("no coordinates")

    name = ""
    first_row = 1
    vals, bad = _parse_floats(F, lines[1][2], 2)
    if bad || length(vals) < 2
        name = String(strip(lines[1][2]))
        vals, bad = _parse_floats(F, lines[2][2], 4)
        (bad || length(vals) < 2) && fail("no coordinates after the name")
        # four numbers are the domain limits of an MSES file, unless every row has that many
        limits = length(vals) == 4 && length(lines) > 2 && length(_parse_floats(F, lines[3][2], 4)[1]) < 4
        first_row = limits ? 3 : 2
    end

    elements = [(F[], F[])]
    for (i, line) in lines[first_row:end]
        vals, bad = _parse_floats(F, line, 2)
        (bad || length(vals) < 2 || !all(isfinite, vals)) && fail("line $i does not hold two numbers")
        if vals[1] == 999 && vals[2] == 999
            push!(elements, (F[], F[]))
        else
            push!(elements[end][1], vals[1])
            push!(elements[end][2], vals[2])
        end
    end
    filter!(e -> !isempty(e[1]), elements)
    isempty(elements) && fail("no coordinates")
    if length(elements) > 1 && element === nothing
        fail("found $(length(elements)) elements, so choose one with `element = 1`, for example,")
    end
    k = something(element, 1)
    k in eachindex(elements) || fail("there is no element $k")
    return Airfoil{F}(name, _from_lednicer(elements[k]...)...)
end

"""
Joins the two surfaces if the first row holds their point counts, as in Lednicer files. The surfaces must also
start close together and end close together, because the first point of an ordinary contour can look like counts.
"""
function _from_lednicer(x, y)
    nu, nl = x[1], y[1]
    if isinteger(nu) && isinteger(nl) && nu > 1 && nl > 1 && nu + nl == length(x) - 1
        up, low = 2:Int(nu)+1, Int(nu)+2:length(x)
        size = hypot(-(extrema(@view x[2:end])...), -(extrema(@view y[2:end])...))
        apart(i, j) = hypot(x[i] - x[j], y[i] - y[j]) > size / 4
        (apart(first(up), first(low)) || apart(last(up), last(low))) && return x, y
        # both surfaces normally start at the same leading edge point: keep it once
        same = x[first(up)] == x[first(low)] && y[first(up)] == y[first(low)]
        low = same ? low[2:end] : low
        return [x[reverse(up)]; x[low]], [y[reverse(up)]; y[low]]
    end
    return x, y
end

"""
    unit_chord(airfoil) -> Airfoil

Move the leading edge to the origin and scale the chord to 1. Coefficients assume a chord of 1, so do
this for coordinates in percent or millimetres. The airfoil is not rotated. Fortran: `NORM` (xfoil.f), which
divides by the horizontal extent instead and so gives another chord if the airfoil is inclined.
"""
function unit_chord(airfoil::Airfoil{T}) where {T}
    check_shape(airfoil)
    x, y = airfoil.x, airfoil.y
    s, xs, ys = similar(x), similar(x), similar(x)
    arc_length!(s, x, y)
    segmented_spline!(xs, x, s)
    segmented_spline!(ys, y, s)
    s_le = leading_edge(x, xs, y, ys, s)
    x_le = spline_eval(s_le, x, xs, s)
    y_le = spline_eval(s_le, y, ys, s)
    chord = hypot((x[1] + x[end]) / 2 - x_le, (y[1] + y[end]) / 2 - y_le)
    return Airfoil{T}(airfoil.name, (x .- x_le) ./ chord, (y .- y_le) ./ chord)
end

"Throws an `ArgumentError` for shapes that cannot be paneled."
function check_shape(airfoil::Airfoil)
    x, y = airfoil.x, airfoil.y
    n = length(x)
    n >= 5 || throw(ArgumentError("airfoil has $n points: at least 5 are needed"))
    # Compare distances along the contour as the splines do: rounding can make distinct points coincide.
    s = arc_length!(similar(x), x, y)
    for i in 3:n
        if s[i] == s[i-1] == s[i-2]
            throw(ArgumentError("airfoil points $(i-2) to $i coincide (two coinciding points mark a sharp corner)"))
        end
    end
    s[1] == s[2] && throw(ArgumentError("airfoil points 1 and 2 coincide"))
    s[n-1] == s[n] && throw(ArgumentError("airfoil points $(n-1) and $n coincide"))
    size = Base.max(maximum(x) - minimum(x), maximum(y) - minimum(y))
    signed_area(x, y) > 1e-7 * size^2 || throw(ArgumentError("airfoil has no thickness"))
    if hypot(x[1] - x[n], y[1] - y[n]) > size / 2
        throw(ArgumentError("airfoil is open: its first and last points must both be at the trailing edge"))
    end
    return airfoil
end

"""
    leading_edge(x, xs, y, ys, s) -> s_le

Locate the leading edge spline parameter `s_le` where the surface tangent is perpendicular
to the chord line connecting the trailing edge midpoint to `(x(s_le), y(s_le))`.
Fortran: `LEFIND` (xgeom.f)
"""
function leading_edge(x::AbstractVector{T}, xs::AbstractVector{T},
                      y::AbstractVector{T}, ys::AbstractVector{T},
                      s::AbstractVector{T}) where {T<:Real}
    n = length(s)

    # Convergence tolerance
    dseps = (s[n] - s[1]) * T(1.0e-5)

    # Trailing edge midpoint coordinates
    xte = T(0.5) * (x[1] + x[n])
    yte = T(0.5) * (y[1] + y[n])

    # First guess for s_le (if loop completes without breaking, Fortran leaves I = N - 1)
    i_le = n - 1
    for i in 3:(n - 2)
        dxte = x[i] - xte
        dyte = y[i] - yte
        dx = x[i + 1] - x[i]
        dy = y[i + 1] - y[i]
        dotp = dxte * dx + dyte * dy
        if dotp < zero(T)
            i_le = i
            break
        end
    end

    sle = s[i_le]

    # Sharp leading edge (doubled point)
    if s[i_le] == s[i_le - 1]
        return sle
    end

    # Newton iteration to drive dot product between chord line and LE tangent to zero
    for iter in 1:50
        xle = spline_eval(sle, x, xs, s)
        yle = spline_eval(sle, y, ys, s)
        dxds = spline_deriv(sle, x, xs, s)
        dyds = spline_deriv(sle, y, ys, s)
        dxdd = spline_deriv2(sle, x, xs, s)
        dydd = spline_deriv2(sle, y, ys, s)

        xchord = xle - xte
        ychord = yle - yte

        res = xchord * dxds + ychord * dyds
        ress = dxds * dxds + dyds * dyds + xchord * dxdd + ychord * dydd

        dsle = -res / ress

        # XFOIL quirk: step clamp uses abs(xchord + ychord) rather than chord length
        dsle = max(dsle, -T(0.02) * abs(xchord + ychord))
        dsle = min(dsle,  T(0.02) * abs(xchord + ychord))
        sle = sle + dsle
        if abs(dsle) < dseps
            return sle
        end
    end

    @debug "leading_edge: LE point not found; continuing with initial guess"
    return s[i_le]
end

"""
    expanding_spacing!(s, ds1, smax)

Fill `s` with a geometrically stretched distribution from `0` to `smax` whose first
interval is `ds1`, solving for the constant step ratio by Newton's method.
Fortran: `SETEXP` (xutils.f)
"""
function expanding_spacing!(s::AbstractVector{T}, ds1::Real, smax::Real) where {T<:Real}
    nn = length(s)
    ds1_t = T(ds1)
    smax_t = T(smax)

    sigma = smax_t / ds1_t
    nex = nn - 1
    rnex = T(nex)
    rni = one(T) / rnex

    # Solve quadratic for initial geometric ratio guess
    aaa = rnex * (rnex - one(T)) * (rnex - 2) / 6
    bbb = rnex * (rnex - one(T)) / 2
    ccc = rnex - sigma

    disc = bbb^2 - 4 * aaa * ccc
    disc = max(zero(T), disc)

    if nex <= 1
        throw(ArgumentError("expanding_spacing!: cannot fill array, length $nn too small"))
    elseif nex == 2
        ratio = -ccc / bbb + one(T)
    else
        ratio = (-bbb + sqrt(disc)) / (2 * aaa) + one(T)
    end

    if ratio != one(T)
        # Newton iteration for actual geometric ratio
        converged = false
        for iter in 1:100
            sigman = (ratio^nex - one(T)) / (ratio - one(T))
            res = sigman^rni - sigma^rni
            dresdr = rni * sigman^rni * (rnex * ratio^(nex - 1) - sigman) / (ratio^nex - one(T))

            dratio = -res / dresdr
            ratio = ratio + dratio

            if abs(dratio) < T(1.0e-5)
                converged = true
                break
            end
        end
        if !converged
            @debug "expanding_spacing!: convergence failed; continuing anyway"
        end
    end

    # Set up stretched array using converged geometric ratio
    s[1] = zero(T)
    ds = ds1_t
    for i in 2:nn
        s[i] = s[i - 1] + ds
        ds = ds * ratio
    end

    return s
end

"""
    continuous_atan(y, x, thold)

Return `atan(y, x)` shifted by an integer multiple of `2π` so that the angle change from
`thold` stays within `[-π, π]`. Fortran: `ATANC` (xutils.f)
"""
function continuous_atan(y::T, x::T, thold::T) where {T<:Real}
    pi_t = T(pi)
    tpi = 2 * pi_t

    thnew = atan(y, x)
    dthet = thnew - thold

    # Remove multiples of 2*pi so angle change cannot exceed +/- pi
    dtcorr = dthet - tpi * trunc(Int, (dthet + copysign(pi_t, dthet)) / tpi)
    return thold + dtcorr
end

continuous_atan(y::Real, x::Real, thold::Real) = continuous_atan(promote(y, x, thold)...)

"""
    normal_vectors!(nx, ny, x, y, s)

Compute outward unit normal vector components `(nx, ny)` at airfoil panel nodes from
segmented splines, averaging normals at doubled corner points. Fortran: `NCALC` (xpanel.f)
"""
function normal_vectors!(nx::AbstractVector{T}, ny::AbstractVector{T},
                         x::AbstractVector{T}, y::AbstractVector{T},
                         s::AbstractVector{T}) where {T<:Real}
    n = length(s)
    n <= 1 && return (nx, ny)

    segmented_spline!(nx, x, s)
    segmented_spline!(ny, y, s)
    for i in 1:n
        sx = ny[i]
        sy = -nx[i]
        smod = sqrt(sx * sx + sy * sy)
        nx[i] = sx / smod
        ny[i] = sy / smod
    end

    # Average normal vectors at corner points
    for i in 1:(n - 1)
        if s[i] == s[i + 1]
            sx = T(0.5) * (nx[i] + nx[i + 1])
            sy = T(0.5) * (ny[i] + ny[i + 1])
            smod = sqrt(sx * sx + sy * sy)
            nx[i] = sx / smod
            ny[i] = sy / smod
            nx[i + 1] = sx / smod
            ny[i + 1] = sy / smod
        end
    end

    return (nx, ny)
end

"""
    panel_angles!(p::Panels)

Compute the outward normal angle `p.angle` of each airfoil surface panel and the trailing
edge panel. Fortran: `APCALC` (xpanel.f)
"""
function panel_angles!(p::Panels{T}) where {T}
    n = p.n
    x = p.x
    y = p.y
    nx = p.nx
    ny = p.ny
    apanel = p.angle

    # Airfoil surface panels
    for i in 1:(n - 1)
        sx = x[i + 1] - x[i]
        sy = y[i + 1] - y[i]
        if sx == zero(T) && sy == zero(T)
            apanel[i] = atan(-ny[i], -nx[i])
        else
            apanel[i] = atan(sx, -sy)
        end
    end

    # Trailing edge panel
    if p.sharp
        apanel[n] = T(pi)
    else
        sx = x[1] - x[n]
        sy = y[1] - y[n]
        apanel[n] = atan(-sx, sy) + T(pi)
    end

    return p
end

"""
    te_geometry!(p::Panels)

Compute the trailing edge gap length (`te_gap`), its projections normal and parallel to
the TE bisector (`te_normal`, `te_stream`), and the `sharp` flag.
Fortran: `TECALC` (xfoil.f)
"""
function te_geometry!(p::Panels{T}) where {T}
    n = p.n

    # TE base vector and TE bisector components
    dxte = p.x[1] - p.x[n]
    dyte = p.y[1] - p.y[n]
    dxs = T(0.5) * (-p.xs[1] + p.xs[n])
    dys = T(0.5) * (-p.ys[1] + p.ys[n])

    # Normal and streamwise projected TE gap areas
    p.te_normal = dxs * dyte - dys * dxte
    p.te_stream = dxs * dxte + dys * dyte

    # Total TE gap length
    p.te_gap = sqrt(dxte^2 + dyte^2)
    p.sharp = p.te_gap < T(0.0001) * p.chord

    return p
end

"""
    make_panels(airfoil::Airfoil{T}, settings::Settings) -> Panels{T}

Generate a curvature-clustered panel distribution from `airfoil` using `settings`,
preserving corners and computing splines, normals, TE geometry, and panel angles.
Fortran: `PANGEN` (xfoil.f)
"""
function make_panels(airfoil::Airfoil{T}, settings::Settings) where {T}
    xb = airfoil.x
    yb = airfoil.y
    nb = length(xb)
    check_shape(airfoil)

    npan = settings.npanel
    npan >= 10 || throw(ArgumentError("npanel must be at least 10, got $npan"))
    cvpar = T(settings.bunching)
    cterat = T(settings.te_density)
    ctrrat = T(settings.refine_density)
    xsref1 = T(settings.refine_top[1])
    xsref2 = T(settings.refine_top[2])
    xpref1 = T(settings.refine_bottom[1])
    xpref2 = T(settings.refine_bottom[2])

    # Number of temporary nodes exceeds requested panel count by factor IPFAC
    ipfac = 5
    n = npan

    # Arc length and segmented splines of buffer airfoil
    sb = Vector{T}(undef, nb)
    xbp = Vector{T}(undef, nb)
    ybp = Vector{T}(undef, nb)
    arc_length!(sb, xb, yb)
    segmented_spline!(xbp, xb, sb)
    segmented_spline!(ybp, yb, sb)

    # Normalizing length (~ chord)
    sbref = T(0.5) * (sb[nb] - sb[1])

    # Curvature array (W5 in Fortran)
    w5 = Vector{T}(undef, nb)
    for i in 1:nb
        w5[i] = abs(spline_curvature(sb[i], xb, xbp, yb, ybp, sb)) * sbref
    end

    # Locate LE arc length and normalized curvature there
    sble = leading_edge(xb, xbp, yb, ybp, sb)
    cvle = abs(spline_curvature(sble, xb, xbp, yb, ybp, sb)) * sbref

    # Check for doubled point (sharp corner) at LE
    ible = 0
    for i in 1:(nb - 1)
        if sble == sb[i] && sble == sb[i + 1]
            ible = i
            break
        end
    end

    # LE and TE points
    xble = spline_eval(sble, xb, xbp, sb)
    yble = spline_eval(sble, yb, ybp, sb)
    xbte = T(0.5) * (xb[1] + xb[nb])
    ybte = T(0.5) * (yb[1] + yb[nb])
    chbsq = (xbte - xble)^2 + (ybte - yble)^2

    # Average curvature over 2*nk+1 points within Rcurv of LE point
    nk = 3
    cvsum = zero(T)
    for k in -nk:nk
        frac = T(k) / T(nk)
        sbk = sble + frac * sbref / max(cvle, T(20))
        cvk = abs(spline_curvature(sbk, xb, xbp, yb, ybp, sb)) * sbref
        cvsum += cvk
    end
    cvavg = cvsum / T(2 * nk + 1)

    # Dummy curvature for sharp LE
    if ible != 0
        cvavg = T(10)
    end

    # Curvature attraction coefficient actually used
    cc = 6 * cvpar

    # Artificial curvature at TE to bunch panels there
    cvte = cvavg * cterat
    w5[1] = cvte
    w5[nb] = cvte

    # Smooth curvature array for smoother panel size distribution.
    # Smoothing length = 1 / averaged LE curvature, clamped to >= 1/4 average panel spacing.
    smool = max(one(T) / max(cvavg, T(20)), T(0.25) / T(npan ÷ 2))
    smoosq = (smool * sbref)^2

    # Tri-diagonal system for smoothed curvatures (W1 = lower, W2 = main, W3 = upper)
    c_w1 = zeros(T, nb)
    c_w2 = zeros(T, nb)
    c_w3 = zeros(T, nb)

    c_w2[1] = one(T)
    c_w3[1] = zero(T)
    for i in 2:(nb - 1)
        dsm = sb[i] - sb[i - 1]
        dsp = sb[i + 1] - sb[i]
        dso = T(0.5) * (sb[i + 1] - sb[i - 1])

        if dsm == zero(T) || dsp == zero(T)
            # Leave curvature at corner point unchanged
            c_w1[i] = zero(T)
            c_w2[i] = one(T)
            c_w3[i] = zero(T)
        else
            c_w1[i] = smoosq * (-one(T) / dsm) / dso
            c_w2[i] = smoosq * (one(T) / dsp + one(T) / dsm) / dso + one(T)
            c_w3[i] = smoosq * (-one(T) / dsp) / dso
        end
    end
    c_w1[nb] = zero(T)
    c_w2[nb] = one(T)

    # Fix curvature at LE point by modifying equations adjacent to LE
    for i in 2:(nb - 1)
        if sb[i] == sble || i == ible || i == ible + 1
            # Node falls right on LE point: fix curvature there
            c_w1[i] = zero(T)
            c_w2[i] = one(T)
            c_w3[i] = zero(T)
            w5[i] = cvle
        elseif sb[i - 1] < sble && sb[i] > sble
            # Modify equation at node just before LE point
            dsm = sb[i - 1] - sb[i - 2]
            dsp = sble - sb[i - 1]
            dso = T(0.5) * (sble - sb[i - 2])

            c_w1[i - 1] = smoosq * (-one(T) / dsm) / dso
            c_w2[i - 1] = smoosq * (one(T) / dsp + one(T) / dsm) / dso + one(T)
            c_w3[i - 1] = zero(T)
            w5[i - 1] = w5[i - 1] + smoosq * cvle / (dsp * dso)

            # Modify equation at node just after LE point
            dsm = sb[i] - sble
            dsp = sb[i + 1] - sb[i]
            dso = T(0.5) * (sb[i + 1] - sble)

            c_w1[i] = zero(T)
            c_w2[i] = smoosq * (one(T) / dsp + one(T) / dsm) / dso + one(T)
            c_w3[i] = smoosq * (-one(T) / dsp) / dso
            w5[i] = w5[i] + smoosq * cvle / (dsm * dso)

            break
        end
    end

    # Artificial curvature in top/bottom local refinement zones
    for i in 2:(nb - 1)
        xoc = ((xb[i] - xble) * (xbte - xble) +
               (yb[i] - yble) * (ybte - yble)) / chbsq

        if sb[i] < sble
            if xoc > xsref1 && xoc < xsref2
                c_w1[i] = zero(T)
                c_w2[i] = one(T)
                c_w3[i] = zero(T)
                w5[i] = cvle * ctrrat
            end
        else
            if xoc > xpref1 && xoc < xpref2
                c_w1[i] = zero(T)
                c_w2[i] = one(T)
                c_w3[i] = zero(T)
                w5[i] = cvle * ctrrat
            end
        end
    end

    # Solve for smoothed curvature array w5
    if ible == 0
        tridiagonal_solve!(c_w2, c_w1, c_w3, w5)
    else
        tridiagonal_solve!(view(c_w2, 1:ible), view(c_w1, 1:ible),
                           view(c_w3, 1:ible), view(w5, 1:ible))
        tridiagonal_solve!(view(c_w2, (ible + 1):nb), view(c_w1, (ible + 1):nb),
                           view(c_w3, (ible + 1):nb), view(w5, (ible + 1):nb))
    end

    # Normalize smoothed curvature array by its peak magnitude
    cvmax = zero(T)
    for i in 1:nb
        cvmax = max(cvmax, abs(w5[i]))
    end
    for i in 1:nb
        w5[i] = w5[i] / cvmax
    end

    # Spline normalized curvature array (W6 = dW5/dS)
    w6 = Vector{T}(undef, nb)
    segmented_spline!(w6, w5, sb)

    # Initial guess for temporary node positions uniform in s
    nn = ipfac * (n - 1) + 1
    snew = Vector{T}(undef, nn)

    # Ratio of panel length at TE to one away from TE
    rdste = T(0.667)
    rtf = (rdste - one(T)) * 2 + one(T)

    nn1 = 0
    if ible == 0
        dsavg = (sb[nb] - sb[1]) / (T(nn - 3) + 2 * rtf)
        snew[1] = sb[1]
        for i in 2:(nn - 1)
            snew[i] = sb[1] + dsavg * (T(i - 2) + rtf)
        end
        snew[nn] = sb[nb]
    else
        nfrac1 = (n * ible) ÷ nb

        nn1 = ipfac * (nfrac1 - 1) + 1
        dsavg1 = (sble - sb[1]) / (T(nn1 - 2) + rtf)
        snew[1] = sb[1]
        for i in 2:nn1
            snew[i] = sb[1] + dsavg1 * (T(i - 2) + rtf)
        end

        # XFOIL quirk: applies RTF offset at the LE end (nn1+1) rather than TE end (nn-1)
        # of the second segment's initial guess; Newton iteration enforces RTF at both TEs.
        nn2 = nn - nn1 + 1
        dsavg2 = (sb[nb] - sble) / (T(nn2 - 2) + rtf)
        for i in 2:(nn2 - 1)
            snew[i - 1 + nn1] = sble + dsavg2 * (T(i - 2) + rtf)
        end
        snew[nn] = sb[nb]
    end

    # Work arrays for Newton tridiagonal system
    w1 = zeros(T, nn)
    w2 = zeros(T, nn)
    w3 = zeros(T, nn)
    w4 = zeros(T, nn)

    # Newton iteration loop for new node positions
    converged = false
    for iter in 1:20
        cv1 = spline_eval(snew[1], w5, w6, sb)
        cv2 = spline_eval(snew[2], w5, w6, sb)
        cvs1 = spline_deriv(snew[1], w5, w6, sb)
        cvs2 = spline_deriv(snew[2], w5, w6, sb)

        cavm = sqrt(cv1^2 + cv2^2)
        if cavm == zero(T)
            cavm_s1 = zero(T)
            cavm_s2 = zero(T)
        else
            cavm_s1 = cvs1 * cv1 / cavm
            cavm_s2 = cvs2 * cv2 / cavm
        end

        for i in 2:(nn - 1)
            dsm = snew[i] - snew[i - 1]
            dsp = snew[i] - snew[i + 1]
            cv3 = spline_eval(snew[i + 1], w5, w6, sb)
            cvs3 = spline_deriv(snew[i + 1], w5, w6, sb)

            cavp = sqrt(cv3^2 + cv2^2)
            if cavp == zero(T)
                cavp_s2 = zero(T)
                cavp_s3 = zero(T)
            else
                cavp_s2 = cvs2 * cv2 / cavp
                cavp_s3 = cvs3 * cv3 / cavp
            end

            fm = cc * cavm + one(T)
            fp = cc * cavp + one(T)

            rez = dsp * fp + dsm * fm

            # Lower, main, and upper diagonals
            w1[i] = -fm + cc * dsm * cavm_s1
            w2[i] = fp + fm + cc * (dsp * cavp_s2 + dsm * cavm_s2)
            w3[i] = -fp + cc * dsp * cavp_s3

            # Residual requiring (1 + C*curv)*deltaS equal on both sides of node i
            w4[i] = -rez

            cv1 = cv2
            cv2 = cv3
            cvs1 = cvs2
            cvs2 = cvs3
            cavm = cavp
            cavm_s1 = cavp_s2
            cavm_s2 = cavp_s3
        end

        # Fix endpoints (at TE)
        w2[1] = one(T)
        w3[1] = zero(T)
        w4[1] = zero(T)
        w1[nn] = zero(T)
        w2[nn] = one(T)
        w4[nn] = zero(T)

        if rtf != one(T)
            # Fudge equations adjacent to TE to get TE panel length ratio RTF
            w4[2] = -((snew[2] - snew[1]) + rtf * (snew[2] - snew[3]))
            w1[2] = -one(T)
            w2[2] = one(T) + rtf
            w3[2] = -rtf

            i = nn - 1
            w4[i] = -((snew[i] - snew[i + 1]) + rtf * (snew[i] - snew[i - 1]))
            w3[i] = -one(T)
            w2[i] = one(T) + rtf
            w1[i] = -rtf
        end

        # Fix sharp LE point
        if ible != 0
            w1[nn1] = zero(T)
            w2[nn1] = one(T)
            w3[nn1] = zero(T)
            w4[nn1] = sble - snew[nn1]
        end

        # Solve for changes w4 in node position arc length values
        tridiagonal_solve!(w2, w1, w3, w4)

        # Under-relaxation factor to keep nodes from changing order
        rlx = one(T)
        dmax = zero(T)
        for i in 1:(nn - 1)
            ds = snew[i + 1] - snew[i]
            dds = w4[i + 1] - w4[i]
            dsrat = one(T) + rlx * dds / ds
            if dsrat > 4
                rlx = (T(4) - one(T)) * ds / dds
            end
            if dsrat < T(0.2)
                rlx = (T(0.2) - one(T)) * ds / dds
            end
            dmax = max(abs(w4[i]), dmax)
        end

        # Update node positions
        for i in 2:(nn - 1)
            snew[i] = snew[i] + rlx * w4[i]
        end

        if abs(dmax) < T(1.0e-3)
            converged = true
            break
        end
    end
    if !converged
        @debug "make_panels: paneling convergence failed; continuing anyway"
    end

    # Extract every IPFAC-th temporary node as the new panel coordinates
    x = Vector{T}(undef, n)
    y = Vector{T}(undef, n)
    s = Vector{T}(undef, n)
    for i in 1:n
        ind = ipfac * (i - 1) + 1
        s[i] = snew[ind]
        x[i] = spline_eval(snew[ind], xb, xbp, sb)
        y[i] = spline_eval(snew[ind], yb, ybp, sb)
    end

    # Check buffer airfoil for corners (doubled points) and insert them
    for ib in 1:(nb - 1)
        if sb[ib] == sb[ib + 1]
            xbcorn = xb[ib]
            ybcorn = yb[ib]
            sbcorn = sb[ib]

            for i in 1:n
                s[i] <= sbcorn && continue

                insert!(x, i, xbcorn)
                insert!(y, i, ybcorn)
                insert!(s, i, sbcorn)
                n += 1

                # Shift nodes adjacent to corner to keep panel sizes comparable
                if i - 2 >= 1
                    s[i - 1] = T(0.5) * (s[i] + s[i - 2])
                    x[i - 1] = spline_eval(s[i - 1], xb, xbp, sb)
                    y[i - 1] = spline_eval(s[i - 1], yb, ybp, sb)
                end

                if i + 2 <= n
                    s[i + 1] = T(0.5) * (s[i] + s[i + 2])
                    x[i + 1] = spline_eval(s[i + 1], xb, xbp, sb)
                    y[i + 1] = spline_eval(s[i + 1], yb, ybp, sb)
                end

                break
            end
        end
    end

    p = Panels{T}(n)
    for i in 1:n
        p.x[i] = x[i]
        p.y[i] = y[i]
    end

    xv = view(p.x, 1:n)
    yv = view(p.y, 1:n)
    sv = view(p.s, 1:n)
    xsv = view(p.xs, 1:n)
    ysv = view(p.ys, 1:n)
    nxv = view(p.nx, 1:n)
    nyv = view(p.ny, 1:n)

    arc_length!(sv, xv, yv)
    segmented_spline!(xsv, xv, sv)
    segmented_spline!(ysv, yv, sv)
    p.s_le = leading_edge(xv, xsv, yv, ysv, sv)

    p.x_le = spline_eval(p.s_le, xv, xsv, sv)
    p.y_le = spline_eval(p.s_le, yv, ysv, sv)
    p.x_te = T(0.5) * (p.x[1] + p.x[n])
    p.y_te = T(0.5) * (p.y[1] + p.y[n])
    p.chord = sqrt((p.x_te - p.x_le)^2 + (p.y_te - p.y_le)^2)

    te_geometry!(p)
    normal_vectors!(nxv, nyv, xv, yv, sv)
    panel_angles!(p)

    return p
end

"""
    panels_from_points(airfoil::Airfoil{T}) -> Panels{T}

Create `Panels{T}` directly from the points of `airfoil` (stripping doubled points),
computing arc length, splines, normals, LE/TE geometry, and panel angles.
Fortran: `ABCOPY` (xgdes.f)
"""
function panels_from_points(airfoil::Airfoil{T}) where {T}
    nb = length(airfoil.x)
    check_shape(airfoil)

    xbuf = copy(airfoil.x)
    ybuf = copy(airfoil.y)
    n = nb

    # Strip out doubled points
    # XFOIL quirk: advances i after shifting, so three consecutive identical points only lose one
    i = 1
    while true
        i += 1
        if xbuf[i - 1] == xbuf[i] && ybuf[i - 1] == ybuf[i]
            for j in i:(n - 1)
                xbuf[j] = xbuf[j + 1]
                ybuf[j] = ybuf[j + 1]
            end
            n -= 1
        end
        i < n || break
    end

    p = Panels{T}(n)
    for i in 1:n
        p.x[i] = xbuf[i]
        p.y[i] = ybuf[i]
    end

    xv = view(p.x, 1:n)
    yv = view(p.y, 1:n)
    sv = view(p.s, 1:n)
    xsv = view(p.xs, 1:n)
    ysv = view(p.ys, 1:n)
    nxv = view(p.nx, 1:n)
    nyv = view(p.ny, 1:n)

    arc_length!(sv, xv, yv)
    segmented_spline!(xsv, xv, sv)
    segmented_spline!(ysv, yv, sv)
    normal_vectors!(nxv, nyv, xv, yv, sv)
    p.s_le = leading_edge(xv, xsv, yv, ysv, sv)

    p.x_le = spline_eval(p.s_le, xv, xsv, sv)
    p.y_le = spline_eval(p.s_le, yv, ysv, sv)
    p.x_te = T(0.5) * (p.x[1] + p.x[n])
    p.y_te = T(0.5) * (p.y[1] + p.y[n])
    p.chord = sqrt((p.x_te - p.x_le)^2 + (p.y_te - p.y_le)^2)

    te_geometry!(p)
    panel_angles!(p)

    return p
end
